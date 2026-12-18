// SPDX-License-Identifier: MIT
//
// gxz reference engine (port of gxz_stock.c): tar stream fed to the
// unmodified liblzma preset encoder (single-threaded). Kept as a
// correctness and ratio reference for the domain-specific engine.

use crate::ffi;
use gxz_api::{die, tar_header, tar_header_cap, Archive, Opts, Out};

pub struct StockArchive<'a> {
    out: Out<'a>,
    strm: ffi::lzma_stream,
    obuf: Vec<u8>,
    emitted: u64,
    raw: bool,
    ended: bool,
}

// SAFETY: the lzma_stream is owned by this instance and only used through
// &mut self; liblzma keeps no thread-affine state in it.
unsafe impl Send for StockArchive<'_> {}

static ZEROS: [u8; 1024] = [0u8; 1024];

impl StockArchive<'_> {
    fn code(&mut self, input: &[u8], act: i32) -> i32 {
        self.strm.next_in = if input.is_empty() { std::ptr::null() } else { input.as_ptr() };
        self.strm.avail_in = input.len();
        loop {
            self.strm.next_out = self.obuf.as_mut_ptr();
            self.strm.avail_out = self.obuf.len();
            let r = unsafe { ffi::lzma_code(&mut self.strm, act) };
            let have = self.obuf.len() - self.strm.avail_out;
            if have > 0 {
                if self.out.write_all(&self.obuf[..have]).is_err() {
                    return -1;
                }
                self.emitted += have as u64;
            }
            if r == ffi::LZMA_STREAM_END {
                return 0;
            }
            if r != ffi::LZMA_OK {
                die!("liblzma encoder error {}", r);
            }
            if act == ffi::LZMA_RUN && self.strm.avail_in == 0 {
                return 0;
            }
        }
    }

    fn end(&mut self) {
        if !self.ended {
            unsafe { ffi::lzma_end(&mut self.strm) };
            self.ended = true;
        }
    }
}

impl Drop for StockArchive<'_> {
    fn drop(&mut self) {
        self.end();
    }
}

impl Archive for StockArchive<'_> {
    fn add(&mut self, name: &[u8], data: &[u8]) -> i32 {
        let mut hdr = vec![0u8; tar_header_cap(name.len())];
        let hlen = tar_header(&mut hdr, name, data.len() as u64);
        let mut ret = self.code(&hdr[..hlen], ffi::LZMA_RUN);
        drop(hdr);
        if ret == 0 {
            ret = self.code(data, ffi::LZMA_RUN);
        }
        if ret == 0 && (data.len() & 511) != 0 {
            ret = self.code(&ZEROS[..512 - (data.len() & 511)], ffi::LZMA_RUN);
        }
        ret
    }

    fn add_raw(&mut self, data: &[u8]) -> i32 {
        if data.is_empty() {
            0
        } else {
            self.code(data, ffi::LZMA_RUN)
        }
    }

    fn emitted(&mut self, _limit: u64) -> u64 {
        self.emitted
    }

    fn finish(&mut self) -> i32 {
        let mut ret = if self.raw { 0 } else { self.code(&ZEROS, ffi::LZMA_RUN) };
        if ret == 0 {
            ret = self.code(&[], ffi::LZMA_FINISH);
        }
        self.end();
        ret
    }
}

/// gxz_stock_open
pub fn stock_open<'a>(out: Out<'a>, opts: &Opts) -> Option<Box<dyn Archive + 'a>> {
    let mut s = Box::new(StockArchive {
        out,
        strm: ffi::lzma_stream::init(),
        obuf: vec![0u8; 1 << 16],
        emitted: 0,
        raw: opts.raw,
        ended: true,
    });
    if unsafe { ffi::lzma_easy_encoder(&mut s.strm, 9, ffi::LZMA_CHECK_CRC64) } != ffi::LZMA_OK {
        return None;
    }
    s.ended = false;
    Some(s)
}
