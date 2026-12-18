// SPDX-License-Identifier: MIT
//
// gxz - bzip2 members of a BMS archive, written by the unmodified libbz2
// encoder at block size 9: the stream of `bzip2 -9` (= `bzip2 --best`),
// byte for byte (port of gxz_bz2.c).
//
// With one thread the file goes through one libbz2 stream. With several
// threads the same bytes are produced block by block: a bzip2 stream is a
// sequence of independently coded blocks (bit-aligned, each with its CRC)
// followed by a combined CRC, and libbz2 cuts the blocks by a simple rule
// on the output of its first run-length stage. That rule is followed here
// on the input (BzScan) to find the input range of every block; each range
// is then compressed as a stream of its own by libbz2 in a worker thread,
// and the block of each such stream is spliced, bit by bit, into one
// stream with the combined CRC. Nothing of libbz2 is modified or copied;
// only its block-cutting rule (bzlib.c: ADD_CHAR_TO_BLOCK,
// add_pair_to_block, copy_input_until_stop) is re-stated. Every spliced
// block is checked to be the only block of its stream; if that ever fails,
// the member is written by the one-stream path instead.

use crate::ffi;
use crate::out::OutFile;
use crate::util::{die_cat, CIn};
use gxz_api::die;
use std::io::Write;

const BZ_IO_CHUNK: usize = 1 << 22;
const BZ_NBLOCK_MAX: u32 = 100000 * 9 - 19; // libbz2: nblockMAX at block size 9
const BZ_MAX_THREADS: usize = 64;
// Input held for one round of blocks: a round is cut short when more is
// buffered (one block of a constant input covers 46 MB).
const BZ_ROUND_BYTES: usize = 256 << 20;

fn write_error(e: &std::io::Error) -> ! {
    die_cat(&[b"write error: ", &ffi::ioerr(e)])
}

/// One libbz2 stream for the whole file (what the bzip2 program does).
fn bz2_serial(inp: &mut CIn, in_path: &[u8], out: &mut OutFile) -> u64 {
    let mut bz: ffi::bz_stream = unsafe { std::mem::zeroed() };
    if unsafe { ffi::BZ2_bzCompressInit(&mut bz, 9, 0, 0) } != ffi::BZ_OK {
        die!("cannot initialize the bzip2 encoder");
    }
    let mut ibuf = vec![0u8; BZ_IO_CHUNK];
    let mut obuf = vec![0u8; BZ_IO_CHUNK];
    let mut total = 0u64;
    let mut action = ffi::BZ_RUN;
    loop {
        if action == ffi::BZ_RUN && bz.avail_in == 0 {
            let r = inp.fread(&mut ibuf);
            if r == 0 {
                if inp.error {
                    die_cat(&[in_path, b": read error"]);
                }
                action = ffi::BZ_FINISH;
            }
            total += r as u64;
            bz.next_in = ibuf.as_mut_ptr() as *mut _;
            bz.avail_in = r as u32;
        }
        bz.next_out = obuf.as_mut_ptr() as *mut _;
        bz.avail_out = BZ_IO_CHUNK as u32;
        let rc = unsafe { ffi::BZ2_bzCompress(&mut bz, action) };
        let have = BZ_IO_CHUNK - bz.avail_out as usize;
        if have > 0 {
            if let Err(e) = out.write_all(&obuf[..have]) {
                write_error(&e);
            }
        }
        if rc == ffi::BZ_STREAM_END {
            break;
        }
        if rc != ffi::BZ_RUN_OK && rc != ffi::BZ_FINISH_OK {
            die!("bzip2 encoder error {}", rc);
        }
    }
    unsafe { ffi::BZ2_bzCompressEnd(&mut bz) };
    total
}

////////////////////////////////////////////////////////////////////////
// Bits
////////////////////////////////////////////////////////////////////////

#[derive(Default)]
struct BitW {
    buf: Vec<u8>,
    acc: u64, // pending bits, in the low nacc bits
    nacc: u32,
}

#[inline]
fn mask(nbits: u32) -> u32 {
    if nbits == 32 {
        u32::MAX
    } else {
        (1u32 << nbits) - 1
    }
}

impl BitW {
    fn put(&mut self, value: u32, nbits: u32) {
        self.acc = (self.acc << nbits) | (value & mask(nbits)) as u64;
        self.nacc += nbits;
        if self.buf.len() + 8 > self.buf.capacity() {
            let cap = self.buf.capacity() * 2 + (1 << 20);
            self.buf.reserve_exact(cap - self.buf.len());
        }
        while self.nacc >= 8 {
            self.nacc -= 8;
            self.buf.push((self.acc >> self.nacc) as u8);
        }
    }

    /// Append the bits [from, to) of src.
    fn copy(&mut self, src: &[u8], mut from: u64, to: u64) {
        while to - from >= 32 {
            self.put(get_bits(src, from, 32), 32);
            from += 32;
        }
        if to > from {
            self.put(get_bits(src, from, (to - from) as u32), (to - from) as u32);
        }
    }

    /// Write the complete bytes collected so far; the pending bits stay.
    fn flush(&mut self, out: &mut OutFile) {
        if !self.buf.is_empty() {
            if let Err(e) = out.write_all(&self.buf) {
                write_error(&e);
            }
        }
        self.buf.clear();
    }
}

/// The nbits (<= 32) bits of src from bit position pos (first bit of a
/// byte is its most significant one).
#[inline]
fn get_bits(src: &[u8], pos: u64, nbits: u32) -> u32 {
    let b = (pos >> 3) as usize;
    let mut v = 0u64;
    for i in 0..5 {
        v = (v << 8) | src[b + i] as u64; // callers keep 5 bytes readable
    }
    ((v >> (40 - (pos & 7) as u32 - nbits)) as u32) & mask(nbits)
}

////////////////////////////////////////////////////////////////////////
// Blocks
////////////////////////////////////////////////////////////////////////

/// State of libbz2's first run-length stage, as far as it decides where a
/// block is full: the current run and the number of bytes in the block.
struct BzScan {
    ch: u32, // 256: no byte seen yet
    len: u32,
    nblock: u32,
}

struct BzJob {
    out: Vec<u8>,
    outlen: u32,
    rc: i32,
}

fn bz_worker(input: &[u8]) -> BzJob {
    // Room for the stream of an incompressible block, and for get_bits.
    let cap = input.len() + input.len() / 100 + 600 + 8;
    let mut out: Vec<u8> = Vec::new();
    if out.try_reserve_exact(cap).is_err() {
        return BzJob { out, outlen: 0, rc: ffi::BZ_MEM_ERROR };
    }
    out.resize(cap, 0);
    let mut outlen = (cap - 8) as u32;
    let rc = unsafe {
        ffi::BZ2_bzBuffToBuffCompress(
            out.as_mut_ptr() as *mut _,
            &mut outlen,
            input.as_ptr() as *mut _,
            input.len() as u32,
            9,
            0,
            0,
        )
    };
    BzJob { out, outlen, rc }
}

/// Splice the single block of the stream in j into w and fold its CRC into
/// combined. Returns false if the stream is not "header, one block, end
/// mark, CRC of that block".
fn bz_splice(w: &mut BitW, j: &BzJob, combined: &mut u32) -> bool {
    let s = &j.out[..];
    let bits = j.outlen as u64 * 8;
    if j.outlen < 4 + 10 + 10
        || &s[..4] != b"BZh9"
        || get_bits(s, 32, 24) != 0x314159
        || get_bits(s, 56, 24) != 0x265359
    {
        return false;
    }
    let crc = get_bits(s, 80, 32);
    let mut end = 0u64;
    let mut found = 0u32;
    for pad in 0..8u64 {
        let pos = bits - pad - 80;
        if get_bits(s, pos, 24) == 0x177245
            && get_bits(s, pos + 24, 24) == 0x385090
            && get_bits(s, pos + 48, 32) == crc
            && (pad == 0 || get_bits(s, bits - pad, pad as u32) == 0)
        {
            end = pos;
            found += 1;
        }
    }
    if found != 1 {
        return false;
    }
    w.copy(s, 32, end);
    *combined = combined.rotate_left(1) ^ crc;
    true
}

/// The stream of bz2_serial, block by block on up to nthreads threads.
/// Returns None (with the output cut back to where the member started and
/// the input rewound) if a consistency check failed; else (input bytes,
/// blocks).
fn bz2_parallel(inp: &mut CIn, in_path: &[u8], out: &mut OutFile, nthreads: usize) -> Option<(u64, u64)> {
    let start = out.tell()?; // not seekable: one stream
    let mut w = BitW::default();
    let mut blocks = 0u64;
    w.put(0x425A6839, 32); // "BZh9"
    let mut combined = 0u32;
    let mut buf: Vec<u8> = Vec::new();
    let (mut fill, mut scan) = (0usize, 0usize);
    let mut st = BzScan { ch: 256, len: 0, nblock: 0 };
    let mut bounds = [0usize; BZ_MAX_THREADS + 2];
    let mut nb = 0usize;
    let mut eof = false;
    let mut ok = true;
    let mut total = 0u64;
    let fallback_hook = std::env::var_os("GXZ_TEST_BZ2_FALLBACK").is_some();

    loop {
        // Find the ends of the next blocks (BzScan: what libbz2 does with
        // every input byte while it runs).
        while nb < nthreads && !(nb > 0 && fill > BZ_ROUND_BYTES) {
            if scan == fill {
                if eof {
                    break;
                }
                if fill + BZ_IO_CHUNK > buf.len() {
                    let cap = buf.len() + buf.len() / 2 + 2 * BZ_IO_CHUNK;
                    buf.resize(cap, 0);
                }
                let r = inp.fread(&mut buf[fill..fill + BZ_IO_CHUNK]);
                if r == 0 {
                    if inp.error {
                        die_cat(&[in_path, b": read error"]);
                    }
                    eof = true;
                    continue;
                }
                fill += r;
                total += r as u64;
            }
            while scan < fill {
                if st.nblock >= BZ_NBLOCK_MAX {
                    // Block full: the pending run opens the next.
                    nb += 1;
                    bounds[nb] = scan - st.len as usize;
                    st.nblock = 0;
                    if nb == nthreads {
                        break;
                    }
                }
                let c = buf[scan] as u32;
                if c != st.ch && st.len == 1 {
                    st.nblock += 1;
                    st.ch = c;
                } else if c != st.ch || st.len == 255 {
                    if st.ch < 256 {
                        st.nblock += if st.len < 4 { st.len } else { 5 };
                    }
                    st.ch = c;
                    st.len = 1;
                } else {
                    st.len += 1;
                }
                scan += 1;
            }
        }
        let mut final_ = false;
        let mut nr = nb;
        if nb < nthreads && eof && scan == fill {
            // end of the input
            final_ = true;
            if st.nblock >= BZ_NBLOCK_MAX {
                // Full at the last byte: libbz2 closes the block before the
                // caller finishes the stream.
                nb += 1;
                bounds[nb] = scan - st.len as usize;
                st.nblock = 0;
                nr = nb;
            }
            if nb == nthreads {
                // (the rest goes into the next round, so that no round has
                // more jobs than threads)
                final_ = false;
            } else if fill > bounds[nb] {
                bounds[nb + 1] = fill;
                nr = nb + 1;
            }
        }

        let jobs: Vec<BzJob> = {
            let b = &buf[..];
            let bd = &bounds;
            std::thread::scope(|sc| {
                let mut handles = Vec::with_capacity(nr);
                for i in 1..nr {
                    let piece = &b[bd[i]..bd[i + 1]];
                    match std::thread::Builder::new().spawn_scoped(sc, move || bz_worker(piece)) {
                        Ok(h) => handles.push(h),
                        Err(_) => die!("cannot create a thread"),
                    }
                }
                let mut jobs = Vec::with_capacity(nr);
                if nr > 0 {
                    jobs.push(bz_worker(&b[bd[0]..bd[1]]));
                }
                for h in handles {
                    jobs.push(h.join().unwrap_or_else(|_| die!("cannot join a thread")));
                }
                jobs
            })
        };
        for j in jobs.iter() {
            if j.rc == ffi::BZ_MEM_ERROR {
                die!("out of memory");
            }
            if ok && (j.rc != ffi::BZ_OK || !bz_splice(&mut w, j, &mut combined)) {
                ok = false;
            }
        }
        drop(jobs);
        if ok && fallback_hook && blocks > 0 {
            ok = false; // test hook: exercise the fallback
        }
        blocks += nr as u64;
        if !ok || final_ {
            break;
        }
        w.flush(out);
        // Keep the bytes after the last finished block.
        let done = bounds[nr];
        buf.copy_within(done..fill, 0);
        fill -= done;
        scan -= done;
        bounds[0] = 0;
        nb = 0;
    }
    drop(buf);
    if ok {
        w.put(0x177245, 24); // end of stream
        w.put(0x385090, 24);
        w.put(combined, 32);
        if w.nacc > 0 {
            let n = 8 - w.nacc;
            w.put(0, n);
        }
        w.flush(out);
        Some((total, blocks))
    } else {
        // Cut the member back to its start and read the input again.
        let okr = out.flush_buf().is_ok()
            && out.seek(start as i64, ffi::SEEK_SET)
            && out.truncate(start)
            && {
                inp.rewind();
                true
            };
        if !okr {
            let e = std::io::Error::last_os_error();
            die_cat(&[in_path, b": cannot restart the bzip2 member: ", &ffi::ioerr(&e)]);
        }
        None
    }
}

/// The stream of `bzip2 -9` for a file, written to out by the unmodified
/// libbz2 encoder; with threads > 1 block by block in parallel, with the
/// same bytes (gxz_bz2_stream). Returns (input bytes, blocks spliced by the
/// parallel path; 0: one stream).
pub fn bz2_stream(inp: &mut CIn, in_path: &[u8], out: &mut OutFile, threads: i32) -> (u64, u64) {
    let threads = if threads as usize > BZ_MAX_THREADS { BZ_MAX_THREADS as i32 } else { threads };
    if threads > 1 {
        if let Some(r) = bz2_parallel(inp, in_path, out, threads as usize) {
            return r;
        }
    }
    (bz2_serial(inp, in_path, out), 0)
}
