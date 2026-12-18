// SPDX-License-Identifier: MIT
//
// gxz input layer (port of gxz_in.c): FASTA (raw / gzip) loading, MiniPhy
// normalization (single-line uppercase records), member names and the
// kernel read-ahead hint. The ustar header writer is gxz_api::tar_header.

use crate::ffi;
use crate::util::cat;
use gxz_api::die;
use std::fs::File;
use std::io::{Read, Write};
use std::os::unix::ffi::OsStrExt;
use std::os::unix::io::{AsRawFd, FromRawFd};
use std::path::Path;

/// Path of a byte string (file names are bytes, not UTF-8).
pub fn bpath(p: &[u8]) -> &Path {
    Path::new(std::ffi::OsStr::from_bytes(p))
}

////////////////////////////////////////////////////////////////////////
// gxz_buf: a malloc-style byte buffer (len valid bytes of cap)
////////////////////////////////////////////////////////////////////////

/// gxz_buf. The allocation is grown with realloc exactly as in C (the
/// growth rule decides how often the kernel is asked for memory), and its
/// bytes are not initialized beyond what was written.
pub struct GBuf {
    ptr: *mut u8,
    pub len: usize,
    cap: usize,
}

// SAFETY: GBuf owns its allocation exclusively, like a Vec<u8>.
unsafe impl Send for GBuf {}
unsafe impl Sync for GBuf {}

impl Default for GBuf {
    fn default() -> Self {
        GBuf { ptr: std::ptr::null_mut(), len: 0, cap: 0 }
    }
}

impl Drop for GBuf {
    fn drop(&mut self) {
        if !self.ptr.is_null() {
            unsafe { std::alloc::dealloc(self.ptr, layout(self.cap)) };
        }
    }
}

fn layout(n: usize) -> std::alloc::Layout {
    std::alloc::Layout::from_size_align(n, 1).unwrap()
}

impl GBuf {
    #[inline]
    pub fn as_slice(&self) -> &[u8] {
        if self.len == 0 {
            &[]
        } else {
            unsafe { std::slice::from_raw_parts(self.ptr, self.len) }
        }
    }

    /// buf_reserve
    pub fn reserve(&mut self, cap: usize) {
        if self.cap >= cap {
            return;
        }
        let mut ncap = if self.cap != 0 { self.cap } else { 1usize << 20 };
        while ncap < cap {
            ncap += ncap / 2 + 4096;
        }
        let nb = unsafe {
            if self.ptr.is_null() {
                std::alloc::alloc(layout(ncap))
            } else {
                std::alloc::realloc(self.ptr, layout(self.cap), ncap)
            }
        };
        if nb.is_null() {
            die!("out of memory ({} bytes)", ncap);
        }
        self.ptr = nb;
        self.cap = ncap;
    }
}

////////////////////////////////////////////////////////////////////////
// Normalization
////////////////////////////////////////////////////////////////////////

#[inline(always)]
fn upper(c: u8) -> u8 {
    c.wrapping_sub(((c.wrapping_sub(b'a') < 26) as u8) << 5)
}

/// Uppercase only ASCII a-z in a sequence (gxz_copy_upper). dst may equal
/// src or precede it. Shared by FASTA sequence lines and the separate BMS
/// superstring.
///
/// # Safety
/// src must be readable and dst writable for n bytes; dst <= src or the
/// ranges are disjoint.
pub unsafe fn copy_upper(dst: *mut u8, src: *const u8, n: usize) {
    if dst as *const u8 == src {
        // In place. Sequence lines are normally uppercase already: look
        // first (a read-only pass that the compiler vectorizes) and
        // rewrite only blocks that contain lowercase letters.
        let mut i = 0usize;
        while i < n {
            let m = if n - i < 4096 { n - i } else { 4096 };
            let blk = std::slice::from_raw_parts_mut(dst.add(i), m);
            let mut any = 0u8;
            for &c in blk.iter() {
                any |= (c.wrapping_sub(b'a') < 26) as u8;
            }
            if any != 0 {
                for c in blk.iter_mut() {
                    *c = upper(*c);
                }
            }
            i += m;
        }
    } else {
        // Overlapping forward copy (dst < src): process in blocks so that
        // the compiler may still vectorize each block.
        let mut i = 0usize;
        let mut tmp = [0u8; 256];
        while i < n {
            let m = if n - i < tmp.len() { n - i } else { tmp.len() };
            let s = std::slice::from_raw_parts(src.add(i), m);
            for (t, &c) in tmp[..m].iter_mut().zip(s.iter()) {
                *t = upper(c);
            }
            std::ptr::copy_nonoverlapping(tmp.as_ptr(), dst.add(i), m);
            i += m;
        }
    }
}

/// Normalize FASTA into ">header\nSEQUENCE\n" records (gxz_normalize):
/// unwrap sequence lines, strip CR, skip blank lines, uppercase ASCII
/// sequence letters, keep header lines verbatim. dst may equal src
/// (in-place) provided the buffer has room for n + 1 bytes; returns
/// usize::MAX if in-place output would overtake the input (records with
/// empty sequences), in which case the caller must retry out-of-place with
/// a buffer of 2 * n + 2 bytes.
///
/// # Safety
/// src readable for n bytes; dst writable as described above.
pub unsafe fn normalize(dst: *mut u8, src: *const u8, n: usize) -> usize {
    let inplace = dst as *const u8 == src;
    let mut p = src;
    let end = src.add(n);
    let mut o = dst;
    // 0 = nothing pending, 1 = header emitted (sequence line pending),
    // 2 = inside a sequence line (terminating LF pending)
    let mut st = 0;

    while p < end {
        let rem = end.offset_from(p) as usize;
        let nl = ffi::memchr(p as *const _, b'\n' as i32, rem) as *const u8;
        let next = if nl.is_null() { end } else { nl.add(1) };
        let mut len = (if nl.is_null() { end } else { nl }).offset_from(p) as usize;
        if len > 0 && *p.add(len - 1) == b'\r' {
            len -= 1;
        }

        if len == 0 {
            // blank line: skipped
        } else if *p == b'>' {
            if st != 0 {
                // Close the open sequence line, or emit the empty sequence
                // line of a record without sequence.
                if inplace && (o.add(1) as *const u8) > p {
                    return usize::MAX;
                }
                *o = b'\n';
                o = o.add(1);
            }
            if o as *const u8 != p {
                std::ptr::copy(p, o, len);
            }
            o = o.add(len);
            // Safe in place: the line's own LF (or CR) was consumed, except
            // for a final header without LF, covered by the n + 1 capacity
            // requirement.
            *o = b'\n';
            o = o.add(1);
            st = 1;
        } else {
            copy_upper(o, p, len);
            o = o.add(len);
            st = 2;
        }
        p = next;
    }

    if st != 0 {
        *o = b'\n';
        o = o.add(1);
    }
    o.offset_from(dst) as usize
}

#[inline]
fn has_gz_magic(b: &[u8]) -> bool {
    b.len() >= 2 && b[0] == 0x1F && b[1] == 0x8B
}

fn normalize_buf(g: &mut GBuf, rawlen: usize) {
    let mut n = unsafe { normalize(g.ptr, g.ptr, rawlen) };
    if n == usize::MAX {
        // Rare: records with empty sequences grow by one LF each.
        let mut tmp: Vec<u8> = Vec::with_capacity(2 * rawlen + 2);
        n = unsafe { normalize(tmp.as_mut_ptr(), g.ptr, rawlen) };
        g.reserve(n + 1);
        unsafe { std::ptr::copy_nonoverlapping(tmp.as_ptr(), g.ptr, n) };
    }
    g.len = n;
}

////////////////////////////////////////////////////////////////////////
// Loading
////////////////////////////////////////////////////////////////////////

/// Ask the kernel to read a file into its cache in the background
/// (gxz_advise_file; no effect where the platform has no such call, or on
/// error). It creates no thread.
pub fn advise_file(path: &[u8]) {
    if path == b"-" {
        return;
    }
    let f = match File::open(bpath(path)) {
        Ok(f) => f,
        Err(_) => return,
    };
    #[cfg(any(target_os = "macos", target_os = "ios"))]
    {
        // macOS: asynchronous read-ahead of a byte range.
        if let Ok(md) = f.metadata() {
            let size = std::os::unix::fs::MetadataExt::size(&md) as i64;
            if md.file_type().is_file() && size > 0 {
                let ra = ffi::radvisory {
                    ra_offset: 0,
                    ra_count: if size > (1i64 << 30) { 1 << 30 } else { size as i32 },
                };
                unsafe {
                    ffi::fcntl(f.as_raw_fd(), ffi::F_RDADVISE, &ra as *const ffi::radvisory);
                }
            }
        }
    }
    #[cfg(target_os = "linux")]
    unsafe {
        ffi::posix_fadvise(f.as_raw_fd(), 0, 0, ffi::POSIX_FADV_WILLNEED);
    }
    drop(f);
}

fn report(path: &[u8], msg: &[u8]) {
    let m = cat(&[b"gxz: ", path, b": ", msg, b"\n"]);
    let _ = std::io::stderr().write_all(&m);
}

/// Load (raw or gzip) and normalize one genome (gxz_load_genome). Returns
/// 0 on success; on failure the message is on stderr and -1 is returned.
pub fn load_genome(path: &[u8], g: &mut GBuf) -> i32 {
    let opened = if path == b"-" {
        let fd = unsafe { ffi::dup(0) };
        if fd < 0 {
            Err(std::io::Error::last_os_error())
        } else {
            Ok(unsafe { File::from_raw_fd(fd) })
        }
    } else {
        File::open(bpath(path))
    };
    let mut f = match opened {
        Ok(f) => f,
        Err(e) => {
            report(path, &ffi::ioerr(&e));
            return -1;
        }
    };

    let md = match f.metadata() {
        Ok(m) => m,
        Err(e) => {
            report(path, &ffi::ioerr(&e));
            return -1;
        }
    };
    let ft = md.file_type();
    let fsize = if ft.is_file() { std::os::unix::fs::MetadataExt::size(&md) as usize } else { 0 };
    g.reserve(fsize + 4096);

    let mut n = 0usize;
    loop {
        if g.cap - n < 2 {
            let c = g.cap;
            g.reserve(c + c / 2);
        }
        let room = unsafe { std::slice::from_raw_parts_mut(g.ptr.add(n), g.cap - n - 1) };
        match f.read(room) {
            Ok(0) => break,
            Ok(r) => n += r,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => {
                report(path, &ffi::ioerr(&e));
                return -1;
            }
        }
    }
    drop(f);

    if has_gz_magic(unsafe { std::slice::from_raw_parts(g.ptr, n) }) {
        match gunzip(path, g, n) {
            Some((z, out)) => {
                *g = z;
                n = out;
            }
            None => return -1,
        }
    }

    normalize_buf(g, n);
    0
}

/// Decompress (possibly multi-member) gzip into a new buffer.
fn gunzip(path: &[u8], g: &GBuf, n: usize) -> Option<(GBuf, usize)> {
    let mut z = GBuf::default();
    z.reserve(n * 4 + 4096);
    let mut zs: ffi::z_stream = unsafe { std::mem::zeroed() };
    if unsafe { ffi::inflate_init2(&mut zs, 15 + 16) } != ffi::Z_OK {
        die!("zlib initialization failed");
    }
    zs.next_in = g.ptr;
    let mut in_left = n;
    let mut out = 0usize;
    loop {
        if z.cap - out < 65536 {
            let c = z.cap;
            z.reserve(c + c / 2);
        }
        let in_chunk = if in_left > (1usize << 30) { 1usize << 30 } else { in_left };
        let out_room = z.cap - out - 1;
        let out_chunk = if out_room > (1usize << 30) { 1usize << 30 } else { out_room };
        zs.avail_in = in_chunk as u32;
        zs.next_out = unsafe { z.ptr.add(out) };
        zs.avail_out = out_chunk as u32;
        let ret = unsafe { ffi::inflate(&mut zs, ffi::Z_NO_FLUSH) };
        in_left -= in_chunk - zs.avail_in as usize;
        out += out_chunk - zs.avail_out as usize;
        if ret == ffi::Z_STREAM_END {
            // Concatenated members: continue if input remains.
            let rest = unsafe { std::slice::from_raw_parts(zs.next_in, in_left) };
            if in_left >= 2 && has_gz_magic(rest) {
                unsafe { ffi::inflateReset(&mut zs) };
                continue;
            }
            // After the last member only zero padding may follow (as gzip
            // accepts it); anything else, such as a cut next member, is an
            // error.
            if rest.iter().any(|&b| b != 0) {
                report(path, b"trailing data after the gzip stream");
                unsafe { ffi::inflateEnd(&mut zs) };
                return None;
            }
            break;
        }
        if ret != ffi::Z_OK && !(ret == ffi::Z_BUF_ERROR && in_left > 0) {
            let msg: Vec<u8> = if zs.msg.is_null() {
                b"zlib error".to_vec()
            } else {
                unsafe { std::ffi::CStr::from_ptr(zs.msg) }.to_bytes().to_vec()
            };
            report(path, &cat(&[b"corrupt gzip data (", &msg, b")"]));
            unsafe { ffi::inflateEnd(&mut zs) };
            return None;
        }
        if ret == ffi::Z_BUF_ERROR && in_left == 0 {
            report(path, b"truncated gzip data");
            unsafe { ffi::inflateEnd(&mut zs) };
            return None;
        }
    }
    unsafe { ffi::inflateEnd(&mut zs) };
    Some((z, out))
}

/// Archive member name: [dir/]basename with a trailing ".gz" stripped
/// (gxz_member_name). For FASTA on "-" use stdin_name verbatim.
pub fn member_name(path: &[u8], dir: Option<&[u8]>, stdin_name: Option<&[u8]>) -> Vec<u8> {
    let mut base = match path.iter().rposition(|&c| c == b'/') {
        Some(i) => &path[i + 1..],
        None => path,
    };
    let from_stdin = stdin_name.is_some() && path == b"-";
    if from_stdin {
        base = stdin_name.unwrap();
    }
    let mut blen = base.len();
    if !from_stdin && blen > 3 && &base[blen - 3..] == b".gz" {
        blen -= 3;
    }
    let d = dir.unwrap_or(b"");
    let mut dlen = d.len();
    while dlen > 0 && d[dlen - 1] == b'/' {
        dlen -= 1;
    }
    let mut name = Vec::with_capacity(dlen + 1 + blen);
    if dlen > 0 {
        name.extend_from_slice(&d[..dlen]);
        name.push(b'/');
    }
    name.extend_from_slice(&base[..blen]);
    name
}

#[cfg(test)]
mod tests {
    use super::*;

    fn norm(s: &[u8]) -> Vec<u8> {
        let mut v = s.to_vec();
        v.reserve(s.len() + 1);
        let n = unsafe { normalize(v.as_mut_ptr(), v.as_ptr(), s.len()) };
        if n == usize::MAX {
            let mut t = vec![0u8; 2 * s.len() + 2];
            let n = unsafe { normalize(t.as_mut_ptr(), s.as_ptr(), s.len()) };
            t.truncate(n);
            return t;
        }
        unsafe { v.set_len(n) };
        v
    }

    #[test]
    fn normalization() {
        assert_eq!(norm(b">h x\r\nac\ngt\r\n\n>e\n>f\nnN"), b">h x\nACGT\n>e\n\n>f\nNN\n");
        assert_eq!(norm(b"acg\n>x"), b"ACG\n>x\n\n");
        assert_eq!(norm(b""), b"");
        assert_eq!(norm(b">a\n>b\n>c\n"), b">a\n\n>b\n\n>c\n\n");
    }

    #[test]
    fn names() {
        assert_eq!(member_name(b"/a/b/x.fa.gz", Some(b"d//"), None), b"d/x.fa");
        assert_eq!(member_name(b"-", None, Some(b"s.gz")), b"s.gz");
        assert_eq!(member_name(b".gz", None, None), b".gz");
    }
}
