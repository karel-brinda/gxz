// SPDX-License-Identifier: MIT
//
// Hand-written declarations of the C interfaces that gxz uses: the C
// library (a few POSIX calls that std does not expose exactly), liblzma
// (stock encoder, CRC64, version), zlib (gzip input) and libbz2 (bzip2
// members). Only what the port calls is declared; the struct layouts
// follow the public headers (lzma/base.h 5.8, zlib.h 1.2/1.3, bzlib.h
// 1.0.8) for LP64 platforms.

#![allow(non_camel_case_types, dead_code)]

use std::ffi::{c_char, c_int, c_long, c_uint, c_ulong, c_void};

////////////////////////////////////////////////////////////////////////
// C library
////////////////////////////////////////////////////////////////////////

pub type off_t = i64;

extern "C" {
    pub fn memchr(s: *const c_void, c: c_int, n: usize) -> *mut c_void;
    pub fn strerror(errnum: c_int) -> *const c_char;
    pub fn strtod(s: *const c_char, end: *mut *mut c_char) -> f64;
    pub fn sysconf(name: c_int) -> c_long;
    pub fn atexit(f: extern "C" fn()) -> c_int;
    pub fn unlink(path: *const c_char) -> c_int;
    pub fn dup(fd: c_int) -> c_int;
    pub fn lseek(fd: c_int, off: off_t, whence: c_int) -> off_t;
    pub fn ftruncate(fd: c_int, len: off_t) -> c_int;
    pub fn fcntl(fd: c_int, cmd: c_int, ...) -> c_int;
    #[cfg(target_os = "linux")]
    pub fn posix_fadvise(fd: c_int, off: off_t, len: off_t, advice: c_int) -> c_int;
    #[cfg(any(target_os = "macos", target_os = "ios", target_os = "freebsd"))]
    fn __error() -> *mut c_int;
    #[cfg(target_os = "linux")]
    fn __errno_location() -> *mut c_int;
}

pub const SEEK_SET: c_int = 0;
pub const SEEK_CUR: c_int = 1;
pub const SEEK_END: c_int = 2;

#[cfg(any(target_os = "macos", target_os = "ios"))]
pub const SC_NPROCESSORS_ONLN: c_int = 58;
#[cfg(target_os = "linux")]
pub const SC_NPROCESSORS_ONLN: c_int = 84;

/// macOS: asynchronous read-ahead of a byte range (fcntl F_RDADVISE).
#[cfg(any(target_os = "macos", target_os = "ios"))]
pub const F_RDADVISE: c_int = 44;
#[cfg(any(target_os = "macos", target_os = "ios"))]
#[repr(C)]
pub struct radvisory {
    pub ra_offset: off_t,
    pub ra_count: c_int,
}
#[cfg(target_os = "linux")]
pub const POSIX_FADV_WILLNEED: c_int = 3;

pub fn errno_location() -> *mut c_int {
    #[cfg(any(target_os = "macos", target_os = "ios", target_os = "freebsd"))]
    unsafe {
        __error()
    }
    #[cfg(target_os = "linux")]
    unsafe {
        __errno_location()
    }
}

/// strerror(errnum) as bytes (the C tool prints these messages).
pub fn strerror_bytes(errnum: c_int) -> Vec<u8> {
    unsafe {
        let p = strerror(errnum);
        if p.is_null() {
            return b"Unknown error".to_vec();
        }
        std::ffi::CStr::from_ptr(p).to_bytes().to_vec()
    }
}

/// The strerror text of an I/O error (errno), as the C tool prints it.
pub fn ioerr(e: &std::io::Error) -> Vec<u8> {
    match e.raw_os_error() {
        Some(n) => strerror_bytes(n),
        None => e.to_string().into_bytes(),
    }
}

////////////////////////////////////////////////////////////////////////
// liblzma
////////////////////////////////////////////////////////////////////////

#[repr(C)]
pub struct lzma_stream {
    pub next_in: *const u8,
    pub avail_in: usize,
    pub total_in: u64,
    pub next_out: *mut u8,
    pub avail_out: usize,
    pub total_out: u64,
    pub allocator: *const c_void,
    pub internal: *mut c_void,
    pub reserved_ptr1: *mut c_void,
    pub reserved_ptr2: *mut c_void,
    pub reserved_ptr3: *mut c_void,
    pub reserved_ptr4: *mut c_void,
    pub seek_pos: u64,
    pub reserved_int2: u64,
    pub reserved_int3: usize,
    pub reserved_int4: usize,
    pub reserved_enum1: c_int,
    pub reserved_enum2: c_int,
}

impl lzma_stream {
    /// LZMA_STREAM_INIT
    pub fn init() -> Self {
        // SAFETY: LZMA_STREAM_INIT is all zeros / NULL.
        unsafe { std::mem::zeroed() }
    }
}

pub const LZMA_OK: c_int = 0;
pub const LZMA_STREAM_END: c_int = 1;
pub const LZMA_RUN: c_int = 0;
pub const LZMA_FINISH: c_int = 3;
pub const LZMA_CHECK_CRC64: c_int = 4;

extern "C" {
    pub fn lzma_easy_encoder(strm: *mut lzma_stream, preset: u32, check: c_int) -> c_int;
    pub fn lzma_code(strm: *mut lzma_stream, action: c_int) -> c_int;
    pub fn lzma_end(strm: *mut lzma_stream);
    pub fn lzma_crc64(buf: *const u8, size: usize, crc: u64) -> u64;
    pub fn lzma_version_string() -> *const c_char;
}

////////////////////////////////////////////////////////////////////////
// zlib
////////////////////////////////////////////////////////////////////////

#[repr(C)]
pub struct z_stream {
    pub next_in: *const u8,
    pub avail_in: c_uint,
    pub total_in: c_ulong,
    pub next_out: *mut u8,
    pub avail_out: c_uint,
    pub total_out: c_ulong,
    pub msg: *const c_char,
    pub state: *mut c_void,
    pub zalloc: *const c_void, // Z_NULL: default allocator
    pub zfree: *const c_void,
    pub opaque: *mut c_void,
    pub data_type: c_int,
    pub adler: c_ulong,
    pub reserved: c_ulong,
}

pub const Z_OK: c_int = 0;
pub const Z_STREAM_END: c_int = 1;
pub const Z_BUF_ERROR: c_int = -5;
pub const Z_NO_FLUSH: c_int = 0;

extern "C" {
    pub fn zlibVersion() -> *const c_char;
    pub fn inflateInit2_(strm: *mut z_stream, window_bits: c_int, version: *const c_char, stream_size: c_int) -> c_int;
    pub fn inflate(strm: *mut z_stream, flush: c_int) -> c_int;
    pub fn inflateReset(strm: *mut z_stream) -> c_int;
    pub fn inflateEnd(strm: *mut z_stream) -> c_int;
}

/// inflateInit2() (a macro in zlib.h).
pub unsafe fn inflate_init2(strm: *mut z_stream, window_bits: c_int) -> c_int {
    inflateInit2_(strm, window_bits, zlibVersion(), std::mem::size_of::<z_stream>() as c_int)
}

////////////////////////////////////////////////////////////////////////
// libbz2
////////////////////////////////////////////////////////////////////////

#[repr(C)]
pub struct bz_stream {
    pub next_in: *mut c_char,
    pub avail_in: c_uint,
    pub total_in_lo32: c_uint,
    pub total_in_hi32: c_uint,
    pub next_out: *mut c_char,
    pub avail_out: c_uint,
    pub total_out_lo32: c_uint,
    pub total_out_hi32: c_uint,
    pub state: *mut c_void,
    pub bzalloc: *const c_void,
    pub bzfree: *const c_void,
    pub opaque: *mut c_void,
}

pub const BZ_RUN: c_int = 0;
pub const BZ_FINISH: c_int = 2;
pub const BZ_OK: c_int = 0;
pub const BZ_RUN_OK: c_int = 1;
pub const BZ_FINISH_OK: c_int = 3;
pub const BZ_STREAM_END: c_int = 4;
pub const BZ_MEM_ERROR: c_int = -3;

extern "C" {
    pub fn BZ2_bzCompressInit(strm: *mut bz_stream, block_size_100k: c_int, verbosity: c_int, work_factor: c_int) -> c_int;
    pub fn BZ2_bzCompress(strm: *mut bz_stream, action: c_int) -> c_int;
    pub fn BZ2_bzCompressEnd(strm: *mut bz_stream) -> c_int;
    pub fn BZ2_bzBuffToBuffCompress(
        dest: *mut c_char,
        dest_len: *mut c_uint,
        source: *mut c_char,
        source_len: c_uint,
        block_size_100k: c_int,
        verbosity: c_int,
        work_factor: c_int,
    ) -> c_int;
}
