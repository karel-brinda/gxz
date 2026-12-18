// SPDX-License-Identifier: MIT
//
// gxz-rs: shared declarations (the Rust counterpart of gxz.h).
//
// Options, resolved encoder settings, the archive writer interface and the
// ustar header writer. Everything here is independent of the data mode and
// of the engine.

use std::io::Write;
use std::sync::Arc;

/// 64 MiB, the dictionary of preset -9.
pub const GXZ_DICT_SIZE: u32 = 1 << 26;
/// Longest history (MiB): that of the reference BMM.
pub const GXZ_DICT_MAX_MIB: u32 = 1500;
/// Setting 43 (MiB): what the input needs.
pub const GXZ_DICT_AUTO: u32 = 65535;
/// Number of indices of encoder settings.
pub const GXZ_NTUNE: usize = 48;

/// Version reported by `--version` (the C tool this port follows).
pub const GXZ_VERSION: &str = env!("CARGO_PKG_VERSION");

/// Print "gxz: <message>" to stderr and exit with status 1 (gxz_die).
#[macro_export]
macro_rules! die {
    ($($arg:tt)*) => {
        $crate::die_str(&format!($($arg)*))
    };
}

#[cold]
#[inline(never)]
pub fn die_str(msg: &str) -> ! {
    use std::io::Write as _;
    let stderr = std::io::stderr();
    let mut h = stderr.lock();
    let _ = h.write_all(b"gxz: ");
    let _ = h.write_all(msg.as_bytes());
    let _ = h.write_all(b"\n");
    let _ = h.flush();
    std::process::exit(1)
}

/// Like `die!`, for messages that contain bytes which need not be UTF-8
/// (file names): the bytes are written as they are.
#[cold]
#[inline(never)]
pub fn die_bytes(msg: &[u8]) -> ! {
    use std::io::Write as _;
    let stderr = std::io::stderr();
    let mut h = stderr.lock();
    let _ = h.write_all(b"gxz: ");
    let _ = h.write_all(msg);
    let _ = h.write_all(b"\n");
    let _ = h.flush();
    std::process::exit(1)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[repr(u8)]
pub enum Engine {
    /// Domain-specific LZMA2 encoder (default).
    Genome = 0,
    /// liblzma preset encoder (reference path, `--stock`).
    Stock = 1,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[repr(u8)]
pub enum Mode {
    Default = 0,
    Small = 1,
    Fast = 2,
}

/// Data mode: selects the input adapter and the encoder policy; it changes
/// nothing in the LZMA2 coder or in the .xz serialization.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[repr(u8)]
pub enum Data {
    /// Ordered genome collection -> .tar.xz
    Phylo = 0,
    /// BMS components (masked superstrings)
    Ms = 1,
}

pub const GXZ_TUNE_NUMERIC: u8 = 1;
pub const GXZ_TUNE_NAMED: u8 = 2;

/// Optional work for a pool thread while a wave is being processed (the
/// CLI reads the next genomes with it). It runs inside calls into the
/// archive, never at the same time as the caller's own code.
pub type SideJob = Arc<dyn Fn() + Send + Sync>;

/// gxz_opts.
#[derive(Clone)]
pub struct Opts {
    pub threads: i32,
    /// Threads of the engine's pool (calling thread included).
    pub pool_threads: i32,
    pub mode: Mode,
    pub data: Data,
    pub engine: Engine,
    /// Raw stream: the archive is one .xz Stream of the bytes given to
    /// add_raw, without tar framing (no headers, padding or tar EOF).
    pub raw: bool,
    /// Archive directory prefix or None.
    pub dir: Option<Vec<u8>>,
    /// 0 = disabled.
    pub batch_bytes: u64,
    pub verbose: i32,
    pub side_job: Option<SideJob>,
    /// How many side jobs a wave may run at once (>= 1).
    pub side_jobs: i32,
    /// Total number of input bytes if known in advance, else 0 (--small
    /// then declares no larger dictionary than the input needs).
    pub size_hint: u64,
    /// Explicit overrides of encoder settings (--tune): value + 1, 0 = not
    /// given; tune_kind says how each was given (GXZ_TUNE_*).
    pub tune: [i32; GXZ_NTUNE],
    pub tune_kind: [u8; GXZ_NTUNE],
}

impl Default for Opts {
    /// All-zero options, as a zero-initialized gxz_opts in C.
    fn default() -> Self {
        Opts {
            threads: 0,
            pool_threads: 0,
            mode: Mode::Default,
            data: Data::Phylo,
            engine: Engine::Genome,
            raw: false,
            dir: None,
            batch_bytes: 0,
            verbose: 0,
            side_job: None,
            side_jobs: 0,
            size_hint: 0,
            tune: [0; GXZ_NTUNE],
            tune_kind: [0; GXZ_NTUNE],
        }
    }
}

/// Where the value of a setting comes from (the stages of the resolver).
pub const GXZ_SRC_DEFAULT: u8 = 0; // shared default
pub const GXZ_SRC_PRESET: u8 = 1; // --fast or --small
pub const GXZ_SRC_MODE: u8 = 2; // data mode (phylo, bms)
pub const GXZ_SRC_USER: u8 = 3; // --tune
pub const GXZ_SRC_DERIVED: u8 = 4; // follows from other settings or the thread count

/// gxz_settings: the resolved configuration of the genome encoder: the
/// value of every index, where it comes from, and what follows for parser
/// and history.
#[derive(Clone, Debug)]
pub struct Settings {
    pub v: [u32; GXZ_NTUNE],
    pub src: [u8; GXZ_NTUNE],
    /// At least one explicit override.
    pub custom: bool,
    /// Parser: optimal parse (false: wave parser).
    pub optimal: bool,
    /// The preset's optimal parse gave way to -T<N>.
    pub parser_switched: bool,
    /// dict=auto
    pub hist_auto: bool,
    /// hist does not depend on the input.
    pub hist_fixed: bool,
    /// Automatic history: upper bound on this host.
    pub hist_limit: u64,
    /// History in bytes (for opts.size_hint if automatic).
    pub hist: u64,
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            v: [0; GXZ_NTUNE],
            src: [0; GXZ_NTUNE],
            custom: false,
            optimal: false,
            parser_switched: false,
            hist_auto: false,
            hist_fixed: false,
            hist_limit: 0,
            hist: 0,
        }
    }
}

/// The output of an archive: the engine only writes to it (in large
/// pieces) and never closes it; the caller keeps it and publishes it after
/// `finish`.
pub type Out<'a> = &'a mut (dyn Write + Send);

/// gxz_archive: one .tar.xz (or raw .xz) per instance. The functions
/// return 0 on success, as in C.
pub trait Archive {
    /// Append one tar member (header + payload + padding). The payload is
    /// only read during the call.
    fn add(&mut self, name: &[u8], data: &[u8]) -> i32;
    /// Raw streams only (opts.raw): append bytes as they are, in pieces of
    /// any size.
    fn add_raw(&mut self, data: &[u8]) -> i32;
    /// Compressed bytes produced so far, for soft size batching. Called at
    /// genome boundaries with the batch limit: an engine that buffers input
    /// encodes it first when the limit may have been reached, so that the
    /// answer is exact near the limit and a lower bound otherwise.
    fn emitted(&mut self, limit: u64) -> u64;
    /// Write tar EOF (not for raw streams) and finish the .xz Stream. The
    /// output stays open. Call exactly once, then drop the instance.
    fn finish(&mut self) -> i32;
}

////////////////////////////////////////////////////////////////////////
// ustar headers (gxz_tar_header of gxz_in.c)
////////////////////////////////////////////////////////////////////////

fn tar_octal(field: &mut [u8], v: u64) {
    // width - 1 octal digits, NUL terminated (as Python tarfile / GNU tar)
    let width = field.len();
    let mut v = v;
    field[width - 1] = 0;
    for i in (0..width - 1).rev() {
        field[i] = b'0' + (v & 7) as u8;
        v >>= 3;
    }
}

fn tar_fill(h: &mut [u8], name: &[u8], prefix: &[u8], size: u64, typ: u8) {
    let h = &mut h[..512];
    h.fill(0);
    h[..name.len()].copy_from_slice(name);
    tar_octal(&mut h[100..108], 0o644);
    tar_octal(&mut h[108..116], 0);
    tar_octal(&mut h[116..124], 0);
    tar_octal(&mut h[124..136], size);
    tar_octal(&mut h[136..148], 0);
    h[148..156].fill(b' ');
    h[156] = typ;
    h[257..265].copy_from_slice(b"ustar\x0000");
    if !prefix.is_empty() {
        h[345..345 + prefix.len()].copy_from_slice(prefix);
    }
    let mut sum: u32 = h.iter().map(|&b| b as u32).sum();
    // 6 octal digits, NUL, space
    for i in (0..6).rev() {
        h[148 + i] = b'0' + (sum & 7) as u8;
        sum >>= 3;
    }
    h[154] = 0;
    h[155] = b' ';
}

/// Room that `tar_header` needs in `out` for a member name.
pub fn tar_header_cap(name_len: usize) -> usize {
    2048 + 2 * name_len
}

/// Write the ustar header(s) for a regular file. Returns the number of
/// bytes written (512, or more when a PAX extended header is required).
/// `out` must have room for `tar_header_cap(name.len())` bytes.
pub fn tar_header(out: &mut [u8], name: &[u8], size: u64) -> usize {
    if size >= (1u64 << 33) {
        let mut m = name.to_vec();
        m.extend_from_slice(b": member larger than the 8 GiB ustar limit");
        die_bytes(&m);
    }

    let nlen = name.len();
    if nlen <= 100 {
        tar_fill(out, name, b"", size, b'0');
        return 512;
    }

    // ustar prefix/name split at the first '/' that fits (as Python's
    // tarfile in USTAR_FORMAT).
    for i in 1..nlen {
        if name[i] != b'/' {
            continue;
        }
        if i <= 155 && nlen - i - 1 <= 100 && nlen - i - 1 > 0 {
            tar_fill(out, &name[i + 1..], &name[..i], size, b'0');
            return 512;
        }
    }

    // PAX extended header carrying the full path.
    let mut reclen = nlen + 7; // " path=" + LF
    let mut digits = 1usize;
    loop {
        let d = (reclen + digits).to_string().len();
        if d == digits {
            break;
        }
        digits = d;
    }
    reclen += digits;
    let padded = (reclen + 511) & !511usize;

    tar_fill(out, b"PaxHeaders/member", b"", reclen as u64, b'x');
    {
        let p = &mut out[512..512 + padded];
        p.fill(0);
        let head = format!("{} path=", reclen);
        let w = head.len();
        p[..w].copy_from_slice(head.as_bytes());
        p[w..w + nlen].copy_from_slice(name);
        p[w + nlen] = b'\n';
    }
    tar_fill(&mut out[512 + padded..], &name[..100], b"", size, b'0');
    512 + padded + 512
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn short_name_header() {
        let mut h = vec![0u8; tar_header_cap(4)];
        assert_eq!(tar_header(&mut h, b"a.fa", 5), 512);
        assert_eq!(&h[..4], b"a.fa");
        assert_eq!(&h[100..108], b"0000644\0");
        assert_eq!(&h[124..136], b"00000000005\0");
        assert_eq!(&h[257..265], b"ustar\x0000");
        assert_eq!(h[156], b'0');
        let sum: u32 = h[..148].iter().chain(h[156..512].iter()).map(|&b| b as u32).sum::<u32>() + 8 * 32;
        let stored = std::str::from_utf8(&h[148..154]).unwrap();
        assert_eq!(u32::from_str_radix(stored, 8).unwrap(), sum);
    }

    #[test]
    fn prefix_split_and_pax() {
        let mut name = vec![b'd'; 120];
        name.push(b'/');
        name.extend_from_slice(b"x.fa");
        let mut h = vec![0u8; tar_header_cap(name.len())];
        assert_eq!(tar_header(&mut h, &name, 1), 512);
        assert_eq!(&h[..4], b"x.fa");
        assert_eq!(&h[345..345 + 120], &name[..120]);

        let long = vec![b'n'; 300];
        let mut h = vec![0u8; tar_header_cap(long.len())];
        let n = tar_header(&mut h, &long, 1);
        assert_eq!(n, 512 + 512 + 512);
        assert_eq!(h[156], b'x');
        assert!(h[512..].starts_with(b"310 path=nnn"));
    }
}
