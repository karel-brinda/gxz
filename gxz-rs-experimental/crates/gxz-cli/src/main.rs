// SPDX-License-Identifier: MIT
//
// gxz (called bxz, "bacterial xz", in Stage 1 from 2026-11-29) - genome
// archiver emitting MiniPhy-style .tar.xz
//
// CLI, genome list handling, batching driver (port of gxz.c).

// The entry point is the C main() (no Rust runtime start-up): the process
// keeps the signal dispositions it inherited, as the C program does (the
// Rust start-up would set SIGPIPE to ignored), and argv arrives as bytes.
#![cfg_attr(not(test), no_main)]

mod bz2;
mod ffi;
mod input;
mod ms;
mod out;
mod seqkit;
mod stock;
mod util;

use gxz_api::{die, Archive, Data, Engine, Mode, Opts, Out, Settings};
use input::{advise_file, bpath, load_genome, member_name, GBuf};
use out::{index_open, input_register, out_close, out_discard, out_open, OutFile};
use std::cell::UnsafeCell;
use std::io::Write;
use std::sync::{Arc, Mutex};
use util::{cat, die_cat};

// The command chooses the input adapter. The raw adapter can use either
// encoder policy, independently of how input bytes are read.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Command {
    Phylo,
    Bms,
    Raw,
    General,
}

fn usage(command: Command) -> &'static str {
    match command {
        Command::General => concat!(
            "Usage: gxz <command> [options] ...\n",
            "\n",
            "Domain-specialized XZ encoders: every output decompresses with stock\n",
            "xz (and stock bzip2 for the bit vectors of BMS archives).\n",
            "\n",
            "Commands:\n",
            "  phylo   ordered collection of bacterial genomes -> MiniPhy-style .tar.xz\n",
            "  bms     components of a BMS (BiGreedy Masked Superstring) archive -> .bms\n",
            "  raw     one byte stream -> .xz (Phylo or superstring compression)\n",
            "\n",
            "Phylo uppercases FASTA sequences. BMS stores the superstring in uppercase\n",
            "and the mask exactly. Raw preserves every input byte.\n",
            "\n",
            "`gxz <command> -h` prints the options of a command. Without a command,\n",
            "`gxz [options] [INPUT ...] OUTPUT` is `gxz phylo`.\n",
            "`gxz --version` prints the version.\n"
        ),
        Command::Raw => concat!(
            "Usage: gxz raw [options] [INPUT] OUTPUT\n",
            "\n",
            "Compress one byte stream to .xz. No FASTA processing, case conversion,\n",
            "gzip decoding or tar framing. Decode with xz -dc.\n",
            "With no INPUT, read stdin. Use - as INPUT for stdin or OUTPUT for stdout.\n",
            "\n",
            "      --phylo         use the Phylo encoder policy (default)\n",
            "      --superstring   use the BMS superstring encoder policy\n",
            "      --fast          maximum throughput\n",
            "      --small         smallest archive\n",
            "  -T, --threads=N     compute threads (default 1, 0 = half of the cores)\n",
            "                      --superstring needs --fast for multiple threads\n",
            "  -f, --force         replace an existing output, never the input\n",
            "      --stock         use the unmodified liblzma preset 9 encoder\n",
            "  -v, --verbose       print statistics to stderr\n",
            "  -h, --help          this help\n",
            "      --help=tune     expert settings (--tune, --show-settings)\n"
        ),
        Command::Bms => concat!(
            "Usage: gxz bms [options] <superstring> <mask> <output.bms>\n",
            "\n",
            "Pack the components of one k-mer set, as written by `kmercamel bms` or\n",
            "`kmercamel ms2mssep`, into a BMS archive: a tar of independently\n",
            "compressed members, named after the input files, that stock tar, xz and\n",
            "bzip2 can unpack.\n",
            "\n",
            "  <superstring>         one DNA sequence line   -> .xz  (gxz encoder)\n",
            "  <mask>                one line of 0/1         -> .bz2 (bzip2 -9)\n",
            "  -j, --joins=FILE      unitig joins, 0/1       -> .bz2 (bzip2 -9)\n",
            "  -a, --abundances=FILE one number per unitig   -> .bz2 (bzip2 -9)\n",
            "\n",
            "GXZ stores every nucleotide in order, in uppercase. The separate 0/1\n",
            "mask is preserved byte for byte, as are joins and abundances. Split\n",
            "case-encoded input with kmercamel ms2mssep before changing case.\n",
            "\n",
            "Mask and joins must be digits 0 and 1, one per position of the\n",
            "superstring (a final line feed is optional and not counted), and there\n",
            "must be as many abundances as the mask and the joins encode unitigs.\n",
            "\n",
            "Effort preset of the superstring encoder (at most one; none = default):\n",
            "      --fast          maximum throughput\n",
            "      --small         smallest archive\n",
            "\n",
            "  -T, --threads=N     compute threads of the superstring encoder (default 1;\n",
            "                      0 = half of the cores; N > 1 with --fast only)\n",
            "  -d, --dir=DIR       directory prefix of archive members (--prefix)\n",
            "  -f, --force         replace an existing archive, never an input file\n",
            "      --stock         superstring with the unmodified liblzma -9 encoder\n",
            "  -v, --verbose       print sizes and times per component to stderr\n",
            "  -h, --help          this help\n",
            "      --help=tune     expert settings (--tune, --show-settings)\n"
        ),
        Command::Phylo => concat!(
            "Usage: gxz phylo [options] [INPUT ...] OUTPUT\n",
            "\n",
            "INPUTs are FASTA files, or lists of paths with -l, in supplied order.\n",
            "With no INPUT, read stdin. Use - as INPUT for stdin or OUTPUT for stdout.\n",
            "\n",
            "Archive phylogenetically ordered bacterial genome FASTA files (raw or\n",
            ".gz) as a MiniPhy-style .tar.xz (ustar, LZMA2, CRC64) readable with\n",
            "stock xz and tar. Uppercase and lowercase bases are equivalent. GXZ\n",
            "writes each sequence on one uppercase line and preserves header case.\n",
            "\n",
            "Effort preset (at most one; none = default effort):\n",
            "      --fast          maximum throughput\n",
            "      --small         smallest archive\n",
            "\n",
            "  -T, --threads=N     compute threads (default 1; 0 = half of the cores)\n",
            "  -d, --dir=DIR       directory prefix of archive members (--prefix)\n",
            "      --batch-size=S  soft compressed size per archive in MB\n",
            "                      writes <prefix>__NNNN.tar.xz (no stdout)\n",
            "  -l, --list          read one genome path per line from each input\n",
            "      --index=FILE    TSV of member sizes, counts, lengths, CRC64 and SeqKit sums\n",
            "      --name=NAME     member name for FASTA on stdin (default stdin.fa)\n",
            "  -f, --force         replace existing archives, never input files\n",
            "      --stock         use the unmodified liblzma -9 encoder\n",
            "  -v, --verbose       print statistics to stderr\n",
            "  -h, --help          this help\n",
            "      --help=tune     expert settings (--tune, --show-settings)\n"
        ),
    }
}

/// Print to stdout or stderr and flush (stdio flushes at exit in C).
fn print_to(stderr: bool, s: &[u8]) {
    if stderr {
        let _ = std::io::stderr().write_all(s);
    } else {
        let mut o = std::io::stdout().lock();
        let _ = o.write_all(s);
        let _ = o.flush();
    }
}

/// Terminate with a status, flushing standard output first (the return
/// from main of C: exit(3), which also runs the atexit handlers).
fn exit(code: i32) -> ! {
    let _ = std::io::stdout().flush();
    std::process::exit(code)
}

fn read_list(path: &[u8], sv: &mut Vec<Vec<u8>>) {
    let mut inp = if path == b"-" {
        util::CIn::stdin()
    } else {
        match std::fs::File::open(bpath(path)) {
            Ok(f) => util::CIn::new(f),
            Err(e) => die_cat(&[path, b": ", &ffi::ioerr(&e)]),
        }
    };

    let mut cap = 1usize << 16;
    let mut n = 0usize;
    let mut buf = vec![0u8; cap];
    loop {
        if n == cap {
            cap *= 2;
            buf.resize(cap, 0);
        }
        let r = inp.fread(&mut buf[n..cap]);
        if r == 0 {
            break;
        }
        n += r;
    }
    if inp.error {
        die_cat(&[path, b": read error"]);
    }
    drop(inp);

    let buf = &buf[..n];
    let mut i = 0usize;
    while i < n {
        let mut j = i;
        while j < n && buf[j] != b'\n' {
            j += 1;
        }
        let mut e = j;
        while e > i && (buf[e - 1] == b'\r' || buf[e - 1] == b' ' || buf[e - 1] == b'\t') {
            e -= 1;
        }
        let mut b = i;
        while b < e && (buf[b] == b' ' || buf[b] == b'\t') {
            b += 1;
        }
        if e > b {
            if buf[b..e].contains(&0) {
                die_cat(&[path, b": NUL in genome path"]);
            }
            if e - b == 1 && buf[b] == b'-' {
                die_cat(&[path, b": expected a file path in the list, got '-'"]);
            }
            sv.push(buf[b..e].to_vec());
        }
        i = j + 1;
    }
}

fn parse_size_mb(s: &[u8]) -> u64 {
    let cs = std::ffi::CString::new(s.to_vec()).unwrap();
    let mut end: *mut std::ffi::c_char = std::ptr::null_mut();
    let errno = ffi::errno_location();
    unsafe { *errno = 0 };
    let v = unsafe { ffi::strtod(cs.as_ptr(), &mut end) };
    let consumed = unsafe { end.offset_from(cs.as_ptr()) } as usize;
    if consumed == 0 || unsafe { *errno } != 0 || v < 0.0 {
        die_cat(&[b"invalid size: ", s]);
    }
    let mut p = consumed;
    let mut mul = 1e6;
    if p < s.len() {
        mul = match s[p] {
            b'k' | b'K' => 1e3,
            b'm' | b'M' => 1e6,
            b'g' | b'G' => 1e9,
            b'b' | b'B' => 1.0,
            _ => die_cat(&[b"invalid size suffix: ", s]),
        };
        p += 1;
        // Accept "MB", "MiB"-style tails loosely (decimal semantics).
        while p < s.len() && (s[p] == b'i' || s[p] == b'b' || s[p] == b'B') {
            p += 1;
        }
        if p < s.len() {
            die_cat(&[b"invalid size: ", s]);
        }
    }
    let b = v * mul;
    if b >= 1.8e19 {
        die_cat(&[b"size too large: ", s]);
    }
    (b + 0.5) as u64
}

/// Thread count: decimal digits only (0 = automatic), at most 64.
fn parse_threads(s: &[u8]) -> i32 {
    if s.is_empty() || s.len() > 4 {
        die_cat(&[b"invalid thread count: '", s, b"'"]);
    }
    let mut v = 0i32;
    for &c in s {
        if !c.is_ascii_digit() {
            die_cat(&[b"invalid thread count: '", s, b"'"]);
        }
        v = v * 10 + (c - b'0') as i32;
    }
    v
}

/// Open an archive instance with the engine named in opts
/// (gxz_archive_open).
pub fn archive_open<'a>(out: Out<'a>, opts: &Opts) -> Option<Box<dyn Archive + 'a>> {
    #[cfg(feature = "genome")]
    {
        if opts.engine == Engine::Genome {
            return gxz_core::genome_open(out, opts);
        }
    }
    stock::stock_open(out, opts)
}

/// CRC64 of the .xz integrity check (gxz_crc64; same contract as
/// lzma_crc64).
pub fn crc64(buf: &[u8], crc: u64) -> u64 {
    #[cfg(feature = "genome")]
    {
        gxz_core::crc64(buf, crc)
    }
    #[cfg(not(feature = "genome"))]
    {
        unsafe { ffi::lzma_crc64(buf.as_ptr(), buf.len(), crc) }
    }
}

////////////////////////////////////////////////////////////////////////
// Read-ahead loader (-T2 and above): jobs of the engine's pool read,
// decompress and normalize the next genomes while the engine works. They
// run on the N threads of the pool; -T1 never creates the loader.
////////////////////////////////////////////////////////////////////////

const ADVISE_AHEAD: usize = 24; // files named to the kernel ahead of the -T1 loader
const LOADER_SLOTS: usize = 16;
const LOADER_AHEAD: usize = 32 << 20; // bytes read ahead per wave

struct LoaderCounters {
    loaded: usize,  // genomes 0 .. loaded - 1 are ready or failed
    taken: usize,   // genomes 0 .. taken - 1 have been consumed
    advised: usize, // genomes 0 .. advised - 1 were named to the kernel
    wave_bytes: usize, // bytes read ahead since the main loop last ran
    status: [i32; LOADER_SLOTS],
}

/// One genome buffer of the loader. Ownership of a slot is handed over by
/// the counters under the mutex, never by the cell itself:
/// - slot k % LOADER_SLOTS belongs to the side job that claimed genome k
///   (loaded++ under the mutex) until that job stores its status;
/// - the main loop reads slot k only after genome k is loaded (loaded > k
///   and, if a side job loaded it, after the wave that ran the job has
///   returned from the archive call), and keeps it while taken == k;
/// - a side job claims genome k only if k - taken < LOADER_SLOTS, so it
///   never claims the slot of the genome that the main loop holds;
/// - the main loop itself (loader_step) only writes slots while no side
///   job runs: side jobs run only inside calls into the archive (the
///   contract of Opts::side_job), and the main loop is not inside one.
struct Slot(UnsafeCell<GBuf>);

// SAFETY: see the ownership protocol above; every access to a slot is
// exclusive by construction, and the mutex orders the hand-overs.
unsafe impl Sync for Slot {}

struct Loader {
    paths: Arc<Vec<Vec<u8>>>,
    n: usize,
    mu: Mutex<LoaderCounters>,
    buf: Vec<Slot>,
}

impl Loader {
    /// Load the next genome into its slot (main loop; no read-ahead job is
    /// running). The caller checked that a slot is free.
    fn step(&self) {
        let mut c = self.mu.lock().unwrap();
        let k = c.loaded;
        // The kernel reads the files of the following waves meanwhile.
        while c.advised < self.n && c.advised < k + 1 + 2 * LOADER_SLOTS {
            advise_file(&self.paths[c.advised]);
            c.advised += 1;
        }
        // SAFETY: main loop, no side job runs (see Slot).
        let b = unsafe { &mut *self.buf[k % LOADER_SLOTS].0.get() };
        drop(c);
        let st = load_genome(&self.paths[k], b);
        let mut c = self.mu.lock().unwrap();
        c.status[k % LOADER_SLOTS] = st;
        c.loaded = k + 1;
    }

    /// Side job of the engine's pool: while a wave is parsed and range
    /// coded, a pool thread reads and normalizes the genomes of the next
    /// wave. It only runs while the main loop is inside a call into the
    /// archive, so the two never touch the loader at the same time.
    fn side(&self) {
        let mut c = self.mu.lock().unwrap();
        // Several of these jobs run at once: each claims the next genome,
        // loads it without the lock, and accounts for it afterwards.
        while c.loaded < self.n && c.loaded - c.taken < LOADER_SLOTS && c.wave_bytes < LOADER_AHEAD {
            let k = c.loaded;
            c.loaded += 1;
            while c.advised < self.n && c.advised < k + 1 + 2 * LOADER_SLOTS {
                advise_file(&self.paths[c.advised]);
                c.advised += 1;
            }
            // SAFETY: genome k was claimed by this job just now (see Slot).
            let b = unsafe { &mut *self.buf[k % LOADER_SLOTS].0.get() };
            // Count the claim at once (by the size of the previous occupant
            // of the slot or 1 MiB), so that the jobs together stop near
            // the budget.
            let guess = if b.len > 0 { b.len } else { 1usize << 20 };
            c.wave_bytes += guess;
            drop(c);
            let st = load_genome(&self.paths[k], b);
            c = self.mu.lock().unwrap();
            c.status[k % LOADER_SLOTS] = st;
        }
    }
}

fn archive_basename(path: &[u8]) -> &[u8] {
    match path.iter().rposition(|&c| c == b'/') {
        Some(i) => &path[i + 1..],
        None => path,
    }
}

fn check_index_field(name: &[u8]) {
    if name.iter().any(|&c| c == b'\t' || c == b'\r' || c == b'\n') {
        die!("--index: tabs and line breaks in names cannot be represented in TSV");
    }
}

// Count the records of the normalized member while its buffer is still
// owned by the caller. A header can have an empty sequence. A leading
// sequence without a header is a single additional record.
fn index_member(f: &mut OutFile, index_path: &[u8], path: &[u8], member: &[u8], g: &[u8]) {
    let mut count = 0usize;
    let mut length = 0usize;
    let end = g.len();
    let mut p = 0usize;
    while p < end {
        let nl = match unsafe { ffi::memchr(g.as_ptr().add(p) as *const _, b'\n' as i32, end - p) } {
            q if q.is_null() => end,
            q => q as usize - g.as_ptr() as usize,
        };
        if g[p] == b'>' {
            count += 1;
        } else {
            if p == 0 {
                count += 1;
            }
            for &q in &g[p..nl] {
                length += (q != b' ' && !(b'\t'..=b'\r').contains(&q)) as usize;
            }
        }
        p = if nl == end { end } else { nl + 1 };
    }
    let seqkit = seqkit::seqkit_sum(g, count);
    let crc = crc64(g, 0);
    let line = cat(&[
        archive_basename(path),
        b"\t",
        member,
        format!("\t{}\t{}\t{}\t{:016x}\t", g.len(), count, length, crc).as_bytes(),
        &seqkit,
        b"\n",
    ]);
    if let Err(e) = f.write_all(&line) {
        let _ = index_path;
        die_cat(&[b"cannot write Phylo index: ", &ffi::ioerr(&e)]);
    }
}

/// long_opt: "--name" or "--name=VALUE". Returns None if a does not match,
/// Some(None) for "--name", Some(Some(value)) for "--name=value".
fn long_opt<'a>(a: &'a [u8], name: &str) -> Option<Option<&'a [u8]>> {
    let n = name.len();
    if a.len() < n || &a[..n] != name.as_bytes() {
        return None;
    }
    if a.len() == n {
        return Some(None);
    }
    if a[n] == b'=' {
        return Some(Some(&a[n + 1..]));
    }
    None
}

// Returns the option argument for "-x VAL", "-xVAL", "--long VAL" or
// "--long=VAL"; advances *i when the value is a separate argv element.
fn opt_arg(argv: &[Vec<u8>], i: &mut usize, inl: Option<Vec<u8>>) -> Vec<u8> {
    if let Some(v) = inl {
        return v;
    }
    if *i + 1 >= argv.len() {
        die_cat(&[b"option ", &argv[*i], b" requires an argument"]);
    }
    *i += 1;
    argv[*i].clone()
}

#[cfg(not(test))]
#[no_mangle]
pub extern "C" fn main(argc: std::ffi::c_int, argv: *const *const std::ffi::c_char) -> std::ffi::c_int {
    let argv: Vec<Vec<u8>> = (0..argc.max(0) as usize)
        .map(|i| unsafe { std::ffi::CStr::from_ptr(*argv.add(i)) }.to_bytes().to_vec())
        .collect();
    let code = real_main(&argv);
    exit(code);
}

fn real_main(argv: &[Vec<u8>]) -> i32 {
    let argc = argv.len();
    let mut opts = Opts::default();
    opts.threads = 1;
    #[cfg(feature = "genome")]
    {
        opts.engine = Engine::Genome;
    }
    #[cfg(not(feature = "genome"))]
    {
        opts.engine = Engine::Stock;
    }

    let mut command = Command::Phylo;
    let mut pos: Vec<Vec<u8>> = Vec::new();
    let mut stdin_name: Option<Vec<u8>> = None;
    let mut index_path: Option<Vec<u8>> = None;
    let mut lists = false;
    let mut policy_set = false;
    let mut force = false;
    let mut no_more_opts = false;
    let mut have_tune = false;
    let mut show_settings = false;
    let mut show_json = false;
    let mut ms_paths: [Option<Vec<u8>>; 4] = [None, None, None, None];

    // Command: the first argument. Without one the arguments are those of
    // `gxz phylo`.
    let mut first = 1usize;
    opts.data = Data::Phylo;
    let a1: &[u8] = if argc > 1 { &argv[1] } else { b"" };
    if argc > 1 && a1 == b"phylo" {
        first = 2;
    } else if argc > 1 && a1 == b"raw" {
        command = Command::Raw;
        opts.raw = true;
        first = 2;
    } else if argc > 1 && a1 == b"bms" {
        command = Command::Bms;
        opts.data = Data::Ms;
        first = 2;
    } else if argc < 2 || a1 == b"-h" || a1 == b"--help" {
        print_to(argc < 2, usage(Command::General).as_bytes());
        return if argc < 2 { 2 } else { 0 };
    } else if argc > 1 && (a1 == b"-V" || a1 == b"--version") {
        let v = unsafe { std::ffi::CStr::from_ptr(ffi::lzma_version_string()) };
        print_to(
            false,
            format!("gxz {} (liblzma {})\n", gxz_api::GXZ_VERSION, v.to_string_lossy()).as_bytes(),
        );
        return 0;
    }

    let mut i = first;
    while i < argc {
        let a: &[u8] = &argv[i];

        if no_more_opts || a.is_empty() || a[0] != b'-' || a.len() == 1 {
            pos.push(a.to_vec());
            i += 1;
            continue;
        }

        if a[1] == b'-' {
            let own = |x: Option<&[u8]>| x.map(|v| v.to_vec());
            if a.len() == 2 {
                no_more_opts = true;
            } else if let Some(inl) = long_opt(a, "--threads") {
                opts.threads = parse_threads(&opt_arg(argv, &mut i, own(inl)));
            } else if let Some(inl) = long_opt(a, "--dir").or_else(|| long_opt(a, "--prefix")) {
                opts.dir = Some(opt_arg(argv, &mut i, own(inl)));
            } else if let Some(inl) = long_opt(a, "--batch-size").or_else(|| long_opt(a, "--max-size")) {
                if command != Command::Phylo {
                    die!("--batch-size requires gxz phylo");
                }
                opts.batch_bytes = parse_size_mb(&opt_arg(argv, &mut i, own(inl)));
            } else if a == b"--small" {
                if opts.mode == Mode::Fast {
                    die!("--fast and --small are mutually exclusive");
                }
                opts.mode = Mode::Small;
            } else if a == b"--fast" {
                if opts.mode == Mode::Small {
                    die!("--fast and --small are mutually exclusive");
                }
                opts.mode = Mode::Fast;
            } else if let Some(inl) = if command == Command::Bms { long_opt(a, "--joins") } else { None } {
                ms_paths[2] = Some(opt_arg(argv, &mut i, own(inl)));
            } else if let Some(inl) = if command == Command::Bms { long_opt(a, "--abundances") } else { None } {
                ms_paths[3] = Some(opt_arg(argv, &mut i, own(inl)));
            } else if a == b"--list" {
                lists = true;
            } else if a == b"--force" {
                force = true;
            } else if let Some(inl) = long_opt(a, "--index") {
                if command != Command::Phylo || index_path.is_some() {
                    die!("--index is allowed once with gxz phylo");
                }
                index_path = Some(opt_arg(argv, &mut i, own(inl)));
            } else if let Some(inl) = long_opt(a, "--name") {
                stdin_name = Some(opt_arg(argv, &mut i, own(inl)));
            } else if command == Command::Raw && (a == b"--phylo" || a == b"--superstring") {
                let policy = if a == b"--phylo" { Data::Phylo } else { Data::Ms };
                if policy_set && policy != opts.data {
                    die!("--phylo and --superstring are mutually exclusive");
                }
                opts.data = policy;
                policy_set = true;
            } else if a == b"--raw" {
                die!("use 'gxz raw{}' instead of --raw", if command == Command::Bms { " --superstring" } else { "" });
            } else if a == b"--stock" {
                opts.engine = Engine::Stock;
            } else if a == b"--verbose" {
                opts.verbose += 1;
            } else if let Some(inl) = long_opt(a, "--tune") {
                // --tune=NAME=VALUE[,...] or IDX:VALUE[,...]
                let v = opt_arg(argv, &mut i, own(inl));
                if let Err(e) = gxz_tune::gxz_tune_parse(&mut opts, &String::from_utf8_lossy(&v)) {
                    die!("{}", e);
                }
                have_tune = true;
            } else if let Some(inl) = long_opt(a, "--show-settings") {
                show_settings = true;
                match inl {
                    Some(b"json") => show_json = true,
                    Some(b"text") | None => {}
                    Some(x) => die_cat(&[b"--show-settings=", x, b": text or json"]),
                }
            } else if let Some(inl) = long_opt(a, "--help") {
                match inl {
                    None => print_to(false, usage(command).as_bytes()),
                    Some(b"tune") => {
                        let mut v: Vec<u8> = Vec::new();
                        gxz_tune::gxz_tune_help(&mut v);
                        print_to(false, &v);
                    }
                    Some(x) => die_cat(&[b"--help=", x, b": unknown topic (try --help=tune)"]),
                }
                return 0;
            } else {
                die_cat(&[b"unknown option: ", a, b" (try --help)"]);
            }
            i += 1;
            continue;
        }

        // Short options (possibly clustered: -lv, -T4, -dDIR).
        let mut ci = 1usize;
        while ci < a.len() {
            let c = a[ci];
            let rest = if ci + 1 < a.len() { Some(a[ci + 1..].to_vec()) } else { None };
            if c == b'v' {
                opts.verbose += 1;
            } else if c == b'h' {
                print_to(false, usage(command).as_bytes());
                return 0;
            } else if command == Command::Bms && (c == b'j' || c == b'a') {
                ms_paths[if c == b'j' { 2 } else { 3 }] = Some(opt_arg(argv, &mut i, rest));
                break;
            } else if c == b'l' {
                lists = true;
            } else if c == b'f' {
                force = true;
            } else if c == b'T' || c == b'd' {
                let val = opt_arg(argv, &mut i, rest);
                if c == b'T' {
                    opts.threads = parse_threads(&val);
                } else {
                    opts.dir = Some(val);
                }
                break;
            } else {
                die_cat(&[b"unknown option: -", &[c], b" (try --help)"]);
            }
            ci += 1;
        }
        i += 1;
    }

    if command != Command::Phylo && (lists || stdin_name.is_some()) {
        die!("--list and --name require gxz phylo");
    }
    if command == Command::Raw && opts.dir.is_some() {
        die!("gxz raw does not take a directory prefix");
    }

    if opts.threads < 0 {
        die!("invalid thread count");
    }
    if opts.threads == 0 {
        // Auto-detect: half of the logical cores (never all of them).
        let nc = unsafe { ffi::sysconf(ffi::SC_NPROCESSORS_ONLN) };
        opts.threads = if nc > 1 { (nc / 2) as i32 } else { 1 };
    }
    if opts.threads > 64 {
        opts.threads = 64;
    }

    if opts.data == Data::Ms {
        // The optimal parse of the default and --small presets is serial;
        // only --fast has a parser for waves of several slices.
        if opts.threads != 1 && opts.mode != Mode::Fast && opts.engine == Engine::Genome {
            die!("{}: multiple threads require --fast", if opts.raw { "raw --superstring" } else { "bms" });
        }
    }
    // The settings are resolved once here, so that an unsupported value or
    // combination is refused before any output is created; --show-settings
    // prints them and ends (no input is needed).
    if opts.engine != Engine::Genome {
        if have_tune || show_settings {
            die!("--tune and --show-settings belong to the gxz encoder: not available with --stock");
        }
    } else {
        let mut st = Settings::default();
        if let Err(e) = gxz_tune::gxz_settings_resolve(&opts, &mut st) {
            die!("{}", e);
        }
        if show_settings {
            let mut v: Vec<u8> = Vec::new();
            gxz_tune::gxz_settings_print(&mut v, &opts, &st, show_json);
            print_to(false, &v);
            return 0;
        }
    }

    if command == Command::Raw {
        if pos.is_empty() || pos.len() > 2 {
            print_to(true, usage(command).as_bytes());
            return 2;
        }
        let inp: &[u8] = if pos.len() == 1 { b"-" } else { &pos[0] };
        return ms::raw_main(&opts, inp, &pos[pos.len() - 1], force);
    }

    if command == Command::Bms {
        if pos.len() != 3 {
            print_to(true, usage(command).as_bytes());
            return 2;
        }
        opts.pool_threads = opts.threads;
        if opts.dir.as_deref() == Some(b"") {
            opts.dir = None;
        }
        ms_paths[0] = Some(pos[0].clone());
        ms_paths[1] = Some(pos[1].clone());
        return ms::ms_main(&opts, &ms_paths, &pos[2], force);
    }

    phylo_main(opts, pos, stdin_name, index_path, lists, force)
}

fn phylo_main(
    mut opts: Opts,
    pos: Vec<Vec<u8>>,
    stdin_name: Option<Vec<u8>>,
    index_path: Option<Vec<u8>>,
    lists: bool,
    force: bool,
) -> i32 {
    if pos.is_empty() {
        print_to(true, usage(Command::Phylo).as_bytes());
        return 2;
    }
    let out_path: &[u8] = &pos[pos.len() - 1];
    if opts.batch_bytes > 0 && out_path == b"-" {
        die!("--batch-size cannot write to stdout");
    }

    // Only the last positional argument is the output. An omitted input is
    // equivalent to one explicit "-" in either input mode.
    let nsrc = pos.len() - 1;
    let mut have_stdin = nsrc == 0;
    for p in &pos[..nsrc] {
        if p == b"-" {
            if have_stdin {
                die!("stdin may only be read once");
            }
            have_stdin = true;
        }
    }
    let stdin_name: Vec<u8> = match stdin_name {
        Some(s) => {
            if lists || !have_stdin {
                die!("--name requires FASTA input on stdin");
            }
            if s.is_empty()
                || s.iter().any(|&c| c == b'/' || c == b'\\' || c == b'\r' || c == b'\n')
                || s == b"."
                || s == b".."
            {
                die!("--name expects a single file name");
            }
            s
        }
        None => b"stdin.fa".to_vec(),
    };

    let mut inputs: Vec<Vec<u8>> = Vec::new();
    for k in 0..(if nsrc > 0 { nsrc } else { 1 }) {
        let src: &[u8] = if nsrc > 0 { &pos[k] } else { b"-" };
        if lists {
            input_register(src);
            read_list(src, &mut inputs);
        } else {
            inputs.push(src.to_vec());
        }
    }

    if opts.dir.as_deref() == Some(b"") {
        opts.dir = None;
    }

    for p in &inputs {
        input_register(p);
    }

    // Upper bound of the tar stream, so that --small declares no larger
    // dictionary than the input can use: file sizes (eight times the size
    // for names ending in .gz) plus headers. A wrong guess only changes how
    // far back matches reach, never what is decoded.
    {
        let mut hint = 1024u64;
        for p in &inputs {
            let md = if p == b"-" { None } else { std::fs::metadata(bpath(p)).ok() };
            let md = match md {
                Some(m) => m,
                None => {
                    hint = 0; // unknown: the loader reports it
                    break;
                }
            };
            let gz = p.len() > 3 && &p[p.len() - 3..] == b".gz";
            hint += std::os::unix::fs::MetadataExt::size(&md) * if gz { 8 } else { 1 } + 2048;
        }
        opts.size_hint = hint;
    }

    // Two inputs must not map to the same archive member (the batch number
    // is not part of the comparison: order is global). Checked before any
    // output is created.
    {
        let names: Vec<Vec<u8>> = inputs
            .iter()
            .map(|p| {
                let nm = member_name(p, None, Some(&stdin_name));
                if index_path.is_some() {
                    check_index_field(&nm);
                }
                nm
            })
            .collect();
        let mut order: Vec<usize> = (0..inputs.len()).collect();
        order.sort_unstable_by(|&a, &b| names[a].cmp(&names[b]).then(a.cmp(&b)));
        for k in 1..inputs.len() {
            if names[order[k - 1]] == names[order[k]] {
                die_cat(&[
                    b"inputs '",
                    &inputs[order[k - 1]],
                    b"' and '",
                    &inputs[order[k]],
                    b"' map to the same archive member '",
                    &names[order[k]],
                    b"'",
                ]);
            }
        }
    }

    let batching = opts.batch_bytes > 0;
    let mut prefix: Vec<u8> = Vec::new();
    let mut dir_base: Option<Vec<u8>> = None;
    if batching {
        let mut plen = out_path.len();
        if plen >= 7 && &out_path[plen - 7..] == b".tar.xz" {
            plen -= 7;
        }
        prefix = out_path[..plen].to_vec();
        if let Some(d) = &opts.dir {
            let mut dlen = d.len();
            while dlen > 0 && d[dlen - 1] == b'/' {
                dlen -= 1;
            }
            dir_base = Some(d[..dlen].to_vec());
        }
    }

    let mut index_out: Option<OutFile> = None;
    if let Some(ip) = &index_path {
        check_index_field(archive_basename(out_path));
        if let Some(d) = &opts.dir {
            check_index_field(d);
        }
        let mut f = index_open(ip, force);
        if let Err(e) = f.write_all(
            b"archive\tmember\tuncompressed_bytes\tsequence_count\ttotal_sequence_length\tmember_crc64\tseqkit_sum\n",
        ) {
            die_cat(&[ip, b": write error: ", &ffi::ioerr(&e)]);
        }
        index_out = Some(f);
    }

    let mut g = GBuf::default();

    // Thread budget: all N threads belong to the engine's pool; with two or
    // more of them, reading ahead is a job of that pool (one of the jobs of
    // every wave), not a thread of its own.
    let n = inputs.len();
    let inputs = Arc::new(inputs);
    let use_loader = opts.threads >= 2 && n > 1;
    opts.pool_threads = opts.threads;
    let mut loader: Option<Arc<Loader>> = None;
    if use_loader {
        let l = Arc::new(Loader {
            paths: inputs.clone(),
            n,
            mu: Mutex::new(LoaderCounters { loaded: 0, taken: 0, advised: 0, wave_bytes: 0, status: [0; LOADER_SLOTS] }),
            buf: (0..LOADER_SLOTS).map(|_| Slot(UnsafeCell::new(GBuf::default()))).collect(),
        });
        let l2 = l.clone();
        opts.side_job = Some(Arc::new(move || l2.side()));
        // Two read-ahead jobs per wave from four threads on (one job reads
        // and normalizes about 2.7 GB/s, less than four threads parse on
        // clonal collections).
        opts.side_jobs = if opts.threads >= 4 { 2 } else { 1 };
        loader = Some(l);
    }

    let mut advised = 0usize;
    let mut batch_no = 0u32;
    let mut batch_dir: Option<Vec<u8>> = None;
    let mut batch_path: Vec<u8> = Vec::new();
    let mut ret = 0;
    let mut k = 0usize;

    // One archive per pass of the outer loop. An archive is opened before
    // the genome that it starts with is loaded, and closed at a genome
    // boundary once the soft limit is reached (or at the end of the
    // input), exactly where the loop of gxz.c opens and closes it.
    'batches: while k < n || batch_no == 0 {
        batch_no += 1;
        let mut out = if batching {
            batch_path = cat(&[&prefix, format!("__{:04}.tar.xz", batch_no).as_bytes()]);
            let f = out_open(&batch_path, force);
            if let Some(db) = &dir_base {
                batch_dir = Some(cat(&[db, format!("__{:04}", batch_no).as_bytes()]));
            }
            f
        } else {
            out_open(out_path, force)
        };
        let mut failed = false;
        {
            let mut ar = match archive_open(&mut out, &opts) {
                Some(a) => a,
                None => die!("cannot initialize encoder"),
            };
            let mut first = true;
            loop {
                if !first && (k == n || (batching && ar.emitted(opts.batch_bytes) >= opts.batch_bytes)) {
                    if let Some(ix) = index_out.as_mut() {
                        if let Err(e) = ix.flush() {
                            die_cat(&[index_path.as_deref().unwrap(), b": write error: ", &ffi::ioerr(&e)]);
                        }
                    }
                    if ar.finish() != 0 {
                        die!("write error");
                    }
                    break;
                }
                if k == n {
                    // Empty input list: emit an empty archive.
                    if ar.finish() != 0 {
                        die!("write error");
                    }
                    break;
                }
                first = false;

                let gp: &GBuf = if let Some(l) = &loader {
                    // Slots below k are free; genome k is loaded here if
                    // the pool has not read that far ahead.
                    let st = {
                        let mut c = l.mu.lock().unwrap();
                        c.taken = k;
                        c.wave_bytes = 0;
                        let need = c.loaded <= k;
                        drop(c);
                        if need {
                            loop {
                                l.step();
                                if l.mu.lock().unwrap().loaded > k {
                                    break;
                                }
                            }
                        }
                        l.mu.lock().unwrap().status[k % LOADER_SLOTS]
                    };
                    if st != 0 {
                        ret = 1;
                        failed = true;
                        break;
                    }
                    // SAFETY: genome k is loaded and held by the main loop
                    // while taken == k (see Slot).
                    unsafe { &*l.buf[k % LOADER_SLOTS].0.get() }
                } else {
                    // -T1: no read-ahead of our own; name the next files to
                    // the kernel so that their reads do not wait for the
                    // disk.
                    while advised < n && advised < k + 1 + ADVISE_AHEAD {
                        advise_file(&inputs[advised]);
                        advised += 1;
                    }
                    if load_genome(&inputs[k], &mut g) != 0 {
                        ret = 1;
                        failed = true;
                        break;
                    }
                    &g
                };
                let dir = if batching { batch_dir.as_deref() } else { opts.dir.as_deref() };
                let name = member_name(&inputs[k], dir, Some(&stdin_name));
                if let Some(ix) = index_out.as_mut() {
                    let ap: &[u8] = if batching { &batch_path } else { out_path };
                    index_member(ix, index_path.as_deref().unwrap(), ap, &name, gp.as_slice());
                }
                if ar.add(&name, gp.as_slice()) != 0 {
                    die!("write error");
                }
                k += 1;
            }
            // The archive (its borrow of out) ends here; after a failure it
            // is dropped unfinished, as the C program leaves it.
        }
        if failed {
            // Do not leave a truncated archive behind (an archive that was
            // there before stays as it was).
            out_discard(Some(out));
            out_discard(index_out.take());
            break 'batches;
        }
        out_close(out);
    }

    drop(loader);

    if ret != 0 {
        return ret;
    }

    // Publish only after every archive has been closed successfully.
    if let Some(ix) = index_out.take() {
        out_close(ix);
    }
    0
}

#[cfg(test)]
mod bench {
    /// Loading + normalization alone (no encoder): every genome of the
    /// list in GXZ_BENCH_LIST is loaded into one reused buffer, as the -T1
    /// loop does, N times (GXZ_BENCH_REPS, default 5). Run with
    /// `cargo test --release -p gxz-cli -- --ignored --nocapture load_bench`
    /// from the directory that the list's relative paths start from.
    #[test]
    #[ignore]
    fn load_bench() {
        let list = std::env::var_os("GXZ_BENCH_LIST").expect("GXZ_BENCH_LIST");
        let reps: usize = std::env::var("GXZ_BENCH_REPS").ok().and_then(|s| s.parse().ok()).unwrap_or(5);
        let mut paths = Vec::new();
        super::read_list(std::os::unix::ffi::OsStrExt::as_bytes(list.as_os_str()), &mut paths);
        let mut g = super::GBuf::default();
        let mut best = f64::MAX;
        let mut bytes = 0usize;
        for _ in 0..reps {
            let t = std::time::Instant::now();
            bytes = 0;
            for p in &paths {
                assert_eq!(super::load_genome(p, &mut g), 0);
                bytes += g.len;
            }
            best = best.min(t.elapsed().as_secs_f64());
        }
        println!("rust load+normalize: {} genomes, {} normalized bytes, best of {}: {:.4} s ({:.0} MB/s)",
            paths.len(), bytes, reps, best, bytes as f64 / best / 1e6);
    }
}
