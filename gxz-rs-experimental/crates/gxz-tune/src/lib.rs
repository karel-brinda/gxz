// SPDX-License-Identifier: MIT
//
// gxz-rs: encoder settings: one table, one resolver (port of gxz_tune.c).
//
// Every tunable of the encoder has an index (the numeric --tune=IDX:VALUE
// of development scripts); the ones meant for experiments also have a
// name, a unit and checked dependencies (--tune=NAME=VALUE, --help=tune).
// gxz_settings_resolve() is the only place where values are decided:
//
//   1. shared defaults            (TUNE_BASE)
//   2. preset: --fast, --small    (TUNE_BASE)
//   3. data mode: phylo, bms      (MODE_POLICY)
//   4. explicit overrides         (--tune)
//   5. derived values and checks  (thread count, dependencies, memory)
//
// The command line validates with it before an output is opened,
// --show-settings and --help=tune print from it, and the encoder reads its
// result: nothing about a preset or a data mode is decided anywhere else.

use gxz_api::{
    Data, Mode, Opts, Settings, GXZ_DICT_AUTO, GXZ_DICT_MAX_MIB, GXZ_DICT_SIZE, GXZ_NTUNE,
    GXZ_SRC_DEFAULT, GXZ_SRC_DERIVED, GXZ_SRC_MODE, GXZ_SRC_PRESET, GXZ_SRC_USER,
    GXZ_TUNE_NAMED, GXZ_TUNE_NUMERIC, GXZ_VERSION,
};
use std::io::Write;

/// Size of the error buffers of the C call sites (gxz.c, gxz_enc.c): a
/// message is cut to ERR_LEN - 1 bytes, as vsnprintf does.
pub const ERR_LEN: usize = 256;

/// Preset column: as the shared default.
const NA: i32 = -1;

struct Base {
    idx: u8,
    shared: u32,
    fast: i32,
    small: i32,
}

const fn b(idx: u8, shared: u32, fast: i32, small: i32) -> Base {
    Base { idx, shared, fast, small }
}

// Shared defaults and what the presets change (see gxz_tune.c for what each
// index is; the reasons for the values are in the encoder).
const TUNE_BASE: [Base; 44] = [
    b(0, 16, NA, NA),        // seed length of the sampled index (bases)
    b(1, 2, 4, NA),          // log2 of the fine sampling stride
    b(2, 25, NA, NA),        // log2 of the index buckets
    b(3, 8, 2, 64),          // index candidates per probe
    b(4, 4, NA, NA),         // lc
    b(5, 0, NA, NA),         // lp
    b(6, 0, NA, NA),         // pb
    // 7: slice size in MiB, derived from the thread count
    // 8: shortest accepted match, derived from the seed length
    b(9, 24, NA, NA),        // diagonal limit
    b(10, 8, NA, NA),        // bytes from which a diagonal is accepted
    b(11, 24, NA, NA),       // demotion limit
    b(12, 3, NA, NA),        // slices per pool thread
    b(13, 64, 13, NA),       // text: nice length
    b(14, 8, 1, NA),         // text: chain depth (3-byte chain)
    b(15, 6, NA, NA),        // diagonal penalty
    b(16, 64, NA, NA),       // switch length
    b(17, 256, NA, 4096),    // comparison horizon of candidates (bytes)
    b(18, 4, 6, 2),          // log2 of the coarse sampling stride
    b(19, 64, NA, NA),       // copies up to this length are indexed finely
    b(20, 1024, 64, 0),      // misses before probing gets sparse (0: never)
    b(21, 2, 4, 0),          // back-off of re-probe checks
    // 22, 23: probes of a re-probe check, derived from the strides
    b(22, 0, 8, NA),
    b(24, 96, NA, NA),       // smallest genome parsed in parallel (KiB)
    b(25, 1, NA, NA),        // parallel indexing
    b(26, 1 << 20, 3, NA),   // text: skip of the search in earlier waves
    b(28, 4, 5, NA),         // log2 of the coarse stride in waves of several slices
    b(29, 50, NA, NA),       // fine pre-indexing (percent)
    b(30, 1, NA, NA),        // incremental indexing
    b(31, 0, 32, NA),        // diagonals shorter than this keep probing sparse
    b(32, 1, 0, NA),         // parser: 0 wave, 1 optimal
    b(33, 13, NA, NA),       // longest seed of the nearest-occurrence tables
    b(34, 0x10, NA, 0x7F0),  // seed lengths with a table of their own (bit mask)
    b(35, 1, NA, NA),        // shortest region that is parsed optimally
    b(36, 64, NA, NA),       // nice length of the optimal parse
    b(37, 1, NA, NA),        // seed-table insertions inside copies
    b(38, 32, NA, NA),       // matches from this length on are kept (anchors)
    b(39, 1, NA, NA),        // literal + rep0 moves
    b(40, 1, NA, NA),        // text priced with the live model
    b(41, 128, 0, 512),      // text: depth of the 6-byte chain
    b(42, 0, NA, NA),        // earlier occurrences of the longest seed
    b(43, 64, NA, GXZ_DICT_AUTO as i32), // history in MiB
    b(44, 0, NA, NA),        // slide space in MiB (0: automatic)
    b(45, 0, NA, NA),        // limit of the occurrence ring in MiB (0: automatic)
    b(46, 16, 0, 0),         // text: inherit the previous match from this length
    b(47, 0, NA, NA),        // text: depth divisor of inherited positions
];

struct Policy {
    data: Data,
    mode: Mode,
    idx: u8,
    val: u32,
}

// What a data mode changes in a preset (reasons: gxz_tune.c).
const MODE_POLICY: [Policy; 9] = [
    Policy { data: Data::Ms, mode: Mode::Fast, idx: 1, val: 2 },
    Policy { data: Data::Ms, mode: Mode::Fast, idx: 18, val: 2 },
    Policy { data: Data::Ms, mode: Mode::Fast, idx: 3, val: 4 },
    Policy { data: Data::Ms, mode: Mode::Fast, idx: 10, val: 4 },
    Policy { data: Data::Ms, mode: Mode::Fast, idx: 16, val: 4 },
    Policy { data: Data::Ms, mode: Mode::Fast, idx: 17, val: 32 },
    Policy { data: Data::Ms, mode: Mode::Default, idx: 42, val: 4 },
    Policy { data: Data::Ms, mode: Mode::Small, idx: 42, val: 32 },
    Policy { data: Data::Ms, mode: Mode::Small, idx: 34, val: 0x10 },
];

/// How the value of a named setting maps to its index.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Int,
    Pow2,
    Parser,
    Dict,
}

/// A named setting (the controls meant for experiments).
#[derive(Debug)]
pub struct Named {
    pub name: &'static str,
    pub idx: u8,
    pub kind: Kind,
    /// Range of the value as the user writes it.
    pub lo: u32,
    pub hi: u32,
    pub unit: &'static str,
    pub help: &'static str,
}

/// The named settings, in the order of --help=tune and --show-settings.
pub const TUNE_NAMED: [Named; 13] = [
    Named { name: "parser", idx: 32, kind: Kind::Parser, lo: 0, hi: 1, unit: "",
        help: "wave (greedy, parallel) or optimal (priced, -T1 only)" },
    Named { name: "dict", idx: 43, kind: Kind::Dict, lo: 64, hi: 1500, unit: "",
        help: "history: 64MiB...1500MiB, or auto (what the input needs, up \
               to 1500MiB and a third of the memory); wave: 64MiB only" },
    Named { name: "seed", idx: 0, kind: Kind::Int, lo: 8, hi: 16, unit: "bases",
        help: "seed length of the sampled index" },
    Named { name: "stride", idx: 1, kind: Kind::Pow2, lo: 1, hi: 64, unit: "positions",
        help: "fine sampling interval of the index (power of two)" },
    Named { name: "coarse-stride", idx: 18, kind: Kind::Pow2, lo: 1, hi: 64, unit: "positions",
        help: "sampling interval inside long copies (power of two, at \
               least stride)" },
    Named { name: "candidates", idx: 3, kind: Kind::Int, lo: 1, hi: 4096, unit: "",
        help: "index candidates compared per probe" },
    Named { name: "horizon", idx: 17, kind: Kind::Int, lo: 8, hi: 1 << 20, unit: "bytes",
        help: "how far candidates are compared" },
    Named { name: "dp-min", idx: 35, kind: Kind::Int, lo: 1, hi: 1 << 30, unit: "bytes",
        help: "shortest region that is parsed optimally (optimal)" },
    Named { name: "dp-anchor", idx: 38, kind: Kind::Int, lo: 0, hi: 1 << 30, unit: "bytes",
        help: "matches from this length on are kept as anchors (optimal)" },
    Named { name: "chain", idx: 42, kind: Kind::Int, lo: 0, hi: 4096, unit: "",
        help: "earlier occurrences of the longest seed tried (optimal)" },
    Named { name: "text-depth", idx: 14, kind: Kind::Int, lo: 0, hi: 65536, unit: "",
        help: "text search: depth of the 3-byte chain" },
    Named { name: "text-depth2", idx: 41, kind: Kind::Int, lo: 0, hi: 65536, unit: "",
        help: "text search: depth of the 6-byte chain (0: none)" },
    Named { name: "text-nice", idx: 13, kind: Kind::Int, lo: 4, hi: 273, unit: "bytes",
        help: "text search: stop at a match of this length" },
];

/// Position of index idx in TUNE_NAMED, if it has a name.
pub fn named_of(idx: usize) -> Option<usize> {
    TUNE_NAMED.iter().position(|n| n.idx as usize == idx)
}

/// An error message as the C err buffer holds it: at most ERR_LEN - 1
/// bytes (cut back to a character boundary, since a String must stay
/// UTF-8; C would cut inside the character).
fn fail(msg: String) -> Result<(), String> {
    Err(truncate_err(msg))
}

fn truncate_err(mut msg: String) -> String {
    let max = ERR_LEN - 1;
    if msg.len() > max {
        let mut n = max;
        while !msg.is_char_boundary(n) {
            n -= 1;
        }
        msg.truncate(n);
    }
    msg
}

fn log2u(v: u32) -> u32 {
    let mut l = 0u32;
    while (1u32.wrapping_shl(l)) < v {
        l += 1;
    }
    l
}

/// 1U << v as the C code computes it at run time (the shift count is
/// taken modulo 32 by the hardware; only reachable for numeric overrides).
#[inline]
fn shl1(v: u32) -> u32 {
    1u32.wrapping_shl(v)
}

////////////////////////////////////////////////////////////////////////
// Host properties
////////////////////////////////////////////////////////////////////////

mod host {
    use std::os::raw::{c_int, c_long};

    extern "C" {
        fn sysconf(name: c_int) -> c_long;
    }

    #[cfg(any(target_os = "macos", target_os = "ios"))]
    mod names {
        pub const SC_PAGESIZE: i32 = 29;
        pub const SC_PHYS_PAGES: i32 = 200;
        pub const SC_NPROCESSORS_ONLN: i32 = 58;
    }
    #[cfg(target_os = "linux")]
    mod names {
        pub const SC_PAGESIZE: i32 = 30;
        pub const SC_PHYS_PAGES: i32 = 85;
        pub const SC_NPROCESSORS_ONLN: i32 = 84;
    }
    #[cfg(any(target_os = "freebsd", target_os = "dragonfly"))]
    mod names {
        pub const SC_PAGESIZE: i32 = 47;
        pub const SC_PHYS_PAGES: i32 = 121;
        pub const SC_NPROCESSORS_ONLN: i32 = 58;
    }

    fn sc(name: i32) -> i64 {
        // SAFETY: sysconf has no preconditions.
        unsafe { sysconf(name as c_int) as i64 }
    }

    pub fn phys_pages() -> i64 {
        sc(names::SC_PHYS_PAGES)
    }
    pub fn page_size() -> i64 {
        sc(names::SC_PAGESIZE)
    }
    pub fn nprocessors_onln() -> i64 {
        sc(names::SC_NPROCESSORS_ONLN)
    }
}

/// sysconf(_SC_NPROCESSORS_ONLN) (for -T0 in the command line).
pub fn host_nprocessors_onln() -> i64 {
    host::nprocessors_onln()
}

/// Largest history that the automatic choice allows on a host with ram
/// bytes of physical memory (None: unknown): the window (1.25 x history)
/// and the tables together stay under a third of the physical memory;
/// never more than the 1500 MiB of the reference.
pub fn hist_limit_for_ram(ram: Option<u64>) -> u64 {
    let mut h = (GXZ_DICT_MAX_MIB as u64) << 20;
    if let Some(ram) = ram {
        let fixed = 1400u64 << 20;
        let room = if ram / 3 > fixed { (ram / 3 - fixed) / 5 * 4 } else { 0 };
        if h > room {
            h = room;
        }
    }
    h
}

/// hist_host_limit() of gxz_tune.c.
pub fn hist_host_limit() -> u64 {
    let pages = host::phys_pages();
    let psize = host::page_size();
    let ram = if pages > 0 && psize > 0 {
        Some((pages as u64).wrapping_mul(psize as u64))
    } else {
        None
    };
    hist_limit_for_ram(ram)
}

/// Dictionary size that an .xz declares for a history of dict bytes.
pub fn gxz_dict_encoded(dict: u64) -> u64 {
    // LZMA2 declares 2^n or 2^n + 2^(n-1), from 4 KiB to 4 GiB - 1.
    for d in 0u32..40 {
        let s = ((2 | (d & 1)) as u64) << (d / 2 + 11);
        if s >= dict {
            return s;
        }
    }
    u32::MAX as u64
}

////////////////////////////////////////////////////////////////////////
// Resolver
////////////////////////////////////////////////////////////////////////

/// Resolve the settings of opts (mode, data, threads, --tune, size_hint).
/// Err(message) if a value or a combination is not supported.
pub fn gxz_settings_resolve(opts: &Opts, s: &mut Settings) -> Result<(), String> {
    resolve_with_limit(opts, s, hist_host_limit())
}

/// gxz_settings_resolve with the host limit of the automatic history given
/// (hist_host_limit() on a real run; fixed values in tests).
pub fn resolve_with_limit(o: &Opts, s: &mut Settings, host_limit: u64) -> Result<(), String> {
    *s = Settings::default();
    let fast = o.mode == Mode::Fast;
    let small = o.mode == Mode::Small;
    let threads = if o.pool_threads > 0 { o.pool_threads } else { o.threads };

    // 1 and 2: shared defaults, preset.
    for e in TUNE_BASE.iter() {
        let i = e.idx as usize;
        s.v[i] = e.shared;
        s.src[i] = GXZ_SRC_DEFAULT;
        let p = if fast { e.fast } else if small { e.small } else { NA };
        if p != NA {
            s.v[i] = p as u32;
            s.src[i] = GXZ_SRC_PRESET;
        }
    }
    // 3: data mode.
    for p in MODE_POLICY.iter() {
        if p.data == o.data && p.mode == o.mode {
            s.v[p.idx as usize] = p.val;
            s.src[p.idx as usize] = GXZ_SRC_MODE;
        }
    }
    // 4: explicit overrides. Numeric 43:0, 44:0 mean "not given".
    for i in 0..GXZ_NTUNE {
        if o.tune[i] <= 0 {
            continue;
        }
        let val = (o.tune[i] - 1) as u32;
        if (i == 43 || i == 44) && val == 0 {
            continue;
        }
        s.v[i] = val;
        s.src[i] = GXZ_SRC_USER;
        s.custom = true;
    }
    let named = |i: usize| o.tune_kind[i] == GXZ_TUNE_NAMED;
    let given = |s: &Settings, i: usize| s.src[i] == GXZ_SRC_USER;

    // 5: derived values and dependencies.
    // Strides: the coarse grid is never finer than the fine one.
    if s.v[1] > 6 {
        return fail("stride (index 1): at most 64 (log2 at most 6)".into());
    }
    if s.v[18] < s.v[1] {
        if named(18) {
            return fail(format!(
                "coarse-stride={} is smaller than stride={}",
                shl1(s.v[18]),
                shl1(s.v[1])
            ));
        }
        s.v[18] = s.v[1];
        s.src[18] = GXZ_SRC_DERIVED;
    }
    if s.v[28] < s.v[1] {
        s.v[28] = s.v[1];
        s.src[28] = GXZ_SRC_DERIVED;
    }
    // Probes of a re-probe check: one fine step (--fast: 8), and one coarse
    // step after a long copy.
    if s.src[22] == GXZ_SRC_DEFAULT {
        s.v[22] = shl1(s.v[1]);
        s.src[22] = GXZ_SRC_DERIVED;
    }
    if !given(s, 23) {
        s.v[23] = if s.v[18] < 31 { shl1(s.v[18]) } else { 0 };
        s.src[23] = GXZ_SRC_DERIVED;
    }
    if s.v[22] < 1 || s.v[22] > 64 || s.v[23] < 1 || s.v[23] > 64 {
        return fail(
            "strides and re-probe checks (indices 1, 18, 22, 23): a check covers 1 to 64 \
             positions (coarse-stride at most 64)"
                .into(),
        );
    }
    // One 4 MiB slice per wave at -T1; 2 MiB slices with a pool.
    if !given(s, 7) {
        s.v[7] = if threads > 1 { 2 } else { 4 };
        s.src[7] = GXZ_SRC_DERIVED;
    }
    if !given(s, 8) {
        s.v[8] = s.v[0];
        s.src[8] = GXZ_SRC_DERIVED;
    }
    // Parser: the optimal parse follows the coder in stream order and is
    // not available to waves of several slices.
    s.optimal = s.v[32] != 0;
    if s.optimal && threads > 1 {
        if named(32) {
            return fail(format!("parser=optimal needs -T1 ({} threads requested)", threads));
        }
        s.optimal = false;
        s.parser_switched = true;
        s.v[32] = 0;
        s.src[32] = GXZ_SRC_DERIVED;
    }
    if !s.optimal && s.v[42] != 0 {
        if named(42) {
            return fail(format!("chain={} needs parser=optimal", s.v[42]));
        }
        s.v[42] = 0;
        s.src[42] = GXZ_SRC_DERIVED;
    }
    for n in TUNE_NAMED.iter() {
        let i = n.idx as usize;
        if !s.optimal && named(i) && (i == 35 || i == 38) {
            return fail(format!(
                "{} needs parser=optimal{}",
                n.name,
                if s.parser_switched { " (-T1)" } else { "" }
            ));
        }
    }
    // Text search.
    if s.v[13] < 4 {
        if named(13) {
            return fail(format!("text-nice={}: 4...273", s.v[13]));
        }
        s.v[13] = 4;
        s.src[13] = GXZ_SRC_DERIVED;
    }
    // Ranges that the encoder relies on.
    let ksmask = s.v[34];
    let mut nsm = 0u32;
    let mut k = 3u32;
    while k + 3 <= s.v[33] && k < 16 {
        if ksmask & (1u32 << k) != 0 {
            nsm += 1;
        }
        k += 1;
    }
    if s.v[33] < 6 || s.v[33] > 14 || nsm + 3 > 10 {
        return fail(
            "seed tables (indices 33, 34): longest seed 6...14, at most 7 tables of their own"
                .into(),
        );
    }
    if s.v[35] < 1 {
        return fail("dp-min (index 35): at least 1".into());
    }
    if s.v[36] < 8 {
        return fail("index 36 (nice length of the optimal parse): at least 8".into());
    }
    if s.v[0] < 8 || s.v[0] > 16 {
        return fail("seed (index 0): 8...16 bases".into());
    }
    if s.v[2] < 16 || s.v[2] > 28 {
        return fail("index 2 (log2 of the index buckets): 16...28".into());
    }
    // lc + lp: unsigned addition in C (wraps).
    if s.v[4].wrapping_add(s.v[5]) > 4 || s.v[6] > 4 {
        return fail(
            "indices 4, 5, 6 (lc, lp, pb): lc + lp at most 4, pb at most 4".into(),
        );
    }
    if s.v[3] < 1 {
        return fail("candidates (index 3): at least 1".into());
    }
    if s.v[10] < 2 {
        return fail("index 10 (diagonal acceptance): at least 2".into());
    }
    if s.v[7] < 1 || s.v[7] > 1024 {
        return fail("index 7 (slice size in MiB): 1...1024".into());
    }
    // History. The wave parser reaches 64 MiB back; the optimal parse
    // reaches further through the nearest-occurrence tables.
    s.hist_auto = s.v[43] == GXZ_DICT_AUTO;
    s.hist_limit = host_limit;
    if s.hist_limit < GXZ_DICT_SIZE as u64 {
        s.hist_limit = GXZ_DICT_SIZE as u64;
    }
    if !s.hist_auto && s.v[43] < 64 {
        if named(43) {
            return fail(format!("dict={}MiB: at least 64MiB in this version", s.v[43]));
        }
        s.v[43] = 64; // numeric scripts: raised, as before
        s.src[43] = GXZ_SRC_DERIVED;
    }
    let dict = s.v[43];
    if !s.optimal {
        if !s.hist_auto && dict != 64 {
            return fail(format!("dict={}MiB: the wave parser supports 64MiB only", dict));
        }
        s.hist = GXZ_DICT_SIZE as u64;
        s.hist_fixed = true;
    } else if s.hist_auto {
        let mut h = s.hist_limit;
        if o.size_hint > 0 && h > o.size_hint {
            h = o.size_hint;
        }
        if h < GXZ_DICT_SIZE as u64 {
            h = GXZ_DICT_SIZE as u64;
        }
        s.hist = h;
        s.hist_fixed = false;
    } else {
        if dict > GXZ_DICT_MAX_MIB {
            return fail(format!("dict={}MiB: at most {}MiB", dict, GXZ_DICT_MAX_MIB));
        }
        s.hist = (dict as u64) << 20;
        s.hist_fixed = true;
    }
    // Named values in their documented ranges (numeric indices keep the
    // semantics of development scripts and are checked above only as far
    // as the encoder needs).
    for n in TUNE_NAMED.iter() {
        let i = n.idx as usize;
        if !named(i) || n.kind == Kind::Parser || n.kind == Kind::Dict {
            continue;
        }
        let val = if n.kind == Kind::Pow2 { shl1(s.v[i]) } else { s.v[i] };
        if val < n.lo || val > n.hi {
            return fail(format!("{}={}: {}...{}", n.name, val, n.lo, n.hi));
        }
    }
    Ok(())
}

////////////////////////////////////////////////////////////////////////
// --tune
////////////////////////////////////////////////////////////////////////

/// parse_u of gxz_tune.c: a decimal number (strtoul from a leading digit)
/// of at most max; returns the value and the rest of the string.
fn parse_u(t: &[u8], max: u64) -> Option<(u32, &[u8])> {
    if t.is_empty() || !t[0].is_ascii_digit() {
        return None;
    }
    let mut v: u64 = 0;
    let mut overflow = false;
    let mut n = 0;
    while n < t.len() && t[n].is_ascii_digit() {
        match v.checked_mul(10).and_then(|x| x.checked_add((t[n] - b'0') as u64)) {
            Some(x) => v = x,
            None => overflow = true, // strtoul: ERANGE
        }
        n += 1;
    }
    if overflow || v > max {
        return None;
    }
    Some((v as u32, &t[n..]))
}

fn lossy(b: &[u8]) -> String {
    String::from_utf8_lossy(b).into_owned()
}

/// Parse one --tune argument (NAME=VALUE or IDX:VALUE items, comma
/// separated) into opts. Err(message) on a refused argument.
pub fn gxz_tune_parse(opts: &mut Opts, arg: &str) -> Result<(), String> {
    // A C string ends at the first NUL.
    let arg = match arg.find('\0') {
        Some(p) => &arg[..p],
        None => arg,
    };
    let a = arg.as_bytes();
    if a.is_empty() {
        return fail("--tune: empty".into());
    }
    let mut t = 0usize;
    while t < a.len() {
        let item = t;
        let ilen = a[t..].iter().position(|&c| c == b',').unwrap_or(a.len() - t);
        if ilen == 0 || ilen >= 64 {
            return fail(format!("--tune: malformed item in '{}'", arg));
        }
        let buf = &a[item..item + ilen];
        t = item + ilen;
        if t < a.len() && a[t] == b',' {
            t += 1;
            if t == a.len() {
                return fail(format!("--tune: trailing comma in '{}'", arg));
            }
        }
        if buf[0].is_ascii_digit() {
            // IDX:VALUE (development indices)
            let parsed = parse_u(buf, (GXZ_NTUNE - 1) as u64).and_then(|(idx, end)| {
                if end.first() != Some(&b':') {
                    return None;
                }
                let (val, end) = parse_u(&end[1..], (i32::MAX - 1) as u64)?;
                if !end.is_empty() {
                    return None;
                }
                Some((idx, val))
            });
            let (idx, val) = match parsed {
                Some(x) => x,
                None => {
                    return fail(format!(
                        "--tune: '{}' is not IDX:VALUE with IDX below {}",
                        lossy(buf),
                        GXZ_NTUNE
                    ))
                }
            };
            let idx = idx as usize;
            if opts.tune_kind[idx] == GXZ_TUNE_NAMED {
                return fail(format!(
                    "--tune: index {} is also given as {}",
                    idx,
                    TUNE_NAMED[named_of(idx).unwrap()].name
                ));
            }
            opts.tune[idx] = val as i32 + 1; // a later numeric item wins
            opts.tune_kind[idx] = GXZ_TUNE_NUMERIC;
            continue;
        }
        let eq = buf.iter().position(|&c| c == b'=');
        let eq = match eq {
            Some(e) if e != 0 && e + 1 < buf.len() => e,
            _ => {
                return fail(format!(
                    "--tune: '{}' is not NAME=VALUE (names: gxz --help=tune)",
                    lossy(buf)
                ))
            }
        };
        let name = &buf[..eq];
        let vs = &buf[eq + 1..];
        let name_s = lossy(name);
        let vs_s = lossy(vs);
        let j = match TUNE_NAMED.iter().position(|n| n.name.as_bytes() == name) {
            Some(j) => j,
            None => {
                return fail(format!(
                    "--tune: unknown setting '{}' (names: gxz --help=tune)",
                    name_s
                ))
            }
        };
        let idx = TUNE_NAMED[j].idx as usize;
        if opts.tune_kind[idx] == GXZ_TUNE_NAMED {
            return fail(format!("--tune: {} is given twice", name_s));
        }
        if opts.tune_kind[idx] == GXZ_TUNE_NUMERIC {
            return fail(format!("--tune: {} is also given as index {}", name_s, idx));
        }
        let val: u32 = match TUNE_NAMED[j].kind {
            Kind::Parser => {
                if vs == b"wave" {
                    0
                } else if vs == b"optimal" {
                    1
                } else {
                    return fail(format!("--tune: parser={}: wave or optimal", vs_s));
                }
            }
            Kind::Dict => {
                if vs == b"auto" {
                    GXZ_DICT_AUTO
                } else {
                    let (mut val, end) = match parse_u(vs, 1 << 20) {
                        Some(x) => x,
                        None => {
                            return fail(format!(
                                "--tune: dict={}: a size such as 256MiB, or auto",
                                vs_s
                            ))
                        }
                    };
                    if end == b"GiB" {
                        val = val.wrapping_mul(1024);
                    } else if end != b"MiB" {
                        return fail(format!("--tune: dict={}: the unit is MiB or GiB", vs_s));
                    }
                    if val == 0 || val >= GXZ_DICT_AUTO {
                        return fail(format!(
                            "--tune: dict={}: 64MiB...{}MiB, or auto",
                            vs_s, GXZ_DICT_MAX_MIB
                        ));
                    }
                    val
                }
            }
            Kind::Pow2 => match parse_u(vs, 1 << 30) {
                Some((v, end)) if end.is_empty() && v != 0 && (v & (v - 1)) == 0 => log2u(v),
                _ => return fail(format!("--tune: {}={}: a power of two", name_s, vs_s)),
            },
            Kind::Int => match parse_u(vs, (i32::MAX - 1) as u64) {
                Some((v, end)) if end.is_empty() => v,
                _ => {
                    return fail(format!(
                        "--tune: {}={}: a non-negative integer",
                        name_s, vs_s
                    ))
                }
            },
        };
        opts.tune[idx] = val as i32 + 1;
        opts.tune_kind[idx] = GXZ_TUNE_NAMED;
    }
    Ok(())
}

////////////////////////////////////////////////////////////////////////
// --show-settings, --help=tune
////////////////////////////////////////////////////////////////////////

const SRC_NAME: [&str; 5] = ["default", "preset", "mode", "option", "derived"];

/// Value of a named setting as the user writes it.
fn named_value(s: &Settings, j: usize) -> String {
    let v = s.v[TUNE_NAMED[j].idx as usize];
    match TUNE_NAMED[j].kind {
        Kind::Parser => (if v != 0 { "optimal" } else { "wave" }).to_string(),
        Kind::Dict => {
            if v == GXZ_DICT_AUTO {
                "auto".to_string()
            } else {
                format!("{}MiB", v)
            }
        }
        Kind::Pow2 => format!("{}", shl1(v)),
        Kind::Int => format!("{}", v),
    }
}

fn preset_name(o: &Opts) -> &'static str {
    match o.mode {
        Mode::Fast => "fast",
        Mode::Small => "small",
        Mode::Default => "default",
    }
}

/// Settings of the optimal parse: without it they have no effect, and
/// giving them by name is refused.
fn optimal_only(idx: usize) -> bool {
    idx == 35 || idx == 38 || idx == 42
}

/// The complete configuration as one --tune argument.
fn replay(out: &mut String, s: &Settings) {
    out.push_str("--tune=");
    for j in 0..TUNE_NAMED.len() {
        if !s.optimal && optimal_only(TUNE_NAMED[j].idx as usize) {
            continue;
        }
        let val = named_value(s, j);
        out.push_str(&format!(
            "{}{}={}",
            if j != 0 { "," } else { "" },
            TUNE_NAMED[j].name,
            val
        ));
    }
    for i in 0..GXZ_NTUNE {
        if (named_of(i).is_some() && (s.optimal || !optimal_only(i))) || i == 27 {
            continue;
        }
        // Automatic sizes stay automatic.
        if (i == 44 || i == 45) && s.src[i] != GXZ_SRC_USER {
            continue;
        }
        out.push_str(&format!(",{}:{}", i, s.v[i]));
    }
}

/// --show-settings: the resolved configuration, as text or JSON.
pub fn gxz_settings_print(f: &mut dyn Write, opts: &Opts, s: &Settings, json: bool) {
    let o = opts;
    let ms = o.data == Data::Ms;
    let cmd = if o.raw { "raw" } else if ms { "bms" } else { "phylo" };
    let policy = if ms { "superstring" } else { "phylo" };
    let threads = if o.pool_threads > 0 { o.pool_threads } else { o.threads };
    let lim = s.hist_limit >> 20;
    let mut out = String::new();
    if json {
        out.push_str(&format!(
            "{{\n \"gxz\": \"{}\",\n \"command\": \"{}\",\n",
            GXZ_VERSION, cmd
        ));
        if o.raw {
            out.push_str(&format!(" \"policy\": \"{}\",\n", policy));
        }
        out.push_str(&format!(
            " \"preset\": \"{}\",\n \"threads\": {},\n \"custom\": {},\n \"settings\": [\n",
            preset_name(o),
            threads,
            if s.custom { "true" } else { "false" }
        ));
        for (j, n) in TUNE_NAMED.iter().enumerate() {
            let i = n.idx as usize;
            let val = named_value(s, j);
            let num = n.kind == Kind::Int || n.kind == Kind::Pow2;
            let q = if num { "" } else { "\"" };
            out.push_str(&format!(
                "  {{\"name\": \"{}\", \"index\": {}, \"value\": {}{}{}, \"unit\": \"{}\", \
                 \"source\": \"{}\", \"used\": {}}},\n",
                n.name,
                i,
                q,
                val,
                q,
                n.unit,
                SRC_NAME[s.src[i] as usize],
                if !s.optimal && optimal_only(i) { "false" } else { "true" }
            ));
        }
        let mut first = true;
        for i in 0..GXZ_NTUNE {
            if named_of(i).is_some() || i == 27 {
                continue;
            }
            out.push_str(&format!(
                "{}  {{\"index\": {}, \"value\": {}, \"source\": \"{}\"}}",
                if first { "" } else { ",\n" },
                i,
                s.v[i],
                SRC_NAME[s.src[i] as usize]
            ));
            first = false;
        }
        out.push_str(&format!(
            "\n ],\n \"history\": {{\"automatic\": {}, ",
            if s.hist_fixed { "false" } else { "true" }
        ));
        if s.hist_fixed {
            out.push_str(&format!(
                "\"bytes\": {}, \"encoded_dictionary_bytes\": {}}},\n",
                s.hist,
                gxz_dict_encoded(s.hist)
            ));
        } else {
            out.push_str(&format!(
                "\"rule\": \"input size, at least 64 MiB, at most {} MiB on this host\", \
                 \"limit_bytes\": {}}},\n",
                lim, s.hist_limit
            ));
        }
        out.push_str(" \"replay\": \"");
        replay(&mut out, s);
        out.push_str("\"\n}\n");
        let _ = f.write_all(out.as_bytes());
        return;
    }
    out.push_str(&format!(
        "gxz {} settings: {}{}{}, preset {}{}, -T{}\n\n",
        GXZ_VERSION,
        cmd,
        if o.raw { " --" } else { "" },
        if o.raw { policy } else { "" },
        preset_name(o),
        if s.custom { " (custom)" } else { "" },
        threads
    ));
    out.push_str(&format!(
        "{:<14} {:<9} {:<10} {:<8} {}\n",
        "setting", "value", "unit", "source", "index"
    ));
    for (j, n) in TUNE_NAMED.iter().enumerate() {
        let i = n.idx as usize;
        let val = named_value(s, j);
        out.push_str(&format!(
            "{:<14} {:<9} {:<10} {:<8} {}{}\n",
            n.name,
            val,
            n.unit,
            SRC_NAME[s.src[i] as usize],
            i,
            if !s.optimal && optimal_only(i) { "   (not used by the wave parser)" } else { "" }
        ));
    }
    out.push_str("\nhistory:        ");
    if s.hist_fixed {
        out.push_str(&format!(
            "{} MiB (dictionary declared in the .xz: {} MiB)\n",
            s.hist >> 20,
            gxz_dict_encoded(s.hist) >> 20
        ));
    } else {
        out.push_str(&format!(
            "automatic: the input size, at least 64 MiB, at most {} MiB on this host\n",
            lim
        ));
    }
    out.push_str("other indices: ");
    for i in 0..GXZ_NTUNE {
        if named_of(i).is_some() || i == 27 {
            continue;
        }
        out.push_str(&format!(
            " {}={}{}",
            i,
            s.v[i],
            if s.src[i] == GXZ_SRC_USER { "*" } else { "" }
        ));
    }
    out.push_str(
        "\n                (* = given with --tune; 44, 45: 0 = automatic; meanings: gxz \
         --help=tune)\n",
    );
    out.push_str("replay:         ");
    replay(&mut out, s);
    out.push('\n');
    let _ = f.write_all(out.as_bytes());
}

/// --help=tune.
pub fn gxz_tune_help(f: &mut dyn Write) {
    let mut out = String::new();
    out.push_str(
        "Expert settings of gxz (all commands). The presets --fast, default and\n\
--small are complete configurations; nothing here is needed for normal\n\
use, and a run with overrides is no longer covered by the size target of\n\
its preset.\n\
\n\
\x20 --show-settings[=json]  print the configuration that the given command,\n\
\x20                         preset, -T and --tune options select, with the\n\
\x20                         source of every value and a --tune line that\n\
\x20                         reproduces it, and exit (no input is read)\n\
\x20 --tune=NAME=VALUE[,...] override settings (repeatable; applied after\n\
\x20                         the preset and the data mode, in any order)\n\
\x20 --tune=IDX:VALUE[,...]  the same by index (development scripts)\n\
\n\
Named settings:\n",
    );
    for n in TUNE_NAMED.iter() {
        out.push_str(&format!("  {:<14} {}\n", n.name, n.help));
    }
    out.push_str(
        "\n\
Rules: a name is given at most once, and not together with its index;\n\
parser=optimal needs -T1; dp-min, dp-anchor and chain need\n\
parser=optimal; with parser=wave the history is 64MiB; dict=auto takes\n\
what the input needs (at least 64MiB, at most 1500MiB and what a third\n\
of the memory of the host allows): the choice of a run is printed with\n\
-v. Invalid values and combinations are refused before any output is\n\
created.\n\
\n\
Defaults (-T1):\n\
\x20                phylo                       bms\n\
\x20                fast     default  small     fast     default  small\n",
    );
    let modes = [Mode::Fast, Mode::Default, Mode::Small];
    let mut s: Vec<Settings> = Vec::with_capacity(6);
    for d in 0..2 {
        for m in modes.iter() {
            let mut o = Opts::default();
            o.threads = 1;
            o.data = if d != 0 { Data::Ms } else { Data::Phylo };
            o.mode = *m;
            let mut st = Settings::default();
            if let Err(e) = gxz_settings_resolve(&o, &mut st) {
                // char err[160] in gxz_tune_help
                let mut e = e;
                if e.len() > 159 {
                    let mut n = 159;
                    while !e.is_char_boundary(n) {
                        n -= 1;
                    }
                    e.truncate(n);
                }
                let _ = f.write_all(out.as_bytes());
                let _ = f.flush();
                gxz_api::die!("{}", e);
            }
            s.push(st);
        }
    }
    for j in 0..TUNE_NAMED.len() {
        out.push_str(&format!("  {:<14}", TUNE_NAMED[j].name));
        for c in 0..6 {
            let val = named_value(&s[c], j);
            out.push_str(&format!(" {:<8}{}", val, if c == 2 { "  " } else { "" }));
        }
        out.push('\n');
    }
    out.push_str(
        "\n\
Other indices (IDX:VALUE only; see gxz_tune.c and gxz_genome_open):\n\
\x20 2 log2 of index buckets, 4/5/6 lc/lp/pb, 7 slice MiB, 8 shortest match,\n\
\x20 9-11, 15, 16 diagonal following, 12 slices per thread, 19-26, 28-31\n\
\x20 indexing and probing, 33/34 seed tables, 36 nice length of the optimal\n\
\x20 parse, 37 insertions inside copies, 39/40 parse moves and text prices,\n\
\x20 44 slide space MiB, 45 occurrence ring MiB, 46/47 text inheritance.\n",
    );
    let _ = f.write_all(out.as_bytes());
}

#[cfg(test)]
mod tests;
