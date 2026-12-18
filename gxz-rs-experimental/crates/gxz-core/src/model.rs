// SPDX-License-Identifier: MIT
//
// LZMA model, range coder and prices (gxz_enc.c, "LZMA model, range
// coder").

use crate::util::gxz_inline;
use core::mem::offset_of;

pub const LZMA2_UMAX: usize = 1 << 21;
pub const LZMA2_CMAX: usize = 1 << 16;
pub const CHUNK_CLIMIT: usize = LZMA2_CMAX - 128;
pub const MATCH_MAX: usize = 273;

pub type Prob = u16;
pub const PROB_INIT: u16 = 1024;
pub const PRICE_SHIFT: u32 = 6; // prices in 1/64 bit

#[repr(C)]
#[derive(Clone, Copy)]
pub struct LenModel {
    pub choice: Prob,
    pub choice2: Prob,
    pub low: [[Prob; 8]; 16],
    pub mid: [[Prob; 8]; 16],
    pub high: [Prob; 256],
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct LzmaModel {
    pub is_match: [[Prob; 16]; 12],
    pub is_rep: [Prob; 12],
    pub is_rep0: [Prob; 12],
    pub is_rep1: [Prob; 12],
    pub is_rep2: [Prob; 12],
    pub is_rep0_long: [[Prob; 16]; 12],
    pub dist_slot: [[Prob; 64]; 4],
    pub dist_special: [Prob; 128],
    pub dist_align: [Prob; 16],
    pub match_len: LenModel,
    pub rep_len: LenModel,
    pub literal: [Prob; 0x300 << 4],
}

// Offsets of the model fields in probabilities: the coder addresses the
// model as one array of prob_t (no bounds checks, as in C).
pub const IS_MATCH: usize = offset_of!(LzmaModel, is_match) / 2;
pub const IS_REP: usize = offset_of!(LzmaModel, is_rep) / 2;
pub const IS_REP0: usize = offset_of!(LzmaModel, is_rep0) / 2;
pub const IS_REP1: usize = offset_of!(LzmaModel, is_rep1) / 2;
pub const IS_REP2: usize = offset_of!(LzmaModel, is_rep2) / 2;
pub const IS_REP0_LONG: usize = offset_of!(LzmaModel, is_rep0_long) / 2;
pub const DIST_SLOT: usize = offset_of!(LzmaModel, dist_slot) / 2;
pub const DIST_SPECIAL: usize = offset_of!(LzmaModel, dist_special) / 2;
pub const DIST_ALIGN: usize = offset_of!(LzmaModel, dist_align) / 2;
pub const MATCH_LEN: usize = offset_of!(LzmaModel, match_len) / 2;
pub const REP_LEN: usize = offset_of!(LzmaModel, rep_len) / 2;
pub const LITERAL: usize = offset_of!(LzmaModel, literal) / 2;
pub const MODEL_PROBS: usize = core::mem::size_of::<LzmaModel>() / 2;
// In a len_model:
pub const L_CHOICE: usize = offset_of!(LenModel, choice) / 2;
pub const L_CHOICE2: usize = offset_of!(LenModel, choice2) / 2;
pub const L_LOW: usize = offset_of!(LenModel, low) / 2;
pub const L_MID: usize = offset_of!(LenModel, mid) / 2;
pub const L_HIGH: usize = offset_of!(LenModel, high) / 2;

const _: () = assert!(core::mem::size_of::<LzmaModel>() == 2 * (LITERAL + (0x300 << 4)));

/// The model as an array of probabilities.
#[inline(always)]
pub fn mp(m: *const LzmaModel) -> *mut Prob {
    m as *mut Prob
}

#[derive(Clone, Copy)]
#[repr(C)]
pub struct Rc {
    pub low: u64,
    pub cache_size: u64,
    pub range: u32,
    pub cache: u8,
    pub out: *mut u8,
}

const fn price_init() -> [u16; 2048 >> 4] {
    // -log2(p) in 1/64 bit units by repeated squaring (integer only).
    let mut t = [0u16; 2048 >> 4];
    let mut i: u32 = 8;
    while i < 2048 {
        let mut w = i;
        let mut bits: u32 = 0;
        let mut j = 0;
        while j < PRICE_SHIFT {
            w = w.wrapping_mul(w);
            bits <<= 1;
            while w >= (1u32 << 16) {
                w >>= 1;
                bits += 1;
            }
            j += 1;
        }
        t[(i >> 4) as usize] = ((11u32 << PRICE_SHIFT) - 15 - bits) as u16;
        i += 16;
    }
    t
}

/// price_tab (computed at compile time; price_init() in C).
pub static PRICE_TAB: [u16; 2048 >> 4] = price_init();

gxz_inline! {
pub fn price_bit(p: Prob, bit: u32) -> u32 {
    unsafe { *PRICE_TAB.get_unchecked((((p as u32) ^ (0u32.wrapping_sub(bit) & 2047)) >> 4) as usize) as u32 }
}
}

gxz_inline! {
pub fn price0(p: Prob) -> u32 {
    unsafe { *PRICE_TAB.get_unchecked((p >> 4) as usize) as u32 }
}
}

gxz_inline! {
pub fn price1(p: Prob) -> u32 {
    unsafe { *PRICE_TAB.get_unchecked(((p ^ 2047) >> 4) as usize) as u32 }
}
}

gxz_inline! {
pub fn rc_reset(rc: &mut Rc, out: *mut u8) {
    rc.low = 0;
    rc.cache_size = 1;
    rc.range = u32::MAX;
    rc.cache = 0;
    rc.out = out;
}
}

gxz_inline! {
pub unsafe fn rc_shift_low(rc: &mut Rc) {
    if (rc.low as u32) < 0xFF000000 || (rc.low >> 32) as u32 != 0 {
        let carry = (rc.low >> 32) as u8;
        let mut o = rc.out;
        let mut c = rc.cache;
        loop {
            *o = c.wrapping_add(carry);
            o = o.add(1);
            c = 0xFF;
            rc.cache_size -= 1;
            if rc.cache_size == 0 {
                break;
            }
        }
        rc.out = o;
        rc.cache = (rc.low >> 24) as u8;
    }
    rc.cache_size += 1;
    rc.low = (rc.low & 0x00FFFFFF) << 8;
}
}

gxz_inline! {
pub unsafe fn rc_bit(rc: &mut Rc, prob: *mut Prob, bit: u32) {
    // Selects instead of branches: data-dependent bits of DNA literals
    // are unpredictable. The range is the loop-carried value of every
    // coding loop; its path is shift, multiply, subtract, select.
    let p = *prob as u32;
    let range = rc.range;
    let q = range >> 11;
    let bound = q.wrapping_mul(p);
    // gxz-rs reoptimization (2026-12-16): range - bound comes from its own
    // multiply-subtract of (q, p, range) instead of a subtraction that
    // waits for `bound`. This takes one cycle off the loop-carried path of
    // the range for a data-dependent bit (shift, multiply, select instead
    // of shift, multiply, subtract, select) and for a constant 1 bit
    // (shift, multiply-subtract). The instruction is opaque to the
    // optimizer, which would merge the two multiplications again.
    // Measured on novel DNA (--fast, dustbinmid40): 6% less CPU time. One
    // multiply-add on operands selected before the multiplication
    // (base + q * pm with base = range or 0, pm = -p or p) was 3% slower
    // than this.
    #[cfg(target_arch = "aarch64")]
    let alt: u32 = {
        let a: u32;
        core::arch::asm!("msub {a:w}, {q:w}, {p:w}, {r:w}", a = lateout(reg) a, q = in(reg) q,
            p = in(reg) p, r = in(reg) range, options(pure, nomem, nostack, preserves_flags));
        a
    };
    #[cfg(not(target_arch = "aarch64"))]
    let alt: u32 = range.wrapping_sub(bound);
    let mut nr = bound;
    let mut np = p + ((2048 - p) >> 5);
    let mut add = 0u64;
    if bit != 0 {
        nr = alt;
        np = p - (p >> 5);
        add = bound as u64;
    }
    *prob = np as Prob;
    rc.low = rc.low.wrapping_add(add);
    rc.range = nr;
    if nr < (1u32 << 24) {
        rc.range = nr << 8;
        rc_shift_low(rc);
    }
}
}

gxz_inline! {
pub unsafe fn rc_direct(rc: &mut Rc, value: u32, mut nbits: u32) {
    loop {
        rc.range >>= 1;
        nbits -= 1;
        if (value >> nbits) & 1 != 0 {
            rc.low = rc.low.wrapping_add(rc.range as u64);
        }
        if rc.range < (1u32 << 24) {
            rc.range <<= 8;
            rc_shift_low(rc);
        }
        if nbits == 0 {
            break;
        }
    }
}
}

////////////////////////////////////////////////////////////////////////
// Modelling apart from range coding (gxz-rs, task B1)
//
// The coder makes binary decisions with adaptive probabilities. `Bits` is
// what a symbol coder needs from the bit level: the range coder `Rc` codes
// each decision at once; the recorder `Rw` updates the probability exactly
// as rc_bit does but appends a record of the decision to a buffer instead
// of the range arithmetic, and adds an upper bound of its coded size. A
// buffer is turned into bytes later by rc_code / rc_code_multi, which do
// the range arithmetic of rc_bit and rc_direct on the records, without the
// model.
//
// Record format (u16):
//   adaptive decision: bits 0..10 = probability of a 0 before the update
//     (31..2017, never 0), bit 15 = the bit, bits 11..14 = 0;
//   group of direct bits (rc_direct): a header with bits 0..10 = 0 and
//     bits 11..15 = the number of bits (2..26), followed by two records
//     with the low and the high 16 bits of the value.
////////////////////////////////////////////////////////////////////////

/// The bit level of a symbol coder.
pub trait Bits {
    unsafe fn bit(&mut self, prob: *mut Prob, bit: u32);
    unsafe fn direct(&mut self, value: u32, nbits: u32);
}

impl Bits for Rc {
    #[inline(always)]
    unsafe fn bit(&mut self, prob: *mut Prob, bit: u32) {
        rc_bit(self, prob, bit);
    }
    #[inline(always)]
    unsafe fn direct(&mut self, value: u32, nbits: u32) {
        rc_direct(self, value, nbits);
    }
}

/// Fixed point of the size estimate: 1/2^16 bit.
pub const COST_SHIFT: u32 = 16;

/// RC_COST[c] >= 2^16 * (log2(2048 / c) + eps) for a decision coded with
/// probability c / 2048 (1 <= c <= 2048), where eps = -log2(1 - 2^-13) is
/// the most the range coder loses to the truncation of `range >> 11` in
/// one decision (see rc_code_bound). Integer only, rounded up: log2(c) is
/// bounded from below by repeated squaring with truncation, which can only
/// lower each intermediate value and hence every bit derived from it.
const fn cost_init() -> [u32; 2049] {
    // eps * 2^32 = 756425.9...; rounded up generously.
    const EPS32: u64 = 756_500;
    let mut t = [0u32; 2049];
    let mut c: u64 = 1;
    while c <= 2048 {
        let mut e: u32 = 0;
        while (c >> (e + 1)) != 0 {
            e += 1;
        }
        // x / 2^62 = c / 2^e in [1, 2)
        let mut x: u128 = (c as u128) << (62 - e);
        let mut frac: u64 = 0;
        let mut i = 0;
        while i < 32 {
            x = (x * x) >> 62;
            frac <<= 1;
            if x >= (1u128 << 63) {
                x >>= 1;
                frac |= 1;
            }
            i += 1;
        }
        // cost * 2^32 <= (11 - e) * 2^32 - frac, plus eps
        let u: u64 = (((11 - e) as u64) << 32) - frac + EPS32;
        let s = 32 - COST_SHIFT;
        t[c as usize] = ((u + (1u64 << s) - 1) >> s) as u32;
        c += 1;
    }
    t
}

pub static RC_COST: [u32; 2049] = cost_init();

/// Cost charged for one direct bit: 1 bit plus eps (a direct bit loses at
/// most -log2(1 - 2^-24) < eps to the truncation of range >> 1).
pub const COST_DIRECT: u32 = RC_COST[1024];

/// Largest cost of one record (probability 31 / 2048 is the least that
/// the adaptation can reach: p - (p >> 5) stays >= 31 and p + ((2048 - p)
/// >> 5) stays <= 2017).
pub const COST_MAX: u32 = RC_COST[31];

const _: () = assert!(RC_COST[2048] == RC_COST[2048] && COST_DIRECT >= 1 << COST_SHIFT);

gxz_inline! {
/// Upper bound of the bytes of a chunk (after the five flushing calls of
/// rc_shift_low) whose decisions have the estimate `est`:
///
/// Let S be the number of normalizations. range starts at 2^32 - 1 and
/// ends in [2^24, 2^32); every decision multiplies it by a factor f with
/// -log2 f <= its RC_COST / 2^16 (the probability factor, and the loss of
/// the truncation, which is below 2^-13 relatively because range >= 2^24
/// before every decision); every normalization multiplies it by 256. So
/// 256^S < 2^32 / ((2^32 - 1) prod f), i.e. 8 S < est / 2^16 + 4e-10, and
/// S <= floor(est / 2^19) + 1. Each rc_shift_low call keeps
/// bytes + cache_size = 1 + calls, with cache_size >= 1, so the chunk has
/// at most S + 5 bytes.
pub fn rc_code_bound(est: u64) -> usize {
    (est >> (COST_SHIFT + 3)) as usize + 6
}
}

/// Recorder: the write position in the decision buffer and the size
/// estimate of the open chunk.
///
/// est = sum over the decisions of REC_TAB[record] = (RC_COST << 28) |
/// probability after the update: one load gives both. The low 28 bits of
/// the sum carry into the cost part at most once per 2^28 / 2017 records
/// (at most 32 units of 2^-16 bit in a chunk of REC_CAP records), which
/// only raises the estimate (rec_est takes the high part). A chunk is
/// closed below 2^35 units of cost, so est stays below 2^63.
#[derive(Clone, Copy)]
#[repr(C)]
pub struct Rw {
    pub w: *mut u16,
    pub est: u64,
    pub tab: *const u64, // REC_TAB
    pub lim: *mut u16,   // the chunk is closed when w reaches this
}

/// The estimate of a recorder in RC_COST units.
#[inline(always)]
pub fn rec_est(est: u64) -> u64 {
    est >> REC_EST_SHIFT
}

pub const REC_EST_SHIFT: u32 = 28;

/// REC_TAB[p | bit << 15] for 31 <= p <= 2017 (every probability the
/// model can hold): RC_COST of the coded value in the high 32 bits, the
/// updated probability (as rc_bit computes it) in the low 16 bits.
pub fn rec_tab() -> *const u64 {
    static TAB: std::sync::OnceLock<Box<[u64]>> = std::sync::OnceLock::new();
    TAB.get_or_init(|| {
        let mut t = vec![0u64; 1 << 16].into_boxed_slice();
        for p in 31u32..=2017 {
            for bit in 0..2u32 {
                let np = if bit != 0 { p - (p >> 5) } else { p + ((2048 - p) >> 5) };
                let c = if bit != 0 { 2048 - p } else { p };
                t[(p | (bit << 15)) as usize] = ((RC_COST[c as usize] as u64) << REC_EST_SHIFT) | np as u64;
            }
        }
        t
    }).as_ptr()
}

impl Bits for Rw {
    #[inline(always)]
    unsafe fn bit(&mut self, prob: *mut Prob, bit: u32) {
        let r = *prob as u32 | (bit << 15);
        *self.w = r as u16;
        self.w = self.w.add(1);
        let t = *self.tab.add(r as usize);
        self.est = self.est.wrapping_add(t);
        *prob = t as Prob;
    }
    #[inline(always)]
    unsafe fn direct(&mut self, value: u32, nbits: u32) {
        *self.w = (nbits << 11) as u16;
        *self.w.add(1) = value as u16;
        *self.w.add(2) = (value >> 16) as u16;
        self.w = self.w.add(3);
        self.est = self.est.wrapping_add(((nbits * COST_DIRECT) as u64) << REC_EST_SHIFT);
    }
}

// The range pass keeps, per stream, only low, range and the record
// pointer in registers; the byte output state (cache, cache_size, out) is
// touched at normalizations only and lives in memory.
#[derive(Clone, Copy)]
struct Rcold {
    csz: u64,
    out: *mut u8,
    cache: u8,
}

#[cold]
#[inline(never)]
unsafe fn rc_out_run(c: &mut Rcold, carry: u8) {
    let mut o = c.out;
    *o = c.cache.wrapping_add(carry);
    o = o.add(1);
    for _ in 1..c.csz {
        *o = 0xFFu8.wrapping_add(carry);
        o = o.add(1);
    }
    c.out = o;
}

gxz_inline! {
/// rc_shift_low on (low, c); returns the new low.
unsafe fn rc_shift_low_split(low: u64, c: &mut Rcold) -> u64 {
    if (low as u32) < 0xFF000000 || (low >> 32) as u32 != 0 {
        let carry = (low >> 32) as u8;
        if c.csz == 1 {
            *c.out = c.cache.wrapping_add(carry);
            c.out = c.out.add(1);
        } else {
            rc_out_run(c, carry);
        }
        c.cache = (low >> 24) as u8;
        c.csz = 1;
    } else {
        c.csz += 1;
    }
    (low & 0x00FFFFFF) << 8
}
}

/// A group of direct bits (header at r): rc_direct on the split state.
#[cold]
#[inline(never)]
unsafe fn rc_rec_direct(low: u64, range: u32, r: *const u16, c: &mut Rcold) -> (u64, u32) {
    let x = *r as u32;
    let v = (*r.add(1) as u32) | ((*r.add(2) as u32) << 16);
    let mut rc = Rc { low, cache_size: c.csz, range, cache: c.cache, out: c.out };
    rc_direct(&mut rc, v, x >> 11);
    c.csz = rc.cache_size;
    c.cache = rc.cache;
    c.out = rc.out;
    (rc.low, rc.range)
}

gxz_inline! {
/// (range - bound, bound) if bit 15 of x is set, else (bound, 0): the new
/// range and the addend of low (rc_bit with selects; on arm64 the selects
/// are forced, the compiler made a branch of them in the range pass).
fn rc_sel<const MSUB: bool>(x: u32, q: u32, p: u32, range: u32) -> (u32, u64) {
    let bound = q.wrapping_mul(p);
    #[cfg(target_arch = "aarch64")]
    {
        let nr: u32;
        let add: u64;
        unsafe {
            if MSUB {
                let alt: u32;
                core::arch::asm!("msub {a:w}, {q:w}, {p:w}, {r:w}", a = lateout(reg) alt, q = in(reg) q,
                    p = in(reg) p, r = in(reg) range, options(pure, nomem, nostack, preserves_flags));
                core::arch::asm!("tst {x:w}, #0x8000", "csel {nr:w}, {a:w}, {b:w}, ne",
                    "csel {add:x}, {b:x}, xzr, ne",
                    x = in(reg) x, a = in(reg) alt, b = in(reg) bound as u64,
                    nr = lateout(reg) nr, add = lateout(reg) add, options(pure, nomem, nostack));
            } else {
                core::arch::asm!("tst {x:w}, #0x8000", "sub {t:w}, {r:w}, {b:w}",
                    "csel {nr:w}, {t:w}, {b:w}, ne", "csel {add:x}, {b:x}, xzr, ne",
                    x = in(reg) x, r = in(reg) range, b = in(reg) bound as u64, t = out(reg) _,
                    nr = lateout(reg) nr, add = lateout(reg) add, options(pure, nomem, nostack));
            }
        }
        (nr, add)
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        if (x >> 15) != 0 {
            (range.wrapping_sub(bound), bound as u64)
        } else {
            (bound, 0)
        }
    }
}
}

// MSUB: range - bound by its own multiply-subtract (one cycle less on the
// chain of the range, one more multiplication: for a single stream, which
// is latency-bound), or by a subtraction (interleaved streams, which are
// bound by throughput; measured on dustbinmid40: K = 1 2.08 against 2.28
// ns per record, K = 4 equal).

/// The range arithmetic of one record (rc_bit without the model; rc_direct
/// for a group of direct bits) on the split state; advances $p.
macro_rules! rc_step {
    ($low:ident, $range:ident, $p:ident, $c:expr) => { rc_step!($low, $range, $p, $c, false) };
    ($low:ident, $range:ident, $p:ident, $c:expr, $msub:expr) => {{
        let x = *$p as u32;
        let pr = x & 0x7FF;
        if pr == 0 {
            core::hint::cold_path();
            let (l, r) = rc_rec_direct($low, $range, $p, &mut $c);
            $low = l;
            $range = r;
            $p = $p.add(3);
        } else {
            $p = $p.add(1);
            let (nr, add) = rc_sel::<{ $msub }>(x, $range >> 11, pr, $range);
            $low = $low.wrapping_add(add);
            $range = nr;
            if nr < (1u32 << 24) {
                // (about one record in 30 on DNA: keep the common path
                // free of taken branches)
                core::hint::cold_path();
                $range = nr << 8;
                $low = rc_shift_low_split($low, &mut $c);
            }
        }
    }};
}

fn rc_split(rc: &Rc) -> (u64, u32, Rcold) {
    (rc.low, rc.range, Rcold { csz: rc.cache_size, out: rc.out, cache: rc.cache })
}

fn rc_join(low: u64, range: u32, c: &Rcold) -> Rc {
    Rc { low, cache_size: c.csz, range, cache: c.cache, out: c.out }
}

/// Range code the records [r, end) into rc.
pub unsafe fn rc_code(rc: &mut Rc, r: *const u16, end: *const u16) {
    let (mut low, mut range, mut c) = rc_split(rc);
    let mut p = r;
    while p < end {
        rc_step!(low, range, p, c, true);
    }
    *rc = rc_join(low, range, &c);
}

/// Records consumed by one step at most, and steps between end checks.
const REC_ITEM_MAX: usize = 3;
const RUN_BLOCK: usize = 16;
const RUN_FAR: usize = REC_ITEM_MAX * RUN_BLOCK;

/// K independent streams, one record of each per step, until one of them
/// ends: K dependency chains of the range for the CPU to overlap. The
/// streams have their own locals (an array indexed in a loop stayed in
/// memory).
macro_rules! rc_run_body {
    ($rc:ident, $r:ident, $end:ident; $($j:literal $low:ident $range:ident $p:ident $c:ident),+) => {{
        $( let (mut $low, mut $range, mut $c) = rc_split(&$rc[$j]); let mut $p = $r[$j]; )+
        'outer: loop {
            if true $( && ($end[$j] as usize).wrapping_sub($p as usize) >= 2 * RUN_FAR && $p < $end[$j] )+ {
                for _ in 0..RUN_BLOCK {
                    $( rc_step!($low, $range, $p, $c); )+
                }
                continue;
            }
            loop {
                if false $( || $p >= $end[$j] )+ {
                    break 'outer;
                }
                $( rc_step!($low, $range, $p, $c); )+
            }
        }
        $( $rc[$j] = rc_join($low, $range, &$c); $r[$j] = $p; )+
    }};
}

#[inline(never)]
unsafe fn rc_run2(rc: &mut [Rc; 2], r: &mut [*const u16; 2], end: &[*const u16; 2]) {
    rc_run_body!(rc, r, end; 0 l0 g0 p0 c0, 1 l1 g1 p1 c1)
}
#[inline(never)]
unsafe fn rc_run3(rc: &mut [Rc; 3], r: &mut [*const u16; 3], end: &[*const u16; 3]) {
    rc_run_body!(rc, r, end; 0 l0 g0 p0 c0, 1 l1 g1 p1 c1, 2 l2 g2 p2 c2)
}
#[inline(never)]
unsafe fn rc_run4(rc: &mut [Rc; 4], r: &mut [*const u16; 4], end: &[*const u16; 4]) {
    rc_run_body!(rc, r, end; 0 l0 g0 p0 c0, 1 l1 g1 p1 c1, 2 l2 g2 p2 c2, 3 l3 g3 p3 c3)
}

pub const RC_STREAMS_MAX: usize = 4;

/// Range code n <= 4 independent record buffers [r[j], end[j]) into the
/// coders rc[j], interleaved: all streams together until one ends, then
/// the rest, and so on.
pub unsafe fn rc_code_multi(rc: &mut [Rc], r: &mut [*const u16], end: &[*const u16]) {
    let n = rc.len();
    loop {
        let mut act = [0usize; RC_STREAMS_MAX];
        let mut na = 0;
        for j in 0..n {
            if r[j] < end[j] {
                act[na] = j;
                na += 1;
            }
        }
        macro_rules! run {
            ($k:literal, $f:ident) => {{
                let mut s: [Rc; $k] = core::array::from_fn(|i| rc[act[i]]);
                let mut p: [*const u16; $k] = core::array::from_fn(|i| r[act[i]]);
                let q: [*const u16; $k] = core::array::from_fn(|i| end[act[i]]);
                $f(&mut s, &mut p, &q);
                for i in 0..$k {
                    rc[act[i]] = s[i];
                    r[act[i]] = p[i];
                }
            }};
        }
        match na {
            0 => return,
            1 => {
                let j = act[0];
                rc_code(&mut rc[j], r[j], end[j]);
                r[j] = end[j];
            }
            2 => run!(2, rc_run2),
            3 => run!(3, rc_run3),
            _ => run!(4, rc_run4),
        }
    }
}

gxz_inline! {
pub unsafe fn rc_bittree<B: Bits>(rc: &mut B, probs: *mut Prob, mut nbits: u32, sym: u32) {
    let mut m: u32 = 1;
    loop {
        nbits -= 1;
        let bit = (sym >> nbits) & 1;
        rc.bit(probs.add(m as usize), bit);
        m = (m << 1) | bit;
        if nbits == 0 {
            break;
        }
    }
}
}

gxz_inline! {
pub unsafe fn rc_bittree_rev<B: Bits>(rc: &mut B, probs: *mut Prob, mut nbits: u32, mut sym: u32) {
    let mut m: u32 = 1;
    loop {
        let bit = sym & 1;
        sym >>= 1;
        rc.bit(probs.add(m as usize), bit);
        m = (m << 1) | bit;
        nbits -= 1;
        if nbits == 0 {
            break;
        }
    }
}
}

gxz_inline! {
pub unsafe fn price_bittree(probs: *const Prob, nbits: u32, mut sym: u32) -> u32 {
    let mut price = 0u32;
    sym |= 1u32 << nbits;
    loop {
        let bit = sym & 1;
        sym >>= 1;
        price += price_bit(*probs.add(sym as usize), bit);
        if sym == 1 {
            break;
        }
    }
    price
}
}

gxz_inline! {
pub unsafe fn price_bittree_rev(probs: *const Prob, mut nbits: u32, mut sym: u32) -> u32 {
    let mut price = 0u32;
    let mut m: u32 = 1;
    loop {
        let bit = sym & 1;
        sym >>= 1;
        price += price_bit(*probs.add(m as usize), bit);
        m = (m << 1) | bit;
        nbits -= 1;
        if nbits == 0 {
            break;
        }
    }
    price
}
}

gxz_inline! {
/// price_len: lm points to a len_model inside a model.
pub unsafe fn price_len(lm: *const Prob, ps: u32, len: u32) -> u32 {
    let len = len - 2;
    if len < 8 {
        return price0(*lm.add(L_CHOICE))
            + price_bittree(lm.add(L_LOW + 8 * ps as usize), 3, len);
    }
    if len < 16 {
        return price1(*lm.add(L_CHOICE)) + price0(*lm.add(L_CHOICE2))
            + price_bittree(lm.add(L_MID + 8 * ps as usize), 3, len - 8);
    }
    price1(*lm.add(L_CHOICE)) + price1(*lm.add(L_CHOICE2))
        + price_bittree(lm.add(L_HIGH), 8, len - 16)
}
}

/// price_len(lm, ps, l) for every l in [2, upto) into out[l] (upto <= 274),
/// and price_bittree(probs, 6, k) for every k into out[k].
///
/// gxz-rs reoptimization (2026-12-16): the optimal parse tabulates these
/// prices for every block. The symbols of a bit tree share the prices of
/// their common prefixes, so a table is filled level by level (two
/// lookups per inner node) instead of symbol by symbol (one lookup per
/// bit of every symbol). The sums are the same integers.
pub unsafe fn price_len_fill(lm: *const Prob, ps: u32, out: *mut u32, upto: u32) {
    let c0 = price0(*lm.add(L_CHOICE));
    let c1 = price1(*lm.add(L_CHOICE));
    let c10 = c1 + price0(*lm.add(L_CHOICE2));
    let c11 = c1 + price1(*lm.add(L_CHOICE2));
    let mut acc = [0u32; 512];
    for (tree, base, first) in [(L_LOW + 8 * ps as usize, c0, 2u32), (L_MID + 8 * ps as usize, c10, 10u32)] {
        if first >= upto {
            break;
        }
        let t = lm.add(tree);
        acc[1] = base;
        for m in 1..8usize {
            let p = *t.add(m);
            acc[2 * m] = acc[m] + price0(p);
            acc[2 * m + 1] = acc[m] + price1(p);
        }
        let n = if upto - first < 8 { (upto - first) as usize } else { 8 };
        for k in 0..n {
            *out.add(first as usize + k) = acc[8 + k];
        }
    }
    if upto > 18 {
        let nsym = (upto - 18) as usize; // symbols [0, nsym) of the 8-bit tree
        let t = lm.add(L_HIGH);
        acc[1] = c11;
        for level in 0..8usize {
            let cnt = ((nsym - 1) >> (8 - level)) + 1;
            let m0 = 1usize << level;
            for m in m0..m0 + cnt {
                let p = *t.add(m);
                acc[2 * m] = acc[m] + price0(p);
                acc[2 * m + 1] = acc[m] + price1(p);
            }
        }
        for k in 0..nsym {
            *out.add(18 + k) = acc[256 + k];
        }
    }
}

/// price_bittree(probs, 6, k) for k in [0, 64) into out[k] (see
/// price_len_fill).
pub unsafe fn price_bittree6_fill(probs: *const Prob, out: *mut u32) {
    let mut acc = [0u32; 128];
    for m in 1..64usize {
        let p = *probs.add(m);
        acc[2 * m] = acc[m] + price0(p);
        acc[2 * m + 1] = acc[m] + price1(p);
    }
    for k in 0..64usize {
        *out.add(k) = acc[64 + k];
    }
}

gxz_inline! {
pub unsafe fn enc_len<B: Bits>(rc: &mut B, lm: *mut Prob, ps: u32, len: u32) {
    let len = len - 2;
    if len < 8 {
        rc.bit(lm.add(L_CHOICE), 0);
        rc_bittree(rc, lm.add(L_LOW + 8 * ps as usize), 3, len);
    } else if len < 16 {
        rc.bit(lm.add(L_CHOICE), 1);
        rc.bit(lm.add(L_CHOICE2), 0);
        rc_bittree(rc, lm.add(L_MID + 8 * ps as usize), 3, len - 8);
    } else {
        rc.bit(lm.add(L_CHOICE), 1);
        rc.bit(lm.add(L_CHOICE2), 1);
        rc_bittree(rc, lm.add(L_HIGH), 8, len - 16);
    }
}
}

gxz_inline! {
pub fn dist_slot_of(d0: u32) -> u32 {
    if d0 < 4 {
        return d0;
    }
    let n = 31 - crate::util::clz32(d0);
    (n << 1) | ((d0 >> (n - 1)) & 1)
}
}

gxz_inline! {
pub unsafe fn price_dist(m: *const Prob, dist: u32, len: u32) -> u32 {
    let d0 = dist.wrapping_sub(1);
    let slot = dist_slot_of(d0);
    let ls = if len < 6 { len - 2 } else { 3 };
    let mut price = price_bittree(m.add(DIST_SLOT + 64 * ls as usize), 6, slot);
    if slot >= 4 {
        let footer = (slot >> 1) - 1;
        let dbase = (2 | (slot & 1)) << footer;
        let red = d0 - dbase;
        if slot < 14 {
            price += price_bittree_rev(
                m.add(DIST_SPECIAL + dbase as usize - slot as usize - 1), footer, red);
        } else {
            price += (footer - 4) << PRICE_SHIFT;
            price += price_bittree_rev(m.add(DIST_ALIGN), 4, red & 15);
        }
    }
    price
}
}

// LZMA states
#[inline(always)]
pub fn st_is_lit(s: u32) -> bool {
    s < 7
}
gxz_inline! {
pub fn st_lit(s: u32) -> u32 {
    if s <= 3 { 0 } else if s <= 9 { s - 3 } else { s - 6 }
}
}
#[inline(always)]
pub fn st_match(s: u32) -> u32 {
    if s < 7 { 7 } else { 10 }
}
#[inline(always)]
pub fn st_longrep(s: u32) -> u32 {
    if s < 7 { 8 } else { 11 }
}
#[inline(always)]
pub fn st_shortrep(s: u32) -> u32 {
    if s < 7 { 9 } else { 11 }
}
