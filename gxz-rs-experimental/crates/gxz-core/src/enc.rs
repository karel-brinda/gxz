// SPDX-License-Identifier: MIT
//
// Output and LZMA2 chunk framing; LZMA symbol encoding (gxz_enc.c).
//
// The coder functions take the engine as `&Genc` (parameters and the
// window, read only) and the encoder as `&mut Lzenc`; the main encoder
// lives inside the engine (z0), whose bytes the `&Genc` view never reads.

use crate::model::*;
use crate::types::*;
use crate::util::*;

pub unsafe fn out_reserve(z: &mut Lzenc, n: usize) {
    if z.ocap - z.olen >= n {
        return;
    }
    let ncap = z.ocap * 2 + n;
    z.obuf = crealloc(z.obuf, ncap);
    if z.obuf.is_null() {
        oom_plain();
    }
    z.ocap = ncap;
}

/// out_flush: write the main encoder's buffer.
pub unsafe fn out_flush(e: *mut Genc) -> i32 {
    let z = &mut (*e).z0;
    if z.olen > 0 {
        let out = &mut *(*e).out;
        if out.write_all(core::slice::from_raw_parts(z.obuf, z.olen)).is_err() {
            return -1;
        }
        (*e).emitted += z.olen as u64;
        z.olen = 0;
    }
    0
}

////////////////////////////////////////////////////////////////////////
// Token hash (GXZ_TOKEN_HASH=1, development)
////////////////////////////////////////////////////////////////////////

const TH_R: u64 = 0x9E37_79B9_7F4A_7C15;

fn th_mix(mut x: u64) -> u64 {
    // splitmix64 finalizer
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Append one symbol to a hash: h = h * R + mix(v), and pw = R^(symbols).
/// The hash of a concatenation is h(A) * pw(B) + h(B), so hashes of
/// slices coded apart are merged in stream order (th_merge).
#[cold]
#[inline(never)]
pub fn th_push(h: &mut u64, pw: &mut u64, v: u64, n: usize) {
    let m = th_mix(v);
    for _ in 0..n {
        *h = h.wrapping_mul(TH_R).wrapping_add(m);
        *pw = pw.wrapping_mul(TH_R);
    }
}

pub const TH_LIT: u64 = 1;
const TH_KIND: u32 = 58;

/// Symbol value: kind, length and distance.
pub fn th_val(kind: u64, len: usize, dist: u32) -> u64 {
    (kind << TH_KIND) ^ ((len as u64) << 32) ^ dist as u64
}

pub fn th_reset(z: &mut Lzenc) {
    z.th_tok = 0;
    z.th_tpow = 1;
    z.th_sym = 0;
    z.th_spow = 1;
}

/// z = z followed by s.
pub fn th_merge(z: &mut Lzenc, s: &Lzenc) {
    z.th_tok = z.th_tok.wrapping_mul(s.th_tpow).wrapping_add(s.th_tok);
    z.th_tpow = z.th_tpow.wrapping_mul(s.th_tpow);
    z.th_sym = z.th_sym.wrapping_mul(s.th_spow).wrapping_add(s.th_sym);
    z.th_spow = z.th_spow.wrapping_mul(s.th_spow);
}

/// Hash of the LZMA symbol enc_match is about to code.
#[cold]
#[inline(never)]
unsafe fn th_sym_match(z: &mut Lzenc, dist: u32, len: u32) {
    let kind = if dist == z.reps[0] {
        if len == 1 { 8 } else { 3 }
    } else if dist == z.reps[1] {
        4
    } else if dist == z.reps[2] {
        5
    } else if dist == z.reps[3] {
        6
    } else {
        7
    };
    th_push(&mut z.th_sym, &mut z.th_spow, th_val(kind, len as usize, dist), 1);
}

pub unsafe fn model_reset(e: &Genc, z: &mut Lzenc) {
    let p = mp(&z.m);
    let n = (core::mem::size_of::<LzmaModel>() - core::mem::size_of_val(&z.m.literal)) / 2
        + (0x300usize << (e.lc + e.lp));
    for i in 0..n {
        *p.add(i) = PROB_INIT;
    }
    z.state = 0;
    z.reps = [1, 1, 1, 1];
}

gxz_inline! {
pub fn chunk_csize(z: &Lzenc) -> usize {
    (z.rc.out as usize - z.cbuf as usize) + z.rc.cache_size as usize + 4
}
}

pub unsafe fn chunk_begin(e: &Genc, z: &mut Lzenc, off: usize) {
    rc_reset(&mut z.rc, z.cbuf);
    z.chunk_off = off;
    z.chunk_open = true;
    if z.need_state_reset {
        model_reset(e, z);
    }
}

pub unsafe fn chunk_end(e: &Genc, z: &mut Lzenc, off: usize) {
    if !z.chunk_open {
        return;
    }
    z.chunk_open = false;
    let usize_ = off - z.chunk_off;
    if usize_ == 0 {
        return;
    }

    for _ in 0..5 {
        rc_shift_low(&mut z.rc);
    }
    let csize = z.rc.out as usize - z.cbuf as usize;
    if csize > LZMA2_CMAX || usize_ > LZMA2_UMAX {
        gxz_api::die!("internal error: LZMA2 chunk overflow ({}, {})", csize, usize_);
    }
    let mut mode = 0u32;
    if z.first_chunk {
        mode = 3;
    } else if z.need_state_reset {
        mode = 1;
    }
    chunk_emit(z, mode, chunk_props(e), usize_, z.cbuf, csize);
    z.first_chunk = false;
    z.need_state_reset = false;
    (*z.st).chunks += 1;
}

/// The properties byte of an LZMA2 chunk header.
pub fn chunk_props(e: &Genc) -> u8 {
    ((e.pb * 5 + e.lp) * 9 + e.lc) as u8
}

/// Append one LZMA chunk (header and csize bytes at src) to the output
/// buffer. mode: 3 = dictionary reset and properties (first chunk only),
/// 1 = state reset, 0 = neither.
unsafe fn chunk_emit(z: &mut Lzenc, mode: u32, props: u8, usize_: usize, src: *const u8, csize: usize) {
    out_reserve(z, csize + 8);
    let h = z.obuf.add(z.olen);
    let mut n = 0usize;
    *h.add(n) = (0x80 | (mode << 5) | ((usize_ - 1) >> 16) as u32) as u8;
    n += 1;
    *h.add(n) = ((usize_ - 1) >> 8) as u8;
    n += 1;
    *h.add(n) = (usize_ - 1) as u8;
    n += 1;
    *h.add(n) = ((csize - 1) >> 8) as u8;
    n += 1;
    *h.add(n) = (csize - 1) as u8;
    n += 1;
    if mode >= 2 {
        *h.add(n) = props;
        n += 1;
    }
    core::ptr::copy_nonoverlapping(src, h.add(n), csize);
    z.olen += n + csize;
    z.csize += (n + csize) as u64;
}

#[cold]
#[inline(never)]
unsafe fn chunk_room_slow(e: &Genc, z: &mut Lzenc, off: usize, open: bool) -> usize {
    if open {
        chunk_end(e, z, off);
    }
    chunk_begin(e, z, off);
    LZMA2_UMAX
}

gxz_inline! {
/// Make sure the open chunk can take one more symbol; returns the
/// uncompressed room left in the chunk.
pub unsafe fn chunk_room(e: &Genc, z: &mut Lzenc, off: usize) -> usize {
    if !z.chunk_open {
        return chunk_room_slow(e, z, off, false);
    }
    let used = off - z.chunk_off;
    if used >= LZMA2_UMAX - 1 || chunk_csize(z) >= CHUNK_CLIMIT {
        return chunk_room_slow(e, z, off, true);
    }
    LZMA2_UMAX - used
}
}

////////////////////////////////////////////////////////////////////////
// Chunks planned by estimate, range coded K at a time (gxz-rs, task B1)
//
// With a recorder (z.rx set) the symbol coders run the model only: every
// binary decision becomes a record in the buffer of the open chunk (see
// Rw in model.rs) and adds an upper bound of its coded size to z.rw.est.
// A chunk is closed by that bound instead of the coder's real output, so
// the model pass never needs the range coder. Closed chunks wait until K
// of them are there (or the stream needs its bytes) and are then range
// coded together by rc_code_multi: K independent dependency chains.
//
// What a chunk may contain is decided exactly as by chunk_room: the
// uncompressed room (2 MiB) splits matches at the same offsets relative to
// the chunk start, and a chunk is otherwise closed only between symbols.
// No chunk is stored uncompressed, as in the serial coder, which never
// writes control 1 or 2: a chunk is closed by its (estimated) compressed
// size, so incompressible data only costs the LZMA overhead of about 1%;
// and an uncompressed chunk would need a state reset after it, because
// the model pass has already adapted to its symbols.
//
// tune 27 (development switch), value & 7: 0 = serial coder (default);
// 1 = recorder with the serial chunk boundaries (the records are range
// coded at every chunk_room check and the boundary is taken from the real
// size: must give the serial coder's bytes exactly; tests the record
// format); 2..5 = chunks planned by estimate, K = 1..4 chunks range coded
// together. Value & 8 (nosplit, any coder): a match piece that does not
// fit into the uncompressed room of the chunk starts a new chunk instead
// of being split at the 2 MiB limit. Without it the pieces of a long match
// depend on where the chunk began, which depends on the coder's boundaries
// (real or estimated size); the model sees the pieces, and the parse reads
// the model, so planned boundaries could change the parse. With it the
// coded symbols are a function of the parser's symbols alone.
////////////////////////////////////////////////////////////////////////

/// Records of one chunk buffer before the chunk is closed.
pub const REC_CAP: usize = 1 << 22;
/// Records one step of the symbol coders adds between two chunk_room
/// checks, at most: a batch of 32 literals of 9 decisions (enc_lit_run);
/// a group of REP_BATCH rep0 matches has 8 x 14, a match at most 25 (of
/// which 3 for up to 26 direct bits).
const STEP_RECS: usize = 32 * 9;
/// Largest estimate of one step: 288 decisions at the largest cost per
/// decision dominate every match (a match: at most 22 adaptive decisions
/// plus 26 direct bits of about 1 bit each).
const STEP_EST: u64 = STEP_RECS as u64 * COST_MAX as u64;
const STEP_BYTES: usize = (STEP_EST >> (COST_SHIFT + 3)) as usize + 1;
/// A chunk stays open while est < EST_LIM: then (est >> 19) <= CMAX -
/// STEP_BYTES - 6 before a step and (est >> 19) <= CMAX - 6 after it, so
/// rc_code_bound(est) <= CMAX for every closed chunk.
pub const EST_LIM: u64 = ((LZMA2_CMAX - STEP_BYTES - 5) as u64) << (COST_SHIFT + 3);
const REC_BUF: usize = REC_CAP + STEP_RECS + 64;
/// Output buffer of one chunk: at most one byte per normalization (every
/// decision normalizes at most once, a direct bit too) plus the flush; so
/// even a wrong estimate cannot write past it before the size check.
const OUT_BUF: usize = REC_BUF * 9 + 64;

#[derive(Clone, Copy, Default)]
struct Pend {
    b: usize,      // its record buffer
    n: usize,      // records
    usize_: usize, // uncompressed bytes
    mode: u32,     // control: 3, 1 or 0 (see chunk_emit)
    est: u64,
}

pub struct Rx {
    pub exact: bool,
    pub k: usize, // chunks range coded together
    props: u8,
    bufs: [*mut u16; RC_STREAMS_MAX],
    outs: [*mut u8; RC_STREAMS_MAX],
    pend: [Pend; RC_STREAMS_MAX],
    npend: usize,
    cur: usize, // buffer of the open chunk
    pub est_sum: u64,  // statistics: sum of rc_code_bound - 6 of the coded chunks
    pub real_sum: u64, // ... and of their real sizes
    pub worst: i64,    // largest real - (rc_code_bound - 6)
    pub recs: u64,     // records range coded
    pub t_range: f64,  // seconds in the range pass
}

/// Recorder for an encoder (tune 27 = mode, see above).
pub unsafe fn rx_new(e: &Genc, mode: u32) -> *mut Rx {
    let mode = mode & 7;
    let k = if mode <= 1 { 1 } else { (mode - 1) as usize };
    if k > RC_STREAMS_MAX {
        gxz_api::die!("invalid tuning parameters");
    }
    let mut rx = Box::new(Rx {
        exact: mode == 1,
        k,
        props: chunk_props(e),
        bufs: [core::ptr::null_mut(); RC_STREAMS_MAX],
        outs: [core::ptr::null_mut(); RC_STREAMS_MAX],
        pend: [Pend::default(); RC_STREAMS_MAX],
        npend: 0,
        cur: 0,
        est_sum: 0,
        real_sum: 0,
        worst: i64::MIN,
        recs: 0,
        t_range: 0.0,
    });
    for j in 0..k {
        rx.bufs[j] = xmalloc(REC_BUF * 2);
        if !rx.exact {
            rx.outs[j] = xmalloc(OUT_BUF);
        }
    }
    Box::into_raw(rx)
}

pub unsafe fn rx_free(rx: *mut Rx) {
    if rx.is_null() {
        return;
    }
    let b = Box::from_raw(rx);
    for j in 0..b.k {
        xfree(b.bufs[j]);
        xfree(b.outs[j]);
    }
}

/// Start the recorder of an encoder (before its first symbol).
pub unsafe fn rx_attach(z: &mut Lzenc, rx: *mut Rx) {
    z.rx = rx;
    z.rw.w = (*rx).bufs[0];
    z.rw.est = 0;
    z.rw.tab = rec_tab();
    z.rw.lim = (*rx).bufs[0].add(REC_CAP);
}

/// tune 27 = 1: range code the records since the last check with the
/// encoder's own coder.
unsafe fn rx_catch_up(z: &mut Lzenc) {
    let b = (*z.rx).bufs[0];
    rc_code(&mut z.rc, b, z.rw.w);
    z.rw.w = b;
}

unsafe fn rec_begin(e: &Genc, z: &mut Lzenc, off: usize) {
    let rx = &mut *z.rx;
    // A buffer that no waiting chunk holds (npend < k here: a chunk is
    // range coded when k of them wait). genc_emitted can flush the
    // waiting chunks while a chunk is open, so the buffers of the
    // waiting chunks are not always the first npend.
    let mut b = 0;
    while (0..rx.npend).any(|i| rx.pend[i].b == b) {
        b += 1;
    }
    rx.cur = b;
    z.rw.w = rx.bufs[rx.cur];
    z.rw.lim = z.rw.w.add(REC_CAP);
    z.rw.est = 0;
    z.chunk_off = off;
    z.chunk_open = true;
    if z.need_state_reset {
        model_reset(e, z);
    }
}

/// Close the open chunk (as chunk_end); it waits for its range coding.
unsafe fn rec_end(z: &mut Lzenc, off: usize) {
    if !z.chunk_open {
        return;
    }
    z.chunk_open = false;
    let usize_ = off - z.chunk_off;
    if usize_ == 0 {
        return;
    }
    if usize_ > LZMA2_UMAX {
        gxz_api::die!("internal error: LZMA2 chunk overflow (-, {})", usize_);
    }
    let rx = &mut *z.rx;
    let mut mode = 0u32;
    if z.first_chunk {
        mode = 3;
    } else if z.need_state_reset {
        mode = 1;
    }
    rx.pend[rx.npend] = Pend {
        b: rx.cur,
        n: z.rw.w.offset_from(rx.bufs[rx.cur]) as usize,
        usize_,
        mode,
        est: rec_est(z.rw.est),
    };
    rx.npend += 1;
    z.first_chunk = false;
    z.need_state_reset = false;
    (*z.st).chunks += 1;
    if rx.npend == rx.k {
        rx_flush(z);
    }
}

/// Range code the closed chunks that wait and append them to the output.
pub unsafe fn rx_flush(z: &mut Lzenc) {
    let rx = &mut *z.rx;
    let n = rx.npend;
    if n == 0 || rx.exact {
        return;
    }
    let mut rcs = [Rc { low: 0, cache_size: 0, range: 0, cache: 0, out: core::ptr::null_mut() }; RC_STREAMS_MAX];
    let mut r = [core::ptr::null::<u16>(); RC_STREAMS_MAX];
    let mut end = [core::ptr::null::<u16>(); RC_STREAMS_MAX];
    for i in 0..n {
        rc_reset(&mut rcs[i], rx.outs[i]);
        r[i] = rx.bufs[rx.pend[i].b];
        end[i] = r[i].add(rx.pend[i].n);
        rx.recs += rx.pend[i].n as u64;
    }
    let t0 = now_sec();
    rc_code_multi(&mut rcs[..n], &mut r[..n], &end[..n]);
    rx.t_range += now_sec() - t0;
    for i in 0..n {
        for _ in 0..5 {
            rc_shift_low(&mut rcs[i]);
        }
        let pd = rx.pend[i];
        let csize = rcs[i].out as usize - rx.outs[i] as usize;
        let bound = rc_code_bound(pd.est);
        // Run-time check of the planning: the size bound (and with it
        // the LZMA2 limit, see EST_LIM) must hold for every chunk.
        if csize > bound || csize > LZMA2_CMAX {
            gxz_api::die!("internal error: LZMA2 chunk overflow ({} > {} estimated, {})",
                csize, bound, pd.usize_);
        }
        rx.est_sum += (bound - 6) as u64;
        rx.real_sum += csize as u64;
        let d = csize as i64 - (bound - 6) as i64;
        if d > rx.worst {
            rx.worst = d;
        }
        chunk_emit(z, pd.mode, rx.props, pd.usize_, rx.outs[i], csize);
    }
    rx.npend = 0;
}

gxz_inline! {
/// chunk_room with a recorder.
unsafe fn rec_room(e: &Genc, z: &mut Lzenc, off: usize) -> usize {
    if (*z.rx).exact {
        rx_catch_up(z);
        return chunk_room(e, z, off);
    }
    if !z.chunk_open {
        return rec_room_slow(e, z, off);
    }
    let used = off - z.chunk_off;
    if used >= LZMA2_UMAX - 1 || z.rw.est >= EST_LIM << REC_EST_SHIFT || z.rw.w >= z.rw.lim {
        return rec_room_slow(e, z, off);
    }
    LZMA2_UMAX - used
}
}

#[cold]
#[inline(never)]
unsafe fn rec_room_slow(e: &Genc, z: &mut Lzenc, off: usize) -> usize {
    rec_end(z, off);
    rec_begin(e, z, off);
    LZMA2_UMAX
}

/// Close the open chunk and write every chunk out (before the output is
/// needed: per-slice coded waves, the end of the stream).
pub unsafe fn chunk_close(e: &Genc, z: &mut Lzenc, off: usize) {
    if z.rx.is_null() {
        chunk_end(e, z, off);
    } else if (*z.rx).exact {
        rx_catch_up(z);
        chunk_end(e, z, off);
    } else {
        rec_end(z, off);
        rx_flush(z);
    }
}

/// Compressed bytes of the encoder so far, as the wave statistics count
/// them: the chunks written (csize) and, with planned chunks, the
/// estimates of the chunks waiting for range coding (as if written).
pub unsafe fn chunk_coded(z: &Lzenc) -> u64 {
    let mut b = z.csize;
    if !z.rx.is_null() && !(*z.rx).exact {
        let rx = &*z.rx;
        for i in 0..rx.npend {
            b += rx.pend[i].est >> (COST_SHIFT + 3);
        }
    }
    b
}

/// Compressed bytes of the open chunk: the coder's output so far; with
/// planned chunks its estimate.
pub unsafe fn chunk_open_bytes(z: &mut Lzenc) -> u64 {
    if !z.chunk_open {
        return 0;
    }
    if !z.rx.is_null() {
        if !(*z.rx).exact {
            return rec_est(z.rw.est) >> (COST_SHIFT + 3);
        }
        rx_catch_up(z);
    }
    (z.rc.out as usize - z.cbuf as usize) as u64
}

/// What the symbol coders need from an encoder besides the bit level: the
/// coder state (copied to locals for a symbol) and the chunk framing.
pub trait Sink: Bits + Copy {
    unsafe fn get(z: &Lzenc) -> Self;
    unsafe fn put(self, z: &mut Lzenc);
    /// chunk_room
    unsafe fn room(e: &Genc, z: &mut Lzenc, off: usize) -> usize;
    /// chunk_end and chunk_begin at off
    unsafe fn restart(e: &Genc, z: &mut Lzenc, off: usize);
}

impl Sink for Rc {
    #[inline(always)]
    unsafe fn get(z: &Lzenc) -> Self {
        z.rc
    }
    #[inline(always)]
    unsafe fn put(self, z: &mut Lzenc) {
        z.rc = self;
    }
    #[inline(always)]
    unsafe fn room(e: &Genc, z: &mut Lzenc, off: usize) -> usize {
        chunk_room(e, z, off)
    }
    #[inline(always)]
    unsafe fn restart(e: &Genc, z: &mut Lzenc, off: usize) {
        chunk_end(e, z, off);
        chunk_begin(e, z, off);
    }
}

impl Sink for Rw {
    #[inline(always)]
    unsafe fn get(z: &Lzenc) -> Self {
        z.rw
    }
    #[inline(always)]
    unsafe fn put(self, z: &mut Lzenc) {
        z.rw = self;
    }
    #[inline(always)]
    unsafe fn room(e: &Genc, z: &mut Lzenc, off: usize) -> usize {
        rec_room(e, z, off)
    }
    #[inline(always)]
    unsafe fn restart(e: &Genc, z: &mut Lzenc, off: usize) {
        if (*z.rx).exact {
            rx_catch_up(z);
            chunk_end(e, z, off);
            chunk_begin(e, z, off);
        } else {
            rec_end(z, off);
            rec_begin(e, z, off);
        }
    }
}

////////////////////////////////////////////////////////////////////////
// LZMA symbol encoding
////////////////////////////////////////////////////////////////////////

gxz_inline! {
pub unsafe fn lit_ctx(e: &Genc, off: usize) -> usize {
    let prev: u32 = if off > 0 { *e.buf.add(off - 1) as u32 } else { 0 };
    let pos = (off as u64).wrapping_add(e.base) as u32;
    ((((pos & e.lp_mask) << e.lc) | (prev >> (8 - e.lc))) as usize) * 0x300
}
}

gxz_inline! {
pub unsafe fn enc_literal<C: Sink>(e: &Genc, z: &mut Lzenc, off: usize) {
    let ps = (off as u64).wrapping_add(e.base) as u32 & e.pb_mask;
    // The coder state is copied to locals for the symbol, so that it
    // stays in registers between the binary decisions.
    let mut lrc = C::get(z);
    let rc = &mut lrc;
    let m = mp(&z.m);
    rc.bit(m.add(IS_MATCH + 16 * z.state as usize + ps as usize), 0);
    let probs = m.add(LITERAL + lit_ctx(e, off));
    let mut sym = *e.buf.add(off) as u32;

    if st_is_lit(z.state) {
        rc_bittree(rc, probs, 8, sym);
    } else {
        let mut mb = *e.buf.add(off - z.reps[0] as usize) as u32;
        let mut offset: u32 = 0x100;
        sym |= 0x100;
        loop {
            mb <<= 1;
            let match_bit = mb & offset;
            let idx = offset + match_bit + (sym >> 8);
            let bit = (sym >> 7) & 1;
            rc.bit(probs.add(idx as usize), bit);
            sym <<= 1;
            offset &= !(mb ^ sym);
            if sym >= (1u32 << 16) {
                break;
            }
        }
    }
    lrc.put(z);
    z.state = st_lit(z.state);
}
}

gxz_inline! {
pub unsafe fn price_literal(e: &Genc, m: *const Prob, off: usize, state: u32, rep0: u32) -> u32 {
    let ps = (off as u64).wrapping_add(e.base) as u32 & e.pb_mask;
    let mut price = price0(*m.add(IS_MATCH + 16 * state as usize + ps as usize));
    let probs = m.add(LITERAL + lit_ctx(e, off));
    let mut sym = *e.buf.add(off) as u32;

    if st_is_lit(state) {
        price += price_bittree(probs, 8, sym);
    } else {
        let mut mb = *e.buf.add(off - rep0 as usize) as u32;
        let mut offset: u32 = 0x100;
        sym |= 0x100;
        loop {
            mb <<= 1;
            let match_bit = mb & offset;
            let idx = offset + match_bit + (sym >> 8);
            let bit = (sym >> 7) & 1;
            price += price_bit(*probs.add(idx as usize), bit);
            sym <<= 1;
            offset &= !(mb ^ sym);
            if sym >= (1u32 << 16) {
                break;
            }
        }
    }
    price
}
}

gxz_inline! {
/// Encode a match of len bytes (2..273, or 1 for a short rep0) at
/// 1-based distance dist. Rep distances are detected here.
pub unsafe fn enc_match<C: Sink>(e: &Genc, z: &mut Lzenc, off: usize, dist: u32, len: u32) {
    if z.th_on {
        th_sym_match(z, dist, len);
    }
    let ps = ((off as u64).wrapping_add(e.base) as u32 & e.pb_mask) as usize;
    // Coder state in locals (registers) for the whole symbol.
    let mut lrc = C::get(z);
    let rc = &mut lrc;
    let st = z.state as usize;
    let m = mp(&z.m);
    rc.bit(m.add(IS_MATCH + 16 * st + ps), 1);

    if dist == z.reps[0] {
        rc.bit(m.add(IS_REP + st), 1);
        rc.bit(m.add(IS_REP0 + st), 0);
        rc.bit(m.add(IS_REP0_LONG + 16 * st + ps), (len != 1) as u32);
        if len == 1 {
            z.state = st_shortrep(st as u32);
            lrc.put(z);
            return;
        }
        enc_len(rc, m.add(REP_LEN), ps as u32, len);
        z.state = st_longrep(st as u32);
        (*z.st).reps += 1;
        lrc.put(z);
        return;
    }

    if dist == z.reps[1] {
        rc.bit(m.add(IS_REP + st), 1);
        rc.bit(m.add(IS_REP0 + st), 1);
        rc.bit(m.add(IS_REP1 + st), 0);
        z.reps[1] = z.reps[0];
    } else if dist == z.reps[2] {
        rc.bit(m.add(IS_REP + st), 1);
        rc.bit(m.add(IS_REP0 + st), 1);
        rc.bit(m.add(IS_REP1 + st), 1);
        rc.bit(m.add(IS_REP2 + st), 0);
        z.reps[2] = z.reps[1];
        z.reps[1] = z.reps[0];
    } else if dist == z.reps[3] {
        rc.bit(m.add(IS_REP + st), 1);
        rc.bit(m.add(IS_REP0 + st), 1);
        rc.bit(m.add(IS_REP1 + st), 1);
        rc.bit(m.add(IS_REP2 + st), 1);
        z.reps[3] = z.reps[2];
        z.reps[2] = z.reps[1];
        z.reps[1] = z.reps[0];
    } else {
        rc.bit(m.add(IS_REP + st), 0);
        enc_len(rc, m.add(MATCH_LEN), ps as u32, len);
        let d0 = dist.wrapping_sub(1);
        let slot = dist_slot_of(d0);
        let ls = if len < 6 { len - 2 } else { 3 } as usize;
        rc_bittree(rc, m.add(DIST_SLOT + 64 * ls), 6, slot);
        if slot >= 4 {
            let footer = (slot >> 1) - 1;
            let dbase = (2 | (slot & 1)) << footer;
            let red = d0 - dbase;
            if slot < 14 {
                rc_bittree_rev(rc, m.add(DIST_SPECIAL + dbase as usize - slot as usize - 1),
                    footer, red);
            } else {
                rc.direct(red >> 4, footer - 4);
                rc_bittree_rev(rc, m.add(DIST_ALIGN), 4, red & 15);
            }
        }
        z.reps[3] = z.reps[2];
        z.reps[2] = z.reps[1];
        z.reps[1] = z.reps[0];
        z.reps[0] = dist;
        z.state = st_match(st as u32);
        (*z.st).matches += 1;
        lrc.put(z);
        return;
    }

    z.reps[0] = dist;
    enc_len(rc, m.add(REP_LEN), ps as u32, len);
    z.state = st_longrep(st as u32);
    (*z.st).reps += 1;
    lrc.put(z);
}
}

/// Parse-stage view of the encoder: the price model (probabilities at
/// the end of the previous wave) plus the LZMA state and rep distances
/// implied by the symbols emitted so far in the slice. Rep distances
/// are 0 while unknown (start of a slice).
#[derive(Clone, Copy)]
pub struct Simctx {
    pub m: *const Prob,
    pub state: u32,
    pub reps: [u32; 4],
}

gxz_inline! {
pub fn sim_lits(s: &mut Simctx, n: usize) {
    let mut i = 0;
    while i < n && i < 3 {
        s.state = st_lit(s.state);
        i += 1;
    }
}
}

gxz_inline! {
pub fn sim_match(s: &mut Simctx, dist: u32, len: usize) {
    let r = &mut s.reps;
    if dist == r[0] {
        s.state = st_longrep(s.state);
    } else if dist == r[1] || dist == r[2] || dist == r[3] {
        if dist != r[1] {
            if dist != r[2] {
                r[3] = r[2];
            }
            r[2] = r[1];
        }
        r[1] = r[0];
        r[0] = dist;
        s.state = st_longrep(s.state);
    } else {
        r[3] = r[2];
        r[2] = r[1];
        r[1] = r[0];
        r[0] = dist;
        s.state = st_match(s.state);
    }
    if len > MATCH_MAX {
        s.state = 11; // continued as rep0 matches
    }
}
}

/// Price of coding len bytes (2..273) at dist in the simulated state.
pub unsafe fn price_match(e: &Genc, sim: &Simctx, off: usize, dist: u32, len: u32) -> u32 {
    let m = sim.m;
    let ps = ((off as u64).wrapping_add(e.base) as u32 & e.pb_mask) as usize;
    let st = sim.state as usize;
    let mut price = price1(*m.add(IS_MATCH + 16 * st + ps));

    if dist == sim.reps[0] {
        price += price1(*m.add(IS_REP + st)) + price0(*m.add(IS_REP0 + st))
            + price1(*m.add(IS_REP0_LONG + 16 * st + ps));
        return price + price_len(m.add(REP_LEN), ps as u32, len);
    }
    if dist == sim.reps[1] {
        price += price1(*m.add(IS_REP + st)) + price1(*m.add(IS_REP0 + st))
            + price0(*m.add(IS_REP1 + st));
        return price + price_len(m.add(REP_LEN), ps as u32, len);
    }
    if dist == sim.reps[2] {
        price += price1(*m.add(IS_REP + st)) + price1(*m.add(IS_REP0 + st))
            + price1(*m.add(IS_REP1 + st)) + price0(*m.add(IS_REP2 + st));
        return price + price_len(m.add(REP_LEN), ps as u32, len);
    }
    if dist == sim.reps[3] {
        price += price1(*m.add(IS_REP + st)) + price1(*m.add(IS_REP0 + st))
            + price1(*m.add(IS_REP1 + st)) + price1(*m.add(IS_REP2 + st));
        return price + price_len(m.add(REP_LEN), ps as u32, len);
    }
    price += price0(*m.add(IS_REP + st));
    price += price_len(m.add(MATCH_LEN), ps as u32, len);
    price + price_dist(m, dist, len)
}

/// Encode n literals starting at off.
pub unsafe fn enc_lit_run<C: Sink>(e: &Genc, z: &mut Lzenc, mut off: usize, mut n: usize) {
    (*z.st).lits += n as u64;
    if z.th_on {
        th_push(&mut z.th_sym, &mut z.th_spow, TH_LIT, n);
    }
    while n > 0 {
        let room = C::room(e, z, off);
        // Encode a batch without re-checking the compressed limit
        // for every byte: 32 literals take well under 128 bytes.
        let mut batch = if n < 32 { n } else { 32 };
        if batch > room {
            batch = room;
        }
        // The first literal may follow a match (matched-literal
        // coding); the others are plain literals. Their coding loop
        // keeps the range coder in registers.
        enc_literal::<C>(e, z, off);
        if batch > 1 {
            let mut rc = C::get(z);
            let mut state = z.state;
            let buf = e.buf as *const u8;
            let delta = e.base as u32;
            let pb_mask = e.pb_mask;
            let lp_mask = e.lp_mask;
            let lc = e.lc;
            let m = mp(&z.m);
            let mut prev = *buf.add(off) as u32;
            for i in 1..batch {
                let pos = ((off + i) as u32).wrapping_add(delta);
                rc.bit(m.add(IS_MATCH + 16 * state as usize + (pos & pb_mask) as usize), 0);
                let probs = m.add(LITERAL
                    + ((((pos & lp_mask) << lc) | (prev >> (8 - lc))) as usize) * 0x300);
                let sym = *buf.add(off + i) as u32;
                let mut mm: u32 = 1;
                let mut b: i32 = 7;
                if (sym & 0xE0) == 0x40 {
                    // Uppercase letter (every base): the three
                    // high bits are 0, 1, 0. Coding known
                    // bits as constants shortens the range
                    // update of each (no select).
                    rc.bit(probs.add(1), 0);
                    rc.bit(probs.add(2), 1);
                    rc.bit(probs.add(5), 0);
                    let b4 = (sym >> 4) & 1;
                    rc.bit(probs.add(10), b4);
                    mm = 20 | b4;
                    b = 3;
                    if (sym & 8) == 0 {
                        // A, C, G, T: bit 3 is 0 as well.
                        rc.bit(probs.add(mm as usize), 0);
                        mm <<= 1;
                        b = 2;
                    }
                }
                while b >= 0 {
                    let bit = (sym >> b) & 1;
                    rc.bit(probs.add(mm as usize), bit);
                    mm = (mm << 1) | bit;
                    b -= 1;
                }
                prev = sym;
                state = st_lit(state);
            }
            rc.put(z);
            z.state = state;
        }
        off += batch;
        n -= batch;
    }
}

pub const REP_BATCH: usize = 8; // maximum-length rep0 matches coded per group

/// Encode a match of arbitrary length (>= 2), splitting into LZMA
/// matches of at most 273 bytes and across LZMA2 chunk boundaries.
pub unsafe fn enc_match_run<C: Sink>(e: &Genc, z: &mut Lzenc, mut off: usize, dist: u32, mut len: usize) {
    (*z.st).match_bytes += len as u64;
    while len > 0 {
        if len == 1 {
            // Cannot happen through the splitting below, but keep
            // the encoder total: a single byte goes out as literal.
            enc_lit_run::<C>(e, z, off, 1);
            return;
        }
        let mut room = C::room(e, z, off);
        if room < 2 || (z.nosplit && room < if len < MATCH_MAX { len } else { MATCH_MAX }) {
            // (nosplit: the next piece goes to a new chunk whole, so
            // that the pieces do not depend on where chunks begin.)
            C::restart(e, z, off);
            room = LZMA2_UMAX;
        }
        if z.state == 11 && dist == z.reps[0]
            && len >= REP_BATCH * MATCH_MAX + 2
            && room >= REP_BATCH * MATCH_MAX
        {
            // Inside a long copy: maximum-length matches at the
            // current distance, one after another. All fourteen
            // binary decisions of each are known in advance, so
            // a group is coded with the coder state in registers
            // and without selects. (A group adds at most 11 bytes
            // per symbol, within the slack that chunk_room left.)
            if z.th_on {
                th_push(&mut z.th_sym, &mut z.th_spow, th_val(3, MATCH_MAX, dist), REP_BATCH);
            }
            let mut rc = C::get(z);
            let m = mp(&z.m);
            for _ in 0..REP_BATCH {
                let ps = ((off as u64).wrapping_add(e.base) as u32 & e.pb_mask) as usize;
                rc.bit(m.add(IS_MATCH + 16 * 11 + ps), 1);
                rc.bit(m.add(IS_REP + 11), 1);
                rc.bit(m.add(IS_REP0 + 11), 0);
                rc.bit(m.add(IS_REP0_LONG + 16 * 11 + ps), 1);
                rc.bit(m.add(REP_LEN + L_CHOICE), 1);
                rc.bit(m.add(REP_LEN + L_CHOICE2), 1);
                let mut t = 1usize;
                while t < 256 {
                    rc.bit(m.add(REP_LEN + L_HIGH + t), 1);
                    t = 2 * t + 1;
                }
                off += MATCH_MAX;
            }
            rc.put(z);
            (*z.st).reps += REP_BATCH as u64;
            len -= REP_BATCH * MATCH_MAX;
            continue;
        }
        let mut l = if len < MATCH_MAX { len } else { MATCH_MAX };
        if l > room {
            l = room;
        }
        if len - l == 1 {
            l -= 1;
        }
        if l < 2 {
            // room == 2 and len == 3: start a new chunk instead.
            C::restart(e, z, off);
            continue;
        }
        enc_match::<C>(e, z, off, dist, l as u32);
        off += l;
        len -= l;
    }
}
