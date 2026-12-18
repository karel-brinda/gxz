// SPDX-License-Identifier: MIT
//
// DNA parser (parse stage; thread-safe on distinct slices) of gxz_enc.c:
// anchor lookup in the sampled index, exact extension, SNP-tolerant
// diagonal following, cost-based choice between diagonals.

use crate::index::*;
use crate::types::*;
use crate::util::*;
use core::mem::MaybeUninit;
use gxz_api::GXZ_DICT_SIZE;

#[cold]
#[inline(never)]
unsafe fn grow_toks(sl: &mut Slice) {
    sl.toks_cap = sl.toks_cap * 2 + 4096;
    sl.toks = xrealloc(sl.toks, sl.toks_cap * core::mem::size_of::<Tok>());
}

gxz_inline! {
pub unsafe fn tok_push(sl: &mut Slice, len: u32, dist: u32) {
    if sl.ntoks == sl.toks_cap {
        grow_toks(sl);
    }
    *sl.toks.add(sl.ntoks) = Tok { len, dist };
    sl.ntoks += 1;
}
}

gxz_inline! {
pub unsafe fn tok_lits(sl: &mut Slice, mut n: usize) {
    while n > 0 {
        let l = if n > 0x40000000 { 0x40000000u32 } else { n as u32 };
        tok_push(sl, l, 0);
        n -= l as usize;
    }
}
}

gxz_inline! {
pub unsafe fn tok_match(sl: &mut Slice, mut n: usize, dist: u32) {
    while n > 0 {
        let l = if n > 0x40000000 { 0x40000000u32 } else { n as u32 };
        tok_push(sl, l, dist);
        n -= l as usize;
    }
}
}

pub const DIAG_TMP: usize = 96;
pub const SW_PROBES_MAX: usize = 64; // probe positions of one re-probe check

// Static cost model of the parser, in 1/8 bit.
pub const C_LIT: i32 = 18; // literal base
pub const C_NEW: i32 = 264; // match at a new distance
pub const C_REPN: i32 = 80; // match at one of the three older recent distances
pub const C_REP0: i32 = 64; // match resuming the current distance
pub const C_SNP: i32 = 72; // rep0 match after a mismatch run
pub const C_INF: i32 = 0x3FFFFFFF;

gxz_inline! {
/// Scan diagonal d to the right of q (first mismatch after a match).
/// Mismatch runs are bridged while a penalty score stays under the
/// limit; a matching run of at least diag_accept bytes (or reaching the
/// end of the piece) confirms the diagonal. On success the bridged
/// tokens are in tmp[0..n), followed by lits literals and a match of
/// r bytes (possibly 0) that starts at the returned position x.
/// Returns (ok, n, x, r, lits).
pub unsafe fn scan_fwd(e: &Genc, d_: *const u8, q: usize, z: usize, d: u32, tmp: *mut Tok)
    -> (bool, u32, usize, usize, usize)
{
    let pen = e.diag_pen;
    let limit = e.diag_limit;
    let accept = e.diag_accept as usize;
    let dd = d as usize;
    let mut n = 0u32;
    let mut x = q;
    let mut lits = 0usize;
    let mut r = 0usize;
    let mut score = 0u32;
    let mut ok = false;

    while (n as usize) + 2 < DIAG_TMP {
        while x < z && *d_.add(x) != *d_.add(x - dd) {
            x += 1;
            lits += 1;
            score = score.wrapping_add(pen);
            if score > limit {
                break;
            }
        }
        if score > limit {
            break;
        }
        if x >= z {
            ok = n > 0;
            r = 0;
            break;
        }
        r = mlen(d_.add(x), d_.add(x - dd), z - x);
        if r >= accept || (r >= 2 && x + r >= z) {
            ok = true;
            break;
        }
        if r >= 2 {
            if lits > 0 {
                *tmp.add(n as usize) = Tok { len: lits as u32, dist: 0 };
                n += 1;
                lits = 0;
            }
            *tmp.add(n as usize) = Tok { len: r as u32, dist: d };
            n += 1;
        } else {
            lits += r;
        }
        score = if score as usize > r { score - r as u32 } else { 0 };
        x += r;
    }
    (ok, n, x, r, lits)
}
}

/// Mirror of scan_fwd: extend diagonal d to the left of ms, not before
/// lit. Accepted tokens are stored in reverse order in tmp; returns the
/// new left boundary and their number.
pub unsafe fn diag_back(e: &Genc, d_: *const u8, lit: usize, ms: usize, d: u32, tmp: *mut Tok)
    -> (usize, u32)
{
    let pen = e.diag_pen;
    let limit = e.diag_limit;
    let accept = e.diag_accept as usize;
    let dd = d as usize;
    let mut y = ms;
    let mut n = 0u32;
    // Positions x - 1 - d must stay inside the buffer.
    let lo = if lit > dd { lit } else { dd };

    loop {
        let mut nn = n;
        let mut x = y;
        let mut lits = 0usize;
        let mut r = 0usize;
        let mut score = 0u32;
        let mut ok = false;

        while (nn as usize) + 2 < DIAG_TMP {
            while x > lo && *d_.add(x - 1) != *d_.add(x - 1 - dd) {
                x -= 1;
                lits += 1;
                score = score.wrapping_add(pen);
                if score > limit {
                    break;
                }
            }
            if score > limit || x <= lo {
                break;
            }
            r = mlen_back(d_.add(x), d_.add(x - dd), x - lo);
            if r >= accept {
                ok = true;
                break;
            }
            if r >= 2 {
                if lits > 0 {
                    *tmp.add(nn as usize) = Tok { len: lits as u32, dist: 0 };
                    nn += 1;
                    lits = 0;
                }
                *tmp.add(nn as usize) = Tok { len: r as u32, dist: d };
                nn += 1;
            } else {
                lits += r;
            }
            score = if score as usize > r { score - r as u32 } else { 0 };
            x -= r;
        }

        if !ok {
            break;
        }
        if lits > 0 {
            *tmp.add(nn as usize) = Tok { len: lits as u32, dist: 0 };
            nn += 1;
        }
        *tmp.add(nn as usize) = Tok { len: r as u32, dist: d };
        nn += 1;
        n = nn;
        y = x - r;
    }
    (y, n)
}

/// Estimated cost of coding [x, end) on diagonal d, with x at the first
/// byte after a match: mismatch runs cost literals plus a rep0 match; a
/// run of 8 mismatches is taken as the end of the diagonal.
///
/// The bytes are compared eight at a time: per word, a bit mask of the
/// mismatching bytes gives the number of mismatches, the number of
/// mismatch runs that end inside [x, end) (each followed by a rep0 match)
/// and the length of the run that is open at the end of the word.
pub unsafe fn diag_cost(d_: *const u8, mut x: usize, end: usize, d: u32) -> u32 {
    let dd = d as usize;
    let mut c = 0u32;
    let mut m = 0u32; // length of the mismatch run that ends just before x
    const CL: u32 = C_LIT as u32;
    const CS: u32 = C_SNP as u32;
    const CN: u32 = C_NEW as u32;

    while x + 8 <= end {
        let v = ld64(d_.add(x)) ^ ld64(d_.add(x - dd));
        if v == 0 {
            if m > 0 {
                c = c.wrapping_add(CS);
                m = 0;
            }
            x += 8;
            continue;
        }
        // Bit i of mm: byte i of the word differs.
        let nz = ((v & 0x7F7F7F7F7F7F7F7F).wrapping_add(0x7F7F7F7F7F7F7F7F)) | v;
        let mm = ((((nz & 0x8080808080808080) >> 7).wrapping_mul(0x0102040810204080)) >> 56) as u32;
        // Mismatches that continue the open run.
        let lead = (!mm & 0x1FF).trailing_zeros();
        if m + lead >= 8 {
            // The 8th mismatch of the run is byte 7 - m.
            x += (8 - m) as usize;
            return c
                .wrapping_add((mm & ((1u32 << (8 - m)) - 1)).count_ones().wrapping_mul(CL))
                .wrapping_add(((end - x) as u32).wrapping_mul(CL))
                .wrapping_add(CN);
        }
        // Runs ending in this word: a matching byte preceded by a
        // mismatching one (the byte before the word counts through m).
        let prev = (mm << 1) | (m > 0) as u32;
        c = c
            .wrapping_add(mm.count_ones().wrapping_mul(CL))
            .wrapping_add((prev & !mm & 0xFF).count_ones().wrapping_mul(CS));
        // Open run at the end of the word (mm != 0xFF here).
        let trail = ((!mm & 0xFF) << 24).leading_zeros();
        m = if trail == 8 { m + 8 } else { trail };
        x += 8;
    }

    // Tail: byte by byte.
    while x < end {
        if *d_.add(x) != *d_.add(x - dd) {
            x += 1;
            c = c.wrapping_add(CL);
            m += 1;
            if m >= 8 {
                return c.wrapping_add(((end - x) as u32).wrapping_mul(CL)).wrapping_add(CN);
            }
        } else {
            if m > 0 {
                c = c.wrapping_add(CS);
                m = 0;
            }
            x += 1;
        }
    }
    c
}

#[derive(Clone, Copy)]
pub struct Cand {
    pub cost: i32,
    pub d: u32,
    pub ms: usize,  // match start (after exact backward extension)
    pub len: usize, // exact match length from ms
    pub full: bool, // the forward comparison reached its bound
}

/// Distances already evaluated during one re-probe check, each with the
/// end of the exact run that was compared: a later probe position inside
/// that run would yield the same match start at no lower cost.
pub const SEEN_MAX: usize = 8;

pub struct Seen {
    pub d: [u32; SEEN_MAX],
    pub end: [usize; SEEN_MAX],
    pub n: u32,
}

gxz_inline! {
pub fn seen_has(s: &Seen, d: u32, pp: usize) -> bool {
    let n = if (s.n as usize) < SEEN_MAX { s.n as usize } else { SEEN_MAX };
    for i in 0..n {
        if s.d[i] == d && pp < s.end[i] {
            return true;
        }
    }
    false
}
}

gxz_inline! {
pub fn seen_add(s: &mut Seen, d: u32, end: usize) {
    s.d[s.n as usize % SEEN_MAX] = d;
    s.end[s.n as usize % SEEN_MAX] = end;
    s.n += 1;
}
}

gxz_inline! {
pub fn rec_index(rec: &[u32; 4], d: u32) -> u32 {
    if rec[0] == d { 0 } else if rec[1] == d { 1 } else if rec[2] == d { 2 }
    else if rec[3] == d { 3 } else { 4 }
}
}

gxz_inline! {
pub fn rec_use(rec: &mut [u32; 4], d: u32) {
    let i = rec_index(rec, d);
    let mut j = if i < 3 { i } else { 3 } as usize;
    while j > 0 {
        rec[j] = rec[j - 1];
        j -= 1;
    }
    rec[0] = d;
}
}

gxz_inline! {
/// Evaluate distance d as a candidate at probe position pp, where the
/// first 8 bytes are known to match. lo bounds the backward extension,
/// q is the origin of the cost comparison (bytes [q, ms) are literals).
/// Returns the end of the exact run compared.
pub unsafe fn cand_eval(d_: *const u8, lo: usize, q: usize, pp: usize, z: usize, d: u32,
    entry: i32, horizon: usize, best: &mut Cand) -> usize
{
    let dd = d as usize;
    // Candidates are ranked on a bounded window; the winner is extended
    // to its full length afterwards (cand_finish).
    let mut fmax = z - (pp + 8);
    if fmax > 64 * horizon {
        fmax = 64 * horizon;
    }
    let mut bmax = pp - lo;
    if bmax > pp - dd {
        bmax = pp - dd;
    }
    let b = mlen_back(d_.add(pp), d_.add(pp - dd), bmax);
    let ms = pp - b;
    let mut cost = entry.wrapping_add((ms as i32).wrapping_sub(q as i32).wrapping_mul(C_LIT));
    // The forward comparison (up to 16 kB) can only add cost and at
    // most 8 + fmax bytes: skip it when even a match up to the bound
    // would not replace the best candidate.
    if cost > best.cost || (cost == best.cost && b + 8 + fmax <= best.len) {
        return pp + 8;
    }
    let f = 8 + mlen(d_.add(pp + 8), d_.add(pp + 8 - dd), fmax);
    let mut end = pp + horizon;
    if end > z {
        end = z;
    }
    if pp + f < end {
        cost = cost.wrapping_add(diag_cost(d_, pp + f, end, d) as i32);
    }
    if cost < best.cost || (cost == best.cost && b + f > best.len) {
        best.cost = cost;
        best.d = d;
        best.ms = ms;
        best.len = b + f;
        best.full = f == 8 + fmax;
    }
    pp + f
}
}

gxz_inline! {
/// Extend the selected candidate to its full exact length.
pub unsafe fn cand_finish(d_: *const u8, z: usize, c: &mut Cand) {
    let e = c.ms + c.len;
    let dd = c.d as usize;
    if e < z && *d_.add(e) == *d_.add(e - dd) {
        c.len += mlen(d_.add(e), d_.add(e - dd), z - e);
    }
}
}

gxz_inline! {
/// Collect and evaluate all candidates at probe position pp: the recent
/// distances (except skip_d) and, unless rec_only, the hash chain entries
/// of the bucket of h64 (the hash of the k-mer at pp). seen is None or
/// the distances evaluated so far in a re-probe check.
pub unsafe fn probe(e: &Genc, d_: *const u8, lo: usize, q: usize, pp: usize, z: usize,
    rec: &[u32; 4], skip_d: u32, best: &mut Cand, lookups: &mut u64, ncands: &mut u64,
    h64: u64, mut seen: Option<&mut Seen>, rec_only: bool)
{
    let w = ld64(d_.add(pp));
    let horizon = e.horizon as usize;

    for i in 0..4 {
        let d = rec[i];
        if d == 0 || d == skip_d || d as usize > pp {
            continue;
        }
        if ld64(d_.add(pp - d as usize)) == w {
            if let Some(s) = seen.as_deref() {
                if seen_has(s, d, pp) {
                    continue;
                }
            }
            let end = cand_eval(d_, lo, q, pp, z, d, if i == 0 { C_REP0 } else { C_REPN },
                horizon, best);
            if let Some(s) = seen.as_deref_mut() {
                seen_add(s, d, end);
            }
        }
    }
    if rec_only {
        return;
    }

    *lookups += 1;
    let ring_mask = (1u32 << e.ring_bits) - 1;
    let p32 = (pp as u32).wrapping_add(e.base as u32);
    let maxd = if pp < GXZ_DICT_SIZE as usize { pp as u32 } else { GXZ_DICT_SIZE };
    let tmask = (1u32 << e.s_log) - 1;
    let tag = hash_tag(h64, tmask);
    let mut ct = *e.head.add(hash_bucket(h64, e.hbits) as usize);
    let mut left = e.max_cands;
    let mut hops = 64u32;
    loop {
        let c = ct & !tmask;
        let dd = p32.wrapping_sub(c);
        if dd.wrapping_sub(1) < maxd {
            if (ct & tmask) == tag {
                *ncands += 1;
                if ld64(d_.add(pp - dd as usize)) == w && dd != skip_d
                    && rec_index(rec, dd) == 4
                    && !(match seen.as_deref() { Some(s) => seen_has(s, dd, pp), None => false })
                {
                    let end = cand_eval(d_, lo, q, pp, z, dd, C_NEW, horizon, best);
                    if let Some(s) = seen.as_deref_mut() {
                        seen_add(s, dd, end);
                    }
                }
                left -= 1;
                if left == 0 {
                    break;
                }
            }
        } else if dd.wrapping_sub(1) < (1u32 << 31) {
            break; // older than the dictionary
        }
        // (else: position ahead of pp within the wave)
        hops -= 1;
        if hops == 0 {
            break;
        }
        let nt = *e.chain.add(((c >> e.s_log) & ring_mask) as usize);
        if c.wrapping_sub(nt & !tmask).wrapping_sub(1) >= (1u32 << 31) {
            break; // not older: stale ring slot
        }
        ct = nt;
    }
}
}

#[derive(Clone, Copy)]
struct Hq {
    pos: usize,
    h: u64,
}

pub unsafe fn parse_dna(e: &Genc, sl: &mut Slice, a: usize, z: usize, rec: &mut [u32; 4]) {
    let d_ = e.buf as *const u8;
    let k = e.k;
    let mut p = a;
    let mut lit = a;
    let mut d: u32 = 0;
    let mut on = false;
    let mut lookups = 0u64;
    let mut ncands = 0u64;
    let mut misses = 0usize; // consecutive failed literal-mode probes
    let mut sw_fail = 0u32; // consecutive re-probe checks without switch
    let mut sw_skip = 0u32; // weak mismatches to pass without a check
    let mut run_before = 0usize; // length of the match that just ended
    let mut misses_kept = 0usize; // literal-mode misses before the last anchor
    let mut anchor_at = a; // start of the diagonal run in progress
    // Hashes of the literal-mode prefetch pipeline: the k-mer hashed for
    // the bucket prefetch is the one of the second stage 8 probes later
    // and of the probe 16 probes later (while the probe step is
    // unchanged; the stored position tells).
    let mut hq = [Hq { pos: usize::MAX, h: 0 }; 16];
    let mut it = 0u32;
    let mut cold = true; // a literal run begins: the pipeline is empty

    let need_tail = if k > 9 { k as usize } else { 9 };
    if z - a < need_tail + 1 {
        tok_lits(sl, z - a);
        return;
    }
    let last = z - need_tail;
    let tm = (1u32 << e.s_log) - 1;
    let rm = (1u32 << e.ring_bits) - 1;

    loop {
        if on {
            // p is the first mismatch after a match on diagonal d.
            if p >= z {
                break;
            }
            let mut tmpm = MaybeUninit::<[Tok; DIAG_TMP]>::uninit();
            let tmp = tmpm.as_mut_ptr() as *mut Tok;
            let (alive, n, x, r, lits) = scan_fwd(e, d_, p, z, d, tmp);

            if alive && r < e.switch_len as usize && sw_skip > 0 {
                // Recent checks on this diagonal found nothing
                // better: back off.
                sw_skip -= 1;
            } else if !(alive && r >= e.switch_len as usize) {
                // The diagonal continues only weakly: look for a
                // better one around the mismatch.
                // After a long copy the source was indexed on the
                // coarse grid only: probe a full coarse step.
                let probes = if run_before >= e.fine_max as usize {
                    e.wave_sw_probes
                } else {
                    e.sw_probes
                } as usize;
                let mut best = Cand { cost: C_INF, d: 0, ms: 0, len: 0, full: false };
                let mut pe = p + probes;
                if pe > last + 1 {
                    pe = last + 1;
                }
                // Three passes, so that the cache misses of all
                // probe positions overlap: buckets; then (buckets
                // cached) candidate bytes and chain slots; then
                // the probes themselves.
                let mut hsm = MaybeUninit::<[u64; SW_PROBES_MAX]>::uninit();
                let hs = hsm.as_mut_ptr() as *mut u64;
                let mut pp = p;
                while pp < pe {
                    let h = kmer_hash64(d_.add(pp), k);
                    *hs.add(pp - p) = h;
                    prefetch_r(e.head.add(hash_bucket(h, e.hbits) as usize));
                    pp += 1;
                }
                {
                    let mut pp = p;
                    while pp < pe {
                        let h = *hs.add(pp - p);
                        let ct = *e.head.add(hash_bucket(h, e.hbits) as usize);
                        let c = ct & !tm;
                        let dd = (pp as u32).wrapping_add(e.base as u32).wrapping_sub(c);
                        if dd.wrapping_sub(1) < GXZ_DICT_SIZE && dd as usize <= pp {
                            if (ct & tm) == hash_tag(h, tm) {
                                prefetch_r(d_.add(pp - dd as usize));
                            }
                            prefetch_r(e.chain.add(((c >> e.s_log) & rm) as usize));
                        }
                        pp += 1;
                    }
                }
                // A candidate that starts at p and matches up to
                // the comparison bound cannot be beaten at its
                // entry cost: at a recent distance the check
                // ends; at a new distance only recent distances
                // within the next few positions could still be
                // cheaper (C_REPN + n * C_LIT < C_NEW).
                let mut seen = Seen { d: [0; SEEN_MAX], end: [0; SEEN_MAX], n: 0 };
                let mut rec_only = false;
                let mut pp = p;
                while pp < pe {
                    probe(e, d_, p, p, pp, z, rec, d, &mut best, &mut lookups, &mut ncands,
                        *hs.add(pp - p), Some(&mut seen), rec_only);
                    if !rec_only && best.full && best.ms == p && best.cost <= C_NEW {
                        if best.cost < C_NEW {
                            break;
                        }
                        rec_only = true;
                        let pr = p + 1 + ((C_NEW - C_REPN) / C_LIT) as usize;
                        if pe > pr {
                            pe = pr;
                        }
                    }
                    pp += 1;
                }
                if best.cost < C_INF {
                    let mut end = p + probes + e.horizon as usize;
                    if end > z {
                        end = z;
                    }
                    let cost_a: i32 = if alive {
                        diag_cost(d_, p, end, d) as i32
                    } else {
                        (((end - p) as i32).wrapping_mul(C_LIT)).wrapping_add(C_NEW)
                    };
                    // Candidate costs were measured up to
                    // pp + horizon <= end; charge the rest
                    // neutrally by ignoring it (bias to stay).
                    let acceptable = best.len >= e.min_match as usize
                        || rec_index(rec, best.d) < 4;
                    if acceptable && best.cost + 16 < cost_a {
                        cand_finish(d_, z, &mut best);
                        tok_lits(sl, best.ms - p);
                        tok_match(sl, best.len, best.d);
                        d = best.d;
                        rec_use(rec, d);
                        p = best.ms + best.len;
                        lit = p;
                        run_before = best.len;
                        sw_fail = 0;
                        sw_skip = 0;
                        continue;
                    }
                }
                if alive && e.sw_backoff != 0 {
                    if sw_fail < e.sw_backoff {
                        sw_fail += 1;
                    }
                    sw_skip = (1u32 << sw_fail) - 1;
                }
            }

            if alive {
                for i in 0..n as usize {
                    let t = *tmp.add(i);
                    tok_push(sl, t.len, t.dist);
                }
                tok_lits(sl, lits);
                if r > 0 {
                    tok_match(sl, r, d);
                }
                p = x + r;
                lit = p;
                run_before = r;
                continue;
            }
            on = false;
            lit = p;
            // A diagonal that covered little (a chance k-mer hit in
            // novel or highly divergent sequence) does not end the
            // sparse probing of a long novel run.
            if p - anchor_at < e.accel_keep {
                misses = misses_kept;
            }
            cold = true;
            continue;
        }

        if p > last {
            break;
        }

        // Homopolymer run (e.g. N stretches): distance-1 match.
        if ld64(d_.add(p)) == ld64(d_.add(p + 1)) {
            let r = 9 + mlen(d_.add(p + 9), d_.add(p + 8), z - (p + 9));
            tok_lits(sl, p + 1 - lit);
            tok_match(sl, r - 1, 1);
            p += r;
            lit = p;
            continue;
        }

        // The probe of a later position will miss the cache on the
        // hash table: request its bucket now.
        // Two-stage software pipeline: bucket of the probe 16 steps
        // ahead, then (bucket now cached) the candidate bytes and
        // chain slot of the probe 8 steps ahead. The distances follow
        // the current probe step, so the prefetched positions are the
        // ones that will be probed.
        let pstep: usize = if misses < e.accel_after {
            1
        } else if misses < e.accel_after.wrapping_mul(8) {
            3
        } else {
            5
        };
        if cold {
            // Entering a literal run: request the buckets of the
            // first 16 probe positions now. Without this the probes
            // between the positions covered by the preceding check
            // and those reached by the pipeline below wait for
            // memory one by one (most of them when the run starts
            // with a sparse step).
            cold = false;
            for i in 0..16u32 {
                let x = p + i as usize * pstep;
                if x > last {
                    break;
                }
                let h = kmer_hash64(d_.add(x), k);
                let s = &mut hq[((it + i) & 15) as usize];
                s.pos = x;
                s.h = h;
                prefetch_r(e.head.add(hash_bucket(h, e.hbits) as usize));
            }
        }
        let h0 = if hq[(it & 15) as usize].pos == p {
            hq[(it & 15) as usize].h
        } else {
            kmer_hash64(d_.add(p), k)
        };
        if p + 16 * pstep <= last {
            let p2 = p + 16 * pstep;
            let p1 = p + 8 * pstep;
            let h2 = kmer_hash64(d_.add(p2), k);
            hq[(it & 15) as usize].pos = p2;
            hq[(it & 15) as usize].h = h2;
            prefetch_r(e.head.add(hash_bucket(h2, e.hbits) as usize));
            let h1 = if hq[((it + 8) & 15) as usize].pos == p1 {
                hq[((it + 8) & 15) as usize].h
            } else {
                kmer_hash64(d_.add(p1), k)
            };
            let ct = *e.head.add(hash_bucket(h1, e.hbits) as usize);
            let c = ct & !tm;
            let dd = (p1 as u32).wrapping_add(e.base as u32).wrapping_sub(c);
            if dd.wrapping_sub(1) < GXZ_DICT_SIZE && dd as usize <= p1 {
                if (ct & tm) == hash_tag(h1, tm) {
                    prefetch_r(d_.add(p1 - dd as usize));
                }
                prefetch_r(e.chain.add(((c >> e.s_log) & rm) as usize));
            }
        }

        let mut best = Cand { cost: C_INF, d: 0, ms: 0, len: 0, full: false };
        it = it.wrapping_add(1);
        probe(e, d_, lit, p, p, z, rec, 0, &mut best, &mut lookups, &mut ncands, h0, None, false);
        let mut shared = false;
        if p == a && a > 0 && *d_.add(a - 1) == b'\n' && z - a >= 2 * CS_K as usize {
            // Start of a sequence line: previous contigs beginning
            // with the same bases whose header tail also matches.
            // The header parse can then use the same distance, so
            // its entry cost is that of a repeated distance.
            let p32 = (a as u32).wrapping_add(e.base as u32);
            let maxd = if a < GXZ_DICT_SIZE as usize { a as u32 } else { GXZ_DICT_SIZE };
            let w = ld64(d_.add(a));
            let mut c = *e.cs_head.add(kmer_hash(d_.add(a), CS_K, CS_HBITS) as usize);
            let mut left = 24u32;
            let before = best;
            while c != 0 && left > 0 {
                let dd = p32.wrapping_sub(*e.cs_pos.add(c as usize - 1));
                c = *e.cs_prev.add(c as usize - 1);
                if dd.wrapping_sub(1) >= maxd {
                    if dd.wrapping_sub(1) < (1u32 << 31) {
                        break; // left the dictionary
                    }
                    continue; // ahead of this piece in the wave
                }
                left -= 1;
                if ld64(d_.add(a - dd as usize)) != w || rec_index(rec, dd) != 4 {
                    continue;
                }
                let tmax = if a - (dd as usize) < 48 { a - dd as usize } else { 48 };
                let tb = mlen_back(d_.add(a), d_.add(a - dd as usize), tmax);
                if tb >= 12 {
                    cand_eval(d_, a, a, a, z, dd, C_REPN + 16 - tb as i32,
                        e.horizon as usize, &mut best);
                }
            }
            shared = best.d != before.d || best.ms != before.ms || best.len != before.len;
        }
        if best.cost == C_INF
            || (best.len < e.min_match as usize && !shared && rec_index(rec, best.d) == 4)
        {
            // In a long run of novel sequence only long matches
            // matter: probe every 3rd, then every 5th position (a
            // probe step coprime to the sampling step still finds
            // every sufficiently long match).
            // (the step in force for this probe, so that the next
            // position is one that was prefetched)
            misses += 1;
            p += pstep;
            continue;
        }
        misses_kept = misses;
        misses = 0;
        sw_fail = 0;
        sw_skip = 0;

        {
            // Extend the diagonal to the left through mismatches,
            // then emit: literals, left extension, anchor match.
            let mut tmpm = MaybeUninit::<[Tok; DIAG_TMP]>::uninit();
            let tmp = tmpm.as_mut_ptr() as *mut Tok;
            let mut ntmp = 0u32;
            cand_finish(d_, z, &mut best);
            let mut y = best.ms;
            if best.ms > lit {
                let (yy, nn) = diag_back(e, d_, lit, best.ms, best.d, tmp);
                y = yy;
                ntmp = nn;
            }
            tok_lits(sl, y - lit);
            while ntmp > 0 {
                ntmp -= 1;
                let t = *tmp.add(ntmp as usize);
                tok_push(sl, t.len, t.dist);
            }
            tok_match(sl, best.len, best.d);
            anchor_at = y;
            d = best.d;
            rec_use(rec, d);
            p = best.ms + best.len;
            lit = p;
            run_before = best.len;
            on = true;
        }
    }

    tok_lits(sl, z - lit);
    sl.lookups += lookups;
    sl.cands += ncands;
}
