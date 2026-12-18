// SPDX-License-Identifier: MIT
//
// Encode stage (range coding of resolved symbols) and slice parse: DNA
// tokens, then resolution into final symbols (gxz_enc.c).

use crate::dp::*;
use crate::dt::*;
use crate::enc::*;
use crate::index::*;
use crate::model::*;
use crate::parse_dna::*;
use crate::text::*;
use crate::types::*;
use crate::util::*;

/// Range code the resolved symbols of the slice that start at *poff and
/// advance *poff past them (with a recorder: run the model and record).
pub unsafe fn encode_ftoks(e: &Genc, z: &mut Lzenc, sl: *const Slice, poff: &mut usize) {
    if z.rx.is_null() {
        encode_ftoks_g::<Rc>(e, z, sl, poff)
    } else {
        encode_ftoks_g::<Rw>(e, z, sl, poff)
    }
}

unsafe fn encode_ftoks_g<C: Sink>(e: &Genc, z: &mut Lzenc, sl: *const Slice, poff: &mut usize) {
    let mut off = *poff;
    let ftoks = (*sl).ftoks;
    let nftoks = (*sl).nftoks;
    for i in 0..nftoks {
        let t = *ftoks.add(i);
        if e.verbose > 1 {
            const LIM: [u32; 8] = [1, 4, 16, 64, 256, 1024, 8192, u32::MAX];
            let mut b = 0usize;
            while t.len > LIM[b] {
                b += 1;
            }
            if t.dist == 0 {
                (*z.st).lit_hist[b][0] += 1;
                (*z.st).lit_hist[b][1] += t.len as u64;
            } else if t.dist != z.reps[0] {
                (*z.st).mat_hist[b][0] += 1;
                (*z.st).mat_hist[b][1] += t.len as u64;
            }
        }
        if z.th_on {
            let v = if t.dist == 0 { TH_LIT } else { th_val(if t.len >= 2 { 1 } else { 2 }, t.len as usize, t.dist) };
            th_push(&mut z.th_tok, &mut z.th_tpow, v, if t.dist == 0 { t.len as usize } else { 1 });
        }
        if t.dist == 0 {
            enc_lit_run::<C>(e, z, off, t.len as usize);
        } else if t.len >= 2 {
            enc_match_run::<C>(e, z, off, t.dist, t.len as usize);
        } else if t.dist == z.reps[0] && C::room(e, z, off) >= 1 {
            enc_match::<C>(e, z, off, t.dist, 1); // short rep
            (*z.st).match_bytes += 1;
        } else {
            enc_lit_run::<C>(e, z, off, 1);
        }
        off += t.len as usize;
    }
    *poff = off;
}

pub unsafe fn encode_slice(e: &Genc, z: &mut Lzenc, sl: *const Slice) {
    // A slice resolved with live prices is already coded.
    if (*sl).live_done {
        return;
    }
    let mut off = (*sl).off;
    encode_ftoks(e, z, sl, &mut off);
    if off != (*sl).off + (*sl).len {
        gxz_api::die!("internal error: slice symbol length mismatch");
    }
}

gxz_inline! {
/// Live resolution (waves of one slice without a pool): code what has
/// been resolved so far, so that the next decision is priced with the
/// probabilities the coder actually has at that point (as the optimal
/// parser of liblzma does: xz:lzma/lzma_encoder_optimum_normal.c), and
/// take over the coder's state and repeated distances.
pub unsafe fn live_flush(e: &Genc, z: *mut Lzenc, sl: &mut Slice, sim: &mut Simctx, eoff: &mut usize) {
    encode_ftoks(e, &mut *z, sl, eoff);
    sl.nftoks = 0;
    sim.state = (*z).state;
    sim.reps = (*z).reps;
}
}

/// True if coding the short match as literals is cheaper under the
/// price model.
pub unsafe fn match_is_costly(e: &Genc, sim: &Simctx, off: usize, dist: u32, len: u32) -> bool {
    let pm = price_match(e, sim, off, dist, len);
    let mut pl = 0u32;
    let mut st = sim.state;
    for i in 0..len as usize {
        // (Matched-literal pricing needs a known rep0.)
        pl += price_literal(e, sim.m, off + i,
            if sim.reps[0] != 0 && sim.reps[0] as usize <= off + i { st } else { 0 },
            sim.reps[0]);
        if pl >= pm {
            return false;
        }
        st = st_lit(st);
    }
    true
}

/// True if raw token i opens a new distance that the following tokens
/// keep using: the distance is then paid once for the whole diagonal,
/// so the match must not be judged on its own.
pub unsafe fn diag_continues(sim: &Simctx, sl: &Slice, i: usize) -> bool {
    let d = (*sl.toks.add(i)).dist;
    if d == sim.reps[0] {
        return false;
    }
    let end = if i + 5 < sl.ntoks { i + 5 } else { sl.ntoks };
    for j in i + 1..end {
        let dj = (*sl.toks.add(j)).dist;
        if dj == d {
            return true;
        }
        if dj != 0 {
            return false;
        }
    }
    false
}

/// Turn the raw tokens of a slice into final LZMA symbols: price-check
/// short matches and parse text spans optimally. Runs in the parse
/// stage with the price model of the previous wave.
///
/// With z set (live resolution) the symbols are range coded as they are
/// resolved and the prices are those of the coder's current model.
pub unsafe fn resolve_slice(e: &Genc, sl: &mut Slice, z: *mut Lzenc) {
    let mut sim = Simctx { m: mp(&e.snap), state: 0, reps: [0; 4] };
    let mut eoff = sl.off;
    sl.live_done = !z.is_null();
    if !z.is_null() {
        sim.m = mp(&(*z).m);
        sim.state = (*z).state;
        sim.reps = (*z).reps;
    }
    if sl.dp.is_null() {
        sl.dp = xmalloc((DP_MAX + 2) * core::mem::size_of::<DpNode>());
        sl.dp_edges = xmalloc((DP_MAX + 2) * 4);
        sl.dk_slot = xmalloc((DP_MAX + 2) * 4);
        sl.dk_cand = xmalloc((DP_MAX + 2) * DT_NK_MAX * 4);
        sl.dp_hd = xmalloc((DP_MAX + 2) * 4);
        sl.dp_hl = xmalloc((DP_MAX + 2) * 2);
        ta_init(&mut sl.lta, 1u32 << 16, 13, e.text_depth2 != 0);
    } else {
        sl.lta.len = 0;
        sl.lta.nspans = 0;
        ta_clear_lists(&mut sl.lta);
    }
    sl.nftoks = 0;
    sl.text_bytes = 0;
    sl.text_price = 0;
    sl.demoted = 0;
    sl.dna_dp_bytes = 0;

    // Nearest-occurrence tables (waves of one slice only: the tables
    // follow the parse in stream order).
    let dk = e.dna_dp && e.incr;
    let dk_lim = sl.off + sl.len;
    let dk_dp = dk;

    let is_anchor = |x: Tok| x.dist == TOK_TEXT || (x.dist != 0 && x.len >= e.dna_anchor);

    let mut off = sl.off;
    let mut i = 0usize;
    while i < sl.ntoks {
        let t = *sl.toks.add(i);
        if dk_dp && e.dna_anchor != 0 && !is_anchor(t) {
            // Region of literals and short matches between two long
            // matches (or text): parsed optimally as a whole, with
            // the short matches as candidates.
            let mut j = i;
            let mut rlen = 0usize;
            while j < sl.ntoks && !is_anchor(*sl.toks.add(j)) {
                rlen += (*sl.toks.add(j)).len as usize;
                j += 1;
            }
            if rlen >= e.dna_dp_min as usize {
                let mut nd = 0u32;
                if j < sl.ntoks && (*sl.toks.add(j)).dist != TOK_TEXT {
                    nd = (*sl.toks.add(j)).dist;
                }
                let mut ti = i; // first token that reaches the block
                let mut tpos = off; // its start
                let mut b = 0usize;
                while b < rlen {
                    let take = if rlen - b < DP_MAX { rlen - b } else { DP_MAX };
                    let b0 = off + b;
                    let b1 = b0 + take;
                    core::ptr::write_bytes(sl.dp_hd, 0, take);
                    let mut tp = tpos;
                    let mut q = ti;
                    while q < j && tp < b1 {
                        let u = *sl.toks.add(q);
                        let te = tp + u.len as usize;
                        if u.dist != 0 && u.len >= 2 {
                            let x0 = if tp > b0 { tp } else { b0 };
                            let x1 = if te < b1 { te } else { b1 };
                            for x in x0..x1 {
                                *sl.dp_hd.add(x - b0) = u.dist;
                                *sl.dp_hl.add(x - b0) = if te - x < 0xFFFF { (te - x) as u16 } else { 0xFFFF };
                            }
                        }
                        if te <= b1 {
                            ti = q + 1;
                            tpos = te;
                        }
                        tp = te;
                        q += 1;
                    }
                    let (hd, hl) = (sl.dp_hd as *const u32, sl.dp_hl as *const u16);
                    dp_block(e, sl, &mut sim, b0, take, 0, 0,
                        if b + take == rlen { nd } else { 0 }, true, dk_lim, hd, hl);
                    if !z.is_null() {
                        live_flush(e, z, sl, &mut sim, &mut eoff);
                    }
                    b += take;
                }
                sl.dna_dp_bytes += rlen as u64;
                off += rlen;
                i = j;
                continue;
            }
        }
        if t.dist == 0 {
            if dk_dp && t.len >= e.dna_dp_min {
                // Novel DNA: optimal parse over chance matches.
                let mut nd = 0u32;
                if i + 1 < sl.ntoks && (*sl.toks.add(i + 1)).dist != TOK_TEXT {
                    nd = (*sl.toks.add(i + 1)).dist;
                }
                let tl = t.len as usize;
                let mut j = 0usize;
                while j < tl {
                    let take = if tl - j < DP_MAX { tl - j } else { DP_MAX };
                    dp_block(e, sl, &mut sim, off + j, take, 0, 0,
                        if j + take == tl { nd } else { 0 }, true, dk_lim,
                        core::ptr::null(), core::ptr::null());
                    if !z.is_null() {
                        live_flush(e, z, sl, &mut sim, &mut eoff);
                    }
                    j += take;
                }
                sl.dna_dp_bytes += t.len as u64;
            } else {
                ftok_lits(sl, t.len);
                sim_lits(&mut sim, t.len as usize);
                if dk {
                    dt_insert_range(e, off, t.len as usize, dk_lim);
                }
            }
        } else if t.dist == TOK_TEXT {
            // Distance of the match that directly follows the span.
            let mut nd = 0u32;
            if i + 1 < sl.ntoks && (*sl.toks.add(i + 1)).dist != TOK_TEXT {
                nd = (*sl.toks.add(i + 1)).dist;
            }
            let si = ta_append(&mut sl.lta, (off as u64).wrapping_add(e.base), e.buf.add(off),
                t.len as usize, false);
            let a0 = (*sl.lta.spans.add(si)).aoff;
            let tl = t.len as usize;
            let mut j = 0usize;
            while j < tl {
                let take = if tl - j < DP_MAX { tl - j } else { DP_MAX };
                dp_block(e, sl, &mut sim, off + j, take, a0 + j as u32, si,
                    if j + take == tl { nd } else { 0 }, false, 0,
                    core::ptr::null(), core::ptr::null());
                if !z.is_null() {
                    live_flush(e, z, sl, &mut sim, &mut eoff);
                }
                j += take;
            }
            sl.text_bytes += t.len as u64;
        } else if t.len < 2 {
            ftok_lits(sl, t.len);
            sim_lits(&mut sim, t.len as usize);
            if dk {
                dt_insert_range(e, off, t.len as usize, dk_lim);
            }
        } else if t.len <= e.demote_max
            && rec_index(&sim.reps, t.dist) == 4
            && match_is_costly(e, &sim, off, t.dist, t.len)
            && !diag_continues(&sim, sl, i)
        {
            // Only matches that open a new distance are price-
            // checked: whether a short match at a repeated distance
            // pays off depends on the local symbol statistics, which
            // the wave-old price model does not capture (checking
            // them too cost +1.3% on divergent data).
            ftok_lits(sl, t.len);
            sim_lits(&mut sim, t.len as usize);
            sl.demoted += 1;
            if dk {
                dt_insert_range(e, off, t.len as usize, dk_lim);
            }
        } else {
            ftok_push(sl, t.len, t.dist);
            sim_match(&mut sim, t.dist, t.len as usize);
            if dk && e.dk_ins != 0 {
                dt_insert_range(e, off, t.len as usize, dk_lim);
            }
        }
        off += t.len as usize;
        if !z.is_null() {
            live_flush(e, z, sl, &mut sim, &mut eoff);
        }
        i += 1;
    }
    if !z.is_null() && eoff != sl.off + sl.len {
        gxz_api::die!("internal error: slice symbol length mismatch");
    }
}

/// parse_slice: raw tokens of one slice, then resolve_slice. e is the
/// engine as a raw pointer: with incremental indexing (waves of one
/// slice) the contig-start index of the engine grows here.
pub unsafe fn parse_slice(e: *mut Genc, sl: *mut Slice) {
    let sl = &mut *sl;
    sl.ntoks = 0;
    sl.lookups = 0;
    sl.cands = 0;
    // Recent match distances survive header text: when the previous
    // genome breaks its contigs at the same places, the diagonal is the
    // same on both sides of a header.
    let mut rec = [0u32; 4];
    for i in 0..sl.npieces {
        let pc = *sl.pieces.add(i);
        if pc.typ == SEG_TEXT {
            let mut n = pc.len;
            while n > 0 {
                // Bound text spans (arena spans are 32-bit).
                let l = if n > (1usize << 20) { 1u32 << 20 } else { n as u32 };
                tok_push(sl, l, TOK_TEXT);
                n -= l as usize;
            }
        } else if (*e).incr {
            // Wave of one slice (always at -T1): the index follows
            // the parse piece by piece, so that a contig finds the
            // weak (finely indexed) bytes of every earlier contig
            // of the wave, not only their coarse grid. The piece
            // itself goes onto its pre-parse grid first (matches
            // within the contig).
            let ti = sl.ntoks;
            {
                let er = &*e;
                index_piece(er, pc.off, pc.len, if er.fine_pre { er.s_log } else { er.wave_c_log });
                parse_dna(er, sl, pc.off, pc.off + pc.len, &mut rec);
                if !er.fine_pre {
                    index_piece_fine(er, sl, &pc, ti);
                }
            }
            if pc.len >= 2 * CS_K as usize && pc.off > 0 && *(*e).buf.add(pc.off - 1) == b'\n' {
                cs_insert(e, pc.off);
            }
        } else {
            parse_dna(&*e, sl, pc.off, pc.off + pc.len, &mut rec);
        }
    }
    // Share of weakly matched DNA (drives the index mode of the next
    // wave).
    let mut weak = 0u64;
    let mut dna = 0u64;
    let fine_max = (*e).fine_max;
    for i in 0..sl.ntoks {
        let t = *sl.toks.add(i);
        if t.dist == TOK_TEXT {
            continue;
        }
        dna += t.len as u64;
        if t.dist == 0 || t.len < fine_max {
            weak += t.len as u64;
        }
    }
    sl.weak_bytes = weak;
    sl.dna_bytes = dna;
    let z: *mut Lzenc = if (*e).live && (*e).incr {
        core::ptr::addr_of_mut!((*e).z0)
    } else {
        core::ptr::null_mut()
    };
    resolve_slice(&*e, sl, z);
}
