// SPDX-License-Identifier: MIT
//
// Price-driven optimal parse of text spans and of novel DNA (dp_block of
// gxz_enc.c).

use crate::dt::*;
use crate::enc::*;
use crate::model::*;
use crate::text::*;
use crate::types::*;
use crate::util::*;
use core::mem::MaybeUninit;

gxz_inline! {
/// Price of the distance of a new-distance match: from the wave's tables
/// (text; dps == None) or, for DNA, from the block's slot prices dps and
/// the coder's current model m.
pub unsafe fn xpt_dist(e: &Genc, dps: *const [u32; 64], m: *const Prob, dist: u32, len: u32) -> u32 {
    if dps.is_null() {
        return pt_dist(e, dist, len);
    }
    let d0 = dist.wrapping_sub(1);
    let slot = dist_slot_of(d0);
    let ls = if len < 6 { len - 2 } else { 3 } as usize;
    let mut price = *(*dps.add(ls)).get_unchecked(slot as usize);
    if slot >= 4 {
        let footer = (slot >> 1) - 1;
        let dbase = (2 | (slot & 1)) << footer;
        let red = d0 - dbase;
        if slot < 14 {
            price += price_bittree_rev(m.add(DIST_SPECIAL + dbase as usize - slot as usize - 1),
                footer, red);
        } else {
            price += ((footer - 4) << PRICE_SHIFT) + price_bittree_rev(m.add(DIST_ALIGN), 4, red & 15);
        }
    }
    price
}
}

gxz_inline! {
/// The same for the four length states at once (pd[t]: lengths t + 2,
/// t = 3 for 5 and more): the slot and the bits below it are priced once.
pub unsafe fn xpt_dist4(e: &Genc, dps: *const [u32; 64], m: *const Prob, dist: u32, pd: &mut [u32; 4]) {
    if dps.is_null() {
        for t in 0..4u32 {
            pd[t as usize] = pt_dist(e, dist, t + 2);
        }
        return;
    }
    let d0 = dist.wrapping_sub(1);
    let slot = dist_slot_of(d0);
    let mut tail = 0u32;
    if slot >= 4 {
        let footer = (slot >> 1) - 1;
        let dbase = (2 | (slot & 1)) << footer;
        let red = d0 - dbase;
        if slot < 14 {
            tail = price_bittree_rev(m.add(DIST_SPECIAL + dbase as usize - slot as usize - 1),
                footer, red);
        } else {
            tail = ((footer - 4) << PRICE_SHIFT) + price_bittree_rev(m.add(DIST_ALIGN), 4, red & 15);
        }
    }
    for t in 0..4usize {
        pd[t] = *(*dps.add(t)).get_unchecked(slot as usize) + tail;
    }
}
}

gxz_inline! {
pub unsafe fn dp_relax(nodes: *mut DpNode, j: usize, n: usize, next_d: u32, next_pen: u32,
    mut price: u32, len: u32, dist: u32, state: u32, r0: u32, r1: u32, r2: u32, r3: u32)
{
    let nd = &mut *nodes.add(j);
    if j == n && next_d != 0 {
        // The span is followed by a match at next_d: charge what
        // that match will cost given the final rep distances.
        if r0 != next_d {
            price = price.wrapping_add(if r1 == next_d || r2 == next_d || r3 == next_d {
                5u32 << PRICE_SHIFT
            } else {
                next_pen
            });
        }
    }
    if price < nd.price {
        nd.price = price;
        nd.len = len as u16;
        nd.dist = dist;
        nd.state = state as u8;
        nd.lr = 0;
        nd.pre = 0;
        nd.reps = [r0, r1, r2, r3];
    }
}
}

gxz_inline! {
/// Two-step move into node j: [a match of pre bytes at dist,] one literal,
/// then a match of len bytes at the same distance (rep0). A node keeps a
/// single best way in, so the nodes between the steps may belong to other
/// paths; the literal + rep0 continuation of a match through a mismatch
/// would be lost there (the same device as the "literal + rep0" and
/// "match + literal + rep0" trials of xz:lzma/lzma_encoder_optimum_normal.c).
pub unsafe fn dp_relax2(nodes: *mut DpNode, j: usize, n: usize, next_d: u32, next_pen: u32,
    mut price: u32, len: u32, dist: u32, state: u32, r0: u32, r1: u32, r2: u32, r3: u32, pre: u32)
{
    let nd = &mut *nodes.add(j);
    if j == n && next_d != 0 && r0 != next_d {
        price = price.wrapping_add(if r1 == next_d || r2 == next_d || r3 == next_d {
            5u32 << PRICE_SHIFT
        } else {
            next_pen
        });
    }
    if price < nd.price {
        nd.price = price;
        nd.len = len as u16;
        nd.dist = dist;
        nd.state = state as u8;
        nd.lr = 1;
        nd.pre = pre as u16;
        nd.reps = [r0, r1, r2, r3];
    }
}
}

/// Optimal parse of buf[off, off + n) (n <= DP_MAX) under the prices of
/// sim.m; la is the position of the first byte in the slice's local
/// arena, lsi its span there. Appends the symbols to the slice and
/// advances the simulated state.
///
/// With dna set the block is a run of novel DNA: candidates come from the
/// dense short-seed table instead of the text arenas (la and lsi are
/// unused), and every position whose seed ends before dk_lim is inserted
/// into that table as the parse passes it. hd/hl (or null): for every
/// position inside a match of the DNA parser its distance and the
/// length that remains, offered to the parse as one more candidate.
pub unsafe fn dp_block(e: &Genc, sl: &mut Slice, sim: &mut Simctx, off: usize, n: usize, la: u32,
    lsi: usize, next_d: u32, dna: bool, dk_lim: usize, hd: *const u32, hl: *const u16)
{
    let nodes = sl.dp;
    let m = sim.m;
    let buf = e.buf as *const u8;
    let l_arena: *mut Tarena = &mut sl.lta;
    let span_end: u32 = if dna {
        0
    } else {
        let sp = &*(*l_arena).spans.add(lsi);
        sp.aoff + sp.len
    };
    let nice = if dna { e.dna_nice } else { e.text_nice } as usize;
    // DNA: length and slot prices of this block, from the coder's
    // current model (the wave's tables for long matches). The parse and
    // the model then evolve together from the first byte, as in liblzma:
    // from the flat initial model, where a literal costs 8 bits, the
    // parse codes novel DNA with short matches to the nearest earlier
    // occurrence, and the model learns their lengths, distance slots and
    // flags. A model that has first learned literals (2.15 bits per
    // base) prices such matches out for good; that state is 3-4% larger
    // on novel DNA (Stage 2 log, 2026-12-15).
    let mut dplm = MaybeUninit::<[[u32; MATCH_MAX + 1]; 4]>::uninit();
    let mut drlm = MaybeUninit::<[[u32; MATCH_MAX + 1]; 4]>::uninit();
    let mut dpsm = MaybeUninit::<[[u32; 64]; 4]>::uninit();
    let dpl = dplm.as_mut_ptr() as *mut [u32; MATCH_MAX + 1];
    let drl = drlm.as_mut_ptr() as *mut [u32; MATCH_MAX + 1];
    let dps_tab = dpsm.as_mut_ptr() as *mut [u32; 64];
    // (Text is priced the same way when the slice is resolved live;
    // e.text_live == false keeps the wave's tables for it.)
    let lv = dna || (e.text_live && m != mp(&e.snap) as *const Prob);
    let dps: *const [u32; 64] = if lv { dps_tab } else { core::ptr::null() };
    if lv {
        // (Filled level by level: see price_len_fill.)
        let pl = DNA_PL_N as usize;
        for ps in 0..=e.pb_mask as usize {
            price_len_fill(m.add(MATCH_LEN), ps as u32, (*dpl.add(ps)).as_mut_ptr(), DNA_PL_N);
            price_len_fill(m.add(REP_LEN), ps as u32, (*drl.add(ps)).as_mut_ptr(), DNA_PL_N);
            core::ptr::copy_nonoverlapping(e.pt_len[0][ps].as_ptr().add(pl),
                (*dpl.add(ps)).as_mut_ptr().add(pl), MATCH_MAX + 1 - pl);
            core::ptr::copy_nonoverlapping(e.pt_len[1][ps].as_ptr().add(pl),
                (*drl.add(ps)).as_mut_ptr().add(pl), MATCH_MAX + 1 - pl);
        }
        for ls in 0..4usize {
            price_bittree6_fill(m.add(DIST_SLOT + 64 * ls), (*dps_tab.add(ls)).as_mut_ptr());
        }
    }

    // Positions [0, nq) of the block have DT_LOOK bytes before dk_lim.
    let mut nq = 0usize;
    let dks = sl.dk_slot;
    let dkc = sl.dk_cand;
    let kmin = e.dt_kmin;
    let kmax = e.dt_kmax;
    let nk = e.dt_nk as usize;
    if dna && off + DT_LOOK <= dk_lim {
        nq = dk_lim + 1 - DT_LOOK - off;
        if nq > n {
            nq = n;
        }
        let mut w = dt_word(buf.add(off));
        for i in 0..nq {
            *dks.add(i) = w;
            w = (w << 2) | dt_code(*buf.add(off + i + DT_LOOK));
        }
        let pc = if nq < DT_PF { nq } else { DT_PF };
        for i in 0..pc {
            dt_read(e, *dks.add(i), (off as u64 + i as u64).wrapping_add(e.base) as u32,
                dkc.add(i * nk));
        }
    }

    for i in 1..=n {
        (*nodes.add(i)).price = DP_INF;
    }
    (*nodes).price = 0;
    (*nodes).state = sim.state as u8;
    (*nodes).reps = sim.reps;

    // If the following match (distance next_d) also covers the end of
    // this span, tstart is where that shared tail begins: long matches
    // committed before it must leave the parser a way to stop there.
    let mut tstart = n;
    // Extra cost of opening next_d as a new distance after the span
    // instead of continuing it as rep0.
    let next_pen = if next_d == 0 { 0 } else { pt_dist(e, next_d, 6) + (2u32 << PRICE_SHIFT) };
    if next_d != 0 && next_d as usize <= off {
        let tb = mlen_back(buf.add(off + n), buf.add(off + n - next_d as usize), n);
        if tb >= 4 {
            tstart = n - tb;
        }
    }

    let pb_mask = e.pb_mask;
    let base = e.base;
    let mut skip = 0usize;
    let mut inh_at = usize::MAX; // text: position that inherits a match
    let mut inh_len = 0u32;
    let mut inh_dist = 0u32;
    for i in 0..n {
        let nd = &*nodes.add(i);
        let ca = la.wrapping_add(i as u32);

        if i >= skip && nd.price < DP_INF {
            let cur = off + i;
            let ps = ((cur as u64).wrapping_add(base) as u32 & pb_mask) as usize;
            let st = nd.state as u32;
            let r0 = nd.reps[0];
            let r1 = nd.reps[1];
            let r2 = nd.reps[2];
            let r3 = nd.reps[3];
            let ndreps = nd.reps;
            let ndprice = nd.price;
            let mut avail = n - i;
            if avail > MATCH_MAX {
                avail = MATCH_MAX;
            }

            // Literal
            dp_relax(nodes, i + 1, n, next_d, next_pen,
                ndprice.wrapping_add(price_literal(e, m, cur, st, r0)),
                1, 0, st_lit(st), r0, r1, r2, r3);

            // Price of a rep0 match of l2 bytes that follows a literal
            // coded in state sa at position pa.
            macro_rules! dp_rep0_after_lit {
                ($sa:expr, $pa:expr, $l2:expr) => {{
                    let sl_ = st_lit($sa) as usize;
                    let pp_ = ((($pa) as u64 + 1).wrapping_add(base) as u32 & pb_mask) as usize;
                    price1(*m.add(IS_MATCH + 16 * sl_ + pp_))
                        + price1(*m.add(IS_REP + sl_)) + price0(*m.add(IS_REP0 + sl_))
                        + price1(*m.add(IS_REP0_LONG + 16 * sl_ + pp_))
                        + (if lv { (*drl.add(pp_))[$l2] } else { e.pt_len[1][pp_][$l2] })
                }};
            }
            // Literal + rep0 (DNA): the mismatch inside a diverged copy.
            if lv && e.dna_lr && r0 != 0 && r0 as usize <= cur && avail >= 3
                && *buf.add(cur) != *buf.add(cur - r0 as usize)
            {
                let l2 = mlen(buf.add(cur + 1), buf.add(cur + 1 - r0 as usize), avail - 1);
                if l2 >= 2 {
                    dp_relax2(nodes, i + 1 + l2, n, next_d, next_pen,
                        ndprice.wrapping_add(price_literal(e, m, cur, st, r0))
                            .wrapping_add(dp_rep0_after_lit!(st, cur, l2)),
                        l2 as u32, r0, st_longrep(st_lit(st)), r0, r1, r2, r3, 0);
                }
            }
            // Match of L bytes at d (price bp, state sm after it,
            // repeated distances q) + literal + rep0.
            macro_rules! dp_try_mlr {
                ($L:expr, $d:expr, $bp:expr, $sm:expr, $q0:expr, $q1:expr, $q2:expr, $q3:expr) => {{
                    let l_ = ($L) as usize;
                    if lv && e.dna_lr && i + l_ + 3 <= n {
                        let d_ = ($d) as usize;
                        let p_ = cur + l_;
                        let mut av_ = n - i - l_ - 1;
                        if av_ > MATCH_MAX {
                            av_ = MATCH_MAX;
                        }
                        let l2_ = if *buf.add(p_) == *buf.add(p_ - d_) { 0 }
                            else { mlen(buf.add(p_ + 1), buf.add(p_ + 1 - d_), av_) };
                        if l2_ >= 2 {
                            let sm_ = $sm;
                            dp_relax2(nodes, i + l_ + 1 + l2_, n, next_d, next_pen,
                                ($bp).wrapping_add(price_literal(e, m, p_, sm_, d_ as u32))
                                    .wrapping_add(dp_rep0_after_lit!(sm_, p_, l2_)),
                                l2_ as u32, d_ as u32, st_longrep(st_lit(sm_)),
                                $q0, $q1, $q2, $q3, l_ as u32);
                        }
                    }
                }};
            }

            let p_match = ndprice.wrapping_add(price1(*m.add(IS_MATCH + 16 * st as usize + ps)));
            let plen: *const u32 = if lv { (*dpl.add(ps)).as_ptr() } else { e.pt_len[0][ps].as_ptr() };
            let p_rep = p_match + price1(*m.add(IS_REP + st as usize));
            let p_norm = p_match + price0(*m.add(IS_REP + st as usize));
            let prlen: *const u32 = if lv { (*drl.add(ps)).as_ptr() } else { e.pt_len[1][ps].as_ptr() };

            // Rep matches
            let mut rep_len = [0u32; 4];
            let mut rep_price = [0u32; 4];
            let mut longest = 0usize;
            for k in 0..4usize {
                let d = ndreps[k];
                rep_len[k] = 0;
                if d == 0 || d as usize > cur {
                    continue;
                }
                if (k > 0 && d == r0) || (k > 1 && d == r1) || (k > 2 && d == r2) {
                    continue;
                }
                let l = mlen(buf.add(cur), buf.add(cur - d as usize), avail);
                let stu = st as usize;
                if k == 0 {
                    if l >= 1 {
                        dp_relax(nodes, i + 1, n, next_d, next_pen,
                            p_rep + price0(*m.add(IS_REP0 + stu))
                                + price0(*m.add(IS_REP0_LONG + 16 * stu + ps)),
                            1, d, st_shortrep(st), r0, r1, r2, r3);
                    }
                    rep_price[0] = p_rep + price0(*m.add(IS_REP0 + stu))
                        + price1(*m.add(IS_REP0_LONG + 16 * stu + ps));
                } else if k == 1 {
                    rep_price[1] = p_rep + price1(*m.add(IS_REP0 + stu)) + price0(*m.add(IS_REP1 + stu));
                } else {
                    rep_price[k] = p_rep + price1(*m.add(IS_REP0 + stu)) + price1(*m.add(IS_REP1 + stu))
                        + price_bit(*m.add(IS_REP2 + stu), k as u32 - 2);
                }
                if l < 2 {
                    continue;
                }
                rep_len[k] = l as u32;
                if l > longest {
                    longest = l;
                }
            }

            // Normal matches: nearest distance for each length, first
            // from the text of this slice, then from earlier waves.
            let mut mlensm = MaybeUninit::<[u32; DP_CANDS]>::uninit();
            let mut mdistm = MaybeUninit::<[u32; DP_CANDS]>::uninit();
            let mlens = mlensm.as_mut_ptr() as *mut u32;
            let mdist = mdistm.as_mut_ptr() as *mut u32;
            let mut nm = 0u32;
            if dna {
                if i < nq {
                    // The small tables stay in the cache and are read
                    // now, so that occurrences within the last DT_PF
                    // positions (short tandem repeats) are seen.
                    for j in 0..e.dt_nsm as usize {
                        let k = e.dt_ks[j];
                        *dkc.add(i * nk + j) = *e.dt[k as usize].add((*dks.add(i) >> (32 - 2 * k)) as usize);
                    }
                    let mut best = kmin as usize - 1;
                    dt_gather(e, dkc.add(i * nk), cur, avail, &ndreps, &mut best, mlens, mdist, &mut nm);
                    if best > longest && nm > 0 {
                        longest = best;
                    }
                }
                if !hd.is_null() && *hd.add(i) != 0 {
                    let d = *hd.add(i);
                    let mut hlen = *hl.add(i) as u32;
                    if hlen as usize > avail {
                        hlen = avail as u32;
                    }
                    let mut use_ = hlen >= 2 && d != r0 && d != r1 && d != r2 && d != r3
                        && (nm as usize) < DP_CANDS;
                    let mut q = 0;
                    while use_ && q < nm as usize {
                        if *mlens.add(q) >= hlen && *mdist.add(q) <= d {
                            use_ = false; // a table candidate is better
                        }
                        q += 1;
                    }
                    if use_ {
                        // Keep the list sorted by length; drop the
                        // candidates that the hint makes useless.
                        let mut tlm = MaybeUninit::<[u32; DP_CANDS]>::uninit();
                        let mut tdm = MaybeUninit::<[u32; DP_CANDS]>::uninit();
                        let tl = tlm.as_mut_ptr() as *mut u32;
                        let td = tdm.as_mut_ptr() as *mut u32;
                        let mut w = 0usize;
                        let mut placed = false;
                        for q in 0..nm as usize {
                            if *mlens.add(q) <= hlen && *mdist.add(q) >= d {
                                continue;
                            }
                            if !placed && *mlens.add(q) > hlen {
                                *tl.add(w) = hlen;
                                *td.add(w) = d;
                                w += 1;
                                placed = true;
                            }
                            *tl.add(w) = *mlens.add(q);
                            *td.add(w) = *mdist.add(q);
                            w += 1;
                        }
                        if !placed {
                            *tl.add(w) = hlen;
                            *td.add(w) = d;
                            w += 1;
                        }
                        core::ptr::copy_nonoverlapping(tl, mlens, w);
                        core::ptr::copy_nonoverlapping(td, mdist, w);
                        nm = w as u32;
                        if hlen as usize > longest {
                            longest = hlen as usize;
                        }
                    }
                }
            } else if avail >= 3 {
                let mut best = 2usize;
                let mut td = e.text_depth;
                let mut td2 = e.text_depth2;
                // The longest match of the previous position goes
                // on here, one byte shorter: it is taken over, and
                // the chains are searched to an eighth of their
                // depth for something longer.
                if inh_at == i && inh_len as usize > avail {
                    inh_len = avail as u32;
                }
                if inh_at == i && inh_len >= e.text_inherit
                    && inh_dist != r0 && inh_dist != r1 && inh_dist != r2 && inh_dist != r3
                {
                    *mlens = inh_len;
                    *mdist = inh_dist;
                    nm = 1;
                    best = inh_len as usize;
                    if e.text_inh_div == 0 {
                        td = 0;
                        td2 = 0;
                    } else {
                        td = td / e.text_inh_div + 1;
                        td2 /= e.text_inh_div;
                    }
                }
                if best < avail && td + td2 > 0 {
                    ta_gather(&*l_arena, lsi, buf.add(cur), (cur as u64).wrapping_add(base), avail,
                        td, td2, &ndreps, &mut best, mlens, mdist, &mut nm);
                }
                if (nm as usize) < DP_CANDS && best < avail && td + td2 > 0
                    && best < e.text_gta_skip as usize
                {
                    ta_gather(&e.gta, usize::MAX, buf.add(cur), (cur as u64).wrapping_add(base),
                        avail, td, td2, &ndreps, &mut best, mlens, mdist, &mut nm);
                }
                if best > longest && nm > 0 {
                    longest = best;
                }
                if e.text_inherit != 0 && nm > 0 && *mlens.add(nm as usize - 1) > e.text_inherit {
                    inh_at = i + 1;
                    inh_len = *mlens.add(nm as usize - 1) - 1;
                    inh_dist = *mdist.add(nm as usize - 1);
                }
            }

            // The distance of the following DNA match is a candidate
            // too: a header tail often continues into the contig.
            let mut xlen = 0u32;
            if next_d != 0 && next_d as usize <= cur && next_d != r0 && next_d != r1
                && next_d != r2 && next_d != r3
            {
                xlen = mlen(buf.add(cur), buf.add(cur - next_d as usize), avail) as u32;
                if xlen < 2 {
                    xlen = 0;
                } else if (nm as usize) < DP_CANDS && (nm == 0 || xlen > *mlens.add(nm as usize - 1)) {
                    // Longest so far: it joins the candidate list
                    // (the list stays sorted by length).
                    *mlens.add(nm as usize) = xlen;
                    *mdist.add(nm as usize) = next_d;
                    nm += 1;
                    if xlen as usize > longest {
                        longest = xlen as usize;
                    }
                    xlen = 0;
                }
            }

            if longest >= nice {
                // Long match available: relax every candidate at its
                // full length only, then skip the nodes inside the
                // cheapest one (the bytes it leaves uncovered are
                // charged 3 bits each for the comparison).
                let cross = i < tstart && i + longest > tstart && tstart - i >= 2;
                let tl = (tstart.wrapping_sub(i)) as u32;
                let mut bprice = DP_INF;
                let mut blen = 0u32;
                for k in 0..4usize {
                    let l = rep_len[k];
                    if l < 2 {
                        continue;
                    }
                    let mut q = [r0, r1, r2, r3];
                    let mut t = k;
                    while t > 0 {
                        q[t] = q[t - 1];
                        t -= 1;
                    }
                    q[0] = ndreps[k];
                    let pr = rep_price[k] + *prlen.add(l as usize);
                    dp_relax(nodes, i + l as usize, n, next_d, next_pen, pr, l,
                        q[0], st_longrep(st), q[0], q[1], q[2], q[3]);
                    if cross && l > tl {
                        dp_relax(nodes, tstart, n, next_d, next_pen,
                            rep_price[k] + *prlen.add(tl as usize),
                            tl, q[0], st_longrep(st), q[0], q[1], q[2], q[3]);
                    }
                    let cmp = pr.wrapping_add(((longest - l as usize) as u32).wrapping_mul(3u32 << PRICE_SHIFT));
                    if cmp < bprice {
                        bprice = cmp;
                        blen = l;
                    }
                }
                for j in 0..nm as usize {
                    let l = *mlens.add(j);
                    let dj = *mdist.add(j);
                    let pr = p_norm + *plen.add(l as usize) + xpt_dist(e, dps, m, dj, l);
                    dp_relax(nodes, i + l as usize, n, next_d, next_pen, pr, l,
                        dj, st_match(st), dj, r0, r1, r2);
                    if cross && l > tl {
                        dp_relax(nodes, tstart, n, next_d, next_pen,
                            p_norm + *plen.add(tl as usize) + xpt_dist(e, dps, m, dj, tl),
                            tl, dj, st_match(st), dj, r0, r1, r2);
                    }
                    let cmp = pr.wrapping_add(((longest - l as usize) as u32).wrapping_mul(3u32 << PRICE_SHIFT));
                    if cmp < bprice {
                        bprice = cmp;
                        blen = l;
                    }
                }
                if xlen >= 2 {
                    dp_relax(nodes, i + xlen as usize, n, next_d, next_pen,
                        p_norm + *plen.add(xlen as usize) + xpt_dist(e, dps, m, next_d, xlen),
                        xlen, next_d, st_match(st), next_d, r0, r1, r2);
                }
                // Nodes before the shared tail stay open so that
                // the parse can reach it through literals as well.
                if !cross && (i + blen as usize <= tstart || i >= tstart) {
                    skip = i + blen as usize;
                }
            } else {
                for k in 0..4usize {
                    if rep_len[k] < 2 {
                        continue;
                    }
                    let mut q = [r0, r1, r2, r3];
                    let mut t = k;
                    while t > 0 {
                        q[t] = q[t - 1];
                        t -= 1;
                    }
                    q[0] = ndreps[k];
                    for l in 2..=rep_len[k] {
                        dp_relax(nodes, i + l as usize, n, next_d, next_pen,
                            rep_price[k] + *prlen.add(l as usize),
                            l, q[0], st_longrep(st), q[0], q[1], q[2], q[3]);
                    }
                    dp_try_mlr!(rep_len[k], q[0], rep_price[k] + *prlen.add(rep_len[k] as usize),
                        st_longrep(st), q[0], q[1], q[2], q[3]);
                }
                if xlen >= 2 {
                    let mut pd = [0u32; 4];
                    xpt_dist4(e, dps, m, next_d, &mut pd);
                    for l in 2..=xlen {
                        dp_relax(nodes, i + l as usize, n, next_d, next_pen,
                            p_norm + *plen.add(l as usize) + pd[if l < 6 { l as usize - 2 } else { 3 }],
                            l, next_d, st_match(st), next_d, r0, r1, r2);
                    }
                }
                // (DNA: a candidate of seed length k is relaxed from
                // kmin bytes on.)
                let mut l: u32 = if dna { kmin } else { 2 };
                for j in 0..nm as usize {
                    let d = *mdist.add(j);
                    let mlj = *mlens.add(j);
                    let mut pd = [0u32; 4];
                    xpt_dist4(e, dps, m, d, &mut pd);
                    while l <= mlj {
                        dp_relax(nodes, i + l as usize, n, next_d, next_pen,
                            p_norm + *plen.add(l as usize) + pd[if l < 6 { l as usize - 2 } else { 3 }],
                            l, d, st_match(st), d, r0, r1, r2);
                        l += 1;
                    }
                    if mlj >= 2 {
                        dp_try_mlr!(mlj, d, p_norm + *plen.add(mlj as usize)
                            + pd[if mlj < 6 { mlj as usize - 2 } else { 3 }],
                            st_match(st), d, r0, r1, r2);
                    }
                }
            }
        }

        if dna {
            if i < nq {
                // Read ahead the entries of the position DT_PF
                // ahead and the window bytes they point to.
                let a = i + DT_PF;
                if a < nq {
                    let aabs = (off as u64 + a as u64).wrapping_add(base) as u32;
                    dt_read(e, *dks.add(a), aabs, dkc.add(a * nk));
                    let mut last = 0u32;
                    for j in 0..nk {
                        let d = aabs.wrapping_sub(*dkc.add(a * nk + j));
                        if d != last && d != 0 && d as usize <= e.hist && d as usize <= off + a {
                            prefetch_r(buf.add(off + a - d as usize));
                            last = d;
                        }
                    }
                }
                if i + 2 * DT_PF < nq {
                    prefetch_w(e.dt_big.add((*dks.add(i + 2 * DT_PF) >> (32 - 2 * kmax)) as usize));
                }
                dt_put(e, *dks.add(i), off + i);
            }
        } else if ca + 3 <= span_end {
            ta_insert(&mut *l_arena, ca, (span_end - ca) as usize);
        }
    }

    // Backtrack, then emit in forward order.
    let mut ne = 0usize;
    let mut i = n;
    while i > 0 {
        *sl.dp_edges.add(ne) = i as u32;
        ne += 1;
        let nd = &*nodes.add(i);
        i -= nd.len as usize + if nd.lr != 0 { 1 + nd.pre as usize } else { 0 };
    }
    while ne > 0 {
        ne -= 1;
        let nd = *nodes.add(*sl.dp_edges.add(ne) as usize);
        if nd.lr != 0 {
            if nd.pre != 0 {
                ftok_push(sl, nd.pre as u32, nd.dist);
            }
            ftok_lits(sl, 1);
            ftok_push(sl, nd.len as u32, nd.dist);
        } else if nd.dist == 0 {
            ftok_lits(sl, 1);
        } else {
            ftok_push(sl, nd.len as u32, nd.dist);
        }
    }
    if !dna {
        sl.text_price += (*nodes.add(n)).price as u64;
    }
    sim.state = (*nodes.add(n)).state as u32;
    sim.reps = (*nodes.add(n)).reps;
}
