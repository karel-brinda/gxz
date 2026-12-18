// SPDX-License-Identifier: MIT
//
// Text spans: arenas and the per-wave price tables of the parse stage
// (gxz_enc.c, "Text spans: arenas and price-driven optimal parse").

use crate::model::*;
use crate::types::*;
use crate::util::*;
use gxz_api::GXZ_DICT_SIZE;

/// Tabulate the prices that the text parse asks for most often.
pub unsafe fn price_tables(e: *mut Genc) {
    let e = &mut *e;
    let m = mp(&e.snap) as *const Prob;
    for ps in 0..=e.pb_mask {
        for l in 2..=MATCH_MAX as u32 {
            e.pt_len[0][ps as usize][l as usize] = price_len(m.add(MATCH_LEN), ps, l);
            e.pt_len[1][ps as usize][l as usize] = price_len(m.add(REP_LEN), ps, l);
        }
    }
    for ls in 0..4usize {
        for slot in 0..64u32 {
            e.pt_slot[ls][slot as usize] = price_bittree(m.add(DIST_SLOT + 64 * ls), 6, slot);
        }
    }
    for a in 0..16u32 {
        e.pt_align[a as usize] = price_bittree_rev(m.add(DIST_ALIGN), 4, a);
    }
}

gxz_inline! {
/// price_dist() through the per-wave tables.
pub unsafe fn pt_dist(e: &Genc, dist: u32, len: u32) -> u32 {
    let d0 = dist.wrapping_sub(1);
    let slot = dist_slot_of(d0);
    let ls = if len < 6 { len - 2 } else { 3 } as usize;
    let mut price = *e.pt_slot.get_unchecked(ls).get_unchecked(slot as usize);
    if slot >= 4 {
        let footer = (slot >> 1) - 1;
        let dbase = (2 | (slot & 1)) << footer;
        let red = d0 - dbase;
        if slot < 14 {
            price += price_bittree_rev(
                (mp(&e.snap) as *const Prob).add(DIST_SPECIAL + dbase as usize - slot as usize - 1),
                footer, red);
        } else {
            price += ((footer - 4) << PRICE_SHIFT) + *e.pt_align.get_unchecked((red & 15) as usize);
        }
    }
    price
}
}

pub const TA_BLK_SHIFT: u32 = 5;
pub const DP_MAX: usize = 1024;
pub const DP_INF: u32 = 0x3FFFFFFF;
pub const DP_CANDS: usize = 48;

gxz_inline! {
pub unsafe fn thash(p: *const u8, hbits: u32) -> u32 {
    ((ld32(p) & 0xFFFFFF).wrapping_mul(2654435761)) >> (32 - hbits)
}
}

#[inline(always)]
unsafe fn thash6(p: *const u8, hbits: u32) -> u32 {
    ((ld64(p) & 0xFFFFFFFFFFFF).wrapping_mul(0x9E3779B185EBCA87) >> (64 - hbits)) as u32
}

pub unsafe fn ta_reserve(a: &mut Tarena, need: u64) {
    if need <= a.cap as u64 {
        return;
    }
    let mut ncap: u64 = if a.cap != 0 { a.cap as u64 } else { 1 << 16 };
    while ncap < need {
        ncap *= 2;
    }
    if ncap > 0xC0000000 {
        gxz_api::die!("text arena overflow");
    }
    a.cap = ncap as u32;
    a.ta = crealloc(a.ta, a.cap as usize);
    a.blk = crealloc(a.blk, ((a.cap >> TA_BLK_SHIFT) as usize + 2) * 4);
    if a.ta.is_null() || a.blk.is_null() {
        oom_plain();
    }
}

const TBLK_LAYOUT_ALIGN: usize = 64;
const TC_CHUNK_LAYOUT: usize = (1usize << TC_CHUNK_SHIFT) * core::mem::size_of::<Tblk>();

/// Add one chunk to a block pool (see Tchain: nothing is copied).
#[cold]
#[inline(never)]
unsafe fn tc_grow(c: &mut Tchain) {
    use std::alloc::{alloc, Layout};
    // Block numbers must fit in a head word (see TBLK_CBITS); the arena
    // limit (3 GiB of text, 15 entries per block) stays below that.
    if c.nchunks >= 1u32 << (32 - TBLK_CBITS - TC_CHUNK_SHIFT) {
        gxz_api::die!("text arena overflow");
    }
    if c.nchunks == c.tcap {
        c.tcap = if c.tcap != 0 { c.tcap * 2 } else { 16 };
        c.chunks = xrealloc(c.chunks, c.tcap as usize * core::mem::size_of::<*mut Tblk>());
    }
    // Not zeroed: tc_push writes a whole block when it takes it, and
    // the pages of a chunk become resident only as blocks are used.
    let nb = alloc(Layout::from_size_align_unchecked(TC_CHUNK_LAYOUT, TBLK_LAYOUT_ALIGN)) as *mut Tblk;
    if nb.is_null() {
        oom_plain();
    }
    *c.chunks.add(c.nchunks as usize) = nb;
    c.nchunks += 1;
}

unsafe fn tc_free(c: &mut Tchain) {
    use std::alloc::{dealloc, Layout};
    for k in 0..c.nchunks as usize {
        dealloc(*c.chunks.add(k) as *mut u8,
            Layout::from_size_align_unchecked(TC_CHUNK_LAYOUT, TBLK_LAYOUT_ALIGN));
    }
    xfree(c.chunks);
    c.chunks = core::ptr::null_mut();
    c.nchunks = 0;
    c.tcap = 0;
    c.n = 0;
}

gxz_inline! {
/// Address of block b of a pool.
unsafe fn tc_blk(c: &Tchain, b: u32) -> *mut Tblk {
    (*c.chunks.add((b >> TC_CHUNK_SHIFT) as usize)).add((b & ((1u32 << TC_CHUNK_SHIFT) - 1)) as usize)
}
}

/// Append the arena offset v to the list of bucket h.
#[inline(always)]
unsafe fn tc_push(c: &mut Tchain, head: *mut u32, h: usize, v: u32) {
    let w = *head.add(h);
    let cnt = w & TBLK_CMASK; // 0: empty bucket
    if cnt != 0 && (cnt as usize) < TBLK_N {
        *(*tc_blk(c, w >> TBLK_CBITS)).e.get_unchecked_mut(cnt as usize) = v;
        *head.add(h) = w + 1;
        return;
    }
    if c.n == c.nchunks << TC_CHUNK_SHIFT {
        tc_grow(c);
    }
    let nb = c.n;
    c.n += 1;
    // The whole block is written (one cache line), so that the
    // references formed to it later never cover uninitialized memory.
    let mut e = [0u32; TBLK_N];
    e[0] = v;
    core::ptr::write(tc_blk(c, nb), Tblk { next: w >> TBLK_CBITS, e });
    *head.add(h) = nb << TBLK_CBITS | 1;
}

/// Empty the occurrence lists of an arena (its text is re-inserted or
/// replaced by the caller). The blocks are reused.
pub unsafe fn ta_clear_lists(a: &mut Tarena) {
    core::ptr::write_bytes(a.head, 0, 1usize << a.hbits);
    a.ch.n = 1;
    if a.ch.nchunks == 0 {
        tc_grow(&mut a.ch);
    }
    if a.two {
        core::ptr::write_bytes(a.head2, 0, 1usize << a.hbits);
        a.ch2.n = 1;
        if a.ch2.nchunks == 0 {
            tc_grow(&mut a.ch2);
        }
    }
}

pub unsafe fn ta_init(a: &mut Tarena, cap: u32, hbits: u32, two: bool) {
    core::ptr::write_bytes(a as *mut Tarena, 0, 1);
    a.hbits = hbits;
    a.two = two;
    a.head = xcalloc(1usize << hbits, 4);
    if two {
        a.head2 = xcalloc(1usize << hbits, 4);
    }
    ta_clear_lists(a);
    ta_reserve(a, cap as u64);
}

pub unsafe fn ta_free(a: &mut Tarena) {
    xfree(a.ta);
    xfree(a.spans);
    xfree(a.blk);
    xfree(a.head);
    xfree(a.head2);
    tc_free(&mut a.ch);
    tc_free(&mut a.ch2);
}

gxz_inline! {
pub unsafe fn ta_insert(a: &mut Tarena, at: u32, avail: usize) {
    let h = thash(a.ta.add(at as usize), a.hbits) as usize;
    tc_push(&mut a.ch, a.head, h, at);
    if a.two && avail >= 6 {
        let h2 = thash6(a.ta.add(at as usize), a.hbits) as usize;
        tc_push(&mut a.ch2, a.head2, h2, at);
    }
}
}

gxz_inline! {
pub unsafe fn ta_map_span(a: &mut Tarena, k: usize) {
    let sp = *a.spans.add(k);
    if sp.len == 0 {
        return;
    }
    let b0 = (sp.aoff + (1u32 << TA_BLK_SHIFT) - 1) >> TA_BLK_SHIFT;
    let b1 = (sp.aoff + sp.len - 1) >> TA_BLK_SHIFT;
    let mut b = b0;
    while b <= b1 {
        *a.blk.add(b as usize) = k as u32;
        b += 1;
    }
}
}

pub unsafe fn ta_rebuild(a: &mut Tarena) {
    ta_clear_lists(a);
    for k in 0..a.nspans {
        let sp = *a.spans.add(k);
        ta_map_span(a, k);
        let mut i = 0u32;
        while i + 3 <= sp.len {
            ta_insert(a, sp.aoff + i, (sp.len - i) as usize);
            i += 1;
        }
    }
}

/// Room kept after the text of an arena. ta_gather tests the byte at
/// cand + best before it knows how far the candidate's span reaches;
/// best < avail <= MATCH_MAX and cand < len, so the probe stays below
/// len + MATCH_MAX, inside this room.
const TA_PAD: u32 = 512;
const _: () = assert!(MATCH_MAX + 16 <= TA_PAD as usize);

/// Append a text span (n bytes at absolute position abs); returns the
/// span index. With expire, spans that left the dictionary are dropped
/// first when the arena is full.
pub unsafe fn ta_append(a: &mut Tarena, abs: u64, src: *const u8, n: usize, expire: bool) -> usize {
    if a.len as u64 + n as u64 + TA_PAD as u64 > a.cap as u64 {
        if expire {
            let mut keep = 0usize;
            while keep < a.nspans
                && (*a.spans.add(keep)).abs + (*a.spans.add(keep)).len as u64 + (GXZ_DICT_SIZE as u64) < abs
            {
                keep += 1;
            }
            let shift = if keep < a.nspans { (*a.spans.add(keep)).aoff } else { a.len };
            core::ptr::copy(a.ta.add(shift as usize), a.ta, (a.len - shift) as usize);
            a.len -= shift;
            core::ptr::copy(a.spans.add(keep), a.spans, a.nspans - keep);
            a.nspans -= keep;
            for k in 0..a.nspans {
                (*a.spans.add(k)).aoff -= shift;
            }
            if a.len as u64 + n as u64 + TA_PAD as u64 > (a.cap / 2) as u64 {
                ta_reserve(a, 2 * (a.len as u64 + n as u64 + TA_PAD as u64));
            }
            ta_rebuild(a);
        } else {
            ta_reserve(a, a.len as u64 + n as u64 + TA_PAD as u64);
        }
    }

    if a.nspans == a.spans_cap {
        a.spans_cap = a.spans_cap * 2 + 256;
        a.spans = xrealloc(a.spans, a.spans_cap * core::mem::size_of::<Tspan>());
    }
    let k = a.nspans;
    a.nspans += 1;
    let sp = &mut *a.spans.add(k);
    sp.abs = abs;
    sp.aoff = a.len;
    sp.len = n as u32;
    core::ptr::copy_nonoverlapping(src, a.ta.add(sp.aoff as usize), n);
    let end = sp.aoff + n as u32;
    core::ptr::write_bytes(a.ta.add(end as usize), 0, 16);
    // Every byte the probe can reach has been written: the room after
    // the text is zeroed when it is first used (later it holds older
    // text). Zeroing all of a new capacity instead would make the whole
    // arena resident, which C's realloc'd arena is not.
    let lim = end + TA_PAD;
    if a.init < lim {
        let from = if a.init > end + 16 { a.init } else { end + 16 };
        core::ptr::write_bytes(a.ta.add(from as usize), 0, (lim - from) as usize);
        a.init = lim;
    }
    a.len += n as u32;
    ta_map_span(a, k);
    k
}

gxz_inline! {
pub unsafe fn ta_span_of(a: &Tarena, at: u32) -> usize {
    let mut k = *a.blk.add((at >> TA_BLK_SHIFT) as usize) as usize;
    // The block may start in an earlier span than `at` belongs to.
    while k + 1 < a.nspans && (*a.spans.add(k + 1)).aoff <= at {
        k += 1;
    }
    while (*a.spans.add(k)).aoff > at {
        k -= 1;
    }
    k
}
}

gxz_inline! {
/// Collect matches of the bytes at cp (absolute position cur_abs) from
/// one arena: for every length above *best the nearest distance, in
/// increasing length. self_ is the span that contains cp itself in this
/// arena (overlapping matches allowed) or usize::MAX.
pub unsafe fn ta_gather(a: &Tarena, self_: usize, cp: *const u8, cur_abs: u64, avail: usize,
    mut depth: u32, depth2: u32, reps: &[u32; 4], best: &mut usize, mlens: *mut u32,
    mdist: *mut u32, nm: &mut u32)
{
    // First the 3-byte chain (near, short candidates), then the 6-byte
    // chain: its entries are a subset of the first chain's, so the ones
    // seen again are no longer than *best and the rest lie further back.
    for pass in 0..2 {
        let ch: &Tchain;
        let w: u32;
        if pass == 0 {
            ch = &a.ch;
            w = *a.head.add(thash(cp, a.hbits) as usize);
        } else {
            if !a.two || depth2 == 0 || avail < 6 {
                break;
            }
            depth = depth2;
            ch = &a.ch2;
            w = *a.head2.add(thash6(cp, a.hbits) as usize);
        }

        // Newest entry first: the blocks from the head of the bucket, and
        // the entries of a block from its end (see Tblk). The head word
        // gives the entries of the first block; older blocks are full.
        let mut b = w >> TBLK_CBITS;
        let mut i = (w & TBLK_CMASK) as usize;
        'walk: while b != 0 {
            let blk = &*tc_blk(ch, b);
            b = blk.next;
            if b != 0 {
                prefetch_r(tc_blk(ch, b) as *const u8);
            }
            while i > 0 {
                if depth == 0 {
                    break 'walk;
                }
                depth -= 1;
                i -= 1;
                let cand = *blk.e.get_unchecked(i);
                // A candidate can only improve on *best if the byte at that
                // offset matches: test it before resolving the span (the
                // arena is padded, so the read is always in bounds).
                if *a.ta.add(cand as usize + *best) != *cp.add(*best) {
                    continue;
                }
                let ks = ta_span_of(a, cand);
                let sp = &*a.spans.add(ks);
                let dist = cur_abs.wrapping_sub(sp.abs + (cand - sp.aoff) as u64);
                if dist > GXZ_DICT_SIZE as u64 {
                    break 'walk;
                }
                let mut maxl = if ks == self_ { avail } else { (sp.aoff + sp.len - cand) as usize };
                if maxl > avail {
                    maxl = avail;
                }
                if maxl > *best {
                    let l = mlen(cp, a.ta.add(cand as usize), maxl);
                    let d32 = dist as u32;
                    if l > *best && dist != reps[0] as u64 && dist != reps[1] as u64
                        && dist != reps[2] as u64 && dist != reps[3] as u64
                    {
                        *best = l;
                        *mlens.add(*nm as usize) = l as u32;
                        *mdist.add(*nm as usize) = d32;
                        *nm += 1;
                        if *nm as usize == DP_CANDS || l == avail {
                            return;
                        }
                    }
                }
            }
            i = TBLK_N;
        }
    }
}
}

#[cold]
#[inline(never)]
unsafe fn grow_ftoks(sl: &mut Slice) {
    sl.ftoks_cap = sl.ftoks_cap * 2 + 4096;
    sl.ftoks = xrealloc(sl.ftoks, sl.ftoks_cap * core::mem::size_of::<Tok>());
}

gxz_inline! {
pub unsafe fn ftok_push(sl: &mut Slice, len: u32, dist: u32) {
    if sl.nftoks == sl.ftoks_cap {
        grow_ftoks(sl);
    }
    *sl.ftoks.add(sl.nftoks) = Tok { len, dist };
    sl.nftoks += 1;
}
}

gxz_inline! {
pub unsafe fn ftok_lits(sl: &mut Slice, n: u32) {
    if sl.nftoks > 0 && (*sl.ftoks.add(sl.nftoks - 1)).dist == 0
        && (*sl.ftoks.add(sl.nftoks - 1)).len < 0x40000000
    {
        (*sl.ftoks.add(sl.nftoks - 1)).len += n;
    } else {
        ftok_push(sl, n, 0);
    }
}
}
