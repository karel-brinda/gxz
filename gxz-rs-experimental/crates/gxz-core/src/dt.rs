// SPDX-License-Identifier: MIT
//
// Nearest-occurrence tables for novel DNA (gxz_enc.c).
//
// Stock xz -9 codes novel DNA mostly as 9-12-byte matches to the nearest
// earlier occurrence of those bytes (measured with tools/lzstat on the
// B9 archives: distances of 2^11...2^18 at 18-22 bits per match), which
// its binary-tree match finder returns for every length (S&M Section
// 6.26; xz:lz/lz_encoder_mf.c, bt4) and which pays once matches dominate
// and their flags are nearly free. The sampled 16-mer index cannot see
// such matches. Here direct-address tables (2 bits per base, 4^k
// entries) hold the most recent position of every k-mer for a set of
// seed lengths k; a query returns, like bt4, the nearest candidate for
// each of those lengths (see dt_read for the three longest). The tables
// are queried only inside literal runs, by the optimal parser
// (dp_block). Entries are absolute positions mod 2^32; a stale entry, or
// one of a non-ACGT byte aliased by the 2-bit code, is harmless because
// every candidate is compared with the window bytes before it is used.

use crate::text::DP_CANDS;
use crate::types::*;
use crate::util::*;
use gxz_api::GXZ_DICT_SIZE;

pub const DT_LOOK: usize = 16; // bases packed per position (lookahead of a query)
pub const DT_PF: usize = 12; // read-ahead distance of the entries, in positions

/// 2-bit code of a base: A 0, C 1, T 2, G 3 (bits 1-2 of the ASCII code).
#[inline(always)]
pub fn dt_code(c: u8) -> u32 {
    ((c as u32) >> 1) & 3
}

/// Slot of the position v in the ring of earlier occurrences (dt_prev):
/// a mask for the 64 MiB ring, the remainder for a ring of another size.
#[inline(always)]
pub fn dt_ring_ix(e: &Genc, v: u32) -> usize {
    (if e.dt_ring == GXZ_DICT_SIZE { v & (GXZ_DICT_SIZE - 1) } else { v % e.dt_ring }) as usize
}

gxz_inline! {
/// The 16 bases at p, first base in the top bits.
pub unsafe fn dt_word(p: *const u8) -> u32 {
    let mut w = 0u32;
    for j in 0..DT_LOOK {
        w = (w << 2) | dt_code(*p.add(j));
    }
    w
}
}

gxz_inline! {
pub unsafe fn dt_put(e: &Genc, w: u32, off: usize) {
    let v = (off as u64).wrapping_add(e.base) as u32;
    for j in 0..e.dt_nsm as usize {
        let k = *e.dt_ks.get_unchecked(j);
        *(*e.dt.get_unchecked(k as usize)).add((w >> (32 - 2 * k)) as usize) = v;
    }
    let slot = e.dt_big.add((w >> (32 - 2 * e.dt_kmax)) as usize);
    // Chain of the occurrences of a kmax-mer: the previous one is kept
    // under the position of the new one (ring over one dictionary).
    if !e.dt_prev.is_null() {
        *e.dt_prev.add(dt_ring_ix(e, v)) = *slot;
    }
    *slot = v;
}
}

gxz_inline! {
/// The entry nearest to abs32 among g[0..n).
pub unsafe fn dt_nearest(g: *const u32, n: u32, abs32: u32) -> u32 {
    let mut best = *g;
    let mut ba = abs32.wrapping_sub(*g).wrapping_sub(1); // an entry at abs32 itself: farthest
    for j in 1..n as usize {
        let a = abs32.wrapping_sub(*g.add(j)).wrapping_sub(1);
        if a < ba {
            ba = a;
            best = *g.add(j);
        }
    }
    best
}
}

gxz_inline! {
/// Table entries for the position abs32 with base word w: one per seed
/// length, shortest first. The three longest come from one cache line of
/// the big table: the entries of the kmax-mers that share the first
/// kmax - 2 bases are adjacent (16 entries, 64 bytes), so the nearest of
/// the 4 that share kmax - 1 bases is the last occurrence of that
/// (kmax - 1)-mer, and the nearest of all 16 that of the (kmax - 2)-mer.
pub unsafe fn dt_read(e: &Genc, w: u32, abs32: u32, ent: *mut u32) {
    let kmax = e.dt_kmax;
    let mut j = 0usize;
    while j < e.dt_nsm as usize {
        let k = *e.dt_ks.get_unchecked(j);
        *ent.add(j) = *(*e.dt.get_unchecked(k as usize)).add((w >> (32 - 2 * k)) as usize);
        j += 1;
    }
    let key = w >> (32 - 2 * kmax);
    let g = e.dt_big.add((key & !15u32) as usize) as *const u32;
    *ent.add(j) = dt_nearest(g, 16, abs32);
    j += 1;
    *ent.add(j) = dt_nearest(g.add((key & 12) as usize), 4, abs32);
    j += 1;
    *ent.add(j) = *g.add((key & 15) as usize);
}
}

/// Insert the positions [off, off + len) that have DT_LOOK bytes before
/// lim.
pub unsafe fn dt_insert_range(e: &Genc, mut off: usize, len: usize, lim: usize) {
    if off + DT_LOOK > lim {
        return;
    }
    let mut end = off + len;
    if end + DT_LOOK > lim + 1 {
        end = lim + 1 - DT_LOOK;
    }
    if off >= end {
        return;
    }
    let buf = e.buf as *const u8;
    let kmax = e.dt_kmax;
    const W: usize = 16;
    let mut ws = [0u32; W];
    let mut w = dt_word(buf.add(off));
    while off < end {
        let n = if end - off < W { end - off } else { W };
        for i in 0..n {
            *ws.get_unchecked_mut(i) = w;
            prefetch_w(e.dt_big.add((w >> (32 - 2 * kmax)) as usize));
            w = (w << 2) | dt_code(*buf.add(off + i + DT_LOOK));
        }
        for i in 0..n {
            dt_put(e, *ws.get_unchecked(i), off + i);
        }
        off += n;
    }
}

gxz_inline! {
/// Candidates for the bytes at cur from the table entries ent (one per
/// seed length, shortest first): for every length above *best the
/// nearest distance, in increasing length.
pub unsafe fn dt_gather(e: &Genc, ent: *const u32, cur: usize, avail: usize, reps: &[u32; 4],
    best: &mut usize, mlens: *mut u32, mdist: *mut u32, nm: &mut u32)
{
    let cp = e.buf.add(cur) as *const u8;
    let abs32 = (cur as u64).wrapping_add(e.base) as u32;
    let nk = e.dt_nk as usize;
    let mut last = 0u32;
    for j in 0..nk {
        let d = abs32.wrapping_sub(*ent.add(j));
        if d == last || d == 0 || d as usize > e.hist || d as usize > cur {
            continue;
        }
        last = d;
        if *best >= avail || *cp.add(*best) != *cp.sub(d as usize).add(*best) {
            continue;
        }
        let l = mlen(cp, cp.sub(d as usize), avail);
        if l > *best && d != reps[0] && d != reps[1] && d != reps[2] && d != reps[3] {
            *best = l;
            *mlens.add(*nm as usize) = l as u32;
            *mdist.add(*nm as usize) = d;
            *nm += 1;
            if *nm as usize == DP_CANDS {
                return;
            }
        }
    }
    // Earlier occurrences of the longest seed, nearest first: among
    // several copies of a locus the nearest is not the one that
    // continues longest (BT4 of liblzma returns the longest match).
    if !e.dt_prev.is_null() {
        let mut p = *ent.add(nk - 1);
        let mut dp = abs32.wrapping_sub(p);
        if dp == 0 || dp as usize > e.hist || dp as usize > cur {
            return;
        }
        let mut left = e.dt_chain;
        while left > 0 {
            left -= 1;
            if dp > e.dt_ring {
                break; // its ring slot has been reused
            }
            let q = *e.dt_prev.add(dt_ring_ix(e, p));
            let d = abs32.wrapping_sub(q);
            if d <= dp || d as usize > e.hist || d as usize > cur {
                break; // not older, or out of the history
            }
            p = q;
            dp = d;
            if *best >= avail || *cp.add(*best) != *cp.sub(d as usize).add(*best) {
                continue;
            }
            let l = mlen(cp, cp.sub(d as usize), avail);
            if l > *best && d != reps[0] && d != reps[1] && d != reps[2] && d != reps[3] {
                *best = l;
                *mlens.add(*nm as usize) = l as u32;
                *mdist.add(*nm as usize) = d;
                *nm += 1;
                if *nm as usize == DP_CANDS {
                    return;
                }
            }
        }
    }
}
}
