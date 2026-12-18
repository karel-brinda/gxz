// SPDX-License-Identifier: MIT
//
// DNA index: sampled k-mer hash chains, partitioned parallel insertion,
// fine indexing of weak bytes, contig-start index, ageing (gxz_enc.c).

use crate::types::*;
use crate::util::*;
use core::ffi::c_void;

gxz_inline! {
pub unsafe fn kmer_hash64(p: *const u8, k: u32) -> u64 {
    let a = ld64(p);
    let b = ld64(p.add(k as usize - 8));
    let mut h = a.wrapping_mul(0x9E3779B185EBCA87) ^ b.wrapping_mul(0xC2B2AE3D27D4EB4F);
    h = (h ^ (h >> 29)).wrapping_mul(0x165667B19E3779F9);
    h
}
}

gxz_inline! {
pub unsafe fn kmer_hash(p: *const u8, k: u32, hbits: u32) -> u32 {
    (kmer_hash64(p, k) >> (64 - hbits)) as u32
}
}

// Index entries are absolute positions (mod 2^32) on the fine sampling
// grid; their low s_log bits are free and hold a tag taken from the
// k-mer hash, so that most entries of other k-mers sharing the bucket
// are rejected without touching the window.
#[inline(always)]
pub fn hash_bucket(h: u64, hbits: u32) -> u32 {
    (h >> (64 - hbits)) as u32
}
#[inline(always)]
pub fn hash_tag(h: u64, tmask: u32) -> u32 {
    (h >> 12) as u32 & tmask
}

#[inline(always)]
unsafe fn homopolymer8(buf: *const u8, q: usize) -> bool {
    let w = ld64(buf.add(q));
    w == ((w >> 8) | (w << 56))
}

/// Insert the sampled k-mers of a DNA piece into the hash chains.
pub unsafe fn index_piece(e: &Genc, off: usize, len: usize, step_log: u32) {
    let k = e.k as usize;
    if len < k {
        return;
    }
    let step = 1u32 << step_log;
    let ring_mask = (1u32 << e.ring_bits) - 1;
    let buf = e.buf as *const u8;
    let head = e.head;
    let chain = e.chain;

    // First sampled absolute position >= piece start.
    let abs0 = (off as u64 + e.base + step as u64 - 1) & !(step as u64 - 1);
    let mut p = (abs0 - e.base) as usize;
    let end = off + len - k; // last valid k-mer start
    let delta = e.base as u32; // pos32 = off + delta

    const BATCH: usize = 32;
    let mut hs = [0u32; BATCH];
    let mut tg = [0u32; BATCH];
    let tmask = (1u32 << e.s_log) - 1;
    while p <= end {
        let mut nb = 0usize;
        let mut q = p;
        while nb < BATCH && q <= end {
            let h64 = kmer_hash64(buf.add(q), e.k);
            let h = hash_bucket(h64, e.hbits);
            *hs.get_unchecked_mut(nb) = h;
            *tg.get_unchecked_mut(nb) = hash_tag(h64, tmask);
            nb += 1;
            prefetch_w(head.add(h as usize));
            q += step as usize;
        }
        q = p;
        for i in 0..nb {
            // Skip homopolymer k-mers (N runs): handled as runs.
            if !homopolymer8(buf, q) {
                let pos32 = (q as u32).wrapping_add(delta);
                let hi = *hs.get_unchecked(i) as usize;
                *chain.add(((pos32 >> e.s_log) & ring_mask) as usize) = *head.add(hi);
                *head.add(hi) = pos32 | *tg.get_unchecked(i);
            }
            q += step as usize;
        }
        p = q;
    }
}

/// Fine sampling of [a, b) (buffer offsets; every k-mer starting there
/// fits its piece), done after parsing: positions on the coarse grid are
/// already indexed. Chains stay sorted by position, so an entry is
/// linked behind newer entries of the same bucket (coarse entries of
/// later positions in the wave).
pub unsafe fn index_fine(e: &Genc, a: usize, b: usize) {
    let step = 1u32 << e.s_log;
    let cmask = (1u32 << e.wave_c_log) - 1;
    let ring_mask = (1u32 << e.ring_bits) - 1;
    let buf = e.buf as *const u8;
    let head = e.head;
    let chain = e.chain;
    let delta = e.base as u32;

    let abs0 = (a as u64 + e.base + step as u64 - 1) & !(step as u64 - 1);
    let mut p = (abs0 - e.base) as usize;

    const BATCH: usize = 32;
    let mut hs = [0u32; BATCH];
    let mut tg = [0u32; BATCH];
    let tmask = step - 1;
    while p < b {
        let mut nb = 0usize;
        let mut q = p;
        while nb < BATCH && q < b {
            let h64 = kmer_hash64(buf.add(q), e.k);
            let h = hash_bucket(h64, e.hbits);
            *hs.get_unchecked_mut(nb) = h;
            *tg.get_unchecked_mut(nb) = hash_tag(h64, tmask);
            nb += 1;
            prefetch_w(head.add(h as usize));
            q += step as usize;
        }
        q = p;
        for i in 0..nb {
            let qq = q;
            q += step as usize;
            let x = (qq as u32).wrapping_add(delta);
            if (x & cmask) == 0 {
                continue; // on the coarse grid
            }
            if homopolymer8(buf, qq) {
                continue;
            }
            let hi = *hs.get_unchecked(i) as usize;
            let slot = ((x >> e.s_log) & ring_mask) as usize;
            let mut c = *head.add(hi) & !tmask;
            if c.wrapping_sub(x).wrapping_sub(1) >= (1u32 << 31) {
                *chain.add(slot) = *head.add(hi);
                *head.add(hi) = x | *tg.get_unchecked(i);
                continue;
            }
            // c is newer than x: find the last entry newer than x.
            let mut steps = 16u32;
            loop {
                let nx = *chain.add(((c >> e.s_log) & ring_mask) as usize) & !tmask;
                if nx.wrapping_sub(x).wrapping_sub(1) >= (1u32 << 31)
                    || c.wrapping_sub(nx).wrapping_sub(1) >= (1u32 << 31)
                {
                    break;
                }
                steps -= 1;
                if steps == 0 {
                    break;
                }
                c = nx;
            }
            if steps != 0 {
                let cs = ((c >> e.s_log) & ring_mask) as usize;
                *chain.add(slot) = *chain.add(cs);
                *chain.add(cs) = x | *tg.get_unchecked(i);
            }
        }
        p = q;
    }
}

/// Collect the index entries of the k-mers starting in [a, b) on the
/// given sampling grid (buffer offsets), for partitioned insertion.
pub unsafe fn collect_range(e: &Genc, sl: *mut Slice, a: usize, b: usize, step_log: u32,
    skip_coarse: bool)
{
    let sl = &mut *sl;
    let step = 1u32 << step_log;
    let tmask = (1u32 << e.s_log) - 1;
    let cmask = (1u32 << e.wave_c_log) - 1;
    let buf = e.buf as *const u8;
    let delta = e.base as u32;
    let nparts = pool_of(e).unwrap().nthreads as u64;
    let abs0 = (a as u64 + e.base + step as u64 - 1) & !(step as u64 - 1);

    let mut q = (abs0 - e.base) as usize;
    while q < b {
        let qq = q;
        q += step as usize;
        let x = (qq as u32).wrapping_add(delta);
        if skip_coarse && (x & cmask) == 0 {
            continue;
        }
        if homopolymer8(buf, qq) {
            continue;
        }
        let h64 = kmer_hash64(buf.add(qq), e.k);
        let bucket = hash_bucket(h64, e.hbits) as u64;
        let part = ((bucket * nparts) >> e.hbits) as usize;
        if *sl.nixp.add(part) == *sl.ixp_cap.add(part) {
            grow_part(sl, part);
        }
        let n = *sl.nixp.add(part);
        *(*sl.ixp.add(part)).add(n) = (bucket << 32) | x as u64 | hash_tag(h64, tmask) as u64;
        *sl.nixp.add(part) = n + 1;
    }
}

#[cold]
#[inline(never)]
unsafe fn grow_part(sl: &mut Slice, part: usize) {
    *sl.ixp_cap.add(part) = *sl.ixp_cap.add(part) * 2 + (1usize << 13);
    *sl.ixp.add(part) = xrealloc(*sl.ixp.add(part), *sl.ixp_cap.add(part) * 8);
}

/// Reset the partition lists of a slice (allocated on first use).
pub unsafe fn collect_begin(e: &Genc, sl: *mut Slice) {
    let sl = &mut *sl;
    let nparts = pool_of(e).unwrap().nthreads as usize;
    if sl.ixp.is_null() {
        sl.ixp = xcalloc(nparts, core::mem::size_of::<*mut u64>());
        sl.nixp = xcalloc(nparts, core::mem::size_of::<usize>());
        sl.ixp_cap = xcalloc(nparts, core::mem::size_of::<usize>());
    }
    for t in 0..nparts {
        *sl.nixp.add(t) = 0;
    }
}

pub const IX_DONE: u64 = 0xFFFFFFFF;

gxz_inline! {
/// Phase 1 of partitioned insertion for one entry: update the bucket
/// head and leave in the entry the value that its chain slot must get
/// (written in phase 2 by the thread that owns the slice, so that no two
/// threads write neighbouring chain slots). With sorted, an entry older
/// than the head (a coarse entry of a later position) is linked behind
/// the newer entries at once; this only reads chain slots of coarse
/// entries, which are complete.
pub unsafe fn ix_insert(e: &Genc, entp: *mut u64, sorted: bool) {
    let tmask = (1u32 << e.s_log) - 1;
    let ring_mask = (1u32 << e.ring_bits) - 1;
    let head = e.head;
    let chain = e.chain;
    let ent = *entp;
    let b = (ent >> 32) as usize;
    let xt = ent as u32;
    let x = xt & !tmask;
    let mut c = *head.add(b) & !tmask;
    if !sorted || c.wrapping_sub(x).wrapping_sub(1) >= (1u32 << 31) {
        *entp = ((*head.add(b) as u64) << 32) | xt as u64;
        *head.add(b) = xt;
        return;
    }
    let mut steps = 16u32;
    loop {
        let nx = *chain.add(((c >> e.s_log) & ring_mask) as usize) & !tmask;
        if nx.wrapping_sub(x).wrapping_sub(1) >= (1u32 << 31)
            || c.wrapping_sub(nx).wrapping_sub(1) >= (1u32 << 31)
        {
            break;
        }
        steps -= 1;
        if steps == 0 {
            break;
        }
        c = nx;
    }
    if steps != 0 {
        let cs = ((c >> e.s_log) & ring_mask) as usize;
        *chain.add(((x >> e.s_log) & ring_mask) as usize) = *chain.add(cs);
        *chain.add(cs) = xt;
    }
    *entp = (IX_DONE << 32) | xt as u64;
}
}

/// Phase 1 for bucket partition `part`: a bucket is owned by one thread
/// and entries are visited in stream order, so the result equals serial
/// insertion. A short ring delays each insertion until its bucket has
/// been prefetched.
pub unsafe fn index_apply_job(arg: *mut c_void, part: usize, _tid: u32) {
    let e = &*(arg as *const Genc);
    let sorted = e.ix_sorted;
    const Q: usize = 16;
    let mut ring: [*mut u64; Q] = [core::ptr::null_mut(); Q];
    let mut rn = 0usize;
    let mut rh = 0usize;

    for j in 0..e.ix_nsl {
        let sl = &*e.slices.add(j);
        let ix = *sl.ixp.add(part);
        let n = *sl.nixp.add(part);
        for i in 0..n {
            prefetch_w(e.head.add((*ix.add(i) >> 32) as usize));
            if rn == Q {
                ix_insert(e, ring[rh], sorted);
                ring[rh] = ix.add(i);
                rh = (rh + 1) % Q;
            } else {
                ring[(rh + rn) % Q] = ix.add(i);
                rn += 1;
            }
        }
    }
    while rn > 0 {
        ix_insert(e, ring[rh], sorted);
        rh = (rh + 1) % Q;
        rn -= 1;
    }
}

/// Phase 2 for one slice: write the chain slots of its positions.
pub unsafe fn index_chain_job(arg: *mut c_void, job: usize, _tid: u32) {
    let e = &*(arg as *const Genc);
    let sl = &*e.slices.add(job);
    let tmask = (1u32 << e.s_log) - 1;
    let ring_mask = (1u32 << e.ring_bits) - 1;
    let chain = e.chain;
    let nparts = pool_of(e).unwrap().nthreads as usize;
    for t in 0..nparts {
        let ix = *sl.ixp.add(t);
        let n = *sl.nixp.add(t);
        for i in 0..n {
            let v = *ix.add(i);
            let old = v >> 32;
            if old != IX_DONE {
                *chain.add(((((v as u32) & !tmask) >> e.s_log) & ring_mask) as usize) = old as u32;
            }
        }
    }
}

#[inline(always)]
unsafe fn fine_or_collect(e: &Genc, sl: *mut Slice, lo: usize, hi: usize, collect: bool) {
    if collect {
        collect_range(e, sl, lo, hi, e.s_log, true);
    } else {
        index_fine(e, lo, hi);
    }
}

/// Fine-index the parts of a parsed slice that are not covered by long
/// matches: novel or divergent sequence, where later genomes need short
/// anchors. Long copies stay on the coarse grid only.
pub unsafe fn index_slice_fine(e: &Genc, sl: *mut Slice, collect: bool) {
    if collect {
        collect_begin(e, sl);
    }
    if e.s_log >= e.wave_c_log {
        return;
    }
    let k = e.k as usize;
    let (pieces, npieces, toks, ntoks, mut off) = {
        let s = &*sl;
        (s.pieces, s.npieces, s.toks, s.ntoks, s.off)
    };
    let mut ti = 0usize;
    for pi in 0..npieces {
        let pc = &*pieces.add(pi);
        let pend = pc.off + pc.len;
        if pc.typ != SEG_DNA || pc.len < k {
            while ti < ntoks && off < pend {
                off += (*toks.add(ti)).len as usize;
                ti += 1;
            }
            continue;
        }
        let kend = pend - k + 1; // k-mer starts are < kend
        let mut ia = 0usize;
        let mut ib = 0usize; // open interval of weak bytes
        while ti < ntoks && off < pend {
            let t = *toks.add(ti);
            ti += 1;
            let weak = t.dist == 0 || t.len < e.fine_max;
            if weak {
                if ib == 0 {
                    ia = off;
                }
                ib = off + t.len as usize;
            } else if ib != 0 {
                let lo = if ia > pc.off + (k - 1) { ia - (k - 1) } else { pc.off };
                let hi = if ib < kend { ib } else { kend };
                fine_or_collect(e, sl, lo, hi, collect);
                ib = 0;
            }
            off += t.len as usize;
        }
        if ib != 0 {
            let lo = if ia > pc.off + (k - 1) { ia - (k - 1) } else { pc.off };
            let hi = if ib < kend { ib } else { kend };
            fine_or_collect(e, sl, lo, hi, collect);
        }
    }
}

/// Incremental variant for waves of one slice: fine-index the weak bytes
/// of one parsed DNA piece, whose tokens are toks[ti..ntoks).
pub unsafe fn index_piece_fine(e: &Genc, sl: &Slice, pc: &Piece, mut ti: usize) {
    let k = e.k as usize;
    if e.s_log >= e.wave_c_log || pc.len < k {
        return;
    }
    let pend = pc.off + pc.len;
    let kend = pend - k + 1; // k-mer starts are < kend
    let mut off = pc.off;
    let mut ia = 0usize;
    let mut ib = 0usize; // open interval of weak bytes
    while ti < sl.ntoks && off < pend {
        let t = *sl.toks.add(ti);
        if t.dist == 0 || t.len < e.fine_max {
            if ib == 0 {
                ia = off;
            }
            ib = off + t.len as usize;
        } else if ib != 0 {
            index_fine(e, if ia > pc.off + (k - 1) { ia - (k - 1) } else { pc.off },
                if ib < kend { ib } else { kend });
            ib = 0;
        }
        off += t.len as usize;
        ti += 1;
    }
    if ib != 0 {
        index_fine(e, if ia > pc.off + (k - 1) { ia - (k - 1) } else { pc.off },
            if ib < kend { ib } else { kend });
    }
}

pub const CS_HBITS: u32 = 14;
pub const CS_K: u32 = 16;

pub unsafe fn cs_insert(e: *mut Genc, off: usize) {
    let e = &mut *e;
    if e.cs_n == e.cs_cap {
        e.cs_cap = e.cs_cap * 2 + 4096;
        e.cs_pos = crealloc(e.cs_pos, e.cs_cap as usize * 4);
        e.cs_prev = crealloc(e.cs_prev, e.cs_cap as usize * 4);
        if e.cs_pos.is_null() || e.cs_prev.is_null() {
            oom_plain();
        }
    }
    let h = kmer_hash(e.buf.add(off), CS_K, CS_HBITS) as usize;
    *e.cs_pos.add(e.cs_n as usize) = (off as u32).wrapping_add(e.base as u32);
    *e.cs_prev.add(e.cs_n as usize) = *e.cs_head.add(h);
    e.cs_n += 1;
    *e.cs_head.add(h) = e.cs_n;
}

/// Age the bucket table. Entries are positions modulo 2^32 and are
/// classified by their distance from the current position: within the
/// dictionary, older than it (< 2^31), or ahead in the wave (>= 2^31). A
/// bucket that is not hit again keeps its entry, and once that entry is
/// more than 2^31 bytes old it would be taken for one ahead of the
/// parser (and later, past 2^32, for a valid candidate): probes and
/// sorted insertions would then walk chain slots that belong to other
/// k-mers. Every 2^30 bytes of input, entries older than the dictionary
/// are therefore reset to a position just older than the dictionary.
pub unsafe fn index_age(e: *mut Genc) {
    let e = &mut *e;
    let tmask = (1u32 << e.s_log) - 1;
    let cur = e.parsed as u32;
    let old = cur.wrapping_sub(gxz_api::GXZ_DICT_SIZE).wrapping_sub(1u32 << 20) & !tmask;
    let head = e.head;
    let n = 1usize << e.hbits;
    for i in 0..n {
        let c = *head.add(i) & !tmask;
        if cur.wrapping_sub(c).wrapping_sub(1) >= gxz_api::GXZ_DICT_SIZE {
            *head.add(i) = old;
        }
    }
    e.aged = e.parsed;
}
