// SPDX-License-Identifier: MIT
//
// Waves, feeding, container; gxz_genome_open and the archive interface
// (gxz_enc.c).
//
// The engine is accessed through a raw pointer here (`(*e).field`): pool
// jobs and the background job run on other threads while the caller
// updates other fields of the engine, as in C. Read-only helpers get a
// short-lived `&Genc`.

use crate::crc::gxz_crc64;
use crate::enc::*;
use crate::index::*;
use crate::model::*;
use crate::pool::*;
use crate::resolve::*;
use crate::text::*;
use crate::types::*;
use crate::util::*;
use crate::xz;
use core::ffi::c_void;
use gxz_api::{Opts, Settings, GXZ_DICT_SIZE, GXZ_SRC_USER};
use std::io::Write;
use std::sync::atomic::{AtomicBool, Ordering};

unsafe fn piece_push(sl: &mut Slice, off: usize, len: usize, typ: u8) {
    if sl.npieces == sl.pieces_cap {
        sl.pieces_cap = sl.pieces_cap * 2 + 256;
        sl.pieces = xrealloc(sl.pieces, sl.pieces_cap * core::mem::size_of::<Piece>());
    }
    *sl.pieces.add(sl.npieces) = Piece { off, len, typ };
    sl.npieces += 1;
}

/// Range code one slice with its own encoder (first chunk: LZMA state
/// reset, the dictionary is kept).
unsafe fn encode_one(e: *mut Genc, sl: *mut Slice) {
    let z = &mut (*sl).z;
    if z.cbuf.is_null() {
        z.cbuf = xmalloc(LZMA2_CMAX + 1024);
        z.ocap = 1usize << 18;
        z.obuf = xmalloc(z.ocap);
        z.st = core::ptr::addr_of_mut!((*sl).zst);
    }
    core::ptr::write_bytes(core::ptr::addr_of_mut!((*sl).zst), 0, 1);
    z.olen = 0;
    z.csize = 0;
    z.chunk_open = false;
    z.first_chunk = false;
    z.need_state_reset = true;
    z.th_on = (*e).z0.th_on;
    z.nosplit = (*e).z0.nosplit;
    th_reset(z);
    let er = &*e;
    encode_slice(er, z, sl);
    chunk_end(er, z, (*sl).off + (*sl).len);
}

unsafe fn collect_coarse_job(arg: *mut c_void, job: usize, _tid: u32) {
    let e = &*(arg as *const Genc);
    let sl = e.slices.add(job);
    collect_begin(e, sl);
    for i in 0..(*sl).npieces {
        let pc = *(*sl).pieces.add(i);
        if pc.typ == SEG_DNA && pc.len >= e.k as usize {
            collect_range(e, sl, pc.off, pc.off + pc.len - e.k as usize + 1,
                if e.fine_pre { e.s_log } else { e.wave_c_log }, false);
        }
    }
}

unsafe fn collect_fine_job(arg: *mut c_void, job: usize, _tid: u32) {
    let e = &*(arg as *const Genc);
    index_slice_fine(e, e.slices.add(job), true);
}

unsafe fn parse_job(arg: *mut c_void, job: usize, _tid: u32) {
    let e = arg as *mut Genc;
    parse_slice(e, (*e).slices.add(job));
}

/// Jobs of one -T<N> wave: the range coding of the waiting wave (one job
/// for the main encoder, or one per slice when it is coded with state
/// resets), then the parse of the slices of the current wave. The two do
/// not share data: the range coder reads the tokens and bytes of the
/// waiting wave; the parser prices with the snapshot taken before the
/// jobs start.
unsafe fn wave_job(arg: *mut c_void, job: usize, _tid: u32) {
    let e = arg as *mut Genc;
    let enc_jobs = (*e).enc_jobs;
    let wave_nsl = (*e).wave_nsl;
    if job >= enc_jobs + wave_nsl {
        // (timed for the first of the read-ahead jobs only)
        let first = job == enc_jobs + wave_nsl;
        let ts = if first { now_sec() } else { 0.0 };
        if let Some(f) = (*e).side_job.as_ref() {
            f();
        }
        if first {
            (*e).st.t_side += now_sec() - ts;
        }
    } else if job >= enc_jobs {
        parse_slice(e, (*e).slices.add(job - enc_jobs));
    } else if (*e).lag_par {
        encode_one(e, (*e).lag_slices.add(job));
    } else {
        let z = core::ptr::addr_of_mut!((*e).z0);
        for j in 0..(*e).lag_nsl {
            encode_slice(&*e, &mut *z, (*e).lag_slices.add(j));
        }
    }
}

/// Background job of a -T<N> wave, on one pool thread while the others
/// index and parse the wave: the CRC64 of the wave's bytes and, when the
/// waiting wave goes through the main encoder, its range coding. Neither
/// shares data with the index or the parser.
unsafe fn wave_bg_job(arg: *mut c_void, _job: usize, _tid: u32) {
    let e = arg as *mut Genc;
    let data = core::slice::from_raw_parts((*e).buf.add((*e).bg_off), (*e).bg_len);
    (*e).crc = gxz_crc64(data, (*e).crc);
    if (*e).bg_encode {
        let z = core::ptr::addr_of_mut!((*e).z0);
        for j in 0..(*e).lag_nsl {
            encode_slice(&*e, &mut *z, (*e).lag_slices.add(j));
        }
    }
}

#[inline(always)]
unsafe fn open_chunk_bytes(z: *mut Lzenc) -> u64 {
    chunk_open_bytes(&mut *z)
}

/// The waiting wave has been range coded: collect per-slice output,
/// advance the encoded position, decide how the next wave is coded.
unsafe fn lag_finish(e: *mut Genc, out_before: u64) -> i32 {
    let z = core::ptr::addr_of_mut!((*e).z0);
    let nsl = (*e).lag_nsl;
    if (*e).lag_par {
        for j in 0..nsl {
            let sl = (*e).lag_slices.add(j);
            out_reserve(&mut *z, (*sl).z.olen);
            core::ptr::copy_nonoverlapping((*sl).z.obuf, (*z).obuf.add((*z).olen), (*sl).z.olen);
            (*z).olen += (*sl).z.olen;
            (*z).csize += (*sl).z.olen as u64;
            (*e).st.lits += (*sl).zst.lits;
            (*e).st.matches += (*sl).zst.matches;
            (*e).st.reps += (*sl).zst.reps;
            (*e).st.match_bytes += (*sl).zst.match_bytes;
            (*e).st.chunks += (*sl).zst.chunks;
            th_merge(&mut *z, &(*sl).z);
        }
        // The stream continues from the state of the last slice.
        let last = core::ptr::addr_of!((*(*e).lag_slices.add(nsl - 1)).z);
        core::ptr::copy_nonoverlapping(core::ptr::addr_of!((*last).m), core::ptr::addr_of_mut!((*z).m), 1);
        (*z).state = (*last).state;
        (*z).reps = (*last).reps;
        (*z).need_state_reset = false;
    }
    (*e).done = (*e).lag_end;
    (*e).last_in = (*e).lag_total;
    (*e).last_out = chunk_coded(&*z) - out_before + open_chunk_bytes(z);
    // Parallel range coding costs one state reset per slice: use it
    // for the next wave only if slices are large in compressed terms
    // (deterministic for a given thread count).
    (*e).par_encode = (chunk_coded(&*z) - out_before + open_chunk_bytes(z)) / nsl as u64
        >= (*e).par_min as u64;
    (*e).lag_nsl = 0;
    out_flush(e)
}

/// Range code the waiting wave now (before a window slide, a batch
/// decision or the end of the stream).
unsafe fn lag_drain(e: *mut Genc) -> i32 {
    if (*e).lag_nsl == 0 {
        return 0;
    }
    let z = core::ptr::addr_of_mut!((*e).z0);
    let out_before = chunk_coded(&*z);
    if (*e).lag_par {
        chunk_close(&*e, &mut *z, (*e).lag_w0);
    }
    (*e).enc_jobs = if (*e).lag_par { (*e).lag_nsl } else { 1 };
    (*e).wave_nsl = 0;
    pool_run((*e).pool.as_deref(), wave_job, e as *mut c_void, (*e).enc_jobs);
    lag_finish(e, out_before)
}

unsafe fn run_wave(e: *mut Genc) -> i32 {
    let z = core::ptr::addr_of_mut!((*e).z0);
    let w0 = ((*e).parsed - (*e).base) as usize;
    let total = ((*e).fill - (*e).parsed) as usize;
    if total == 0 {
        return 0;
    }
    if (*e).parsed - (*e).aged >= (1u64 << 30) {
        index_age(e);
    }

    let t0 = now_sec();
    let out_before = chunk_coded(&*z);
    let pool: Option<&Pool> = (*e).pool.as_deref();
    if let Some(pl) = pool {
        // The parser prices with the model as it stands now (the
        // end of the wave before the waiting one); then the checksum
        // of this wave and the range coding of the waiting wave go
        // to one pool thread for the duration of the wave.
        core::ptr::copy_nonoverlapping(core::ptr::addr_of!((*z).m), core::ptr::addr_of_mut!((*e).snap), 1);
        price_tables(e);
        (*e).bg_off = w0;
        (*e).bg_len = total;
        (*e).bg_encode = (*e).lag_nsl != 0 && !(*e).lag_par;
        pool_bg_start(pl, wave_bg_job, e as *mut c_void);
    } else {
        let data = core::slice::from_raw_parts((*e).buf.add(w0), total);
        (*e).crc = gxz_crc64(data, (*e).crc);
    }
    (*e).usize_ += total as u64;
    let t1 = now_sec();
    (*e).st.t_crc += t1 - t0;

    // Cut the pending segments into slices.
    let slice_size = (*e).slice_size;
    let nsl = (total + slice_size - 1) / slice_size;
    for j in 0..nsl {
        let sl = &mut *(*e).slices.add(j);
        sl.off = w0 + j * slice_size;
        sl.len = if j + 1 == nsl { total - j * slice_size } else { slice_size };
        sl.npieces = 0;
    }
    {
        let mut off = w0;
        for i in 0..(*e).nsegs {
            let seg = *(*e).segs.add(i);
            let mut len = seg.len as usize;
            while len > 0 {
                let j = (off - w0) / slice_size;
                let sl = &mut *(*e).slices.add(j);
                let send = sl.off + sl.len;
                let take = if len < send - off { len } else { send - off };
                piece_push(sl, off, take, seg.typ);
                off += take;
                len -= take;
            }
        }
        (*e).nsegs = 0;
    }

    // Stage 1: index
    let par_index = pool.is_some() && nsl > 1 && (*e).par_index;
    // Divergent regime (most bytes of the previous wave were novel or
    // weakly matched): the whole wave goes onto the fine grid before
    // parsing, so that its slices can anchor on each other and on
    // themselves; otherwise the coarse grid first and the fine grid for
    // weak bytes afterwards.
    let fine_pre = (*e).fine_pre;
    // Coarse step of this wave: slices of one wave see each other only
    // through the coarse grid, so waves of several slices keep the
    // denser one (at most every 16th position).
    // Several slices: at most the multi-slice step; and the dense step
    // (16) when the wave holds more than two tar members per slice
    // (small genomes: the nearest relatives of most genomes are then in
    // the same wave and visible through this grid only).
    (*e).wave_c_log = (*e).c_log;
    if nsl > 1 && (*e).c_log > (*e).c_log_mt {
        (*e).wave_c_log = if (*e).wave_members > 2 * nsl && (*e).c_log_mt > 4 { 4 } else { (*e).c_log_mt };
    }
    if (*e).wave_c_log < (*e).s_log {
        (*e).wave_c_log = (*e).s_log;
    }
    (*e).wave_members = 0;
    (*e).incr = nsl == 1 && (*e).incr_ok;
    (*e).wave_sw_probes = if nsl > 1 { (*e).sw_probes_coarse_mt } else { (*e).sw_probes_coarse };
    if par_index {
        // Hash in parallel per slice, insert in parallel per bucket
        // range.
        (*e).ix_nsl = nsl;
        (*e).ix_sorted = false;
        let tc0 = now_sec();
        pool_run(pool, collect_coarse_job, e as *mut c_void, nsl);
        (*e).st.t_collect += now_sec() - tc0;
        pool_run(pool, index_apply_job, e as *mut c_void, pool.unwrap().nthreads as usize);
        pool_run(pool, index_chain_job, e as *mut c_void, nsl);
    }
    if !(*e).incr {
        for j in 0..nsl {
            let sl = (*e).slices.add(j);
            for i in 0..(*sl).npieces {
                let pc = *(*sl).pieces.add(i);
                if pc.typ != SEG_DNA {
                    continue;
                }
                if !par_index {
                    index_piece(&*e, pc.off, pc.len, if fine_pre { (*e).s_log } else { (*e).wave_c_log });
                }
                if pc.len >= 2 * CS_K as usize && pc.off > 0 && *(*e).buf.add(pc.off - 1) == b'\n' {
                    cs_insert(e, pc.off);
                }
            }
        }
    }
    let t2 = now_sec();
    (*e).st.t_index += t2 - t1;

    // Stage 2: parse. With a pool, the wave parsed before this one is
    // range coded at the same time; the parser then prices with the
    // model as it stands now (the end of the wave before that one).
    let mut lag_ret = 0;
    if pool.is_some() {
        // A waiting wave that is coded per slice (state resets) has
        // its coding jobs here; one that goes through the main
        // encoder is being coded by the background job.
        (*e).enc_jobs = if (*e).lag_nsl != 0 && (*e).lag_par { (*e).lag_nsl } else { 0 };
        if (*e).enc_jobs != 0 {
            chunk_close(&*e, &mut *z, (*e).lag_w0);
        }
        (*e).wave_nsl = nsl;
        let side = if (*e).side_job.is_some() { (*e).side_jobs } else { 0 };
        pool_run(pool, wave_job, e as *mut c_void, (*e).enc_jobs + nsl + side);
    } else {
        pool_run(pool, parse_job, e as *mut c_void, nsl);
    }
    for j in 0..nsl {
        (*e).st.lookups += (*(*e).slices.add(j)).lookups;
        (*e).st.cands += (*(*e).slices.add(j)).cands;
    }
    let t2b = now_sec();
    let mut weak = 0u64;
    let mut dna = 0u64;
    if par_index && !fine_pre {
        (*e).ix_sorted = true;
        pool_run(pool, collect_fine_job, e as *mut c_void, nsl);
        pool_run(pool, index_apply_job, e as *mut c_void, pool.unwrap().nthreads as usize);
        pool_run(pool, index_chain_job, e as *mut c_void, nsl);
    }
    for j in 0..nsl {
        let sl = (*e).slices.add(j);
        (*e).st.text_bytes += (*sl).text_bytes;
        (*e).st.text_out += (*sl).text_price >> (PRICE_SHIFT + 3);
        (*e).st.demoted += (*sl).demoted;
        if !par_index && !fine_pre && !(*e).incr {
            index_slice_fine(&*e, sl, false);
        }
        weak += (*sl).weak_bytes;
        dna += (*sl).dna_bytes;
    }
    (*e).fine_pre = (*e).fine_pre_pct <= 100 && weak * 100 > dna * (*e).fine_pre_pct as u64;
    let t2c = now_sec();
    (*e).st.t_fine += t2c - t2b;
    // The text of the wave joins the global arena (same spans as the
    // text tokens: pieces cut at 1 MiB).
    for j in 0..nsl {
        let sl = (*e).slices.add(j);
        for i in 0..(*sl).npieces {
            let pc = *(*sl).pieces.add(i);
            if pc.typ != SEG_TEXT {
                continue;
            }
            let mut o = 0usize;
            while o < pc.len {
                let n = if pc.len - o > (1usize << 20) { 1usize << 20 } else { pc.len - o };
                let gta = &mut *core::ptr::addr_of_mut!((*e).gta);
                let si = ta_append(gta, (pc.off as u64 + o as u64).wrapping_add((*e).base),
                    (*e).buf.add(pc.off + o), n, true);
                let a0 = (*gta.spans.add(si)).aoff;
                let mut x = 0u32;
                while (x as usize) + 3 <= n {
                    ta_insert(gta, a0 + x, n - x as usize);
                    x += 1;
                }
                o += n;
            }
        }
    }
    let t3 = now_sec();
    (*e).st.t_arena += t3 - t2c;
    (*e).st.t_parse += t2b - t2;

    if let Some(pl) = pool {
        // The background job (checksum; range coding of the waiting
        // wave) ends before the slice sets are swapped. Stage 3 of
        // this wave then runs with the next wave.
        pool_bg_wait(pl);
        if (*e).lag_nsl != 0 {
            lag_ret = lag_finish(e, out_before);
        }
        let sw = (*e).slices;
        (*e).slices = (*e).lag_slices;
        (*e).lag_slices = sw;
        (*e).lag_nsl = nsl;
        (*e).lag_total = total as u64;
        (*e).lag_w0 = w0;
        (*e).lag_end = (*e).fill;
        (*e).lag_par = (*e).par_encode && nsl > 1;
        (*e).parsed = (*e).fill;
        if (*e).cur_nslices < (*e).nslices {
            (*e).cur_nslices = if (*e).cur_nslices * 2 < (*e).nslices { (*e).cur_nslices * 2 } else { (*e).nslices };
        }
        return lag_ret;
    }

    // Stage 3: encode
    for j in 0..nsl {
        encode_slice(&*e, &mut *z, (*e).slices.add(j));
    }
    (*e).last_in = total as u64;
    (*e).last_out = chunk_coded(&*z) - out_before + open_chunk_bytes(z);
    (*e).done = (*e).fill;
    (*e).parsed = (*e).fill;
    // Price model of the next wave.
    core::ptr::copy_nonoverlapping(core::ptr::addr_of!((*z).m), core::ptr::addr_of_mut!((*e).snap), 1);
    price_tables(e);
    let t4 = now_sec();
    (*e).st.t_encode += t4 - t3;

    out_flush(e)
}

unsafe fn feed(e: *mut Genc, typ: u8, mut data: *const u8, mut n: usize) -> i32 {
    let z = core::ptr::addr_of_mut!((*e).z0);
    while n > 0 {
        let wave = (*e).slice_size * (*e).cur_nslices as usize;
        let mut pending = ((*e).fill - (*e).parsed) as usize;
        if pending >= wave {
            let tw = now_sec();
            let wr = run_wave(e);
            (*e).st.t_wave += now_sec() - tw;
            if wr != 0 {
                return -1;
            }
            pending = 0;
        }
        let mut take = wave - pending;
        if take > n {
            take = n;
        }

        let mut foff = ((*e).fill - (*e).base) as usize;
        if foff + take > (*e).cap {
            // Slide: keep the dictionary before `done` plus the
            // pending bytes (a wave waiting for range coding goes
            // out first, so that no stored offset moves).
            if lag_drain(e) != 0 {
                return -1;
            }
            let doff = ((*e).done - (*e).base) as usize;
            let keep_from = if doff > (*e).hist { doff - (*e).hist } else { 0 };
            core::ptr::copy((*e).buf.add(keep_from), (*e).buf, foff - keep_from);
            (*e).base += keep_from as u64;
            foff -= keep_from;
            if (*z).chunk_open {
                (*z).chunk_off -= keep_from;
            }
        }

        core::ptr::copy_nonoverlapping(data, (*e).buf.add(foff), take);
        (*e).fill += take as u64;
        let nsegs = (*e).nsegs;
        if nsegs > 0 && (*(*e).segs.add(nsegs - 1)).typ == typ {
            (*(*e).segs.add(nsegs - 1)).len += take as u64;
        } else {
            if (*e).nsegs == (*e).segs_cap {
                (*e).segs_cap = (*e).segs_cap * 2 + 1024;
                (*e).segs = xrealloc((*e).segs, (*e).segs_cap * core::mem::size_of::<Seg>());
            }
            *(*e).segs.add(nsegs) = Seg { len: take as u64, typ };
            (*e).nsegs += 1;
        }
        data = data.add(take);
        n -= take;
    }
    0
}

const DNA_LINE_MIN: usize = 64;

/// Classify lines and feed them: '>' headers and short lines are text,
/// longer lines are DNA (their LF goes to the following text span). The
/// classes only select the parser; every byte value is coded exactly.
unsafe fn feed_lines(e: *mut Genc, data: &[u8]) -> i32 {
    let len = data.len();
    let dp = data.as_ptr();
    let mut ret = 0;
    let mut p = 0usize;
    while ret == 0 && p < len {
        let nl = memchr_nl(&data[p..]);
        let le = match nl { Some(i) => p + i, None => len };
        let next = if nl.is_some() { le + 1 } else { len };
        if data[p] == b'>' || le - p < DNA_LINE_MIN {
            ret = feed(e, SEG_TEXT, dp.add(p), next - p);
        } else {
            ret = feed(e, SEG_DNA, dp.add(p), le - p);
            if ret == 0 && next > le {
                ret = feed(e, SEG_TEXT, dp.add(le), next - le);
            }
        }
        p = next;
    }
    ret
}

extern "C" {
    fn memchr(s: *const c_void, c: i32, n: usize) -> *mut c_void;
}

#[inline(always)]
fn memchr_nl(s: &[u8]) -> Option<usize> {
    // The C library's memchr, as in C.
    let r = unsafe { memchr(s.as_ptr() as *const c_void, b'\n' as i32, s.len()) };
    if r.is_null() {
        None
    } else {
        Some(r as usize - s.as_ptr() as usize)
    }
}

/// Raw stream: bytes without tar framing (gxz_archive.add_raw).
unsafe fn genc_add_raw(e: *mut Genc, data: &[u8]) -> i32 {
    let t0 = now_sec();
    let ret = feed_lines(e, data);
    (*e).st.t_feed += now_sec() - t0;
    ret
}

unsafe fn genc_add(e: *mut Genc, name: &[u8], data: &[u8]) -> i32 {
    let t0 = now_sec();

    (*e).wave_members += 1;
    let cap = gxz_api::tar_header_cap(name.len());
    let hdr: *mut u8 = xmalloc(cap);
    let hlen = gxz_api::tar_header(core::slice::from_raw_parts_mut(hdr, cap), name, data.len() as u64);
    let mut ret = feed(e, SEG_TEXT, hdr, hlen);
    xfree(hdr);

    if ret == 0 {
        ret = feed_lines(e, data);
    }

    if ret == 0 && (data.len() & 511) != 0 {
        static ZEROS: [u8; 512] = [0; 512];
        ret = feed(e, SEG_TEXT, ZEROS.as_ptr(), 512 - (data.len() & 511));
    }
    (*e).st.t_feed += now_sec() - t0;
    ret
}

unsafe fn genc_emitted(e: *mut Genc, limit: u64) -> u64 {
    let z = core::ptr::addr_of_mut!((*e).z0);
    if !(*z).rx.is_null() {
        rx_flush(&mut *z);
    }
    let pending = (*e).fill - (*e).done;
    if pending > 0 {
        // Estimate the compressed size of the buffered input from
        // the ratio so far (2 bits per byte before any output) and
        // encode it now if the batch limit may have been reached.
        let out = (*e).emitted + (*z).olen as u64;
        let inb = (*e).done;
        let mut est = if inb > 0 && out < inb { pending / (inb / (out + 1) + 1) } else { pending / 4 };
        // The wave coded last says more about the buffered input
        // than the archive as a whole (a run of novel genomes
        // compresses many times worse than the average): take
        // twice its ratio when that gives more.
        if (*e).last_in > 0 {
            let recent = (2 * pending).wrapping_mul((*e).last_out) / (*e).last_in;
            if recent > est {
                est = recent;
            }
        }
        if est > pending {
            est = pending;
        }
        if out + est + (64u64 << 10) >= limit {
            if run_wave(e) != 0 || lag_drain(e) != 0 {
                gxz_api::die!("write error");
            }
        }
    }
    // (again: the waves coded just now may have closed chunks)
    if !(*z).rx.is_null() {
        rx_flush(&mut *z);
    }
    (*e).emitted + (*z).olen as u64 + open_chunk_bytes(z)
}

unsafe fn genc_finish(e: *mut Genc) -> i32 {
    let z = core::ptr::addr_of_mut!((*e).z0);
    static ZEROS: [u8; 1024] = [0; 1024];
    let mut ret = if (*e).raw { 0 } else { feed(e, SEG_TEXT, ZEROS.as_ptr(), ZEROS.len()) };
    if ret == 0 {
        ret = run_wave(e);
    }
    if ret == 0 {
        ret = lag_drain(e);
    }

    if ret == 0 {
        let zz = &mut *z;
        chunk_close(&*e, zz, ((*e).done - (*e).base) as usize);
        out_reserve(zz, 64);
        *zz.obuf.add(zz.olen) = 0x00; // LZMA2 end marker
        zz.olen += 1;
        zz.csize += 1;

        // Block padding, check, index, stream footer.
        let mut pad = (4 - (zz.csize & 3)) & 3;
        while pad > 0 {
            *zz.obuf.add(zz.olen) = 0;
            zz.olen += 1;
            pad -= 1;
        }
        for i in 0..8 {
            *zz.obuf.add(zz.olen) = ((*e).crc >> (8 * i)) as u8;
            zz.olen += 1;
        }

        let idx = xz::index(xz::unpadded_size((*e).block_header_size, zz.csize), (*e).usize_);
        let isize = idx.len();
        out_reserve(zz, isize + 64);
        core::ptr::copy_nonoverlapping(idx.as_ptr(), zz.obuf.add(zz.olen), isize);
        zz.olen += isize;

        xz::stream_footer(core::slice::from_raw_parts_mut(zz.obuf.add(zz.olen), xz::STREAM_HEADER_SIZE),
            isize as u64);
        zz.olen += xz::STREAM_HEADER_SIZE;
        ret = out_flush(e);
    }

    if (*e).z0.th_on {
        let z = &(*e).z0;
        eprintln!("gxz: token hash tok={:016x} sym={:016x}", z.th_tok, z.th_sym);
    }
    if (*e).verbose != 0 && !(*e).z0.rx.is_null() && !(*(*e).z0.rx).exact {
        let rx = &*(*e).z0.rx;
        eprintln!("gxz: planned chunks: K={} real={} estimate={} ({:.4}%), largest real - estimate {} B; \
            range pass {:.3} s for {} records ({:.2} ns each)",
            rx.k, rx.real_sum, rx.est_sum,
            100.0 * (rx.real_sum as f64 / rx.est_sum.max(1) as f64 - 1.0), rx.worst,
            rx.t_range, rx.recs, 1e9 * rx.t_range / rx.recs.max(1) as f64);
    }
    if (*e).verbose != 0 {
        let s = &(*e).st;
        eprintln!(
            "gxz: in={} out={} lits={} matches={} reps={} match_bytes={} chunks={} demoted={}\n\
             gxz: text_in={} text_est={} lookups={} cands={}\n\
             gxz: time feed(total)={:.2} crc={:.2} index={:.2} parse={:.2} fine={:.2} arena={:.2} encode={:.2} collect={:.2} s",
            (*e).usize_, (*e).emitted, s.lits, s.matches, s.reps, s.match_bytes, s.chunks,
            s.demoted, s.text_bytes, s.text_out, s.lookups, s.cands, s.t_feed, s.t_crc,
            s.t_index, s.t_parse, s.t_fine, s.t_arena, s.t_encode, s.t_collect
        );
        eprintln!(
            "gxz: time waves={:.2} read-ahead job={:.2} feed outside waves={:.2} s",
            s.t_wave, s.t_side, s.t_feed - s.t_wave
        );
    }

    if (*e).verbose > 1 {
        const LAB: [&str; 8] = ["1", "2-4", "5-16", "17-64", "65-256", "257-1k", "1k-8k", ">8k"];
        let st = &*(*z).st;
        for b in 0..8 {
            eprintln!(
                "gxz: len {:<7} litruns={} ({} B)  non-rep0 matches={} ({} B)",
                LAB[b], st.lit_hist[b][0], st.lit_hist[b][1], st.mat_hist[b][0], st.mat_hist[b][1]
            );
        }
    }

    genc_free(e);
    ret
}

/// The part of genc_finish that frees the instance (also used when an
/// archive is dropped without finish).
unsafe fn genc_free(e: *mut Genc) {
    // Join the pool first: no job may run while memory is released.
    let pool = core::ptr::replace(core::ptr::addr_of_mut!((*e).pool), None);
    let nthreads = pool.as_ref().map(|p| p.nthreads).unwrap_or(0);
    pool_destroy(pool);
    for w in 0..2 {
        let set = if w == 0 { (*e).slices } else { (*e).lag_slices };
        if set.is_null() {
            continue;
        }
        for j in 0..(*e).nslices as usize {
            let s = &mut *set.add(j);
            xfree(s.pieces);
            xfree(s.toks);
            xfree(s.ftoks);
            if !s.ixp.is_null() {
                for t in 0..nthreads as usize {
                    xfree(*s.ixp.add(t));
                }
                xfree(s.ixp);
                xfree(s.nixp);
                xfree(s.ixp_cap);
            }
            xfree(s.z.cbuf);
            xfree(s.z.obuf);
            xfree(s.dp);
            xfree(s.dp_edges);
            xfree(s.dk_slot);
            xfree(s.dk_cand);
            xfree(s.dp_hd);
            xfree(s.dp_hl);
            if !s.dp.is_null() {
                ta_free(&mut s.lta);
            }
        }
        xfree(set);
    }
    xfree((*e).segs);
    xfree((*e).buf);
    xfree((*e).dt_mem);
    xfree((*e).dt_big_mem);
    xfree((*e).dt_prev);
    xfree((*e).head);
    xfree((*e).chain);
    xfree((*e).cs_head);
    xfree((*e).cs_pos);
    xfree((*e).cs_prev);
    ta_free(&mut *core::ptr::addr_of_mut!((*e).gta));
    xfree((*e).z0.cbuf);
    xfree((*e).z0.obuf);
    rx_free((*e).z0.rx);
    core::ptr::drop_in_place(core::ptr::addr_of_mut!((*e).side_job));
    xfree(e);
}

////////////////////////////////////////////////////////////////////////
// gxz_genome_open
////////////////////////////////////////////////////////////////////////

extern "C" {
    fn sysconf(name: i32) -> i64;
}
#[cfg(target_os = "macos")]
const SC_PHYS_PAGES: i32 = 200;
#[cfg(target_os = "macos")]
const SC_PAGESIZE: i32 = 29;
#[cfg(not(target_os = "macos"))]
const SC_PHYS_PAGES: i32 = 85;
#[cfg(not(target_os = "macos"))]
const SC_PAGESIZE: i32 = 30;

static WARNED: AtomicBool = AtomicBool::new(false);

/// The archive interface over the engine.
pub struct GenomeArchive<'a> {
    e: *mut Genc,
    _out: core::marker::PhantomData<&'a mut (dyn Write + Send)>,
}

impl<'a> gxz_api::Archive for GenomeArchive<'a> {
    fn add(&mut self, name: &[u8], data: &[u8]) -> i32 {
        unsafe { genc_add(self.e, name, data) }
    }
    fn add_raw(&mut self, data: &[u8]) -> i32 {
        unsafe { genc_add_raw(self.e, data) }
    }
    fn emitted(&mut self, limit: u64) -> u64 {
        unsafe { genc_emitted(self.e, limit) }
    }
    fn finish(&mut self) -> i32 {
        if self.e.is_null() {
            return -1;
        }
        let e = core::mem::replace(&mut self.e, core::ptr::null_mut());
        unsafe { genc_finish(e) }
    }
}

impl<'a> Drop for GenomeArchive<'a> {
    fn drop(&mut self) {
        if !self.e.is_null() {
            unsafe { genc_free(self.e) };
            self.e = core::ptr::null_mut();
        }
    }
}

#[cold]
fn invalid() -> ! {
    gxz_api::die!("invalid tuning parameters")
}

/// gxz_genome_open with resolved settings.
pub unsafe fn genome_open_settings<'a>(out: gxz_api::Out<'a>, opts: &Opts, s: &Settings)
    -> Box<dyn gxz_api::Archive + 'a>
{
    let e: *mut Genc = xcalloc(1, core::mem::size_of::<Genc>());
    let out_ptr: *mut (dyn Write + Send + 'a) = out;
    core::ptr::addr_of_mut!((*e).out).write(core::mem::transmute::<
        *mut (dyn Write + Send + 'a),
        *mut (dyn Write + Send + 'static),
    >(out_ptr));
    core::ptr::addr_of_mut!((*e).side_job).write(opts.side_job.clone());
    let ea = &mut *e;
    let z = core::ptr::addr_of_mut!(ea.z0);
    (*z).st = core::ptr::addr_of_mut!(ea.st);
    ea.raw = opts.raw;
    ea.verbose = opts.verbose;
    ea.side_jobs = if opts.side_jobs > 0 { opts.side_jobs as usize } else { 1 };

    // Presets: --small = uniform fine sampling and exhaustive probing;
    // default = adaptive index density; --fast = sparser sampling, fewer
    // candidates, shorter text look-ahead, sparse probing of novel runs.
    // All values come from the resolver (gxz-tune: shared defaults,
    // preset, data mode, --tune, derived values); the comments of
    // gxz_enc.c say why the defaults are what they are.
    let v = &s.v;
    ea.k = v[0];
    // Fine grid: every 4th position; --fast every 16th.
    ea.s_log = v[1];
    // Coarse grid: every 16th position (default), every 64th for --fast
    // in waves of one slice (every 16th in waves of several slices, see
    // run_wave), none for --small.
    ea.c_log = v[18];
    if ea.c_log < ea.s_log {
        ea.c_log = ea.s_log;
    }
    // Waves of several slices: coarse grid at most every 32nd position
    // (--fast; every 16th for the other presets and for waves of small
    // genomes, see run_wave).
    ea.c_log_mt = v[28];
    if ea.c_log_mt < ea.s_log {
        ea.c_log_mt = ea.s_log;
    }
    ea.wave_c_log = ea.c_log;
    ea.fine_max = v[19];
    // 2^25 buckets (128 MiB): on divergent data the index holds up to
    // 2^24 live entries, and shorter chains outweigh the larger table.
    ea.hbits = v[2];
    // --small: 64 index candidates per probe and a horizon of 4096
    // bytes for their comparison (settings found by the supervisor's
    // reviewer, GPT Astra 6.3, on 2026-12-15).
    ea.max_cands = v[3];
    // DNA has no byte alignment (pb=0); lc=4 lets the literal coder see
    // whether the previous base was T (A, C, G share the high nibble).
    ea.lc = v[4];
    ea.lp = v[5];
    ea.pb = v[6];
    // One 4 MiB slice per wave at -T1; with a pool, three 2 MiB slices
    // per thread (see nslices below).
    ea.slice_size = (v[7] as usize) << 20;
    ea.min_match = v[8];
    ea.diag_limit = v[9];
    ea.diag_accept = v[10];
    ea.diag_pen = v[15];
    ea.demote_max = v[11];
    ea.switch_len = v[16];
    ea.horizon = v[17];
    ea.accel_after = v[20] as usize;
    if ea.accel_after == 0 {
        ea.accel_after = usize::MAX / 16;
    }
    // --fast: a diagonal that covers fewer than 32 bytes is taken as a
    // chance hit inside a novel run and leaves the probe step sparse.
    ea.accel_keep = v[31] as usize;
    ea.sw_backoff = v[21];
    // A re-probe check covers one fine step; --fast half of one.
    ea.sw_probes = v[22];
    // After a long copy a re-probe check covers one coarse step (at most
    // 32 positions in waves of several slices, whose step is 16).
    ea.sw_probes_coarse = v[23];
    ea.sw_probes_coarse_mt = if ea.sw_probes_coarse < 32 { ea.sw_probes_coarse } else { 32 };
    if ea.sw_probes_coarse_mt < (1u32 << ea.c_log_mt) && (1u32 << ea.c_log_mt) <= ea.sw_probes_coarse {
        ea.sw_probes_coarse_mt = 1u32 << ea.c_log_mt;
    }
    ea.par_min = (v[24] as usize) << 10;
    ea.par_index = v[25] != 0;
    ea.fine_pre_pct = v[29];
    ea.incr_ok = v[30] != 0;
    // --fast: text of earlier waves is searched only where the text of
    // the current slice offers no match at all.
    ea.text_gta_skip = v[26];
    if ea.sw_probes < 1 || ea.sw_probes as usize > crate::parse_dna::SW_PROBES_MAX
        || ea.sw_probes_coarse < 1 || ea.sw_probes_coarse as usize > crate::parse_dna::SW_PROBES_MAX
    {
        invalid();
    }
    // Default and --small: optimal parse of all DNA outside long copies
    // with nearest-occurrence tables (see dt_gather and dp_block), at
    // -T1 (waves of one slice). --fast keeps the Stage 1 parser.
    ea.dna_dp = s.optimal;
    if s.parser_switched {
        // The optimal parse follows the coder in stream order and is
        // not available to waves of several slices yet.
        // Said once per run, also without -v: the size targets of
        // these presets hold at -T1 only.
        if !WARNED.swap(true, Ordering::Relaxed) {
            eprintln!("gxz: warning: with -T<N>, N > 1, the default and --small presets use the wave \
                parser of --fast: the archive is larger than at -T1 and outside the preset's size target");
        }
    }
    // Longest seed: 13 bases (table of 4^13 entries, 256 MiB).
    ea.dt_kmax = v[33];
    // Seed lengths with a table of their own, as a bit mask (bit k);
    // kmax - 2, kmax - 1 and kmax share the big table.
    let ksmask = v[34];
    ea.dt_nsm = 0;
    let mut k = 3u32;
    while k + 3 <= ea.dt_kmax && k < 16 {
        if ksmask & (1u32 << k) != 0 {
            if ea.dt_nsm as usize >= DT_NK_MAX {
                // (C writes past dt_ks here and then fails the dt_nk
                // check below.)
                invalid();
            }
            ea.dt_ks[ea.dt_nsm as usize] = k;
            ea.dt_nsm += 1;
        }
        k += 1;
    }
    ea.dt_nk = ea.dt_nsm + 3;
    ea.dt_kmin = if ea.dt_nsm > 0 { ea.dt_ks[0] } else { ea.dt_kmax.wrapping_sub(2) };
    // Shortest region that is parsed optimally; matches of the DNA
    // parser from dna_anchor bytes on are kept as they are (0: only
    // literal runs are parsed).
    ea.dna_dp_min = v[35];
    ea.dna_nice = v[36];
    ea.dk_ins = v[37];
    ea.dna_anchor = v[38];
    ea.dna_lr = v[39] != 0;
    ea.text_live = v[40] != 0;
    // Occurrences of the longest seed tried beyond the nearest one
    // (chain of earlier occurrences, 256 MiB): 0 = none.
    ea.dt_chain = if ea.dna_dp { v[42] } else { 0 };
    // Text (default preset): the longest match of the previous
    // position, one byte shorter, is taken over when it has at least
    // 16 bytes left, and the chains are not searched there.
    ea.text_inherit = v[46];
    ea.text_inh_div = v[47];
    if ea.dt_kmax < 6 || ea.dt_kmax as usize > DT_KMAX_MAX || ea.dt_nk as usize > DT_NK_MAX
        || ea.dna_dp_min < 1 || ea.dna_nice < 8
    {
        invalid();
    }
    ea.text_nice = v[13];
    ea.text_depth = v[14];
    // 6-byte chain: 128 entries.
    ea.text_depth2 = v[41];
    if ea.text_nice < 4 {
        ea.text_nice = 4;
    }
    if ea.k < 8 || ea.k > 16 || ea.s_log > 6 || ea.hbits < 16 || ea.hbits > 28
        || ea.lc + ea.lp > 4 || ea.pb > 4 || ea.max_cands < 1 || ea.diag_accept < 2
        || ea.slice_size < (1usize << 16)
    {
        invalid();
    }
    // History kept in the window. Up to 64 MiB back every index works;
    // beyond that only the nearest-occurrence seed tables do.
    ea.hist = s.hist as usize;
    if opts.verbose != 0 {
        let req = if s.hist_auto { "auto".to_string() } else { format!("{} MiB", v[43]) };
        eprintln!(
            "gxz: settings\tpreset={}{}\tparser={}\thistory requested={}\teffective={} MiB\tdictionary declared={} MiB",
            match opts.mode {
                gxz_api::Mode::Fast => "fast",
                gxz_api::Mode::Small => "small",
                gxz_api::Mode::Default => "default",
            },
            if s.custom { " (custom)" } else { "" },
            if s.optimal { "optimal" } else { "wave" },
            req,
            s.hist >> 20,
            gxz_tune::gxz_dict_encoded(s.hist) >> 20
        );
    }
    ea.ring_bits = 27 - ea.s_log;
    // One slice per pool thread.
    ea.nslices = (if opts.pool_threads > 0 { opts.pool_threads } else { opts.threads }) as u32;
    // Three slices per pool thread: smaller parse jobs pack better
    // around the single range-coding and read-ahead jobs of a wave.
    if ea.nslices > 1 {
        ea.nslices = ea.nslices.wrapping_mul(v[12]);
    }
    if ea.slice_size * ea.nslices as usize > (GXZ_DICT_SIZE as usize / 2) {
        ea.slice_size = (GXZ_DICT_SIZE as usize / 2) / ea.nslices as usize;
    }
    ea.pb_mask = (1u32 << ea.pb) - 1;
    ea.lp_mask = (1u32 << ea.lp) - 1;

    // Window: one dictionary of history, slide space and one wave.
    ea.slide = if ea.dna_dp { 32usize << 20 } else { GXZ_DICT_SIZE as usize * 2 };
    if v[44] != 0 {
        ea.slide = (v[44] as usize) << 20; // tune 44 = MiB
    }
    if ea.slide < ea.hist / 4 {
        ea.slide = ea.hist / 4; // a slide moves the whole history
    }
    ea.cap = ea.hist + ea.slide + ea.slice_size * ea.nslices as usize;
    ea.buf = xmalloc(ea.cap + 64);
    ea.slices = xcalloc(ea.nslices as usize, core::mem::size_of::<Slice>());
    ea.lag_slices = xcalloc(ea.nslices as usize, core::mem::size_of::<Slice>());
    if opts.pool_threads > 1 {
        core::ptr::addr_of_mut!(ea.pool).write(Some(pool_create(opts.pool_threads as u32)));
    }
    ea.live = ea.dna_dp;
    if ea.dna_dp {
        let mut tot = 1usize;
        for j in 0..ea.dt_nsm as usize {
            tot += 1usize << (2 * ea.dt_ks[j]);
        }
        ea.dt_mem = xcalloc(tot, 4);
        tot = 0;
        for j in 0..ea.dt_nsm as usize {
            ea.dt[ea.dt_ks[j] as usize] = ea.dt_mem.add(tot);
            tot += 1usize << (2 * ea.dt_ks[j]);
        }
        let bn = 4usize << (2 * ea.dt_kmax);
        ea.dt_big_mem = xcalloc(bn + 64, 1);
        ea.dt_big = ea.dt_big_mem.add((64 - (ea.dt_big_mem as usize & 63)) % 64) as *mut u32;
        if ea.dt_chain > 0 {
            // The chain reaches back over one ring of positions:
            // 64 MiB, or the whole history where that is longer.
            // It costs 4 bytes per position: at most a quarter of the
            // physical memory (tune 45: at most that many MiB).
            ea.dt_ring = GXZ_DICT_SIZE;
            if ea.hist > GXZ_DICT_SIZE as usize {
                let mut r = ea.hist;
                let mut lim = 1500usize << 20;
                let pages = sysconf(SC_PHYS_PAGES);
                let psize = sysconf(SC_PAGESIZE);
                if pages > 0 && psize > 0 {
                    let q = (pages as u64) * (psize as u64) / 16;
                    if lim as u64 > q {
                        lim = q as usize;
                    }
                }
                if s.src[45] == GXZ_SRC_USER {
                    lim = (v[45] as usize) << 20;
                }
                if r > lim {
                    r = lim;
                }
                if r > GXZ_DICT_SIZE as usize {
                    ea.dt_ring = r as u32;
                }
            }
            ea.dt_prev = xcalloc(ea.dt_ring as usize, 4);
        }
    }
    ea.head = xcalloc(1usize << ea.hbits, 4);
    ea.chain = xcalloc(1usize << ea.ring_bits, 4);
    ea.cs_head = xcalloc(1usize << CS_HBITS, 4);

    ta_init(&mut *core::ptr::addr_of_mut!(ea.gta), 1u32 << 22, 16, ea.text_depth2 != 0);
    ea.cur_nslices = 1;
    {
        let pr = mp(&ea.snap);
        for i in 0..MODEL_PROBS {
            *pr.add(i) = PROB_INIT;
        }
    }
    ea.pb_mask = (1u32 << ea.pb) - 1;
    price_tables(e);

    let ea = &mut *e;
    let z = &mut ea.z0;
    z.cbuf = xmalloc(LZMA2_CMAX + 1024);
    z.ocap = 1usize << 20;
    z.obuf = xmalloc(z.ocap);
    z.first_chunk = true;
    z.need_state_reset = true;
    z.th_on = std::env::var_os("GXZ_TOKEN_HASH").map_or(false, |v| v == "1");
    th_reset(z);
    // tune 27: model pass apart from range coding (see enc.rs). Without
    // --tune=27, the development variable GXZ_RC takes the same values
    // (so that test suites can run with another coder unchanged).
    let mut rcm = s.v[27];
    if rcm == 0 {
        if let Some(v) = std::env::var_os("GXZ_RC") {
            rcm = match v.to_str().and_then(|x| x.parse::<u32>().ok()) {
                Some(m) if m < 16 => m,
                _ => gxz_api::die!("GXZ_RC: a value 0...15 (see --tune=27)"),
            };
        }
    }
    z.nosplit = rcm & 8 != 0;
    if rcm & 7 != 0 {
        let rx = rx_new(&*e, rcm);
        rx_attach(z, rx);
    }

    // .xz Stream Header and Block Header
    xz::stream_header(core::slice::from_raw_parts_mut(z.obuf, xz::STREAM_HEADER_SIZE));
    z.olen = xz::STREAM_HEADER_SIZE;
    // (liblzma rounds the dictionary up to the next size LZMA2 can
    // declare.)
    ea.dict_size = ea.hist as u32;
    let bh = xz::block_header(core::slice::from_raw_parts_mut(z.obuf.add(z.olen), 16), ea.dict_size);
    ea.block_header_size = bh as u32;
    z.olen += bh;

    Box::new(GenomeArchive { e, _out: core::marker::PhantomData })
}
