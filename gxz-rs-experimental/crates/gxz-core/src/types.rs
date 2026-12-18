// SPDX-License-Identifier: MIT
//
// Engine state of gxz_enc.c ("Engine state"). The structures are
// allocated zeroed with calloc, as in C (all-zero bytes are their initial
// state: null pointers, false, 0).

use crate::model::{LzmaModel, Rc, Rw, MATCH_MAX};
use crate::pool::Pool;
use gxz_api::SideJob;
use std::io::Write;

pub const SEG_TEXT: u8 = 0;
pub const SEG_DNA: u8 = 1;

pub const TOK_TEXT: u32 = u32::MAX;

// Nearest-occurrence tables for novel DNA (see dt_gather): longest seed
// and largest number of seed lengths.
pub const DNA_PL_N: u32 = 64; // lengths below this get a block-local price
pub const DT_KMAX_MAX: usize = 14;
pub const DT_NK_MAX: usize = 10;

#[derive(Clone, Copy)]
#[repr(C)]
pub struct Tok {
    pub len: u32,
    pub dist: u32, // 0 = literal run, TOK_TEXT = text span, else distance
}

#[derive(Clone, Copy)]
#[repr(C)]
pub struct Seg {
    pub len: u64,
    pub typ: u8,
}

#[derive(Clone, Copy)]
#[repr(C)]
pub struct Piece {
    pub off: usize, // buffer offset
    pub len: usize,
    pub typ: u8,
}

#[derive(Clone, Copy)]
#[repr(C)]
pub struct Tspan {
    pub abs: u64,
    pub aoff: u32,
    pub len: u32,
}

#[derive(Clone, Copy)]
#[repr(C)]
pub struct DpNode {
    pub price: u32,
    pub dist: u32, // 0 = literal; with len == 1: short rep
    pub reps: [u32; 4],
    pub len: u16,
    pub state: u8,
    // Two-step moves (see dp_relax2): lr = the edge is a literal followed
    // by a match of len at dist = rep0; pre != 0 = and before the literal
    // a match of pre bytes at the same distance.
    pub lr: u8,
    pub pre: u16,
}

/// Compact copy of text spans (tar headers, FASTA headers) with hash
/// chains over 3-byte prefixes. One global arena holds the text of the
/// previous waves; every slice has a local one for its own text.
#[repr(C)]
pub struct Tarena {
    pub ta: *mut u8,
    pub len: u32,
    pub cap: u32,
    pub init: u32, // bytes of ta written at least once (see TA_PAD)
    pub spans: *mut Tspan,
    pub nspans: usize,
    pub spans_cap: usize,
    pub blk: *mut u32, // arena block (32 B) -> span index
    // Occurrence lists of the 3-byte prefixes: head[h] is the newest
    // block of the bucket and its number of entries (0: none), see
    // Tchain and TBLK_CBITS.
    pub head: *mut u32,
    pub ch: Tchain,
    pub hbits: u32,
    // Second list over 6-byte prefixes (default and --small): reaches
    // the long matches of a header line without a deep walk through
    // the many occurrences of its 3-byte prefixes.
    pub two: bool,
    pub head2: *mut u32,
    pub ch2: Tchain,
}

/// Entries of one occurrence-list block.
pub const TBLK_N: usize = 15;

/// A head word is block << TBLK_CBITS | entries in that block (1 to
/// TBLK_N). Only the newest block of a bucket can be partly filled, so
/// the count lives in the head and a block has room for one more entry
/// than with a count of its own: 4.27 bytes per entry, close to the 4 of
/// the C prev[] arrays (with 14 entries per block, `mtb` default needed
/// 9 MiB more than C for the lists of the global arena).
pub const TBLK_CBITS: u32 = 4;
pub const TBLK_CMASK: u32 = (1 << TBLK_CBITS) - 1;
const _: () = assert!(TBLK_N as u32 <= TBLK_CMASK && core::mem::size_of::<Tblk>() == 64);

/// One cache line of an occurrence list: arena offsets in insertion
/// order, and the block that holds the older entries of the bucket
/// (always full).
///
/// gxz-rs reoptimization (2026-12-16): the C encoder keeps these lists
/// as hash chains (prev[] indexed by arena offset), so a search follows
/// one dependent load per candidate. The same entries in the same order
/// (newest first) are stored here in blocks of 15: the walk reads them
/// from one cache line and follows one pointer per block.
#[repr(C, align(64))]
#[derive(Clone, Copy)]
pub struct Tblk {
    pub next: u32,
    pub e: [u32; TBLK_N],
}

/// Blocks per chunk of a block pool (1 MiB).
pub const TC_CHUNK_SHIFT: u32 = 14;

/// Block pool of one occurrence list (block 0 is unused: 0 = no block).
///
/// The pool grows by fixed-size chunks that are never moved: block b is
/// entry b & (chunk size - 1) of chunk b >> TC_CHUNK_SHIFT. A single
/// array grown by allocate-copy-free held the old and the new array at
/// the same time and, rounded up to a power of two, twice the blocks in
/// use (`mtb` default: 2 x 64 MiB against the 2 x 32 MiB of C's prev[]
/// arrays, and a 32 MiB copy at each doubling). The chunks stay
/// allocated when the lists are emptied and are reused for the next
/// fill; they are freed with the arena.
#[repr(C)]
pub struct Tchain {
    pub chunks: *mut *mut Tblk, // chunk table
    pub nchunks: u32,           // chunks allocated
    pub tcap: u32,              // capacity of the chunk table
    pub n: u32,                 // blocks in use, block 0 included
}

#[repr(C)]
pub struct Stats {
    pub lits: u64,
    pub matches: u64,
    pub reps: u64,
    pub match_bytes: u64,
    pub text_bytes: u64,
    pub text_out: u64,
    pub lookups: u64,
    pub cands: u64,
    pub chunks: u64,
    pub demoted: u64,
    pub lit_hist: [[u64; 2]; 8],
    pub mat_hist: [[u64; 2]; 8],
    pub t_index: f64,
    pub t_fine: f64,
    pub t_collect: f64,
    pub t_arena: f64,
    pub t_parse: f64,
    pub t_encode: f64,
    pub t_crc: f64,
    pub t_feed: f64,
    pub t_side: f64, // read-ahead job of the pool (-T<N>)
    pub t_wave: f64, // inside run_wave
}

/// One LZMA2 encoder: probability model, range coder, open chunk and
/// output buffer. The stream has one main encoder; when a wave is range
/// coded in parallel, every slice has its own (its first chunk resets
/// the LZMA state, never the dictionary).
#[repr(C)]
pub struct Lzenc {
    pub m: LzmaModel,
    pub rc: Rc,
    pub state: u32,
    pub reps: [u32; 4], // 1-based distances
    pub cbuf: *mut u8,
    pub chunk_off: usize, // buffer offset where the open chunk started
    pub chunk_open: bool,
    pub first_chunk: bool,
    pub need_state_reset: bool,
    pub obuf: *mut u8,
    pub olen: usize,
    pub ocap: usize,
    pub csize: u64, // LZMA2 payload bytes produced
    pub st: *mut Stats,
    // Model pass apart from range coding (tune 27, see enc.rs): with rx
    // set the symbols are recorded through rw instead of coded by rc.
    pub rw: Rw,
    pub rx: *mut crate::enc::Rx,
    pub nosplit: bool, // tune 27 & 8: matches are not split at the 2 MiB limit
    // GXZ_TOKEN_HASH=1 (development): polynomial hashes of the coded
    // symbols, in stream order (see th_push in enc.rs). tok: the symbols
    // the parser handed to the coder (literals one by one, matches of any
    // length, short reps); sym: the LZMA symbols actually coded (matches
    // split into pieces of at most 273 bytes and at the 2 MiB chunk limit).
    pub th_on: bool,
    pub th_tok: u64,
    pub th_tpow: u64,
    pub th_sym: u64,
    pub th_spow: u64,
}

#[repr(C)]
pub struct Slice {
    pub off: usize,
    pub len: usize,
    pub pieces: *mut Piece,
    pub npieces: usize,
    pub pieces_cap: usize,
    pub toks: *mut Tok,
    pub ntoks: usize,
    pub toks_cap: usize,
    pub lookups: u64,
    pub cands: u64,
    // Resolved symbols: literal runs, matches, short reps (len 1).
    pub ftoks: *mut Tok,
    pub nftoks: usize,
    pub ftoks_cap: usize,
    pub lta: Tarena,
    pub dp: *mut DpNode,
    pub dp_edges: *mut u32,
    pub dk_slot: *mut u32, // nearest-occurrence tables: 16 bases per position
    pub dk_cand: *mut u32, // ... and the table entries, read ahead
    pub dp_hd: *mut u32,   // per DP position: distance of the DNA parser's
    pub dp_hl: *mut u16,   // match there (0 = none) and its remaining length
    pub dna_dp_bytes: u64,
    pub live_done: bool, // resolved and range coded in one pass
    pub text_bytes: u64,
    pub text_price: u64,
    pub demoted: u64,
    pub weak_bytes: u64, // DNA bytes outside matches >= fine_max
    pub dna_bytes: u64,
    // Index entries collected for partitioned insertion (-T<N>): one
    // list per bucket partition, each in position order.
    pub ixp: *mut *mut u64, // bucket << 32 | position with tag
    pub nixp: *mut usize,
    pub ixp_cap: *mut usize,
    // Encoder of the slice when the wave is range coded in parallel
    pub z: Lzenc,
    pub zst: Stats,
}

#[repr(C)]
pub struct Genc {
    // (base_iface: the Archive trait object wraps the engine)
    pub out: *mut (dyn Write + Send + 'static),
    pub verbose: i32,
    pub raw: bool, // raw stream: no tar EOF at the end

    // Parameters
    pub k: u32,          // anchor k-mer length (bytes)
    pub s_log: u32,      // log2 of the fine reference sampling step
    pub c_log: u32,      // log2 of the coarse step (pre-parse index)
    pub c_log_mt: u32,   // largest coarse log2 step in waves of several slices
    pub wave_c_log: u32, // coarse step of the wave being processed
    pub fine_max: u32,   // matches shorter than this get fine sampling
    pub hbits: u32,      // hash table bits
    pub ring_bits: u32,  // chain ring bits
    pub max_cands: u32,  // chain candidates examined per lookup
    pub min_match: u32,  // minimum anchored match length
    pub lc: u32,
    pub lp: u32,
    pub pb: u32,
    pub slice_size: usize,
    pub nslices: u32,     // slices per wave
    pub diag_pen: u32,    // score penalty per mismatch on a diagonal
    pub diag_limit: u32,  // diagonal is dropped above this score
    pub diag_accept: u32, // run length that confirms a diagonal
    pub demote_max: u32,  // matches up to this length are price-checked
    pub switch_len: u32,  // bridged runs below this trigger a re-probe
    pub horizon: u32,     // look-ahead of the candidate cost model
    pub accel_after: usize, // failed probes before probing gets sparser
    pub accel_keep: usize,  // diagonal runs shorter than this keep the probe step
    pub sw_backoff: u32,  // max log2 of skipped re-probe checks
    pub sw_probes: u32,   // positions probed at a weak mismatch
    pub sw_probes_coarse: u32, // same, after a long (coarse-indexed) copy
    pub sw_probes_coarse_mt: u32, // same, waves of several slices
    pub wave_sw_probes: u32,      // value for the current wave

    // Window: buf[0] is absolute stream position `base`.
    pub buf: *mut u8,
    pub cap: usize,
    pub base: u64,
    pub fill: u64, // absolute end of buffered data
    pub done: u64, // absolute end of encoded data

    pub segs: *mut Seg,
    pub nsegs: usize,
    pub segs_cap: usize,

    pub slices: *mut Slice,
    pub pool: Option<Box<Pool>>, // None when single-threaded
    pub ix_nsl: usize,   // slices of the wave being indexed
    pub ix_sorted: bool, // fine entries: keep chains sorted by position

    // DNA index
    pub head: *mut u32,
    pub chain: *mut u32,

    // Contig-start index: one entry per sequence line, keyed by its
    // first bases. Lets a contig start reuse the distance of a previous
    // contig that begins with the same sequence, so that the header
    // tail and the contig start share one match distance.
    pub cs_head: *mut u32,
    pub cs_pos: *mut u32,
    pub cs_prev: *mut u32,
    pub cs_n: u32,
    pub cs_cap: u32,

    // Text of the previous waves
    pub gta: Tarena,
    pub text_nice: u32,
    pub text_depth: u32,
    pub text_depth2: u32, // depth of the 6-byte chain (0: not kept)
    // Nearest-occurrence tables for novel DNA (see dt_gather).
    pub dt: [*mut u32; DT_KMAX_MAX + 1], // dt[k]: last position of each k-mer
    pub dt_mem: *mut u32,
    pub dt_big: *mut u32, // table of the longest seed, 64-byte aligned
    pub dt_big_mem: *mut u8,
    pub hist: usize, // bytes of history kept in the window (>= 64 MiB):
    // the largest distance of a seed-table match
    pub slide: usize,   // slide space of the window
    pub dt_ring: u32,   // positions covered by dt_prev
    pub dt_prev: *mut u32, // earlier occurrence of the longest seed, by position
    pub dt_chain: u32,  // occurrences tried beyond the nearest (0 = none)
    pub text_inherit: u32, // text: shortest match that is inherited (0 = off)
    pub text_inh_div: u32, // ... and divisor of the chain depths then (0: no search)
    pub dt_nsm: u32,    // seed lengths with a table of their own
    pub dt_ks: [u32; DT_NK_MAX], // ... in increasing order
    pub dt_nk: u32,     // all seed lengths: those and the three longest
    pub dt_kmin: u32,
    pub dt_kmax: u32,
    pub dk_ins: u32,    // 1: positions inside matches are inserted too
    pub text_live: bool, // text DP: block prices and two-step moves as DNA
    pub dna_lr: bool,   // two-step moves (literal + rep0) in that parse
    pub dna_anchor: u32, // matches of the DNA parser from this length on
    // stay as they are; 0: only literal runs are parsed
    pub dna_dp_min: u32, // shortest literal run that is parsed optimally
    pub dna_nice: u32,   // nice length of that parse
    pub dna_dp: bool,
    pub live: bool, // -T1: resolve with live prices (see live_flush)

    // Probabilities at the end of the previous wave: the price model of
    // the parse stage (read-only while slices are parsed in parallel),
    // with length, distance-slot and align prices tabulated per wave.
    pub snap: LzmaModel,
    pub pt_len: [[[u32; MATCH_MAX + 1]; 16]; 2], // [match|rep][pos_state][len]
    pub pt_slot: [[u32; 64]; 4],
    pub pt_align: [u32; 16],
    pub cur_nslices: u32, // slices of the next wave (ramps up to nslices)
    // -T<N>: a parsed wave is range coded while the next wave is parsed.
    pub lag_slices: *mut Slice, // slices of the wave waiting for range coding
    pub lag_nsl: usize,  // their number (0: no wave is waiting)
    pub lag_w0: usize,   // buffer offset where the waiting wave starts
    pub lag_end: u64,    // stream position where it ends
    pub lag_par: bool,   // it is range coded per slice (state resets)
    pub enc_jobs: usize, // range coding jobs at the head of a job list
    pub wave_nsl: usize, // parse jobs that follow them
    pub bg_off: usize,
    pub bg_len: usize, // bytes of the wave for the background CRC
    pub bg_encode: bool, // the background job range codes the waiting wave
    pub side_job: Option<SideJob>, // extra job(s) of every wave (read-ahead)
    pub side_jobs: usize,
    pub wave_members: usize, // tar members begun since the last wave
    pub parsed: u64,    // stream position parsed so far (>= done)
    pub aged: u64,      // stream position of the last index_age()
    pub last_in: u64,   // input bytes of the wave range coded last
    pub last_out: u64,  // its compressed bytes
    pub lag_total: u64, // input bytes of the waiting wave

    // Main LZMA encoder
    pub z0: Lzenc,
    pub pb_mask: u32,
    pub lp_mask: u32,
    pub par_encode: bool, // range code the next wave in parallel
    pub par_index: bool,  // partitioned parallel index insertion
    pub fine_pre: bool,   // next wave: fine grid before parsing
    pub incr: bool,       // this wave: index each piece as it is parsed
    pub incr_ok: bool,    // incremental indexing allowed (tuning switch)
    pub text_gta_skip: u32, // text: the arena of earlier waves is searched
    // only if the local one has no match this long
    pub fine_pre_pct: u32, // weak-byte share of a wave that triggers it
    pub par_min: usize,    // compressed bytes per slice that justify it

    // Output
    pub emitted: u64, // bytes written to the file
    pub usize_: u64,
    pub crc: u64,
    pub block_header_size: u32,
    pub dict_size: u32, // opt_lzma.dict_size

    pub st: Stats,
}

/// The pool of the engine, if any.
#[inline(always)]
pub fn pool_of(e: &Genc) -> Option<&Pool> {
    e.pool.as_deref()
}
