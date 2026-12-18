// SPDX-License-Identifier: MIT
//
// gxz-rs genome engine: domain-specific LZMA2 encoder for tar streams of
// near-identical bacterial genomes (port of gxz_enc.c and gxz_crc.c).
//
// Pipeline per wave (a wave is nthreads slices of the tar stream):
//   1. index   - sampled k-mer hash chains over DNA bytes (shared, read-only
//                while parsing)                                  (index.rs)
//   2. parse   - per slice: anchor lookup, exact extension, SNP-tolerant
//                diagonal following -> token list (literal runs, matches,
//                text spans)                                     (parse_dna.rs)
//                then resolution into final symbols: optimal parse of text
//                and novel DNA                    (resolve.rs, dp.rs, dt.rs, text.rs)
//   3. encode  - serial: LZMA state machine + range coder -> LZMA2 chunks
//                                                                (enc.rs, model.rs)
//
// The output is one .xz Stream with one Block and CRC64 (xz.rs); LZMA2
// chunks never reset the dictionary after the first one. Waves, feeding,
// the thread pool and the archive interface: wave.rs, pool.rs.

#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

mod util;

mod crc;
mod dp;
mod dt;
mod enc;
mod index;
mod model;
mod parse_dna;
mod pool;
mod resolve;
mod text;
mod types;
mod wave;
mod xz;

/// CRC64 of the .xz integrity check (same contract as lzma_crc64 / gxz_crc64).
pub fn crc64(buf: &[u8], crc: u64) -> u64 {
    crc::gxz_crc64(buf, crc)
}

/// gxz_genome_open: the genome engine behind gxz_api::Archive. None on failure, as NULL in C.
pub fn genome_open<'a>(
    out: gxz_api::Out<'a>,
    opts: &gxz_api::Opts,
) -> Option<Box<dyn gxz_api::Archive + 'a>> {
    // All values come from the resolver (gxz-tune: shared defaults,
    // preset, data mode, --tune, derived values).
    let mut s = gxz_api::Settings::default();
    if let Err(err) = gxz_tune::gxz_settings_resolve(opts, &mut s) {
        gxz_api::die!("{}", err);
    }
    Some(unsafe { wave::genome_open_settings(out, opts, &s) })
}
