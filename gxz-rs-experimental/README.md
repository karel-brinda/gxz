# gxz-rs-experimental: a Rust implementation of `gxz` (experimental)

A Rust port of `gxz` (the C program in this repository, as of `87f1329`, version 0.1.0): the same commands
(`gxz phylo`, `gxz bms`, `gxz raw`), options, presets, thread counts, batching, index, `--tune` and `--stock`,
and the same output formats. **Experimental**: not part of the release, not covered by CI, checked on macOS arm64
only.

## Relation to the C program

With its default settings the Rust program writes **the same bytes** as the C program at `87f1329` for every
preset and thread count that was compared, so the size guarantees, the format invariants (one Stream, one Block,
one LZMA2 dictionary reset) and the edge suites of `tests/` carry over. It differs from the C program in how some
results are computed, not in what is computed:

1. **Text candidate search** (`crates/gxz-core/src/text.rs`): the occurrences of the 3- and 6-byte prefixes of
   FASTA and tar headers are kept in cache-line blocks of 15 entries per hash bucket, newest first, instead of
   hash chains with one dependent load per candidate. Same candidates in the same order.
2. **Range coder** (`model.rs`, `rc_bit`): on arm64, `range - bound` is computed by its own multiply-subtract, one
   cycle less on the loop-carried path of the range.
3. **Per-block price tables of the optimal parse** (`model.rs`, `price_len_fill`, `price_bittree6_fill`): filled
   level by level through the bit trees.
4. **Optional two-pass coder** (`--tune=27:V` or the environment variable `GXZ_RC=V`; off by default): a model
   pass records the binary decisions of each LZMA2 chunk, chunk boundaries are planned from a bounded size
   estimate, and up to four chunks are range-coded interleaved. Same coded symbols and decoded stream as the
   serial coder, different chunk boundaries (archives within a few bytes). `V & 7`: 0 serial (default), 1
   records with serial boundaries (same bytes as 0), 2–5 planned with 1–4 interleaved coders; `V & 8`: a match
   piece that does not fit a chunk starts a new one. `GXZ_TOKEN_HASH=1` prints a hash of the coded symbols.

Known limitation shared with the C program at `87f1329`: `--tune=6:3` and `--tune=6:4` (position bits 3 and 4)
crash, because the per-block price tables of `dp_block` have four rows.

## Layout

| Crate | Port of | Content |
|---|---|---|
| `crates/gxz-api` | `src/gxz.h` | options, settings, the `Archive` trait, ustar headers |
| `crates/gxz-tune` | `src/gxz_tune.c` | presets, data-mode policy, `--tune`, `--show-settings` |
| `crates/gxz-core` | `src/gxz_enc.c`, `src/gxz_crc.c` | the encoder (index, DNA parser, text parser, optimal parse, LZMA2 coder, `.xz` container written natively, CRC64 with PMULL, thread pool) |
| `crates/gxz-cli` | `src/gxz.c`, `gxz_in.c`, `gxz_ms.c`, `gxz_bz2.c`, `gxz_out.c`, `gxz_seqkit.c`, `gxz_stock.c` | the `gxz` binary |

No external crates. zlib, libbz2 and liblzma (`--stock` and the version string only) are the system libraries,
found as for the C build (liblzma through `pkg-config`). Function names follow the C sources, so profiles of the
two programs can be compared; `cargo build --features profile -p gxz-core` keeps the small helpers out of line.

## Build and test

```sh
cd gxz-rs-experimental
cargo build --release                       # target/release/gxz
sh crates/gxz-cli/tests/edge.sh target/release/gxz <workdir> <C gxz>   # the edge suites of ../tests
sh crates/gxz-cli/tests/diff.sh target/release/gxz <C gxz> <workdir>   # command-line behaviour against the C program
python3 crates/gxz-tune/tests/compare_settings.py <C gxz> target/release/gxz   # settings against the C program
```

Rust 1.100 (stable). Release profile: `opt-level = 3`, fat LTO, one codegen unit, `panic = "abort"`. The scalar
fallbacks (no NEON, table CRC64) can be selected with `RUSTFLAGS="--cfg gxz_scalar"`; x86-64 and Linux have not
been built.

## License

MIT, as the rest of the repository.
