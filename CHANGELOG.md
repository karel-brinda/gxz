# Changelog

## Unreleased

- `gxz phylo --index FILE` writes a TSV of archive and member names, normalized FASTA bytes,
  sequence counts, total sequence lengths, per-member CRC-64/XZ checksums and assembly
  fingerprints compatible with SeqKit v2.14.0 `sum -t dna`.
- `gxz bms -k K` (experimental): with `--small` and *k* > 20, distant repeats are found with a
  sampled exact seed of *k*/2 + 1 bases (12–20) instead of the occurrence chain of 13-mers, whose
  cost grows with the history on superstrings of 1 Gbp and more (issue #2). New expert settings
  `far-seed` and `far-sample`. Archives without `-k` are unchanged.

## 0.1.0 (2026-12-16)

First standalone release of GXZ, previously developed as `src/gxz/` of an XZ Utils tree
([karel-brinda/xz](https://github.com/karel-brinda/xz), branch `stage2-claude-fable-5.2-high`, `f513376b`; the
history of `src/gxz/` is kept here).

- `gxz phylo`: phylogenetically ordered bacterial genome collections → MiniPhy-style `.tar.xz`; presets
  `--fast`, default and `--small`; continuous-dictionary threads (`-T<N>`) with `--fast`; soft batching
  (`--batch-size`).
- **Phylo CLI change for early users.** Put the output last, drop `-i` and `-o`, and add `-l` before
  genome lists. For example, use `gxz phylo -l genomes.list out.tar.xz`. Without `-l`, GXZ reads each
  input as FASTA. Omit inputs to read stdin. Use `-` for stdout and `-f` to replace an existing archive.
- `gxz bms`: components of a BiGreedy Masked Superstring archive → `.bms` (superstring as `.xz`, mask, joins and
  abundances as `bzip2 -9` streams); the three presets; `-T<N>` with `--fast`; `-f` to replace an existing
  archive.
- `gxz raw [INPUT] OUTPUT` compresses a byte stream exactly. Replace `gxz phylo --raw` with
  `gxz raw` and `gxz bms --raw` with `gxz raw --superstring`. Use `-` for stdin or stdout.
- Removed numeric compression levels (`-0` through `-9`). Use `--fast`, the default or `--small`.
  The `--stock` option always uses liblzma preset 9. Numeric `--tune` settings still work.
- Expert settings: `gxz --help=tune`, `--tune=NAME=VALUE` for thirteen named settings (the numeric
  `--tune=IDX:VALUE` of development scripts still works), `--show-settings[=json]` with the source of every value
  and a line that reproduces the configuration; one resolver (`src/gxz_tune.c`) decides all encoder settings.
  Archives without overrides are unchanged.
- Standalone CMake build against the system liblzma, zlib and libbz2 (`gxz` at the top of the build directory,
  the diagnostic tools `lzstat` and `kcov` and the test files in `aux/`); `gxz --version`; CTest edge suites; CI on
  Linux (x86-64, arm64) and macOS (arm64).

Validation of the size targets (development benchmark suite: seven batches of the 661k collection, Zenodo
4602622, and real BMS datasets):

| Mode | Preset | State |
|---|---|---|
| Phylo | `--fast` (`-T1`, `-T4`, `-T8`) | within target on 7/7 collections |
| Phylo | default | within target on 7/7 collections |
| Phylo | `--small` | within target on the one collection with a reference (`mpneumo`); the references of the other six need a host with more memory |
| BMS | `--fast`, default, `--small` | within target on the five core datasets; `--fast` also on all 16 superstrings of the corpus |

Timings for publication (quiet host, three repetitions) are still to be taken.
