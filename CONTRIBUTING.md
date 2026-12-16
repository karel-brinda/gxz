# Contributing to GXZ

Read `docs/ARCHITECTURE.md` first; `docs/recipes/add-mode.md` walks through adding a data mode. The rules below are the ones that keep archives correct and results comparable.

## Build

```bash
cmake .
make -j "$(( $(getconf _NPROCESSORS_ONLN) / 2 ))"     # ./gxz; aux/lzstat, aux/kcov
```

Needs a C11 compiler, CMake, liblzma, zlib (gzip input) and libbz2 (`.bz2` members of `gxz bms`;
`-DGXZ_BMS=OFF` builds without it and without that command). The build type defaults to `Release` (`-O2
-DNDEBUG`). `cmake -DCMAKE_C_FLAGS=-DGXZ_PROFILE .` keeps helper functions out of line for sampling profilers;
`-DCMAKE_C_FLAGS=-g` gives line numbers. CMake remembers options in `CMakeCache.txt`: delete it (and
`CMakeFiles/`) to start again from the defaults, or `git clean -fdX` to remove every build file.

`gxz` is also the name of the Go XZ command of some distributions: call the binary by path (`./gxz`).

## Invariants (a change that breaks one is a bug)

1. Every output is decodable by stock tools: `.xz` by unmodified `xz`, `.bz2` by unmodified `bzip2`, the
   container by `tar`. No format extension, no decoder change.
2. Decoded bytes are exactly the specified ones: the canonical tar stream for `gxz phylo`; for `gxz bms` the
   superstring in upper case (ASCII a–z as A–Z, all else unchanged) and every other component byte for byte.
   Both policies of `gxz raw` preserve every input byte.
3. One Stream, one Block, one LZMA2 dictionary reset (at the start).
4. `-T1` creates no thread; `-T<N>` never runs more than N.
5. A match candidate is compared with the bytes it copies before it is used.
6. No output may be one of the inputs; a failed run leaves no partial archive and no damaged file.
7. Phylo `--fast` and default: dictionary 64 MiB, peak memory at most 1 GB at `-T1`.

## Tests

```bash
ctest --output-on-failure        # all of the below; python3, xz, bzip2 and tar on PATH
```

or one suite at a time, from the repository root (`XZ=<path>` selects another stock `xz`):

```bash
python3 tests/edge_suite.py ./gxz xz "$TMPDIR/edge" 1 4   # Phylo edge cases
sh tests/ms_edge.sh ./gxz            # BMS edge cases and rejections (verifier: tests/ms_verify.sh)
sh tests/out_edge.sh ./gxz           # outputs that are inputs, links, failed runs, thread counts
sh tests/bz2_edge.sh ./gxz           # parallel .bz2 members = bzip2 -9, byte for byte
sh tests/tune_edge.sh ./gxz [<earlier gxz>]   # settings: replay, names = indices, refusals
aux/crc_test                         # CRC64 of gxz against liblzma's
```

All suites must pass before a commit that touches the encoder, an adapter or the output code, and the archive
sizes of a small real collection (e.g. the 140 *M. pneumoniae* genomes of the 661k collection,
`mycoplasma_pneumoniae__01`, Zenodo 4602622) for the three Phylo presets must be either unchanged or explained
in the commit message. To check a Phylo archive against its input, compare the SHA-256 of
`xz -dc out.tar.xz | tar -xOf -` with that of the normalized FASTA files in list order, and check
`xz --list --verbose out.tar.xz` for one Stream and one Block.

## Measuring

- Size caps are tested on exact bytes against a stock reference of the same input bytes: B9 = `xz -9 -T1`,
  BMM = `xz -e --lzma2=preset=9,dict=1500MiB,nice=250 -T1` (XZ Utils v5.8.4). Clear `XZ_OPT` and `XZ_DEFAULTS`,
  and check the effective settings with `xz -vv`.
- Reported timings are taken one at a time on an otherwise idle host (wall time, peak memory, host load);
  everything else is a development run and is labelled so. A result from another commit is not a result for
  the current one.
- Compare encoders on the same uncompressed bytes: give stock `xz` the canonical tar stream that `gxz phylo`
  stores (`xz -dc out.tar.xz` of a verified archive), or the uppercase superstring for `gxz bms`.
- Record negative results too (what was tried, on which data, the numbers).

## Code

- C11, tabs, the style of the surrounding file; comments say why, not what.
- Settings are decided only in `gxz_tune.c` (`tune_base`, `mode_policy`, the resolver). A new parameter gets an
  index there and, in `gxz_genome_open`, a comment with the measurement that fixed its default. Give it a name
  (`tune_named`) only if it is meant for experiments, with a range, its dependencies in the resolver and cases in
  `tests/tune_edge.sh`.
- A change of the settings code must not change any archive: save the binary first and pass it to
  `tests/tune_edge.sh` as the second argument (it compares every command, preset and thread count byte for byte),
  and compare `gxz <command> <preset> --show-settings` before and after.
- SIMD needs a guarded scalar fallback.
- A rejected experiment is removed from the code, not left behind a switch.

## Releasing

1. Set the version in `CMakeLists.txt` (`project(gxz VERSION X.Y.Z)`; `gxz --version` takes it from there).
2. Date its section in `CHANGELOG.md` (`## X.Y.Z (YYYY-MM-DD)`).
3. Update the tarball URL and directory of the release in `README.md` (section Installation).
4. Commit, tag `vX.Y.Z` (annotated), push `main` and the tag, and create the GitHub release with the
   `CHANGELOG.md` section as notes. Zenodo archives the release; Bioconda's bot opens the recipe update.

## Licensing and provenance

GXZ is MIT-licensed. Everything linked or vendored must be under a licence compatible with MIT (liblzma 0BSD,
zlib, bzip2's BSD-style licence). Copyleft code (GPL, LGPL, AGPL) may be read as a reference
but not linked, vendored or adapted. Programs that are only run as separate processes are not affected. Note
the source of every adopted idea (paper, program, file and function) in the commit message when it is adopted.
