# GXZ architecture

GXZ (`gxz`) is a set of domain-specialized LZMA2 encoders. Every `.xz` it writes is an ordinary stream (one
Stream, one Block, LZMA2, CRC64) that unmodified `xz` decodes; there is no decoder code in `src/`. liblzma is
used only through its public API (headers, index and footer of the `.xz` Stream, CRC64, the stock encoder of
`--stock`). Three commands share two encoder policies.

| Command | Input | Output |
|---|---|---|
| `gxz phylo` | ordered FASTA inputs or lists of genome paths (`-l`) | MiniPhy-style `.tar.xz` (canonical ustar of normalized FASTA) |
| `gxz bms` | components of a BiGreedy Masked Superstring archive | tar of one `.xz` (superstring) and `.bz2` members (mask, joins, abundances) |
| `gxz raw` | one file or stdin | one byte-exact `.xz` stream using the Phylo or superstring policy |

The code (`src/`) separates three concerns. A data mode touches the first two and never the third.

```
 inputs ──► input adapter ──► bytes + spans ──► shared encoder core ──► .xz
            (mode-specific)     add / add_raw     (mode-independent)
                                      ▲
                       policy: preset defaults + mode_policy rows
```

## 1. Input adapters (mode-specific)

| File | Role |
|---|---|
| `gxz.c` | Commands and options; the Phylo driver: list reading, duplicate member names, read-ahead loader, batching and optional TSV index |
| `gxz_seqkit.c` | Linear DNA assembly fingerprints for the Phylo index |
| `gxz_in.c` | Loading (raw or gzip), FASTA normalization (one upper-case line per record, headers kept), ustar headers |
| `gxz_ms.c` | BMS: component roles, consistency checks (lengths, unitig count vs. abundances), codec routing, tar packing |
| `gxz_bz2.c` | `.bz2` members through the unmodified libbz2 (the bytes of `bzip2 -9`), block-parallel with `-T<N>` |
| `gxz_out.c` | Output files: refused if they are an input (device and inode), regular files published from a temporary sibling by link (no overwrite) or rename (replacement) |

`gxz raw` selects the Phylo policy by default or the BMS policy with `--superstring`.
It reuses the streaming reader in `gxz_ms.c` with uppercasing disabled for both policies.

With `--index`, the Phylo driver counts records and sequence symbols and computes both checksums from
the same normalized buffer it passes to `add`. It writes each row in input order using the current
batch and the final tar member name. One temporary index spans the run. Completed batches remain
independently readable if a later batch fails, and the incomplete index is discarded.

`member_crc64` covers all member bytes. For `seqkit_sum`, GXZ follows
[SeqKit v2.14.0](https://github.com/shenwei356/seqkit/blob/v2.14.0/seqkit/cmd/sum.go) in linear DNA
mode. It hashes lowercase sequence bytes in 32-byte chunks without modifying the member, sorts
the unsigned XXH64 values and appends the total sequence byte count and record count. All values
are serialized as little-endian 64-bit words. The final hexadecimal field is MD5 of the eight
little-endian bytes of the XXH64 of that list. Scratch space for the list is eight bytes per record
plus two words. The internal C implementations follow the [XXH64 specification](https://github.com/Cyan4973/xxHash/blob/dev/doc/xxhash_spec.md)
and [RFC 1321](https://www.rfc-editor.org/rfc/rfc1321) for the fixed eight-byte input. No external
hash library or SeqKit executable is required.

An adapter gives the encoder bytes through the `gxz_archive` interface (`gxz.h`):

- `add(name, data, len)`: one tar member (header, payload, padding); Phylo.
- `add_raw(data, len)`: bytes as they are, in pieces of any size (`opts.raw`); BMS superstrings and `gxz raw`.
- `finish()`: tar end-of-archive (not for raw streams), end of the `.xz` Stream.
- `emitted(limit)`: compressed bytes so far, for soft batching.

Buffers passed in are only read during the call. The adapter owns normalization: the encoder codes exactly the
bytes it is given, whatever they are.

## 2. Data modes and presets (policy)

- `enum gxz_data` (`GXZ_DATA_PHYLO`, `GXZ_DATA_MS`) and `enum gxz_mode` (default, `--small`, `--fast`) in `gxz.h`.
- Every encoder parameter is a *setting* with an index, and `gxz_tune.c` is the only place where values are
  decided. `gxz_settings_resolve()` applies, in this order: shared defaults and preset (`tune_base[]`), data mode
  (`mode_policy[]`: rows of (data mode, preset, index, value); BMS has nine rows: for `--fast` a denser 16-mer
  index and diagonals followed through denser mismatches, for default and `--small` an occurrence chain of the
  longest seed; with `gxz bms -k` and `--small`, a sampled exact seed of *k*/2 + 1 bases replaces the chain for
  *k* > 20), explicit overrides (`--tune`), then derived values and checks (thread count, dependencies
  between settings, memory of the host).
- Its result, `gxz_settings`, is what the command line validates before an output is opened, what
  `--show-settings` and `--help=tune` print, and what `gxz_genome_open` (`gxz_enc.c`) reads; the comments there
  say why each default is what it is.
- Fifteen settings have a name, a unit and checked dependencies (`--tune=NAME=VALUE`; `tune_named[]`, listed by
  `gxz --help=tune`). All settings are reachable by index (`--tune=IDX:VALUE`), which development scripts use.
  Names are strict: a value out of range, a duplicate, or a setting without effect (`dp-min` with the wave
  parser, `parser=optimal` with threads, a history other than 64 MiB with the wave parser) is refused. Indices
  keep their permissive development semantics.
- `gxz <command> [preset] [-T N] [--tune ...] --show-settings[=json]` prints the resolved configuration, the
  source of every value and one `--tune` argument that reproduces it, without reading an input. A run with
  overrides is marked `custom` there and in the `-v` line of a run, which also gives the requested history, the
  effective history and the dictionary declared in the `.xz`.

Nothing else depends on the data mode or the preset: no branch on either exists in the parser, the coder or the
serialization.

## 3. Shared encoder core (`gxz_enc.c`, `gxz_crc.c`)

Input is cut into *waves* of one or more *slices* (4 MiB at `-T1`). Bytes carry a span class, text or DNA,
decided line by line (`feed_lines`: lines of 64 or more bytes are DNA); the class only selects the parser.

1. **Index** (`index_piece`, `ix_insert`): sampled 16-mers of raw bytes, hash table with chains over the last
   64 MiB.
2. **DNA parser** (`parse_dna`): seeds from the index, exact extension (`mlen`, SIMD with scalar fallback),
   cost-based choice between diagonals, continuation through mismatches as literal + rep0. Produces tokens.
3. **Text parser** (`dp_block` with text arenas `ta_*`): forward dynamic programming over FASTA and tar headers
   with 3-byte and 6-byte hash chains.
4. **Optimal parse of DNA** (default and `--small`, `-T1`; `resolve_slice`, `dp_block`, `dt_*`): between long
   copies, candidates are the nearest earlier occurrences of the 4-, 11-, 12- and 13-base seeds at a position
   (direct tables of 2-bit packed k-mers), the DNA parser's matches, and, in the BMS policy, earlier occurrences
   of the 13-base seed. Prices come from the coder's live model; the parse includes the two-step moves "literal
   + rep0" and "match + literal + rep0".
5. **Coder** (`enc_*`, `rc_*`, `chunk_*`): LZMA literals, matches and repeated matches, range coding, LZMA2
   chunks, `.xz` Stream header, Block, index and footer through liblzma's public header functions.

`gxz_stock.c` is a second implementation of `gxz_archive` over the unmodified liblzma `-9` encoder (`--stock`):
the reference path for ablations and tests.

## 4. Contracts at the extension points

- **Dictionary and distances.** A match may copy from at most 64 MiB back (`GXZ_DICT_SIZE`), the dictionary of
  `xz -9`. `--small` keeps a longer history (up to 1500 MiB, less for short inputs and small hosts) and declares
  it in the LZMA2 header; beyond 64 MiB only the seed tables supply candidates. A candidate is legal iff its
  distance is at most the retained history and at most the bytes already fed; **every candidate is compared
  byte by byte with the bytes it would copy before it is used**, whatever produced it (hashes, 2-bit codes and
  table entries are hints, never proofs).
- **Lengths.** LZMA match lengths are 2…273; longer copies are split by the coder (`enc_match_run`).
- **Input bounds and look-ahead.** The window buffer has 64 readable bytes after its end; seed tables read 16
  bytes ahead (`DT_LOOK`) and only insert positions that have them.
- **Resets.** One dictionary reset, at the first chunk; none later (also in uncompressed chunks). Coder state is
  reset where a wave of several slices is coded in parallel. `tools/lzstat` counts both.
- **Threads.** `-T1` creates no thread. `-T<N>` uses a pool of N threads including the caller (`pool_*`); the
  Phylo loader runs as a job of that pool. The live optimal parse is serial, so default and `--small` use the
  `--fast`-style wave parser with `-T<N>`, N > 1 (larger output; `gxz bms` rejects that combination).
- **Memory.** `--fast` about 0.5 GB, default about 0.65–0.95 GB (limit 1 GB at `-T1`); `--small` grows with the
  retained history. All large arrays are allocated in `gxz_genome_open` and freed in `finish`.
- **SIMD.** `mlen_long` (SSE2/AVX2 with run-time dispatch, NEON) and CRC64 (PMULL on arm64) have portable C
  fallbacks selected at compile or run time.

## 5. Checking an archive

Phylo: `xz -t`, SHA-256 of the whole canonical tar stream, members and their order, payload hash, one Stream
and Block (`xz --list --verbose`). `tests/ms_verify.sh` (BMS: every member with stock `xz` or `bzip2`, `.bz2`
members byte-identical to `bzip2 -9`), `tools/lzstat` (symbol statistics, dictionary and state resets). Edge
suites (`ctest`): `tests/edge_suite.py` (Phylo), `tests/ms_edge.sh` (BMS), `tests/out_edge.sh` (output safety),
`tests/bz2_edge.sh` (parallel bzip2).
