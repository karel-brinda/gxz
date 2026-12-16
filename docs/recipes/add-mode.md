# Recipe: add a data mode

How the BMS mode (`gxz bms`) was added, as the steps to repeat for another kind of genomic data. A data mode is
an input adapter plus a few policy rows; the encoder core, the `.xz` serialization and the decoder side are not
touched (`../ARCHITECTURE.md`). Source paths are relative to `src/`; commands run from the repository root,
with `G=./gxz`.

## 0. Before writing code

1. Get the format from its writer, not from a description: for BMS, `kmercamel bms` (KmerCamel, `src/bms.h`)
   fixed the component files, their alphabet (`0`/`1` masks), the codecs and the rule that links mask, joins
   and abundances.
2. Get real data and stock references first (steps 4–5), then run the existing policies on them:

   ```bash
   $G raw --phylo --fast superstring.txt out.fast.xz      # generic --fast policy on raw bytes
   $G raw --phylo superstring.txt out.default.xz          # generic default policy
   ```

   `gxz raw` codes one file as one `.xz` stream, without FASTA or tar handling. For BMS this showed +12.4% and
   +1.3% over `xz -9` on the development superstring (caps: +10% and +1%), i.e. how much policy was missing.
3. Look at what stock `xz` does on the data: `aux/lzstat file.xz` (bits by symbol class, match lengths,
   distance slots; `LZSTAT_HIST=1` for histograms; `lzstat file from to` dumps a byte range). The BMS policy
   came from two such comparisons (repeats shorter than k; nearest occurrence versus longest occurrence).

## 1. Register the mode

- `gxz.h`: add a value to `enum gxz_data`.
- `gxz.c`: recognize the command name as the first argument (next to `phylo`, `bms` and `raw`), add its usage text in
  `usage()`, parse its own options, and call the adapter. Reject what the mode does not support explicitly.

## 2. Write the input adapter (`gxz_<mode>.c`, added to the `gxz` target in `CMakeLists.txt`)

The adapter opens inputs, checks them, and hands bytes to the encoder. `gxz_ms.c` is the model:

- register every input (`gxz_input_register`) and open the output with `gxz_out_open` / `gxz_out_close`, so
  that an output can never be an input and a failed run leaves nothing behind;
- do every consistency check before the output is opened (BMS: 0/1 mask and joins with one digit per position; as many abundances as unitigs);
- open an encoder with `gxz_archive_open(out, &opts)`; set `opts.raw = true` and feed bytes with `add_raw` for
  a plain stream, or use `add(name, data, len)` for tar members; set `opts.size_hint` if the size is known;
- apply any normalization here (BMS: `gxz_copy_upper` on the superstring), never in the encoder;
- route other components to their codecs outside the encoder (BMS: `gxz_bz2_stream`).

Lines of 64 bytes or more are parsed as DNA, shorter ones as text; that is the only thing the encoder infers.

## 3. Give the mode its policy

Add rows to `mode_policy[]` in `gxz_tune.c`: `{ data mode, preset, index, value }`, each with a comment that
states the reason and the measurement. Find values with `--tune` (by name where one exists, `gxz --help=tune`;
by index otherwise) on a development dataset or prefix before fixing them, and check at least one dataset of
every other regime so that a row does not fit one file only. The indices are those of `tune_base[]` in the same
file. `gxz <mode> [preset] --show-settings` then shows the rows with the source `mode`, and its `replay:` line
records the complete configuration of a measurement. If no combination of
existing parameters is enough, add the mechanism to the shared code behind a new tuning index that is off by
default (the occurrence chain, index 42, is the BMS example), and check that archives of the other modes stay
byte-identical.

## 4. Add datasets

- A preparation script that turns the published files into the mode's input, with checks on every stage
  (for BMS: download checked against the published MD5, split with KmerCamel, equal lengths, mask alphabet).
- Declare development and evaluation datasets before tuning; tune on development data only.

## 5. Stock references

```bash
export XZ_OPT= XZ_DEFAULTS=
tr a-z A-Z < x.superstr > x.SUPER                                          # the bytes gxz bms stores
xz -9 -T1 -c x.SUPER > x.SUPER.b9.xz                                       # B9
xz -e --lzma2=preset=9,dict=1500MiB,nice=250 -T1 -c x.SUPER > x.SUPER.bmm.xz   # BMM (needs up to ~16 GB)
bzip2 -9 -c x.mask > x.mask.bz2                                            # the other components, fixed codecs
shasum -a 256 x.SUPER > x.SUPER.sha256
```

References are made from exactly the bytes the specialized encoder stores (BMS: the uppercase superstring).
Decode each reference once and bind it to the SHA-256 of that input (a `.sha256` sidecar); judge a cap only
against a reference bound to the current input, so a replaced or differently cased input cannot be compared
with an old archive of the same name.

## 6. Correctness checks

- A verifier that uses stock tools only (`tests/ms_verify.sh`: `tar -tf`, `xz -t`, `bzip2 -t`, decoded bytes
  against the inputs, one Stream and Block, one dictionary reset).
- An edge suite (`tests/ms_edge.sh`, registered in `CMakeLists.txt` for `ctest`): sizes around chunk and slice boundaries, empty inputs, every byte value,
  all presets and thread counts that the mode exposes, and every rejection, each with unchanged inputs.
- The existing suites must still pass, and the Phylo archives of `mpneumo` must be byte-identical unless the
  change is meant to alter them (`CONTRIBUTING.md`).

## 7. Quick benchmark and the three-path comparison

```bash
$G bms --fast -T1 -v                      x.superstr x.mask x.bms           # the mode's policy
$G bms --fast -T1 -v --tune=<undo rows>   x.superstr x.mask x.generic.bms   # shared encoder, Phylo policy
$G bms --fast -T1 -v --stock              x.superstr x.mask x.stock.bms     # unmodified liblzma -9
```

All three run on identical components, so sizes and times are comparable end to end; likewise for the default
preset and `--small`. `--tune` takes the tuning indices of the mode's `mode_policy[]` rows with the Phylo
defaults of `gxz_genome_open`; for BMS in v0.1.0: `--tune=1:4,18:6,3:2,10:8,16:64,17:256` (`--fast`),
`--tune=42:0` (default), `--tune=42:0,34:2032` (`--small`). Verify each archive (`tests/ms_verify.sh`), test the exact size of the
superstring member against the cap (1.10 × B9, 1.01 × B9, 1.01 × BMM), and record every row, including
failures, with the commit.

## 8. Report

Per dataset: input bytes, bytes of the specialized stream, of the generic policy and of the stock reference,
percent against the cap reference and against B9, pass or over, time and MB/s of the encoder and of the whole
component set, peak memory, verification result, commit. State what the mode's policy adds over the generic
one, which datasets were development and which evaluation, and what was tried and rejected.
