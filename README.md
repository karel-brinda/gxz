# GXZ – XZ for genomic data

Fast, domain-specialized [XZ](https://tukaani.org/xz/) compression for genomic data, tuned for specific genomic regimes such as bacterial genomes and genomic *k*-mer superstrings. On phylogenetically ordered bacterial genomes (single-threaded, `--fast`), GXZ compresses roughly **290× faster than `xz -9`** (~35× faster in the default preset within 1% of `xz -9` size), **10× faster than [AGC](https://github.com/refresh-bio/agc)**, and **1.3× faster than [MBGC2](https://github.com/kowallus/mbgc)** (geometric mean across 7 benchmark collections) while writing standard `.xz` streams (and standard `.bz2` bit vectors in BMS archives). Everything it produces decompresses with unmodified `xz`, `tar`, and `bzip2` — no custom format, no GXZ decompressor.

[![Project Info](https://img.shields.io/badge/Project-Info-blue)](https://brinda.eu/mof)
[![CI](https://github.com/karel-brinda/gxz/actions/workflows/ci.yml/badge.svg)](https://github.com/karel-brinda/gxz/actions/workflows/ci.yml)
[![GitHub release](https://img.shields.io/github/v/release/karel-brinda/gxz)](https://github.com/karel-brinda/gxz/releases/latest)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

<h2>Contents</h2>

<!-- vim-markdown-toc GFM -->

* [1. Overview](#1-overview)
* [2. Installation](#2-installation)
* [3. Usage](#3-usage)
    * [3.1. Phylogenetically ordered genomes (gxz phylo)](#31-phylogenetically-ordered-genomes-gxz-phylo)
    * [3.2. Masked superstrings (gxz bms)](#32-masked-superstrings-gxz-bms)
    * [3.3. Raw byte streams (gxz raw)](#33-raw-byte-streams-gxz-raw)
    * [3.4. Extending GXZ to your own genomic data](#34-extending-gxz-to-your-own-genomic-data)
* [4. FAQ](#4-faq)
    * [4.1. Does nucleotide case matter?](#41-does-nucleotide-case-matter)
    * [4.2. What is the difference between GXZ's `-T` and `xz -T`?](#42-what-is-the-difference-between-gxzs--t-and-xz--t)
    * [4.3. How much memory does GXZ use?](#43-how-much-memory-does-gxz-use)
    * [4.4. What if another `gxz` command is already installed?](#44-what-if-another-gxz-command-is-already-installed)
    * [4.5. How was GXZ developed?](#45-how-was-gxz-developed)
* [5. Related papers and software](#5-related-papers-and-software)
* [6. Issues](#6-issues)
* [7. Changelog](#7-changelog)
* [8. License](#8-license)
* [9. Contact](#9-contact)

<!-- vim-markdown-toc -->


## 1. Overview

Standard `xz -9` achieves strong compression on structured genomic data, but it is designed for generic data: it runs slowly on gigabytes of DNA, and `xz -T` splits streams into independent blocks that reset the dictionary and lose cross-genome matches. GXZ keeps the standard `.xz` format and replaces the encoder with genomic match-finding and continuous-dictionary multithreading.

| Command | Input | Output |
|---|---|---|
| `gxz phylo` | Phylogenetically ordered bacterial genomes (FASTA, plain or `.gz`) | MiniPhy-style `.tar.xz` |
| `gxz bms` | Components of a BiGreedy Masked Superstring (BMS) archive | `.bms` (`tar` of `.xz` + `.bz2` members) |
| `gxz raw` | One file or byte stream, preserved byte for byte | `.xz` |

All three commands share three effort presets and the same command-line conventions ([3. Usage](#3-usage)).


## 2. Installation

**Bioconda:**

```bash
# with conda
conda install -c conda-forge -c bioconda gxz

# with pixi
pixi global install -c conda-forge -c bioconda gxz
```

**From source (latest `main`):**

Requirements (Linux x86-64/arm64, macOS arm64): a C11 compiler, CMake ≥ 3.16, `liblzma` (≥ 5.2, with headers), `zlib`, and `libbz2` (optional with `-DGXZ_BMS=OFF`).

```bash
# Dependencies:
#   Debian/Ubuntu: sudo apt-get install build-essential cmake pkg-config liblzma-dev zlib1g-dev libbz2-dev
#   Fedora:        sudo dnf install gcc cmake pkgconf-pkg-config xz-devel zlib-devel bzip2-devel
#   macOS:         brew install cmake xz pkgconf   (zlib and libbz2 come with macOS)

git clone https://github.com/karel-brinda/gxz && cd gxz
cmake .
make -j 4                               # builds ./gxz (and diagnostic tools aux/lzstat, aux/kcov)
ctest --output-on-failure               # optional (needs python3, xz, bzip2, tar)
cmake --install . --prefix ~/.local     # optional
```

Build without `libbz2` (disables `gxz bms`): `cmake -DGXZ_BMS=OFF . && make -j 4`.


## 3. Usage

The three commands share these conventions; the subsections below describe what is specific to each.

**Effort presets** (at most one; the targets apply per dataset in the Phylo and BMS suites, see [`CHANGELOG.md`](CHANGELOG.md)):

| Preset | Size target | Intended use |
|---|---|---|
| `--fast` | ≤ 10% above `xz -9 -T1` | Highest speed; supports multithreading (`-T<N>`) |
| *(none)* | ≤ 1% above `xz -9 -T1` | Faster compression at essentially `xz -9` size |
| `--small` | ≤ 1% above `xz -e --lzma2=preset=9,dict=1500MiB,nice=250 -T1` | Smallest archive (longer dictionary history) |

Pass `--stock` to run the same input handling with unmodified `liblzma` preset 9 for direct baseline comparisons.

**Threads:** `-T<N>` / `--threads=N` (default `1`; `0` = half of the logical cores) is meant for `--fast`, where all threads share one continuous dictionary. With more than one thread, the default and `--small` presets of `gxz phylo` and `gxz raw` switch to the parser of `--fast` (with a warning; the archive is then outside the preset's size target), and superstrings (`gxz bms`, `gxz raw --superstring`) refuse it.

**Inputs and outputs:**
* The last positional argument is always the output.
* In `gxz phylo` and `gxz raw`, `-` stands for `stdin` as input or `stdout` as output, and omitted inputs mean `stdin`. `gxz bms` writes its archive with seeks and needs an output file.
* An existing output is replaced only with `-f` / `--force`, and never if it is an input file. Outputs are published atomically, so a failed run leaves no partial file.
* `-v` / `--verbose` prints statistics to `stderr`; `gxz <command> -h` lists all options, and `gxz --help=tune` the expert settings.

### 3.1. Phylogenetically ordered genomes (gxz phylo)

```text
gxz phylo [options] [INPUT ...] OUTPUT
```

Compresses microbial genome collections ordered along a phylogeny (for example with [MiniPhy](https://github.com/karel-brinda/miniphy) or [Attotree](https://github.com/karel-brinda/attotree)) into MiniPhy-style `.tar.xz` archives. Omitting the command selects `phylo`. GXZ preserves input order verbatim and never reorders or reverse-complements sequences.

```bash
# Direct FASTA files (plain or .gz)
gxz phylo a.fa b.fa.gz pair.tar.xz

# Ordered list of genome paths (-l / --list), default preset (~xz -9 size)
gxz phylo -l genomes.list collection.tar.xz

# Fast multithreaded compression across lists with a member directory prefix
gxz phylo --fast -T8 -d batch01 -l first.list second.list all.tar.xz

# Smallest archive (longer dictionary history)
gxz phylo --small -l genomes.list compact.tar.xz

# Standard decompression
xz -dc collection.tar.xz | tar -xf -
```

**Stdin and soft batching:**
A FASTA stream on `stdin` becomes `stdin.fa` (override with `--name`). Use `--batch-size` (in decimal MB, or with `K`/`M`/`G`) to split a large collection into standalone numbered archives (`out__0001.tar.xz`, …) closing on genome boundaries:

```bash
gxz phylo --name sample.fa sample.tar.xz < sample.fa
gxz phylo -l genomes.list - | xz -dc | tar -tf -
gxz phylo --fast --batch-size 100 -d batch -l genomes.list out.tar.xz
```

**Format and safety:**
* Writes deterministic POSIX `ustar` archives with members named `<dir>/<basename>` (trailing `.gz` stripped; duplicate member paths rejected before writing).
* Joins wrapped FASTA sequences onto one uppercase line per record, preserves header text and case, removes blank lines and CR, and keeps all other non-whitespace symbols.

**Optional genome index**

```bash
gxz phylo -l --batch-size 100M --index index.tsv genomes.list collection.tar.xz
```

With or without batching, `--index FILE` writes one tab-separated row per genome in input order.
The named index file is published after all archives close successfully. Use `-f` to replace it.
Archive and member names in the TSV cannot contain tabs or line breaks.

| Column | Meaning |
|---|---|
| `archive` | Archive basename, including the batch number if present, or `-` for stdout |
| `member` | Exact path inside the tar archive, including any directory prefix |
| `uncompressed_bytes` | Size of the extracted FASTA, including headers and line breaks, excluding tar padding |
| `sequence_count` | Number of FASTA records, including records with an empty sequence |
| `total_sequence_length` | Total number of sequence symbols, excluding headers and ASCII whitespace |
| `member_crc64` | CRC-64/XZ of the extracted FASTA bytes, printed as 16 lowercase hexadecimal digits |
| `seqkit_sum` | Full `seqkit sum -t dna` fingerprint of the extracted linear FASTA, or `-` for headerless input |

`member_crc64` covers the normalized FASTA exactly as extracted, including headers and line breaks.
`seqkit_sum` identifies the assembly across changes in headers, letter case, line wrapping and contig
order. It preserves contig boundaries, orientation and duplicate counts. The fingerprint has 64 bits
of information. Use it for comparisons and verify exact matches against the sequences when needed.

GXZ computes both columns internally. To check a fingerprint independently, compare the first field
of the following command with `seqkit_sum` for the same member.

```bash
seqkit sum -t dna extracted.fa
```

The reference is [SeqKit v2.14.0](https://github.com/shenwei356/seqkit/releases/tag/v2.14.0).
Embedded spaces and tabs count towards the fingerprint even though `total_sequence_length` excludes them.
An empty file has zero records and uses SeqKit's `seqkit.v0.1_LS_k0_` prefix. A sequence before the
first header counts as one GXZ record and gives `-` for the whole member's fingerprint because
SeqKit requires FASTA headers.

**Key options (`gxz phylo -h`):** `--fast`, `--small`, `-T`/`--threads=N`, `-l`/`--list`, `-d`/`--dir=DIR`, `--batch-size=SIZE`, `--index=FILE`, `--name=NAME`, `-f`/`--force`, `--stock`, `-v`/`--verbose`.


### 3.2. Masked superstrings (gxz bms)

```text
gxz bms [options] <superstring> <mask> <output.bms>
```

Compresses and packages the components of a BiGreedy Masked Superstring (BMS) *k*-mer archive written by [KmerCamel](https://github.com/masked-superstrings/kmercamel) (`kmercamel bms` or `kmercamel ms2mssep`):

> [!NOTE]
> `kmercamel bms` currently requires the [`dev` branch](https://github.com/masked-superstrings/kmercamel/tree/dev) of KmerCamel; it is not yet in `main` or in a release.

```bash
kmercamel bms -k 31 -A -o x unitigs.fa
gxz bms --fast -j x.joins -a x.abundances x.superstr x.mask x.bms

# Standard decompression
tar -xf x.bms && xz -d x.superstr.xz && bzip2 -d x.mask.bz2 x.joins.bz2 x.abundances.bz2
```

* **`<superstring>`** → `<file>.xz` via the GXZ superstring encoder (stored in uppercase).
* **`<mask>`**, optional **`-j`/`--joins=FILE`**, and optional **`-a`/`--abundances=FILE`** → `<file>.bz2` via unmodified `libbz2` level 9 (byte-identical to `bzip2 -9`, preserved byte for byte).
* Before writing, `gxz bms` checks that mask and joins are `0`/`1` digits matching the superstring length (optional trailing newline ignored) and that the abundance count matches the unitig count.
* With `--fast`, `-T<N>` runs the superstring encoder and the `libbz2` members in parallel. `-d`/`--dir` sets an optional member directory prefix. Run `gxz bms -h` for all options.


### 3.3. Raw byte streams (gxz raw)

```text
gxz raw [--phylo | --superstring] [options] [INPUT] OUTPUT
```

Compresses a single file or pipe into a standard `.xz` stream **byte for byte** — no FASTA normalization, case conversion, gzip decoding, or tar framing. Choose `--phylo` (default) for ordered genome streams or `--superstring` for standalone superstrings.

```bash
gxz raw genomes.tar genomes.tar.xz
gxz raw --superstring sample.superstr sample.superstr.xz
xz -dc sample.superstr.xz | cmp - sample.superstr
tar -cf - genomes/ | gxz raw --fast collection.tar.xz
```

Run `gxz raw -h` for all options.


### 3.4. Extending GXZ to your own genomic data

If you have another genomic format where `xz` compresses well but encodes too slowly, GXZ is structured so you can specialize a new data mode without touching LZMA2 range coding, `.xz` framing, or decoders:

```text
inputs ──► input adapter ──► bytes ──► shared LZMA2 encoder core ──► standard .xz
           (mode-specific)                ▲
                               domain policy (gxz_tune.c)
```

* **How it fits together:** [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) documents the three-layer split, buffer/dictionary contracts, and invariants.
* **Step-by-step recipe:** [`docs/recipes/add-mode.md`](docs/recipes/add-mode.md) walks through adding a mode from scratch using `gxz bms` as the worked example (registering a mode, writing an input adapter, tuning policy rows, and verifying with standard tools).
* **Inspecting and tuning:** test existing policies directly on your data with `gxz raw`, inspect where `.xz` bits go with `aux/lzstat` and copy distances with `aux/kcov` (sources in `tools/`), explore settings with `--tune=NAME=VALUE` (`gxz --help=tune`), and print an exact reproducible config line with `--show-settings[=json]`. (Custom `--tune` runs are outside preset size targets.)
* **Rules and tests:** [`CONTRIBUTING.md`](CONTRIBUTING.md) lists the hard invariants, `ctest` suites, and benchmarking protocol.


## 4. FAQ

<a id="does-nucleotide-case-matter"></a>
### 4.1. Does nucleotide case matter?

In `gxz phylo` and `gxz bms`, uppercase and lowercase bases are treated identically and stored in uppercase; original sequence capitalization is lost.

| Command | Input | Recovered | Case behavior |
|---|---|---|---|
| `gxz phylo` | `aCgT` | `ACGT` | Sequence lines uppercased and unwrapped; FASTA header case preserved. |
| `gxz bms` | `aCgT` | `ACGT` | Superstring uppercased; separate `0`/`1` mask, joins, and abundances byte-exact. |
| `gxz raw` | `aCgT` | `aCgT` | Every input byte preserved verbatim. |

Keep the original FASTA (or use `gxz raw`) if you need lowercase soft-masking. For case-encoded masked superstrings (e.g., `.msfa`), split with `kmercamel ms2mssep` *before* changing case so the mask is not lost:

```bash
printf '>example\nACgt\n' > example.msfa
kmercamel ms2mssep -s example.superstr -m example.mask example.msfa
gxz bms example.superstr example.mask example.bms
tar -xOf example.bms example.superstr.xz | xz -dc   # ACGT
tar -xOf example.bms example.mask.bz2 | bzip2 -dc   # 1100
```

### 4.2. What is the difference between GXZ's `-T` and `xz -T`?

Standard `xz -T` splits the stream into independent blocks with fresh dictionaries, losing matches across neighboring genomes. GXZ writes one `.xz` Stream and one Block with a single continuous dictionary across threads. `-T1` spawns no extra threads; `-T0` uses half of the host's logical cores.

### 4.3. How much memory does GXZ use?

At `-T1`: roughly 0.5 GB for `--fast` and under 1 GB for the default preset (64 MiB dictionary, matching `xz -9` decoder RAM). `--small` retains up to 1500 MiB of history (scaled down automatically for smaller inputs and machines) and requires correspondingly more memory to decompress.

### 4.4. What if another `gxz` command is already installed?

Some distributions ship an unrelated Go utility also named `gxz`. Run `gxz --version` to check which binary is on your `PATH`, or invoke GXZ by explicit path (e.g., `./gxz`).

### 4.5. How was GXZ developed?

GXZ originated from our work on [phylogenetic compression](https://brinda.eu/mof) and [masked superstrings](#5-related-papers-and-software), where `xz -9 -T1` achieves high compression ratios but at low encoding speed. Initially built on [XZ Utils](https://github.com/tukaani-project/xz) (v5.8.4; now standalone against `liblzma`), GXZ optimizes encoding for the structure of genomic data while preserving compatibility with unmodified `xz` decoders. It was developed primarily with Claude Fable 5.2, assisted by GPT Astra 6.2/6.3 and Gemini 4 Neon.


## 5. Related papers and software

* **Phylogenetic compression:** K. Břinda et al., *Efficient and robust search of microbial genomes via phylogenetic compression*, *Nature Methods* 22, 692–697 (2025) — [paper](https://www.nature.com/articles/s41592-025-02625-2), [website](https://brinda.eu/mof), [MiniPhy](https://github.com/karel-brinda/miniphy), [Phylign](https://github.com/karel-brinda/phylign), [Attotree](https://github.com/karel-brinda/attotree).
* **Masked superstrings:** O. Sladký, P. Veselý, and K. Břinda, *Masked superstrings as a unified framework for textual k-mer set representations*, *bioRxiv* (2023) — [preprint](https://doi.org/10.1101/2023.02.01.526717), [KmerCamel](https://github.com/masked-superstrings/kmercamel).


## 6. Issues

Please use [GitHub issues](https://github.com/karel-brinda/gxz/issues).


## 7. Changelog

See [`CHANGELOG.md`](CHANGELOG.md) and [Releases](https://github.com/karel-brinda/gxz/releases).


## 8. License

[MIT](LICENSE). GXZ links `liblzma` (0BSD), `zlib` (zlib license), and `libbz2` (BSD-style bzip2 license).


## 9. Contact

* [Karel Brinda](https://brinda.eu) \<karel.brinda@inria.fr\>
