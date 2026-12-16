# GXZ — genomic XZ

[![CI](https://github.com/karel-brinda/gxz/actions/workflows/ci.yml/badge.svg)](https://github.com/karel-brinda/gxz/actions/workflows/ci.yml)

`gxz` compresses genomic data into ordinary `.xz` streams, much faster than `xz` at close to the same size, with
encoders specialized for one kind of data each. Everything it writes is read by unmodified `xz`, `tar` and
`bzip2`; there is no GXZ decompressor.

| Command | Data | Output |
|---|---|---|
| `gxz phylo` | phylogenetically ordered bacterial genomes (FASTA, optionally gzip) | MiniPhy-style `.tar.xz` |
| `gxz bms` | components of a BiGreedy Masked Superstring (BMS) archive of a k-mer set | `.bms`: tar of `.xz` and `.bz2` members |
| `gxz raw` | one file or byte stream, preserved exactly | `.xz` |

All three commands accept the same presets. The size targets below apply to the Phylo and BMS benchmarks
on each dataset separately. See [`CHANGELOG.md`](CHANGELOG.md) for validation results. Compression ratios
on arbitrary raw input depend on its contents.

| Preset | Size target | Goal |
|---|---|---|
| `--fast` | at most 10% above `xz -9 -T1` | highest throughput |
| *(none)* | at most 1% above `xz -9 -T1` | throughput at the size of `xz -9` |
| `--small` | at most 1% above `xz -e --lzma2=preset=9,dict=1500MiB,nice=250 -T1` | smallest archive |

Use `--stock` to run the same input processing with liblzma preset 9 for the XZ stream.
In BMS this applies to the superstring. The bit vectors still use bzip2.

## Installation

Requirements: a C11 compiler, CMake ≥ 3.16, liblzma (XZ Utils ≥ 5.2, with its header), zlib and libbz2; Linux
or macOS.

```bash
git clone https://github.com/karel-brinda/gxz && cd gxz
cmake .
make -j 4                                 # ./gxz
ctest                                     # optional: edge suites (python3, xz, bzip2 and tar on PATH)
cmake --install . --prefix ~/.local       # optional
```

Packages of the libraries: `liblzma-dev zlib1g-dev libbz2-dev` (Debian, Ubuntu), `xz-devel zlib-devel
bzip2-devel` (Fedora), `brew install xz` (macOS: zlib and libbz2 come with the system). `-DGXZ_BMS=OFF` builds
without libbz2 and without `gxz bms`.

Some systems ship another program called `gxz` (the XZ command of Go): check with `gxz --version`, or run this one
by path.

## `gxz phylo`

`gxz phylo [options] [INPUT ...] OUTPUT`

The **last argument is the output**. Supply FASTA files (plain or gzip) in the order you want them
archived. With `-l` or `--list`, each input is a text file containing one genome path per line. GXZ reads
the lists in order and resolves paths from the current working directory. It never reorders or
reorients sequences. Omitting the command selects `phylo`.

```bash
gxz phylo a.fa b.fa.gz pair.tar.xz
gxz phylo -l genomes.list collection.tar.xz
gxz phylo --fast -T8 -d batch -l first.list second.list all.tar.xz
gxz phylo --small -l genomes.list compact.tar.xz
xz -dc collection.tar.xz | tar -xf -
```

With only the output argument, GXZ reads stdin. An explicit `-` can stand for one input or for the
output. FASTA on stdin becomes one archive member named `stdin.fa`. Set `--name` to change this
filename. List input is read in full before compression.

```bash
gxz phylo --name sample.fa sample.tar.xz < sample.fa
gxz phylo -l collection.tar.xz < genomes.list
gxz phylo -l genomes.list - | xz -dc | tar -tf -
gxz phylo -l - < genomes.list > copy.tar.xz
```

Use `-f` or `--force` to replace an existing Phylo archive. GXZ refuses to replace an input even with
`-f`. Shell redirection with `>` opens the destination before GXZ runs, so use a named output for this
protection. With `--batch-size`, supply a file prefix. Each numbered archive is checked separately.

```bash
gxz phylo --fast --batch-size 100 -d batch -l genomes.list out.tar.xz   # out__0001.tar.xz, ... of about 100 MB
```

Members use the input basename with a trailing `.gz` removed and an optional directory prefix (`-d`).
GXZ writes a deterministic ustar archive with one uppercase sequence line per FASTA record. It preserves
header case, removes blank lines and CR, and keeps all other characters.

## `gxz bms`

```bash
kmercamel bms -k 31 -A -o x unitigs.fa                    # writes x.superstr, x.mask, x.joins, x.abundances
gxz bms --fast -j x.joins -a x.abundances x.superstr x.mask x.bms
tar -xf x.bms && xz -d x.superstr.xz && bzip2 -d x.mask.bz2 x.joins.bz2 x.abundances.bz2
```

The superstring is coded by the GXZ encoder as `.xz`; mask, joins and abundances are the streams of `bzip2 -9`
(written in-process by the unmodified libbz2, in parallel with `-T<N>`). The superstring is stored in upper case
(with a separate mask, case carries no information); mask, joins and abundances are kept byte for byte. Before
writing, `gxz bms` checks that mask and joins are digits `0` and `1`, one per position of the superstring (a
final line feed is optional and not counted), and that there are as many abundances as unitigs. `-T<N>` with
N > 1 is available with `--fast`. [KmerCamel](https://github.com/masked-superstrings/kmercamel) writes the
components.

## Does nucleotide case matter?

**Uppercase and lowercase letters represent the same nucleotide in both modes.** Both modes store every
nucleotide in order, in uppercase. The original capitalization of the sequence is lost.

| Input | Sequence supplied | Sequence recovered | What happens to case |
|---|---|---|---|
| `gxz phylo` FASTA | `aCgT` | `ACGT` | GXZ uppercases sequence lines and preserves header case. |
| `gxz bms` superstring | `aCgT` | `ACGT` | GXZ uppercases only the superstring. The separate 0/1 mask is byte-exact. |

Keep the original FASTA if you need lowercase annotations such as soft masking. A masked superstring that
encodes membership in letter case must be split first with `kmercamel ms2mssep`; changing case before splitting
destroys the mask. For example, `ACgt` splits into superstring `ACGT` and mask `1100`:

```bash
printf '>example\nACgt\n' > example.msfa
kmercamel ms2mssep -s example.superstr -m example.mask example.msfa
gxz bms example.superstr example.mask example.bms
tar -xOf example.bms example.superstr.xz | xz -dc     # ACGT
tar -xOf example.bms example.mask.bz2 | bzip2 -dc     # 1100
```

## `gxz raw`

`gxz raw [--phylo | --superstring] [options] [INPUT] OUTPUT`

Use `gxz raw` to compress an existing tar archive or pipe bytes directly into GXZ. Stock `xz -dc` recovers
the exact input, including letter case, line breaks and binary data. GXZ adds no tar headers and leaves
gzip input compressed.

The default `--phylo` policy looks for matches typical of ordered genome collections. Choose
`--superstring` for a standalone superstring. Both policies preserve every byte. Use `gxz bms` to
package a superstring with its mask and other components.

```bash
gxz raw genomes.tar genomes.tar.xz
gxz raw --superstring sample.superstr sample.superstr.xz
xz -dc sample.superstr.xz | cmp - sample.superstr
```

As with `gxz phylo`, the last argument is the output. Omit the input or use `-` to read stdin.
Use `-` as the output to write stdout. For a named output, `-f` or `--force` permits replacing an
existing file while protecting the input.

```bash
tar -cf - genomes/ | gxz raw --fast collection.tar.xz
gxz raw --phylo genomes.tar - | xz -dc | tar -tf -
gxz raw - < sample.fa | xz -dc | cmp - sample.fa
```

Raw mode accepts one input stream. Use `--fast` for multiple threads with `--superstring`.
Run `gxz raw --help` for all options.

## Guarantees

- One `.xz` Stream with one Block and one dictionary; decodes with unmodified `xz`.
- An output is never one of the inputs; a failed run leaves an existing archive untouched and no partial file.
- `-T1` uses one thread; `-T<N>` at most N.
- Memory at `-T1`: about 0.5 GB (`--fast`), below 1 GB (default); `--small` keeps up to 1500 MiB of history
  (less for small inputs and small machines) and needs correspondingly more, as does decompression of its
  archives (like the reference `xz` command above).

## Expert settings

The three presets are complete configurations; nothing else is needed. For experiments, `gxz --help=tune` lists
the settings that `--tune=NAME=VALUE` overrides, and `gxz <command> [preset] --show-settings` prints the
configuration in use with a line that reproduces it. A run with overrides is outside the size target of its
preset.

## More

[`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) (how it is built), [`CONTRIBUTING.md`](CONTRIBUTING.md)
(invariants, tests, measuring), [`docs/recipes/add-mode.md`](docs/recipes/add-mode.md) (adding a data mode),
`tools/` (`lzstat`: where the bits of an `.xz` stream go; `kcov`: where the sequence of a genome list could be
copied from).

GXZ was developed with AI coding agents (Claude, with reviews by other models) under human supervision. The
commit history records the source of each adopted idea.

## License

[MIT](LICENSE). GXZ links liblzma (0BSD), zlib (zlib license) and libbz2 (BSD-style bzip2 license).
