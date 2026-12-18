#!/bin/sh
# SPDX-License-Identifier: MIT
#
# Differential test of two gxz binaries (the Rust port against the C
# reference): every case runs both binaries in the same fresh directory,
# one after the other, and compares the exit status, stdout, stderr and
# every file left in the directory (inputs included, so that a changed
# input is a mismatch too) byte for byte.
#
# Usage: diff.sh <gxz under test> <reference gxz> <workdir> [heavy]
#   heavy: also a genome collection and, if given, a real BMS component
#   set. GXZ_BENCH names a directory with a list file mpneumo_01.list
#   (e.g. the 140 genomes of mycoplasma_pneumoniae__01 from Zenodo
#   4602622) whose lines read benchmarking-files/<path relative to
#   GXZ_BENCH>: each case links benchmarking-files to GXZ_BENCH; GXZ_BMS names a
#   superstring and its mask without the suffixes .superstr and .mask.
#   Everything else takes seconds.
# Engine-independent behaviour only: archives are made with --stock (the
# genome engine is not part of the binary under test until integration).
# Prints one line per case and "N/M cases identical"; exits 1 on any
# mismatch.
set -u
R=$1; C=$2; W=$3; HEAVY=${4:-}
case $R in /*) ;; *) R=$(pwd)/$R;; esac
case $C in /*) ;; *) C=$(pwd)/$C;; esac
XB=${GXZ_BENCH:-}   # heavy cases: directory of the collection (see above)
mkdir -p "$W" || exit 1
W=$(cd "$W" && pwd)
FX=$W/fx
rm -rf "$FX" "$W/run"
mkdir -p "$FX"
pass=0; total=0; fails=""

######################################################################
# Fixtures (relative names inside every case directory)
######################################################################
(
cd "$FX" || exit 1
printf '>a1 first contig\nACGTACGTTTGACCAGTAGGCATCGATCGGATCGATCGACTGATCGTAGC\n>a2\nTTTTGGGGCCCCAAAA\n' > a.fa
# wrapped lines, CRLF, lowercase and IUPAC symbols, blank lines, empty
# records, no trailing newline
printf '>b1 Mixed Case Header\r\nacgtnRYswkm\r\nbdhvACGT\r\n\r\n>b2 empty\r\n>b3\r\nn-*.acgt\r\n\n\n>b4 last' > b.fa
# headerless leading sequence, then records
printf 'acgtacgt\nTTTT\n>h1\nGGGG\n' > headless.fa
printf '' > empty.fa
printf '\n\n\r\n' > blank.fa
printf '>only header' > onlyhdr.fa
printf '>x1\nACGT\n>x2\nCCGG\n' > c.fa
gzip -c c.fa > c.fa.gz
printf '>m1\nACGTACGT\n' > m1; printf '>m2\nGGGGCCCC\n' > m2
gzip -c m1 > multi.fa.gz; gzip -c m2 >> multi.fa.gz; rm m1 m2
head -c 20 c.fa.gz > trunc.fa.gz
cat c.fa.gz > trail.fa.gz; printf 'garbage' >> trail.fa.gz
cat c.fa.gz > zpad.fa.gz; printf '\000\000\000\000' >> zpad.fa.gz
cat c.fa.gz > cut2.fa.gz; head -c 12 c.fa.gz >> cut2.fa.gz
printf '\037\213not really gzip' > bad.fa.gz
mkdir -p d1 d2
printf '>d1\nAAAA\n' > d1/x.fa
printf '>d2\nCCCC\n' > d2/x.fa
printf '>d3\nGGGG\n' > d2/a.fa.gz.fa
# long paths: a ustar prefix split and a PAX header
L1=dddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddd
mkdir -p "$L1"
printf '>long\nACGT\n' > "$L1/x.fa"
L2=nnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnnn.fa
printf '>pax\nACGTTT\n' > "$L2"
printf 'a.fa\nb.fa\n\n  c.fa.gz  \r\nheadless.fa\n' > l1.list
printf 'multi.fa.gz\r\nd1/x.fa\n' > l2.list
printf 'a.fa\nd1/x.fa\nd2/x.fa\n' > dup.list
printf 'a.fa\n-\n' > dash.list
printf 'a.fa\nmissing.fa\nc.fa\n' > miss.list
printf 'a.fa\n\000b.fa\n' > nul.list
printf "$L1/x.fa\n$L2\n" > long.list
# a larger collection for batching: 12 genomes of 40 kB of pseudo-random
# bases (a fixed LCG, so the fixture is the same on every run)
python3 -I - <<'PY'
import random
r = random.Random(12345)
for g in range(1, 13):
    with open("g%02d.fa" % g, "w") as f:
        f.write(">g%d\n" % g)
        for _ in range(500):
            f.write("".join(r.choice("ACGT") for _ in range(80)) + "\n")
PY
ls g??.fa > gen.list
# BMS components: a mixed-case superstring and consistent mask, joins and
# abundances (3 unitigs with joins: runs 1111, 111 and the join at 12)
printf 'acgtACGTnnACGTacgtAA\n' > x.superstr
printf '11110001110011100000\n' > x.mask
printf '00000000000010000000\n' > x.joins
printf '7\n8\n-9\n' > x.abundances
printf '7\n8\n' > short.abundances
printf '11110001110011100000' > nolf.mask
printf '1111000111001110000\n' > shortm.mask
printf '11110001112011100000\n' > bad.mask
printf '7 x\n' > bad.abundances
# bigger: a 5 MB mask and joins (several bzip2 blocks, so that -T4 splices
# blocks) and a superstring of the same length
awk 'BEGIN { s = 777; n = 5000000; m = ""; j = ""; q = "";
	for (i = 0; i < n; ) { s = (s * 1103515245 + 12345) % 2147483648; r = int(s / 65536);
		len = r % 40 + 1; bit = (r / 64) % 2 >= 1 ? "1" : "0";
		for (k = 0; k < len && i < n; ++k) { printf("%s", bit) > "big.mask"; ++i } }
	printf("\n") > "big.mask" }'
tr '01' '00' < big.mask > big.joins
tr '01' 'aC' < big.mask > big.superstr
# constant input: one block covers far more than 900 kB of input
head -c 3000000 /dev/zero | tr '\000' '1' > const.mask
head -c 3000000 /dev/zero | tr '\000' 'A' > const.superstr
printf 'raw\000bytes\377 with NUL and high bits\nacgt\n' > raw.bin
printf 'old archive\n' > old.tar.xz
ln -s a.fa link.fa
ln a.fa hard.fa
) || exit 1

######################################################################
# Runner
######################################################################
snap() { # snap <dir> <out>: status, stdout, stderr and every file
	(cd "$1" && find . -type f -o -type l | LC_ALL=C sort) > "$2"
}

t() { # t <label> [STDIN=file] [CWD=dir] -- <args...>
	lab=$1; shift
	sin=/dev/null; bf=
	while [ $# -gt 0 ] && [ "$1" != "--" ]; do
		case $1 in STDIN=*) sin=${1#STDIN=};; BF=1) bf=1;; esac
		shift
	done
	shift
	total=$((total + 1))
	for who in c r; do
		bin=$C; [ $who = r ] && bin=$R
		d=$W/run/$who
		rm -rf "$d"; mkdir -p "$d"; (cd "$FX" && tar cf - .) | (cd "$d" && tar xf -)
		[ -n "$bf" ] && ln -s "$XB" "$d/benchmarking-files"
		cd "$d"
		s=$sin; case $s in /*|/dev/*) ;; *) s=$d/$s;; esac
		"$bin" "$@" < "$s" > "$W/run/$who.stdout" 2> "$W/run/$who.stderr"
		echo $? > "$W/run/$who.status"
		[ -n "$bf" ] && rm "$d/benchmarking-files"
		cd "$W"
	done
	if cmp -s run/c.status run/r.status && cmp -s run/c.stdout run/r.stdout \
			&& cmp -s run/c.stderr run/r.stderr \
			&& diff -r run/c run/r > /dev/null 2>&1; then
		pass=$((pass + 1))
		echo "ok    $lab (status $(cat run/c.status))"
	else
		fails="$fails $lab"
		echo "FAIL  $lab"
		cmp run/c.status run/r.status >/dev/null || echo "      status: C $(cat run/c.status), Rust $(cat run/r.status)"
		cmp -s run/c.stdout run/r.stdout || echo "      stdout differs"
		cmp -s run/c.stderr run/r.stderr || { echo "      stderr: C:"; sed 's/^/        /' run/c.stderr | head -5; echo "      Rust:"; sed 's/^/        /' run/r.stderr | head -5; }
		diff -r run/c run/r 2>&1 | sed 's/^/      /' | head -8
		mkdir -p "$W/fail/$lab"; cp -R run/. "$W/fail/$lab/" 2>/dev/null
	fi
}

S=--stock

######################################################################
# Command line, help, version, errors
######################################################################
t noargs --
t help -- --help
t help-h -- -h
t version -- --version
t version-V -- -V
t phylo-help -- phylo --help
t phylo-h -- phylo -h
t raw-help -- raw -h
t bms-help -- bms --help
t help-tune -- --help=tune
t help-bad -- phylo --help=foo
t help-inline-after -- phylo -fvh
t unknown-long -- phylo --frobnicate a.fa o.tar.xz
t unknown-short -- phylo -x a.fa o.tar.xz
t unknown-cluster -- phylo -fvq a.fa o.tar.xz
t fast-small -- phylo --fast --small a.fa o.tar.xz
t small-fast -- phylo --small --fast a.fa o.tar.xz
t fast-fast -- phylo $S --fast --fast a.fa o.tar.xz
t threads-bad -- phylo -T x a.fa o.tar.xz
t threads-long -- phylo -T12345 a.fa o.tar.xz
t threads-empty -- phylo --threads= a.fa o.tar.xz
t threads-neg -- phylo -T-1 a.fa o.tar.xz
t threads-missing -- phylo a.fa o.tar.xz -T
t dir-missing -- phylo a.fa o.tar.xz --dir
t tune-stock -- phylo $S --tune=dict=8MiB a.fa o.tar.xz
t show-settings-stock -- phylo $S --show-settings
t show-settings-bad -- phylo $S --show-settings=xml
t raw-option -- phylo --raw a.fa o.tar.xz
t raw-option-bms -- bms --raw x.superstr x.mask o.bms
t batch-bms -- bms --batch-size=1 x.superstr x.mask o.bms
t batch-raw -- raw --max-size 1 raw.bin o.xz
t index-raw -- raw --index=i.tsv raw.bin o.xz
t index-twice -- phylo $S --index=i.tsv --index=j.tsv a.fa o.tar.xz
t list-raw -- raw -l raw.bin o.xz
t name-bms -- bms --name=x x.superstr x.mask o.bms
t dir-raw -- raw -d x raw.bin o.xz
t dir-raw-empty -- raw --dir= raw.bin o.xz
t raw-policy-both -- raw $S --phylo --superstring raw.bin o.xz
t raw-policy-same -- raw $S --superstring --superstring -f raw.bin o.xz
t joins-phylo -- phylo --joins=x a.fa o.tar.xz
t joins-short-phylo -- phylo -j x a.fa o.tar.xz
t phylo-no-pos --
t phylo-only-opts -- phylo $S -f
t raw-no-pos -- raw $S
t raw-3-pos -- raw $S a b c
t bms-2-pos -- bms $S x.superstr x.mask
t bms-stdout -- bms $S x.superstr x.mask -
t batch-stdout -- phylo $S --batch-size=1 a.fa -
t batch-size-bad -- phylo $S --batch-size=abc a.fa o.tar.xz
t batch-size-suffix -- phylo $S --batch-size=1X a.fa o.tar.xz
t batch-size-tail -- phylo $S --batch-size=1MBx a.fa o.tar.xz
t batch-size-neg -- phylo $S --batch-size=-1 a.fa o.tar.xz
t batch-size-huge -- phylo $S --batch-size=1e30 a.fa o.tar.xz
t batch-size-inf -- phylo $S --batch-size=inf a.fa o.tar.xz
t stdin-twice -- phylo $S - - o.tar.xz
t name-no-stdin -- phylo $S --name=s.fa a.fa o.tar.xz
t name-list -- phylo $S -l --name=s.fa - o.tar.xz
t name-slash -- phylo $S --name=a/b - o.tar.xz
t name-dot -- phylo $S --name=.. - o.tar.xz
t name-empty -- phylo $S --name= - o.tar.xz
t index-dash -- phylo $S --index=- a.fa o.tar.xz
t index-empty -- phylo $S --index= a.fa o.tar.xz
t index-tab-name -- phylo $S --index=i.tsv a.fa "o	x.tar.xz"
t index-dir-cr -- phylo $S --index=i.tsv -d "x
y" a.fa o.tar.xz
t index-is-dir -- phylo $S --index=d1 a.fa o.tar.xz
t index-exists -- phylo $S --index=a.fa c.fa o.tar.xz
t index-is-archive -- phylo $S --index=o.tar.xz -f a.fa o.tar.xz
t double-dash -- phylo $S -f -- a.fa o.tar.xz
t T0 -- phylo $S -T0 -f a.fa o.tar.xz
t T64plus -- phylo $S -T 0200 -f a.fa o.tar.xz
t levels -- phylo $S -0 a.fa o.tar.xz

######################################################################
# Phylo archives (--stock)
######################################################################
t fasta-args -- phylo $S a.fa b.fa headless.fa o.tar.xz
t fasta-args-T4 -- phylo $S -T4 a.fa b.fa headless.fa c.fa.gz o.tar.xz
t empty-files -- phylo $S empty.fa blank.fa onlyhdr.fa o.tar.xz
t gz -- phylo $S c.fa.gz multi.fa.gz zpad.fa.gz o.tar.xz
t gz-trunc -- phylo $S a.fa trunc.fa.gz o.tar.xz
t gz-trail -- phylo $S a.fa trail.fa.gz o.tar.xz
t gz-cut-member -- phylo $S cut2.fa.gz o.tar.xz
t gz-bad -- phylo $S bad.fa.gz o.tar.xz
t gz-trunc-T4 -- phylo $S -T4 a.fa c.fa trunc.fa.gz o.tar.xz
t stdin STDIN=b.fa -- phylo $S o.tar.xz
t stdin-dash STDIN=b.fa -- phylo $S a.fa - o.tar.xz
t stdin-name STDIN=b.fa -- phylo $S --name=sample.fna.gz - o.tar.xz
t stdin-name-sep STDIN=b.fa -- phylo $S --name sample.fa o.tar.xz
t stdin-gz STDIN=multi.fa.gz -- phylo $S --name=s.fa - o.tar.xz
t stdout -- phylo $S a.fa c.fa.gz -
t stdout-stdin STDIN=a.fa -- phylo $S - -
t lists -- phylo $S -l l1.list l2.list o.tar.xz
t list-long -- phylo $S --list l1.list o.tar.xz
t list-stdin STDIN=l2.list -- phylo $S -l - o.tar.xz
t list-stdin-implicit STDIN=l2.list -- phylo $S -l o.tar.xz
t list-dash -- phylo $S -l dash.list o.tar.xz
t list-missing-file -- phylo $S -l miss.list o.tar.xz
t list-missing-file-T4 -- phylo $S -T4 -l miss.list o.tar.xz
t list-nul -- phylo $S -l nul.list o.tar.xz
t list-absent -- phylo $S -l nope.list o.tar.xz
t empty-list -- phylo $S -l empty.fa o.tar.xz
t empty-list-batch -- phylo $S --batch-size=1 -l empty.fa o.tar.xz
t dup-dirs -- phylo $S -l dup.list o.tar.xz
t dup-gz -- phylo $S c.fa c.fa.gz o.tar.xz
t dup-stdin STDIN=a.fa -- phylo $S --name=a.fa a.fa - o.tar.xz
t dup-default-stdin STDIN=a.fa -- phylo $S - d1/x.fa o.tar.xz
t dir -- phylo $S -d batch01 a.fa d1/x.fa o.tar.xz
t dir-slashes -- phylo $S --dir=batch01// a.fa o.tar.xz
t dir-empty -- phylo $S --dir= a.fa o.tar.xz
t dir-cluster -- phylo $S -fdpre a.fa o.tar.xz
t prefix -- phylo $S --prefix pre a.fa o.tar.xz
t long-paths -- phylo $S -l long.list o.tar.xz
t long-dir -- phylo $S -d dddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddd a.fa o.tar.xz
t missing-input -- phylo $S a.fa nope.fa o.tar.xz
t dir-input -- phylo $S a.fa d1 o.tar.xz
t exists -- phylo $S a.fa old.tar.xz
t exists-force -- phylo $S -f a.fa old.tar.xz
t out-is-input -- phylo $S -f a.fa c.fa a.fa
t out-is-link -- phylo $S -f a.fa link.fa
t out-is-hardlink -- phylo $S -f a.fa hard.fa
t out-is-list -- phylo $S -f -l l2.list l2.list
t out-is-dir -- phylo $S a.fa d1
t out-in-missing-dir -- phylo $S a.fa nodir/o.tar.xz
t out-devnull -- phylo $S a.fa /dev/null
t index -- phylo $S --index=i.tsv a.fa b.fa headless.fa empty.fa onlyhdr.fa c.fa.gz o.tar.xz
t index-stdout -- phylo $S --index i.tsv a.fa -
t index-exists-force -- phylo $S -f --index=old.tar.xz a.fa o.tar.xz
t index-fail -- phylo $S --index=i.tsv a.fa nope.fa o.tar.xz
t index-T4 -- phylo $S -T4 --index=i.tsv -l gen.list o.tar.xz
t batch -- phylo $S --batch-size=10k -l gen.list o.tar.xz
t batch-dir -- phylo $S --max-size 0.02M -d grp/ -l gen.list out
t batch-index -- phylo $S --batch-size=15kB -d grp --index=i.tsv -l gen.list o.tar.xz
t batch-T4 -- phylo $S -T4 --batch-size=10000B -l gen.list o.tar.xz
t batch-big -- phylo $S --batch-size=1G -l gen.list o.tar.xz
t batch-exists -- phylo $S --batch-size=10k -l gen.list old.tar.xz
t batch-fail -- phylo $S --batch-size=1k a.fa c.fa nope.fa o.tar.xz
t collection-T1 -- phylo $S -T1 -l gen.list o.tar.xz
t collection-T4 -- phylo $S -T4 -l gen.list o.tar.xz
t collection-T2 -- phylo $S -T 2 -l gen.list o.tar.xz
t default-phylo -- $S a.fa o.tar.xz
t verbose -- phylo $S -v -v --verbose a.fa o.tar.xz

######################################################################
# raw
######################################################################
t raw-file -- raw $S raw.bin o.xz
t raw-file-stdout -- raw $S raw.bin -
t raw-stdin STDIN=raw.bin -- raw $S o.xz
t raw-stdin-dash STDIN=raw.bin -- raw $S - -
t raw-superstring -- raw $S --superstring raw.bin o.xz
t raw-T4 -- raw $S -T4 big.superstr o.xz
t raw-missing -- raw $S nope.bin o.xz
t raw-dir-input -- raw $S d1 o.xz
t raw-out-is-input -- raw $S -f raw.bin raw.bin
t raw-exists -- raw $S raw.bin old.tar.xz
t raw-empty -- raw $S empty.fa o.xz

######################################################################
# bms
######################################################################
t bms -- bms $S x.superstr x.mask o.bms
t bms-all -- bms $S -j x.joins -a x.abundances x.superstr x.mask o.bms
t bms-all-long -- bms $S --joins x.joins --abundances=x.abundances -d pre/ x.superstr x.mask o.bms
t bms-cluster -- bms $S -fjx.joins x.superstr x.mask o.bms
t bms-abund-nojoins -- bms $S -a short.abundances x.superstr x.mask o.bms
t bms-abund-count -- bms $S -j x.joins -a short.abundances x.superstr x.mask o.bms
t bms-abund-bad -- bms $S -a bad.abundances x.superstr x.mask o.bms
t bms-nolf-mask -- bms $S x.superstr nolf.mask o.bms
t bms-short-mask -- bms $S x.superstr shortm.mask o.bms
t bms-bad-mask -- bms $S x.superstr bad.mask o.bms
t bms-same-names -- bms $S x.superstr d1/../x.superstr o.bms
t bms-same-member -- bms $S -j d1/x.mask x.superstr x.mask o.bms
t bms-missing -- bms $S x.superstr nope.mask o.bms
t bms-not-regular -- bms $S x.superstr d1 o.bms
t bms-out-is-input -- bms $S -f x.superstr x.mask x.mask
t bms-exists -- bms $S x.superstr x.mask old.tar.xz
t bms-long-name -- bms $S -d dddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddddd x.superstr x.mask o.bms
t bms-T1-big -- bms $S -T1 -j big.joins big.superstr big.mask o.bms
t bms-T4-big -- bms $S -T4 -j big.joins big.superstr big.mask o.bms
t bms-T3-const -- bms $S -T3 const.superstr const.mask o.bms
t bms-T0 -- bms $S -T0 x.superstr x.mask o.bms
t bms-genome-threads -- bms -T4 x.superstr x.mask o.bms
t bms-devnull -- bms $S x.superstr x.mask /dev/null

if [ -n "$HEAVY" ]; then
	[ -n "$XB" ] || { echo "heavy: set GXZ_BENCH" >&2; exit 2; }
	M=$XB
	head -n 30 "$M/mpneumo_01.list" > "$FX/mp30.list"
	t mpneumo30-batch BF=1 -- phylo $S --batch-size=0.1M -d mp --index=i.tsv -l mp30.list o.tar.xz
	t mpneumo30-batch-T4 BF=1 -- phylo $S -T4 --batch-size=0.15M -l mp30.list o.tar.xz
	t mpneumo-T1 BF=1 -- phylo $S -T1 -d mycoplasma_pneumoniae__01 -l benchmarking-files/mpneumo_01.list o.tar.xz
	t mpneumo-T4 BF=1 -- phylo $S -T4 -d mycoplasma_pneumoniae__01 --index=i.tsv -l benchmarking-files/mpneumo_01.list o.tar.xz
	P=${GXZ_BMS:-}
	if [ -n "$P" ] && [ -f "$P.superstr" ] && [ -f "$P.mask" ]; then
		t bms-real-T1 -- bms $S -T1 "$P.superstr" "$P.mask" o.bms
		t bms-real-T4 -- bms $S -T4 "$P.superstr" "$P.mask" o.bms
	fi
fi

echo "$pass/$total cases identical"
[ -z "$fails" ] || { echo "mismatches:$fails"; exit 1; }
exit 0
