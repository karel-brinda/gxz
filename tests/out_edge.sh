#!/bin/sh
# Output safety of gxz (gxz_out.c): an output that is one of the inputs
# (the same path, the path spelled with ./, a symbolic link, a hard link)
# must be refused with every input unchanged, for `gxz phylo` (genome
# files, the list, batch destinations), `gxz bms` and `gxz raw`; a failed
# run must leave an existing archive as it was and no temporary file.
# Usage (from the repository root): out_edge.sh [<gxz>]
# Prints one line per case and "N/N passed"; exits 1 if any case failed.
set -u
g=${1:-./gxz}
case $g in /*) ;; *) g=$(pwd)/$g;; esac
t=$(mktemp -d "${TMPDIR:-/tmp}/out_edge.XXXXXX") || exit 1
trap 'rm -rf "$t"' EXIT
cd "$t" || exit 1
pass=0; total=0

mk() { # fresh inputs
	rm -rf w; mkdir w
	printf '>a contig one\nACGTACGTTTGACCAGTAGGCATCGATCGGATCGATCGACTGATCGTAGCTAGCTAGTCGATCGATGCA\n' > w/a.fa
	printf '>b contig one\nACGTACGTTTGACCAGTAGGCATCGATCGGTTCGATCGACTGATCGTAGCTAGCTAGTCGATCGATGCA\n' > w/b.fa
	printf 'w/a.fa\nw/b.fa\n' > w/list.txt
	printf 'ACGTACGTTTGACCAGTAGG\n' > w/x.superstr
	printf '11110000111100001111\n' > w/x.mask
	printf '00000000000000000000\n' > w/x.joins
	printf '7\n8\n9\n' > w/x.abundances
	printf 'previous archive\n' > w/old.out
	(cd w && shasum -a 256 a.fa b.fa list.txt x.superstr x.mask x.joins x.abundances old.out) > sums
}

unchanged() { (cd w && shasum -a 256 -c ../sums > /dev/null 2>&1) && [ -z "$(find w -name '*.gxz-tmp.*')" ]; }

bad() { # bad <label> <gxz args...>: must fail, inputs unchanged, no temporary file
	lab=$1; shift
	total=$((total + 1))
	if "$g" "$@" > stdout 2> err; then
		echo "FAIL  $lab: accepted"
	elif ! unchanged; then
		echo "FAIL  $lab: an input changed or a temporary file was left"
	else
		pass=$((pass + 1)); echo "ok    $lab ($(head -n 1 err | cut -c1-60))"
	fi
}

good() { # good <label> <output> <gxz args...>: must succeed and leave no temporary file
	lab=$1; o=$2; shift 2
	total=$((total + 1))
	if "$g" "$@" > stdout 2> err && [ -s "$o" ] && unchanged; then
		pass=$((pass + 1)); echo "ok    $lab"
	else
		echo "FAIL  $lab: $(head -n 1 err)"
	fi
}

for preset in --fast ""; do
	mk
	bad "phylo $preset: output is a genome" phylo $preset -fl w/list.txt w/a.fa
	bad "phylo $preset: output is a genome, ./ spelling" phylo $preset -fl w/list.txt ./w/../w/b.fa
	bad "phylo $preset: output is the list" phylo $preset -fl w/list.txt w/list.txt
	bad "index: redirected archive" phylo -f --index stdout w/a.fa -
	bad "index: existing" phylo --index w/old.out w/a.fa w/must-not-exist
	bad "index: input" phylo -f --index w/a.fa w/a.fa w/must-not-exist
	bad "index: input list" phylo -fl --index w/list.txt w/list.txt w/must-not-exist
	bad "index: same new path as archive" phylo -f --index w/must-not-exist w/a.fa ./w/must-not-exist
	bad "index: same existing path as archive" phylo -f --index w/old.out w/a.fa w/old.out
	bad "index: same path as batch" phylo -f --index w/set__0001.tar.xz --batch-size 1 w/a.fa w/set.tar.xz
	bad "index: failure keeps previous index" phylo -f --index w/old.out w/a.fa w/missing.fa w/must-not-exist
	bad "index: duplicate" phylo -f --index w/x --index w/y w/a.fa w/must-not-exist
	bad "index: malformed member" phylo --index w/x -d "$(printf 'bad\tname')" w/a.fa w/must-not-exist
	bad "index: raw" raw --index w/x w/a.fa w/must-not-exist
	bad "index: bms" bms --index w/x w/x.superstr w/x.mask w/must-not-exist
	[ ! -e w/must-not-exist ] && [ ! -e w/set__0001.tar.xz ] && [ ! -e w/x ] && [ ! -e w/y ] || exit 1
	bad "phylo $preset: force cannot replace input" phylo $preset -f w/a.fa w/b.fa ./w/b.fa
	bad "phylo $preset: omitted output" phylo $preset w/a.fa w/b.fa
	bad "phylo $preset: existing archive" phylo $preset -l w/list.txt w/old.out
	bad "phylo $preset: redirected FASTA" phylo $preset -f w/a.fa < w/a.fa
	printf 'w/b.fa\n' > w/second.list
	printf 'w/a.fa\n' > w/first.list
	cp w/second.list w/expected
	bad "phylo $preset: second list as output" phylo $preset -fl w/first.list w/second.list w/second.list
	cmp -s w/expected w/second.list || exit 1
	ln -s a.fa w/sym.out; bad "phylo $preset: output is a symbolic link to a genome" phylo $preset -fl w/list.txt w/sym.out; rm w/sym.out
	ln w/b.fa w/hard.out; bad "phylo $preset: output is a hard link to a genome" phylo $preset -fl w/list.txt w/hard.out; rm w/hard.out
	ln w/list.txt w/hard.out; bad "phylo $preset: output is a hard link to the list" phylo $preset -fl w/list.txt w/hard.out; rm w/hard.out
	# Batch destination <prefix>__0001.tar.xz that is an input.
	ln w/a.fa w/arc__0001.tar.xz
	bad "phylo $preset: batch destination is a hard link to a genome" phylo $preset -fl --batch-size 1 w/list.txt w/arc.tar.xz
	rm w/arc__0001.tar.xz
	# A failing run keeps the archive that was there.
	printf 'w/a.fa\nw/missing.fa\n' > w/bad.txt
	bad "phylo $preset: missing genome, existing archive kept" phylo $preset -fl w/bad.txt w/old.out
	# ... also behind a symbolic link (the link's target is unrelated to
	# the inputs and must stay as it was), and with --stock.
	ln -s old.out w/link.out
	bad "phylo $preset: missing genome, target of a symbolic link kept" phylo $preset -fl w/bad.txt w/link.out
	bad "phylo $preset --stock: missing genome, target of a symbolic link kept" phylo $preset --stock -f w/missing.fa w/link.out
	rm w/bad.txt w/link.out
	# A destination behind a symbolic link is replaced through the link.
	printf 'target\n' > w/tgt.out; ln -s tgt.out w/link2.out
	good "phylo $preset: archive written through a symbolic link" w/tgt.out phylo $preset -fl w/list.txt w/link2.out
	total=$((total + 1))
	if [ -L w/link2.out ] && [ "$(head -c 6 w/tgt.out | od -An -tx1 | tr -d ' ')" = fd377a585a00 ]; then
		pass=$((pass + 1)); echo "ok    phylo $preset: the link stays and its target is the archive"
	else
		echo "FAIL  phylo $preset: symbolic link destination"
	fi
	rm -f w/tgt.out w/link2.out
	cp w/old.out w/new.out
	good "phylo $preset: existing archive replaced" w/new.out phylo $preset -fl w/list.txt w/new.out
	total=$((total + 1))
	if "${XZ:-xz}" -t w/new.out 2> /dev/null; then
		pass=$((pass + 1)); echo "ok    phylo $preset: the new archive is a valid .xz"
	else
		echo "FAIL  phylo $preset: the new archive is not a valid .xz"
	fi

	[ -n "$preset" ] || continue
	bad "bms: output is the superstring" bms $preset w/x.superstr w/x.mask w/x.superstr
	bad "bms: output is the mask, ./ spelling" bms $preset w/x.superstr w/x.mask ./w/x.mask
	bad "bms: output is the joins" bms $preset -j w/x.joins w/x.superstr w/x.mask w/x.joins
	bad "bms: output is the abundances" bms $preset -j w/x.joins -a w/x.abundances w/x.superstr w/x.mask w/x.abundances
	ln -s x.mask w/sym.out; bad "bms: output is a symbolic link to the mask" bms $preset w/x.superstr w/x.mask w/sym.out; rm w/sym.out
	ln w/x.superstr w/hard.out; bad "bms: output is a hard link to the superstring" bms $preset w/x.superstr w/x.mask w/hard.out; rm w/hard.out
	bad "bms: failed check, existing archive kept" bms $preset -a w/x.joins w/x.superstr w/x.mask w/old.out
	bad "bms: existing archive" bms $preset w/x.superstr w/x.mask w/old.out
	bad "bms: force cannot replace input" bms $preset -f w/x.superstr w/x.mask ./w/x.mask
	good "bms: archive written" w/new.bms bms $preset -j w/x.joins -a w/x.abundances w/x.superstr w/x.mask w/new.bms
	good "bms: existing archive replaced" w/new.bms bms $preset -f w/x.superstr w/x.mask w/new.bms
	for e in "" --stock; do
		bad "raw --superstring $e: output is the input" raw -f --superstring $preset $e w/x.superstr w/x.superstr
		bad "raw --superstring $e: output is the input, ./ spelling" raw -f --superstring $preset $e w/x.superstr ./w/x.superstr
		ln -s x.superstr w/sym.out; bad "raw --superstring $e: symbolic link to the input" raw -f --superstring $preset $e w/x.superstr w/sym.out; rm w/sym.out
		ln w/x.superstr w/hard.out; bad "raw --superstring $e: hard link to the input" raw -f --superstring $preset $e w/x.superstr w/hard.out; rm w/hard.out
	done
	bad "raw: output is the input" raw -f $preset w/a.fa ./w/a.fa
	# Standard input redirected from the output file.
	total=$((total + 1))
	if "$g" raw -f $preset --stock - w/a.fa < w/a.fa > stdout 2> err; then
		echo "FAIL  raw: stdin redirected from the output: accepted"
	elif ! unchanged; then
		echo "FAIL  raw: stdin redirected from the output: input changed"
	else
		pass=$((pass + 1)); echo "ok    raw: stdin redirected from the output ($(head -n 1 err | cut -c1-50))"
	fi
	total=$((total + 1))
	if "$g" phylo $preset -fl - w/list.txt < w/list.txt > stdout 2> err; then
		echo "FAIL  phylo: list on stdin redirected from the output: accepted"
	elif ! unchanged; then
		echo "FAIL  phylo: list on stdin redirected from the output: input changed"
	else
		pass=$((pass + 1)); echo "ok    phylo: list on stdin redirected from the output"
	fi
	# A replaced archive keeps the permissions of the old one.
	printf 'private\n' > w/priv.out; chmod 600 w/priv.out
	total=$((total + 1))
	if (umask 022; "$g" phylo $preset -fl w/list.txt w/priv.out) 2> err \
			&& [ "$(stat -f%Lp w/priv.out 2>/dev/null || stat -c%a w/priv.out)" = 600 ]; then
		pass=$((pass + 1)); echo "ok    replaced archive keeps mode 600"
	else
		echo "FAIL  replaced archive: mode $(stat -f%Lp w/priv.out 2>/dev/null || stat -c%a w/priv.out)"
	fi
	rm -f w/priv.out
	# Malformed thread counts are rejected before any output is opened.
	for th in abc 1junk -1 "" 2.5 99999 +2; do
		bad "phylo: --threads=$th" phylo $preset -fl --threads="$th" w/list.txt w/old.out
		bad "phylo: -T '$th'" phylo $preset -fl -T "$th" w/list.txt w/old.out
		bad "bms: -T '$th'" bms $preset -T "$th" w/x.superstr w/x.mask w/old.out
	done
done

echo "$pass/$total passed"
[ "$pass" -eq "$total" ]
