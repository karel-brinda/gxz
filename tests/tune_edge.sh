#!/bin/sh
# Settings of gxz (gxz_tune.c): --show-settings, named and numeric --tune,
# replayed configurations, refused values and combinations.
#   - without overrides every command, preset and thread count gives the
#     bytes of a reference binary, if one is given (a build from before a
#     change of the settings code);
#   - a configuration replayed from --show-settings, a named override and
#     its numeric form, repeated and comma-separated options in any order
#     give identical bytes;
#   - invalid settings are refused before an output exists.
# Synthetic data are correctness controls only.
# Usage (from the repository root): tune_edge.sh [<gxz> [<reference gxz>]]
# XZ names the stock xz. Prints failures and "N/N passed"; exits 1 if any
# case failed.
set -u
g=${1:-./gxz}
ref=${2:-}
xz=${XZ:-xz}
t=$(mktemp -d "${TMPDIR:-/tmp}/tune_edge.XXXXXX") || exit 1
trap 'rm -rf "$t"' EXIT
pass=0; total=0

python3 -I - "$t" <<'EOF'
import random, sys
t = sys.argv[1]
r = random.Random(20261216)
base = [r.choice("ACGT") for _ in range(400000)]
names = []
for g in range(6):
    s = list(base)
    for _ in range(300 * (g + 1)):          # point changes
        s[r.randrange(len(s))] = r.choice("ACGT")
    a = r.randrange(len(s) - 30000)          # a moved block
    blk = s[a:a + 20000]
    del s[a:a + 20000]
    b = r.randrange(len(s))
    s[b:b] = blk
    cut = sorted(r.sample(range(1000, len(s) - 1000), 3))
    with open("%s/g%d.fa" % (t, g), "w") as f:
        prev = 0
        for i, c in enumerate(cut + [len(s)]):
            f.write(">g%d_contig%d sample=%d len=%d\n%s\n" % (g, i, g, c - prev, "".join(s[prev:c])))
            prev = c
    names.append("%s/g%d.fa" % (t, g))
open(t + "/list.txt", "w").write("\n".join(names) + "\n")
# A superstring with repeats of 20-40 bases and its mask.
ss = []
while len(ss) < 600000:
    if ss and r.random() < 0.5:
        a = r.randrange(len(ss))
        ss += ss[a:a + r.randrange(20, 40)]
    else:
        ss += [r.choice("ACGT") for _ in range(r.randrange(10, 60))]
ss = ss[:600000]
open(t + "/x.superstr", "w").write("".join(ss) + "\n")
open(t + "/x.mask", "w").write("".join(r.choice("01") for _ in ss) + "\n")
EOF

P="-l -d batch $t/list.txt"
B="$t/x.superstr $t/x.mask"

ok() { total=$((total + 1)); if [ "$1" = 0 ]; then pass=$((pass + 1)); else echo "FAIL  $2"; fi; }
run() { # run <output> <args...>: gxz with the output appended; 0 if it succeeded
	o=$1; shift
	rm -f "$o"
	"$g" "$@" "$o" 2> "$t/err"
}
same() { # same <label> <file> <file>
	if [ -s "$2" ] && cmp -s "$2" "$3"; then ok 0 "$1"; else ok 1 "$1: outputs differ"; fi
}

# 1. Reference binary: identical bytes without overrides.
if [ -n "$ref" ]; then
	# Builds before the output-last CLI took lists implicitly.
	implicit_list=0
	"$ref" phylo --help | grep -q -- '--list' || implicit_list=1
	# Before gxz raw, the same policies used an option on the archive commands.
	raw_command=0
	"$ref" --help | grep -q '^  raw ' && raw_command=1
	n=0
	while read -r lab args; do
		n=$((n + 1))
		ref_args=$args
		if [ "$implicit_list" = 1 ]; then
			ref_args=$(printf '%s\n' "$args" | sed 's/ -l / /')
		fi
		if [ "$raw_command" = 0 ]; then
			case $args in
				"raw --superstring "*) ref_args="bms --raw ${args#raw --superstring }";;
				"raw "*) ref_args="phylo --raw ${args#raw }";;
			esac
		fi
		"$ref" $ref_args "$t/r.out" 2> /dev/null
		"$g" $args "$t/n.out" 2> /dev/null
		same "reference: $lab" "$t/r.out" "$t/n.out"
		rm -f "$t/r.out" "$t/n.out"
	done <<EOF
phylo-fast-T1 phylo --fast -T1 $P
phylo-default-T1 phylo -T1 $P
phylo-small-T1 phylo --small -T1 $P
phylo-fast-T2 phylo --fast -T2 $P
phylo-fast-T4 phylo --fast -T4 $P
phylo-fast-T8 phylo --fast -T8 $P
phylo-default-T4 phylo -T4 $P
phylo-small-T4 phylo --small -T4 $P
bare-fast-T1 --fast -T1 $P
bms-fast-T1 bms --fast -T1 $B
bms-default-T1 bms -T1 $B
bms-small-T1 bms --small -T1 $B
bms-fast-T4 bms --fast -T4 $B
raw-phylo-fast raw --fast $t/g0.fa
raw-bms-default raw --superstring $t/x.superstr
raw-bms-small raw --superstring --small $t/x.superstr
numeric-fast-1:3,3:4 phylo --fast --tune=1:3,3:4,17:128 -T1 $P
numeric-default-35:64 phylo --tune=35:64,38:16,14:2,41:32 -T1 $P
numeric-default-43:256 phylo --tune=43:256 -T1 $P
numeric-bms-42:0 bms --tune=42:0 -T1 $B
EOF
else
	echo "note  no reference binary given: identity with an earlier build is not tested"
fi

# 2. --show-settings: no files needed, exit 0, replay line reproduces the run.
for c in "phylo --fast" "phylo" "phylo --small" "bms --fast" "bms" "bms --small" "phylo --fast -T4" "phylo -T4" "bms --fast -T4" "raw" "raw --superstring --fast"; do
	total=$((total + 1))
	if "$g" $c --show-settings > "$t/s.txt" 2> "$t/err" && grep -q "^replay: " "$t/s.txt" \
			&& "$g" $c --show-settings=json > "$t/s.json" 2>> "$t/err" \
			&& python3 -I -c 'import json,sys; d=json.load(open(sys.argv[1])); assert d["replay"].startswith("--tune=") and len(d["settings"]) >= 40' "$t/s.json"; then
		pass=$((pass + 1))
	else
		echo "FAIL  --show-settings for '$c': $(head -n 1 "$t/err")"; continue
	fi
	rp=$(sed -n 's/^replay: *//p' "$t/s.txt")
	case $c in bms*) in=$B;; raw*) in=$t/x.superstr;; *) in=$P;; esac
	run "$t/a.out" $c $in; ra=$?
	run "$t/b.out" $c "$rp" $in; rb=$?
	if [ $ra -eq 0 ] && [ $rb -eq 0 ]; then same "replayed settings of '$c'" "$t/a.out" "$t/b.out"; else ok 1 "replayed settings of '$c': exit $ra / $rb: $(head -n 1 "$t/err")"; fi
	# the replayed run is custom, with the same values
	total=$((total + 1))
	rp2=$("$g" $c "$rp" --show-settings | sed -n 's/^replay: *//p')
	if [ -n "$rp" ] && [ "$rp2" = "$rp" ] && "$g" $c "$rp" --show-settings | grep -q "(custom)"; then
		pass=$((pass + 1))
	else
		echo "FAIL  replay of the replay differs for '$c'"
	fi
	rm -f "$t/a.out" "$t/b.out"
done
total=$((total + 1))
if "$g" phylo --fast --tune=stride=8 --show-settings | grep -q "(custom)" && ! "$g" phylo --fast --show-settings | grep -q "(custom)"; then pass=$((pass + 1)); else echo "FAIL  custom mark"; fi

# 3. Equivalent spellings give identical bytes.
eq() { # eq <label> <command and preset> <input> <tune args A> -- <tune args B>
	lab=$1; c=$2; in=$3; shift 3
	a=; while [ "$1" != -- ]; do a="$a $1"; shift; done; shift
	run "$t/a.out" $c $a $in; ra=$?
	run "$t/b.out" $c "$@" $in; rb=$?
	if [ $ra -eq 0 ] && [ $rb -eq 0 ]; then same "$lab" "$t/a.out" "$t/b.out"; else ok 1 "$lab: exit $ra / $rb: $(head -n 1 "$t/err")"; fi
	rm -f "$t/a.out" "$t/b.out"
}
eq "named = numeric (fast)" "phylo --fast -T1" "$P" --tune=stride=8,candidates=4,horizon=128 -- --tune=1:3,3:4,17:128
eq "named = numeric (optimal)" "phylo -T1" "$P" --tune=parser=optimal,dict=256MiB,dp-min=64 -- --tune=32:1,43:256,35:64
eq "named = numeric (text)" "phylo -T1" "$P" --tune=text-depth=2,text-depth2=32,text-nice=32 -- --tune=14:2,41:32,13:32
eq "named = numeric (bms)" "bms -T1" "$B" --tune=chain=8,dp-anchor=16,seed=14 -- --tune=42:8,38:16,0:14
eq "repeated = comma-separated" "phylo --fast -T1" "$P" --tune=stride=8 --tune=candidates=4 --tune=horizon=128 -- --tune=stride=8,candidates=4,horizon=128
eq "item order" "phylo --fast -T1" "$P" --tune=horizon=128,stride=8,candidates=4 -- --tune=candidates=4,horizon=128,stride=8
eq "mixed named and numeric" "phylo --fast -T1" "$P" --tune=stride=8,3:4 --tune=17:128 -- --tune=1:3,candidates=4,horizon=128
eq "GiB = MiB" "phylo -T1" "$P" --tune=dict=1GiB -- --tune=dict=1024MiB
eq "coarse-stride follows stride (numeric)" "phylo --fast -T1" "$P" --tune=1:5,18:3 -- --tune=1:5,18:5
eq "numeric: a later item wins" "phylo --fast -T1" "$P" --tune=1:2,1:3 -- --tune=1:3
eq "numeric dictionary below 64 MiB is raised" "phylo -T1" "$P" --tune=43:16 -- --tune=43:64
eq "numeric 43:0 = not given" "phylo --small -T1" "$P" --tune=43:0 -- --tune=3:64
eq "named = numeric (far seed)" "bms --small -T1" "$B" --tune=far-seed=14,far-sample=4 -- --tune=48:14,49:2
eq "bms -k 31 = far-seed=16 (--small)" "bms --small -T1" "$B" -k 31 -- --tune=far-seed=16
eq "bms -k 63 = far-seed=20 (--small)" "bms --small -T1" "$B" -k 63 -- --tune=far-seed=20
eq "bms -k 20 = no -k (--small)" "bms --small -T1" "$B" -k 20 -- --tune=far-seed=0
eq "bms -k 31 = no -k (default)" "bms -T1" "$B" --kmer=31 -- --tune=chain=4
eq "bms -k does not override far-seed" "bms --small -T1" "$B" -k 31 --tune=far-seed=0 -- --tune=chain=32
# option order relative to the preset and the command options
total=$((total + 1))
"$g" phylo --tune=stride=8 --fast -T1 $P "$t/a.out" 2> /dev/null; "$g" phylo -l -T1 -d batch --fast "$t/list.txt" --tune=stride=8 "$t/b.out" 2> /dev/null
if [ -s "$t/a.out" ] && cmp -s "$t/a.out" "$t/b.out"; then pass=$((pass + 1)); else echo "FAIL  --tune before and after the preset"; fi
rm -f "$t/a.out" "$t/b.out"
# an override changes the archive, not what it decodes to (stock xz)
total=$((total + 1))
"$g" phylo --fast -T1 $P "$t/a.out" 2> /dev/null; "$g" phylo --fast --tune=stride=4,candidates=8 -T1 $P "$t/b.out" 2> /dev/null
if [ -s "$t/b.out" ] && ! cmp -s "$t/a.out" "$t/b.out" && "$xz" -dc "$t/a.out" > "$t/a.tar" && "$xz" -dc "$t/b.out" > "$t/b.tar" \
		&& [ -s "$t/a.tar" ] && cmp -s "$t/a.tar" "$t/b.tar"; then
	pass=$((pass + 1))
else
	echo "FAIL  overridden run: same archive, or other content"
fi
rm -f "$t/a.out" "$t/b.out" "$t/a.tar" "$t/b.tar"

# -k derives the far seed for bms --small only: k/2 + 1 within 12...20, none
# up to k = 20; the far seed then replaces the chain unless the chain is given.
for kv in "15 0 32" "20 0 32" "21 12 0" "31 16 0" "39 20 0" "127 20 0" "1023 20 0"; do
	set -- $kv
	total=$((total + 1))
	"$g" bms --small -k "$1" --show-settings > "$t/s.txt" 2> "$t/err"
	f=$(awk '$1 == "far-seed" {print $2}' "$t/s.txt"); c=$(awk '$1 == "chain" {print $2}' "$t/s.txt")
	if [ "$f" = "$2" ] && [ "$c" = "$3" ]; then pass=$((pass + 1)); else echo "FAIL  bms --small -k $1: far-seed=$f chain=$c, expected $2 and $3"; fi
done
total=$((total + 1))
if [ "$("$g" bms -k 31 --show-settings | awk '$1 == "far-seed" {print $2}')" = 0 ] \
		&& [ "$("$g" bms --small -k 31 --tune=chain=8 --show-settings | awk '$1 == "chain" {print $2}')" = 8 ]; then
	pass=$((pass + 1))
else
	echo "FAIL  -k outside --small, or with a given chain"
fi
# the far seed changes the archive, not what its superstring decodes to (stock xz)
total=$((total + 1))
"$g" bms --small -T1 $B "$t/a.out" 2> /dev/null; "$g" bms --small -T1 --tune=far-seed=12,far-sample=1 $B "$t/b.out" 2> /dev/null
mkdir -p "$t/db"
if [ -s "$t/b.out" ] && ! cmp -s "$t/a.out" "$t/b.out" && tar -xf "$t/b.out" -C "$t/db" \
		&& "$xz" -dc "$t/db/x.superstr.xz" | cmp -s - "$t/x.superstr"; then
	pass=$((pass + 1))
else
	echo "FAIL  far seed: same archive, or other content"
fi
rm -rf "$t/a.out" "$t/b.out" "$t/db"

# 4. -v reports the choices on stderr and leaves stdout to the archive.
total=$((total + 1))
if "$g" phylo --tune=parser=optimal,dict=256MiB -v -T1 $P - > "$t/o.xz" 2> "$t/v.txt" \
		&& grep -q "gxz: settings.*preset=default (custom).*parser=optimal.*requested=256 MiB.*effective=256 MiB.*declared=256 MiB" "$t/v.txt" \
		&& "$xz" -t "$t/o.xz" && [ "$("$xz" --robot -lvv "$t/o.xz" | grep -c 'dict=256MiB')" -ge 1 ]; then
	pass=$((pass + 1))
else
	echo "FAIL  -v with dict=256MiB: $(grep 'gxz: settings' "$t/v.txt")"
fi
total=$((total + 1))
if "$g" phylo --small -v -f -T1 $P "$t/o.xz" 2> "$t/v.txt" && grep -q "preset=small.*parser=optimal.*requested=auto.*effective=64 MiB.*declared=64 MiB" "$t/v.txt"; then pass=$((pass + 1)); else echo "FAIL  -v with the automatic history: $(grep 'gxz: settings' "$t/v.txt")"; fi
total=$((total + 1))
if "$g" phylo --fast -T1 $P - 2> /dev/null | "$xz" -t; then pass=$((pass + 1)); else echo "FAIL  archive on stdout"; fi
total=$((total + 1))
if "$g" phylo --fast --show-settings 2> "$t/err" | grep -q "^setting" && [ ! -s "$t/err" ]; then pass=$((pass + 1)); else echo "FAIL  --show-settings writes to stdout only"; fi

# 5. Refused before an output exists.
bad() { # bad <label> <args...>
	lab=$1; shift
	total=$((total + 1))
	rm -f "$t/bad.out"
	if "$g" "$@" "$t/bad.out" > "$t/stdout" 2> "$t/err"; then
		echo "FAIL  $lab: accepted"
	elif [ -e "$t/bad.out" ] || [ -n "$(find "$t" -name '*.gxz-tmp.*')" ]; then
		echo "FAIL  $lab: output left behind"
	elif ! grep -q "^gxz: " "$t/err"; then
		echo "FAIL  $lab: no message: $(head -n 1 "$t/err")"
	else
		pass=$((pass + 1))
	fi
}
bad "duplicate name" phylo --fast --tune=stride=8,stride=4 $P
bad "duplicate name in two options" phylo --fast --tune=stride=8 --tune=stride=8 $P
bad "name and its index" phylo --fast --tune=stride=8,1:3 $P
bad "index and its name" phylo --fast --tune=1:3 --tune=stride=8 $P
bad "unknown name" phylo --fast --tune=strid=8 $P
bad "name without value" phylo --fast --tune=stride $P
bad "empty value" phylo --fast --tune=stride= $P
bad "empty name" phylo --fast --tune==8 $P
bad "empty argument" phylo --fast --tune= $P
bad "trailing comma" phylo --fast --tune=stride=8, $P
bad "double comma" phylo --fast --tune=stride=8,,candidates=4 $P
bad "letters as a number" phylo --fast --tune=candidates=four $P
bad "negative number" phylo --fast --tune=candidates=-1 $P
bad "number with a tail" phylo --fast --tune=candidates=4x $P
bad "overflow (named)" phylo --fast --tune=candidates=99999999999999999999 $P
bad "overflow (numeric)" phylo --fast --tune=3:99999999999999999999 $P
bad "index out of range" phylo --fast --tune=50:1 $P
bad "index without value" phylo --fast --tune=3: $P
bad "negative numeric value" phylo --fast --tune=3:-1 $P
bad "stride not a power of two" phylo --fast --tune=stride=6 $P
bad "stride zero" phylo --fast --tune=stride=0 $P
bad "stride above 64" phylo --fast --tune=stride=128 $P
bad "coarse-stride below stride" phylo --fast --tune=stride=8,coarse-stride=4 $P
bad "seed out of range" phylo --fast --tune=seed=20 $P
bad "candidates zero" phylo --fast --tune=candidates=0 $P
bad "horizon too small" phylo --fast --tune=horizon=1 $P
bad "text-nice too small" phylo --fast --tune=text-nice=2 $P
bad "unknown parser" phylo --tune=parser=greedy $P
bad "optimal parser with threads" phylo --tune=parser=optimal -T4 $P
bad "optimal parser with threads (fast)" phylo --fast -T2 --tune=parser=optimal $P
bad "dp-min with the wave parser" phylo --fast --tune=dp-min=64 $P
bad "dp-anchor with the wave parser" phylo --fast --tune=dp-anchor=16 $P
bad "chain with the wave parser" phylo --fast --tune=chain=4 $P
bad "dp-min when threads switch the parser" phylo -T4 --tune=dp-min=64 $P
bad "dictionary below 64 MiB" phylo --tune=dict=16MiB $P
bad "dictionary above 1500 MiB" phylo --tune=dict=2000MiB $P
bad "dictionary without a unit" phylo --tune=dict=256 $P
bad "dictionary with another unit" phylo --tune=dict=256MB $P
bad "wave parser with 256 MiB" phylo --fast --tune=dict=256MiB $P
bad "wave parser with 256 MiB (explicit parser)" phylo --tune=parser=wave,dict=256MiB $P
bad "wave parser with 256 MiB (numeric)" phylo --fast --tune=43:256 $P
bad "numeric dictionary above 1500 MiB" phylo --tune=43:2000 $P
bad "numeric seed out of range" phylo --fast --tune=0:40 $P
bad "numeric lc + lp" phylo --fast --tune=4:4,5:2 $P
for level in 0 1 2 3 4 5 6 7 8 9; do
	bad "phylo level -$level" phylo "-$level" $P
	bad "bms level -$level" bms "-$level" $B
done
bad "clustered level" -v9 $P
bad "level with --stock" phylo --stock -1 $P
bad "--tune with --stock" phylo --stock --tune=stride=8 $P
bad "bms: duplicate name" bms --fast --tune=stride=8,stride=8 $B
bad "bms: optimal parser with threads" bms --fast -T4 --tune=parser=optimal $B
bad "bms: chain with the wave parser" bms --fast --tune=chain=4 $B
bad "bms: far-seed with the wave parser" bms --fast --tune=far-seed=16 $B
bad "bms: far-seed below 12" bms --small --tune=far-seed=11 $B
bad "bms: far-seed above 32" bms --small --tune=far-seed=33 $B
bad "bms: far-sample not a power of two" bms --small --tune=far-sample=3 $B
bad "bms: far-sample above 64" bms --small --tune=far-sample=128 $B
bad "bms: numeric far-sample above 6" bms --small --tune=49:7 $B
bad "bms: k zero" bms --small -k 0 $B
bad "bms: k with a tail" bms --small -k 31x $B
bad "bms: k above 1023" bms --small --kmer=1024 $B
bad "phylo: -k" phylo --small -k 31 $P
for a in "--show-settings=xml" "--help=presets" "--stock --show-settings"; do
	total=$((total + 1))
	if "$g" phylo $a > /dev/null 2> "$t/err"; then echo "FAIL  '$a' accepted"; else pass=$((pass + 1)); fi
done

# 6. Help: the ordinary help points to the expert help, which lists every name.
total=$((total + 1))
if "$g" phylo --help | grep -q -- "--help=tune" && "$g" bms --help | grep -q -- "--help=tune" \
		&& [ "$("$g" phylo --help | grep -c -- '--tune\|--show-settings')" -le 1 ]; then pass=$((pass + 1)); else echo "FAIL  ordinary help"; fi
total=$((total + 1))
h=$("$g" phylo --help=tune)
miss=
for k in parser dict seed stride coarse-stride candidates horizon dp-min dp-anchor chain text-depth text-depth2 text-nice far-seed far-sample; do
	printf '%s\n' "$h" | grep -q "^  $k " || miss="$miss $k"
done
if [ -z "$miss" ] && printf '%s\n' "$h" | grep -q -- "--show-settings"; then pass=$((pass + 1)); else echo "FAIL  --help=tune misses:$miss"; fi

echo "$pass/$total passed"
[ "$pass" -eq "$total" ]
