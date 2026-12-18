#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
#
# Byte-for-byte comparison of the settings code of two gxz binaries (the C
# gxz and the Rust gxz-tune-harness, or two builds of either):
# --show-settings, --show-settings=json, --help=tune and the refusals of
# --tune, over a matrix of commands, presets, thread counts and overrides.
# Compares stdout, stderr and exit status. Every case either asks for
# --show-settings or --help=tune or is refused before that (the harness
# does not emulate input processing or the usage texts).
#
# Usage: compare_settings.py <gxz-a> <gxz-b> [-j JOBS] [--quick]
# Prints each mismatch (up to 20 in full) and "N cases, M mismatches";
# exits 1 if any case differs.

import argparse
import concurrent.futures as cf
import itertools
import os
import subprocess
import sys
import tempfile

# Run in an empty directory: a case that the C tool does not refuse and
# that is not --show-settings would write an archive.
CWD = tempfile.mkdtemp(prefix="compare_settings.")

NAMED = {
    "parser": ["wave", "optimal", "Optimal", "greedy", "", "1"],
    "dict": ["auto", "64MiB", "63MiB", "0MiB", "65MiB", "128MiB", "256MiB", "1500MiB",
             "1501MiB", "1GiB", "2GiB", "1048576MiB", "1048577MiB", "64", "64mib",
             "64MB", "64MiBx", "65534MiB", "65535MiB", "64GiB", "1024GiB", "-1MiB",
             "MiB", "auto2", "99999999999999999999MiB"],
    "seed": ["7", "8", "12", "16", "17", "0", "x", "16x", "-1", "2147483646",
             "2147483647", "99999999999999999999"],
    "stride": ["1", "2", "4", "8", "16", "32", "64", "128", "3", "0", "1073741824",
               "2147483648", "x"],
    "coarse-stride": ["1", "2", "4", "8", "16", "32", "64", "128", "6", "0", "x"],
    "candidates": ["0", "1", "2", "64", "4096", "4097", "x"],
    "horizon": ["7", "8", "32", "1048576", "1048577"],
    "dp-min": ["0", "1", "64", "1073741824", "1073741825"],
    "dp-anchor": ["0", "16", "1073741824", "1073741825"],
    "chain": ["0", "4", "32", "4096", "4097"],
    "text-depth": ["0", "1", "65536", "65537"],
    "text-depth2": ["0", "512", "65536", "65537"],
    "text-nice": ["0", "3", "4", "13", "273", "274"],
}

NUM_VALUES = ["0", "1", "2", "3", "4", "6", "7", "8", "13", "16", "31", "32", "64", "65",
              "1024", "65535", "2147483646"]


def overrides():
    o = [None]
    for name, vals in NAMED.items():
        for v in vals:
            o.append(["--tune=%s=%s" % (name, v)])
    for i in range(48):
        for v in NUM_VALUES:
            o.append(["--tune=%d:%s" % (i, v)])
    # malformed numeric
    for s in ["48:1", "100:1", "1", "1:", "1:x", "1:2:3", "01:3", "1:2147483647",
              "1:99999999999999999999", "99999999999999999999:1", "1:-1", "1 :2",
              "-1:2"]:
        o.append(["--tune=" + s])
    # malformed / structure
    long_item = "seed=" + "1" * 60
    for s in ["", ",", "seed=8,", ",seed=8", "seed=8,,stride=4", "=8", "seed", "seed=",
              "unknown=3", "SEED=8", long_item, "seed=" + "1" * 58, "x" * 300,
              "seed=8," * 40 + "x" * 300, "seed=8," + "y" * 300 + ",z", "seed=8=9",
              "é=1", "seed=é", "x" * 63 + "é" + "y" * 300]:
        o.append(["--tune=" + s])
    o.append(["--tune"])  # missing argument
    o.append(["--tune", "seed=12"])
    # duplicates, conflicts, comma lists
    for s in [["--tune=seed=8", "--tune=seed=9"], ["--tune=seed=8,seed=9"],
              ["--tune=0:8", "--tune=seed=9"], ["--tune=seed=9", "--tune=0:8"],
              ["--tune=0:8,0:9"], ["--tune=0:8", "--tune=0:12"],
              ["--tune=stride=8,coarse-stride=4"], ["--tune=stride=8,coarse-stride=8"],
              ["--tune=1:4,coarse-stride=4"], ["--tune=stride=4,18:1"],
              ["--tune=18:40,23:8"], ["--tune=18:7,23:8"], ["--tune=18:31,23:8"],
              ["--tune=18:33,23:8"], ["--tune=22:0"], ["--tune=22:65"], ["--tune=23:64"],
              ["--tune=parser=optimal,chain=4"], ["--tune=parser=wave,chain=4"],
              ["--tune=parser=wave,dp-min=4"], ["--tune=parser=wave,dp-anchor=4"],
              ["--tune=parser=wave,dict=128MiB"], ["--tune=parser=wave,dict=auto"],
              ["--tune=parser=wave,dict=64MiB"], ["--tune=32:0,dict=128MiB"],
              ["--tune=32:0,42:3"], ["--tune=32:0,35:5,38:4"],
              ["--tune=parser=optimal,dict=1500MiB"], ["--tune=parser=optimal,dict=1501MiB"],
              ["--tune=parser=optimal,43:1501"], ["--tune=parser=optimal,43:65535"],
              ["--tune=parser=optimal,43:10"], ["--tune=parser=optimal,dict=10MiB"],
              ["--tune=43:0,44:0"], ["--tune=44:5,45:7"], ["--tune=45:0"],
              ["--tune=33:5"], ["--tune=33:15"], ["--tune=34:0xff"], ["--tune=34:2040"],
              ["--tune=34:4088"], ["--tune=34:8184,33:14"], ["--tune=34:4294967295"],
              ["--tune=34:2147483646,33:14"], ["--tune=4:3,5:1"], ["--tune=4:4,5:1"],
              ["--tune=4:2147483646,5:2147483646"], ["--tune=6:5"], ["--tune=7:0"],
              ["--tune=7:1025"], ["--tune=13:2"], ["--tune=text-nice=2"],
              ["--tune=36:7"], ["--tune=35:0"], ["--tune=dp-min=0"], ["--tune=10:1"],
              ["--tune=3:0"], ["--tune=2:15"], ["--tune=2:29"], ["--tune=0:7"],
              ["--tune=parser=optimal,dp-min=64,dp-anchor=16,chain=8,dict=auto"],
              ["--tune=seed=12,stride=8,coarse-stride=32,candidates=16,horizon=512"],
              ["--tune=text-depth=4,text-depth2=64,text-nice=32"],
              ["--tune=dict=auto", "--tune=parser=optimal"],
              ["--tune=1:3,3:4,17:128"], ["--tune=35:64,38:16,14:2,41:32"],
              ["--tune=43:256"], ["--tune=42:0"], ["--tune=27:5"], ["--tune=27:0"],
              ["--tune=28:0"], ["--tune=28:9"], ["--tune=26:0"], ["--tune=8:3"],
              ["--tune=stride=64,coarse-stride=64"], ["--tune=1:6,18:6"],
              ["--tune=1:7"], ["--tune=stride=128"],
              ]:
        o.append(s)
    return o


COMMANDS = [["phylo"], ["bms"], ["raw"], ["raw", "--superstring"], ["raw", "--phylo"], []]
PRESETS = [[], ["--fast"], ["--small"]]
THREADS_FULL = [[], ["-T1"], ["-T2"], ["-T4"], ["-T5"], ["-T8"], ["-T0"],
                ["--threads=3"], ["-T", "64"], ["-T65"], ["-T9999"], ["-T99999"],
                ["-Tx"], ["-T"], ["--threads="]]
THREADS_SHORT = [["-T1"], ["-T4"]]
OUTPUTS = [["--show-settings"], ["--show-settings=json"]]


def cases(quick):
    seen = set()
    out = []

    def add(c):
        k = "\0".join(c)
        if k not in seen:
            seen.add(k)
            out.append(c)

    # 1. All commands, presets, thread counts, outputs; no override.
    for cmd, pre, thr, outp in itertools.product(
            COMMANDS, PRESETS, THREADS_FULL,
            OUTPUTS + [["--show-settings=text"], ["--show-settings="],
                       ["--show-settings=xml"]]):
        add(cmd + pre + thr + outp)
    # 2. Every override, all commands and presets, -T1/-T4, text and json.
    ov = overrides()
    if quick:
        ov = ov[::7]
    for o in ov:
        if o is None:
            continue
        for cmd, pre, thr, outp in itertools.product(COMMANDS, PRESETS, THREADS_SHORT,
                                                     OUTPUTS):
            add(cmd + pre + thr + o + outp)
    # 3. Overrides at more thread counts (phylo, bms --fast).
    for o in ov:
        if o is None:
            continue
        for cmd, thr in itertools.product([["phylo"], ["bms", "--fast"]],
                                          [["-T2"], ["-T5"], ["-T8"], ["-T0"]]):
            add(cmd + thr + o + ["--show-settings"])
    # 4. Help, option order, misc errors.
    for c in [["--help=tune"], ["phylo", "--help=tune"], ["bms", "--help=tune"],
              ["raw", "--help=tune"], ["--help=foo"], ["phylo", "--tune=seed=3", "--help=tune"],
              ["phylo", "--tune=x", "--help=tune"], ["phylo", "--help=tune", "--tune=x"],
              ["phylo", "--show-settings", "--tune=seed=12"],
              ["phylo", "--fast", "--small", "--show-settings"],
              ["phylo", "--small", "--fast", "--show-settings"],
              ["phylo", "--stock", "--show-settings"], ["phylo", "--stock", "--tune=seed=8"],
              ["bms", "--stock", "-T4", "--show-settings"],
              ["raw", "--phylo", "--superstring", "--show-settings"],
              ["raw", "--superstring", "--phylo", "--show-settings"],
              ["raw", "--superstring", "--superstring", "--show-settings"],
              ["raw", "-d", "x", "--show-settings"], ["raw", "-l", "--show-settings"],
              ["bms", "--list", "--show-settings"], ["phylo", "--raw"], ["bms", "--raw"],
              ["phylo", "--bogus"], ["phylo", "-z"], ["phylo", "-vT4", "--show-settings"],
              ["phylo", "-lvT", "2", "--show-settings"], 
              ["phylo", "in.fa", "out.tar.xz", "--show-settings"],
              ["phylo", "-T4", "-T1", "--tune=parser=optimal", "--show-settings"],
              ["phylo", "--tune=parser=optimal", "-T4", "--show-settings"],
              ["bms", "--joins=j", "-a", "x", "--show-settings"],
              ["phylo", "--index=i.tsv", "--show-settings"],
              ["phylo", "--threads"], ["phylo", "--tune=seed=8", "--show-settings",
                                       "--show-settings=json"],
              ["phylo", "--show-settings=json", "--show-settings"]]:
        add(c)
    return out


def run(binary, args):
    p = subprocess.run([binary] + args, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       stdin=subprocess.DEVNULL, cwd=CWD)
    return p.returncode, p.stdout, p.stderr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("-j", type=int, default=4)
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    for k in ("a", "b"):
        v = getattr(args, k)
        if "/" in v:
            setattr(args, k, os.path.abspath(v))
    cs = cases(args.quick)

    def one(c):
        return c, run(args.a, c), run(args.b, c)

    bad = 0
    stats = {"ok": 0, "err": 0}
    with cf.ThreadPoolExecutor(max_workers=args.j) as ex:
        for c, ra, rb in ex.map(one, cs, chunksize=16):
            stats["ok" if ra[0] == 0 else "err"] += 1
            if ra != rb:
                bad += 1
                if bad <= 20:
                    print("MISMATCH:", " ".join(repr(x) for x in c))
                    for lab, r in (("A", ra), ("B", rb)):
                        print("  %s exit %d" % (lab, r[0]))
                        print("  %s stdout %r" % (lab, r[1][:600]))
                        print("  %s stderr %r" % (lab, r[2][:600]))
                else:
                    print("MISMATCH:", " ".join(repr(x) for x in c))
    if os.listdir(CWD):
        print("note: files written in %s: %s" % (CWD, os.listdir(CWD)))
    print("%d cases (%d exit 0 in A, %d refused), %d mismatches"
          % (len(cs), stats["ok"], stats["err"], bad))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
