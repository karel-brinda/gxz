#!/bin/sh
# SPDX-License-Identifier: MIT
#
# Run the edge suites of the C repository (gxz/tests) on one binary, with
# scratch files under <workdir> (never in gxz/), as gxz/CMakeLists.txt
# invokes them.
# Usage: edge.sh <gxz> <workdir> [<reference gxz for tune_edge>]
# Prints the summary line of every suite; the logs stay in <workdir>.
set -u
G=$1; W=$2; REF=${3:-}
GXZ_SRC=${GXZ_SRC:-$(cd "$(dirname "$0")/../../../.." && pwd)}   # the gxz repository (its tests/ are run)
XZ=${XZ:-/opt/homebrew/bin/xz}
case $G in /*) ;; *) G=$(pwd)/$G;; esac
mkdir -p "$W/tmp" || exit 1
W=$(cd "$W" && pwd)
export TMPDIR=$W/tmp XZ
cd "$GXZ_SRC" || exit 1
python3 -I tests/edge_suite.py "$G" "$XZ" "$W/edge" 1 4 > "$W/edge_suite.log" 2>&1
echo "edge_suite: $? $(tail -n 1 "$W/edge_suite.log")"
python3 -I tests/raw_edge.py "$G" "$XZ" > "$W/raw_edge.log" 2>&1
echo "raw_edge: $? $(tail -n 1 "$W/raw_edge.log")"
sh tests/out_edge.sh "$G" > "$W/out_edge.log" 2>&1
echo "out_edge: $? $(tail -n 1 "$W/out_edge.log")"
sh tests/tune_edge.sh "$G" $REF > "$W/tune_edge.log" 2>&1
echo "tune_edge: $? $(tail -n 1 "$W/tune_edge.log")"
sh tests/ms_edge.sh "$G" > "$W/ms_edge.log" 2>&1
echo "ms_edge: $? $(tail -n 1 "$W/ms_edge.log")"
sh tests/bz2_edge.sh "$G" > "$W/bz2_edge.log" 2>&1
echo "bz2_edge: $? $(tail -n 1 "$W/bz2_edge.log")"
