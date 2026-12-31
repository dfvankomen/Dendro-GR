#!/usr/bin/env bash
# The GPU driver writes every GW step on every rank, whatever each rank's copy
# timing. gw_copy_shim.c makes one rank's copy look done and the others' not.
#   end     1 rank: the last GW step is written, though the loop ends after it
#   active  2 active ranks: they enter the write's collective calls together
#   idle    2 active, 1 idle rank: the idle rank joins the puncture update's
#           broadcast in the same step, not before evolve()'s global barrier
# Oracle: a 1-rank run that writes every step.
# Usage: test_gw_copy_ranks.sh path/to/bssnSolverCUDA path/to/q1.smoke.par.toml
# Needs one GPU, mpicc and a solver linked to the shared CUDA runtime; works in
# a new temporary directory. Exits nonzero on fail.
set -euo pipefail

[ $# -eq 2 ] || { echo "usage: $0 SOLVER PARFILE" >&2; exit 2; }
solver=$(realpath "$1")
par=$(realpath "$2")
here=$(dirname "$(realpath "$0")")
dir=$(mktemp -d "${TMPDIR:-.}/gw_copy_ranks.XXXXXX")
cd "$dir"
mpicc -shared -fPIC -o shim.so "$here/gw_copy_shim.c"
# a statically linked runtime would bypass the shim and pass without testing
ldd "$solver" | grep -q libcudart ||
    { echo "FAIL: $solver does not load a shared libcudart"; exit 1; }

# a sed that matches nothing would test another cadence
for key in BSSN_GW_EXTRACT_FREQ BSSN_REMESH_TEST_FREQ BSSN_DENDRO_GRAIN_SZ \
    BSSN_PROFILE_FILE_PREFIX; do
    grep -q "^$key *=" "$par" || { echo "FAIL: no $key in $par"; exit 1; }
done

# run NAME RANKS GW_FREQ GRAIN [ENV=VALUE...]
run() {
    local name=$1 ranks=$2 freq=$3 grain=$4
    shift 4
    sed -e "s/^BSSN_GW_EXTRACT_FREQ *=.*/BSSN_GW_EXTRACT_FREQ = $freq/" \
        -e "s/^BSSN_REMESH_TEST_FREQ *=.*/BSSN_REMESH_TEST_FREQ = 0/" \
        -e "s/^BSSN_DENDRO_GRAIN_SZ *=.*/BSSN_DENDRO_GRAIN_SZ = $grain/" \
        -e "s/^BSSN_PROFILE_FILE_PREFIX *=.*/BSSN_PROFILE_FILE_PREFIX = \"$name\"/" \
        "$par" > "$name.par.toml"
    timeout -k 10 "${GW_TEST_TIMEOUT:-300}" mpirun --oversubscribe -np "$ranks" \
        env "$@" "$solver" "$name.par.toml" 1 > "$name.log" 2>&1
}

# line NAME STEP: the step's constraint norms, without MIN_DET_GT (column 7),
# which covers the steps since the last write
line() { awk -v s="$2" '$1 == s { $7 = ""; print }' "$1_Constraints.dat"; }

# same A B: equal to 1e-8 relative, or to round-off of the O(1) metric; rank
# count and GPU both move the last digits
same() {
    echo "$1 $2" | awk '{
        n = NF / 2
        for (i = 1; i <= n; i++) {
            d = $i - $(i + n); m = $i < 0 ? -$i : $i
            if (d < 0) d = -d
            if (d > 1e-8 * m + 1e-15) exit 1
        }
        exit (n < 10 || n != int(n))
    }'
}

fails=0
# check NAME RC STEP...: the run ended and its lines at STEPs match the oracle's
check() {
    local name=$1 rc=$2 bad="" s
    shift 2
    [ "$rc" -eq 0 ] || bad=" exit code $rc (124 is a hang);"
    for s in "$@"; do
        same "$(line every "$s")" "$(line "$name" "$s" 2> /dev/null)" ||
            bad="$bad step $s missing or wrong;"
    done
    if [ -z "$bad" ]; then
        echo "PASS $name"
    else
        echo "FAIL $name:$bad see $PWD/$name.log"
        fails=$((fails + 1))
    fi
}

run every 1 1 50 || { echo "FAIL: the oracle run, see $PWD/every.log"; exit 1; }
last=$(tail -1 every_Constraints.dat | cut -f1)
[ "$last" = 4 ] || { echo "FAIL: the last step is $last, not 4"; exit 1; }

shim="LD_PRELOAD=$PWD/shim.so"
rc=0; run end 1 2 50 $shim || rc=$?
check end $rc 0 2 4
rc=0; run active 2 2 50 $shim GW_SHIM_FAST_RANK=1 || rc=$?
check active $rc 0 2 4

# the library keeps two ranks active, whatever the grain size; rank 2 idles
rc=0; run idle 3 2 100000000 $shim GW_SHIM_FAST_RANK=2 || rc=$?
check idle $rc 0 2 4
[ "$(grep 'Selected comm.size' idle.log | tail -1 | awk '{ print $NF }')" = 2 ] ||
    { echo "FAIL: the idle run did not have 2 active ranks"; fails=$((fails + 1)); }
exit $((fails > 0))
