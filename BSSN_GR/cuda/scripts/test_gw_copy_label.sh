#!/usr/bin/env bash
# The GW output labelled step N holds the fields of step N, also when step N+1
# tests for a remesh before the deferred output is written.
# Oracle: a run that writes every step at once and never tests for a remesh.
# Bites only if the step-2 copy is still running when the driver polls it, as
# on an RTX 3060 with this par file; a copy that ends sooner is written at once.
# Usage: test_gw_copy_label.sh path/to/bssnSolverCUDA path/to/q1.smoke.par.toml
# Needs one GPU; works in a new temporary directory. Exits nonzero on fail.
set -euo pipefail

[ $# -eq 2 ] || { echo "usage: $0 SOLVER PARFILE" >&2; exit 2; }
solver=$(realpath "$1")
par=$(realpath "$2")
dir=$(mktemp -d "${TMPDIR:-.}/gw_copy_label.XXXXXX")
cd "$dir"

# run NAME GW_FREQ REMESH_FREQ
run() {
    sed -e "s/^BSSN_GW_EXTRACT_FREQ *=.*/BSSN_GW_EXTRACT_FREQ = $2/" \
        -e "s/^BSSN_REMESH_TEST_FREQ *=.*/BSSN_REMESH_TEST_FREQ = $3/" \
        -e "s/^BSSN_PROFILE_FILE_PREFIX *=.*/BSSN_PROFILE_FILE_PREFIX = \"$1\"/" \
        "$par" > "$1.par.toml"
    mpirun -np 1 "$solver" "$1.par.toml" 1 > "$1.log" 2>&1 ||
        { echo "FAIL: run $1 exited nonzero, see $PWD/$1.log"; exit 1; }
}

# line NAME STEP: the step's constraint norms. MIN_DET_GT (column 7) covers the
# steps since the last write, so it depends on the cadence.
line() { awk -v s="$2" '$1 == s { $7 = ""; print }' "$1_Constraints.dat"; }

# same A B: equal to 1e-8 relative; two GPU runs differ by round-off
same() {
    echo "$1 $2" | awk '{
        n = NF / 2
        for (i = 1; i <= n; i++) {
            d = $i - $(i + n); m = $i < 0 ? -$i : $i
            if (d < 0) d = -d
            if (d > 1e-8 * m) exit 1
        }
        exit (n < 10 || n != int(n))
    }'
}

run every 1 0
run deferred 2 3

want=$(line every 2)
next=$(line every 3)
got=$(line deferred 2)

if ! same "$want" "$want" || ! same "$next" "$next" || same "$want" "$next"; then
    echo "FAIL: the oracle does not tell step 2 from step 3, see $PWD"
    exit 1
fi
if same "$got" "$want"; then
    echo "PASS test_gw_copy_label: the output labelled step 2 holds step 2"
    exit 0
fi
echo "FAIL: the output labelled step 2 does not hold step 2, see $PWD"
printf 'step 2:     %s\nlabelled 2: %s\nstep 3:     %s\n' "$want" "$got" "$next"
exit 1
