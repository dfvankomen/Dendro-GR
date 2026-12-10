#!/bin/sh
# Runs each testTPBinHeader mode and checks its exit status and output.
# Usage: testTPBinHeader.sh <testTPBinHeader binary> <scratch dir>; set
# LAUNCH (for example "mpirun -np 1") to run it under an MPI launcher.
# Exits non-zero if any mode fails.
bin=$1
dir=$2
mkdir -p "$dir" || exit 1
passed=0
failed=0

# check <mode> <ok|abort> <text the output must contain> [<second text>]
check() {
    out=$($LAUNCH "$bin" "$1" "$dir/$1" 2>&1)
    status=$?
    ok=1
    if [ "$2" = ok ]; then
        [ "$status" -eq 0 ] || ok=0
    else
        [ "$status" -ne 0 ] || ok=0
    fi
    case "$out" in
    *"$3"*) ;;
    *) ok=0 ;;
    esac
    case "$out" in
    *"$4"*) ;;
    *) ok=0 ;;
    esac
    if [ "$ok" -eq 1 ]; then
        passed=$((passed + 1))
        echo "PASS $1"
    else
        failed=$((failed + 1))
        printf '%s\n' "$out"
        echo "FAIL $1: exit $status, expected $2 with '$3' ${4:+and '$4'}"
    fi
}

check match ok "layout: 0 mismatches"
check roundoff ok "RESTORED"
check identical ok "old and new restore: 0 differing arrays"
check headerless ok "has no parameter header, so"
check headerless_refused abort "TPID_REQUIRE_BIN_HEADER is set"
check mass abort "par_m_plus is 0.48 in the file and 0.6 in the parameters"
check target_mass abort "target_M_plus is 0.5 in the file and 0.55 in the parameters"
check momentum abort "par_P_plus[1] is 0.11 in the file and 0.2 in the parameters"
check separation abort "par_b is 3 in the file and 4 in the parameters"
check resolution abort "npoints_A is 8 in the file and 10 in the parameters"
check version abort "has header version 2"
check tolerance abort "par_b is 3 in the file and 3.00000000000"
check tolerance_edge abort "par_P_plus[1] is 0.11 in the file and 0.1100000000000022 in the parameters"
check tolerance_larger ok "RESTORED"
check nan_in_file abort "par_b is nan in the file and 3 in the parameters"
check nan_in_parameters abort "par_b is 3 in the file and nan in the parameters"
check truncated_header abort "is truncated"
check truncated_body abort "is truncated"
check bad_magic abort "has a damaged parameter header"
check bare_mass_search ok "bare mass search: 0 mismatches"
check bare_mass_unsolved abort "solved_m_plus is " "TPID_GIVE_BARE_MASS = 1"
check bare_mass_unsolved_minus abort "solved_m_minus is " "TPID_GIVE_BARE_MASS = 1"
check bare_mass_targets abort "solved_m_plus is " "in the file and 0.5 in the parameters. BSSN evaluates with"
check target_ignored ok "RESTORED"

echo "testTPBinHeader: $passed passed, $failed failed"
[ "$failed" -eq 0 ]
