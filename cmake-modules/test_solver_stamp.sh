#!/bin/bash
# test_solver_stamp.sh <CPU solver> <GPU solver>: two solvers of one build must print the same stamp.
# Catches a solver that prints no stamp, or one that does not name the library.
set -u
for solver in "$1" "$2"; do
    [ -x "$solver" ] || { echo "SKIP: $solver is not built"; exit 77; }
done
nvidia-smi -L > /dev/null 2>&1 || { echo "SKIP: no GPU"; exit 77; }

stamp() { timeout 60 "$1" no_parameter_file --compile-info 2>&1 | grep -aE 'LATEST GIT HASH|SOURCE TREE'; }
cpu=$(stamp "$1") gpu=$(stamp "$2")
echo "CPU:"; echo "$cpu"
echo "GPU:"; echo "$gpu"
[ "$(grep -acE ', dendrolib ([0-9a-f]{7}|unknown)' <<< "$cpu")" -eq 2 ] || { echo "FAIL: the CPU stamp does not name dendrolib"; exit 1; }
[ "$cpu" = "$gpu" ] || { echo "FAIL: the stamps differ"; exit 1; }
echo ok
