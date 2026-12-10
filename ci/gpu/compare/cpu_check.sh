#!/usr/bin/env bash
# CPU cross-check of the GPU runs that kept their fields (tut:...,keep):
# reruns each case's input on the CPU build and compares every field of
# every written time with the GPU result (largest difference relative to the
# field's largest magnitude). Prints one line per field; never fails.
#   cpu_check.sh <results-dir> <vela-cpu-binary>
set -u
res=$1 vela=$2 here=$(cd "$(dirname "$0")" && pwd)
cmp="$here/../../../tests/solvers/compare_fields.py"
for tgz in "$res"/fields/*-input.tgz; do
    [ -e "$tgz" ] || { echo "no kept fields in $res"; exit 0; }
    name=$(basename "$tgz" -input.tgz)
    gpu="$res/fields/$name.vela"
    [ -d "$gpu" ] || continue
    w=$(mktemp -d)
    tar -C "$w" -xzf "$tgz"
    t0=$(date +%s.%N)
    # GPUs run DIC GAMG smoothers as Gauss-Seidel (gamg.cpp dicBlockSize): do the same.
    VELA_GAMG_DIC=0 "$vela" -case "$w" > "$w/log.cpu" 2>&1 || { echo "== $name: CPU run failed"; tail -3 "$w/log.cpu"; continue; }
    echo "== $name (CPU $(printf '%.1f' "$(echo "$(date +%s.%N) - $t0" | bc)") s)"
    for td in "$gpu"/*; do
        t=$(basename "$td")
        [ -d "$w/$t" ] || { echo "  t = $t: no CPU time directory"; continue; }
        fields=$(cd "$td" && for f in *; do [ -f "$f" ] && grep -q "internalField" "$f" && echo "$f"; done)
        # shellcheck disable=SC2086
        python3 "$cmp" "$w/$t" "$td" 1 $fields 2>&1 | sed "s/^/  t = $t /"
    done
    rm -rf "${w:?}"
done
