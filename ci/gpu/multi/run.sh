#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Runs on a rented pod with 2+ GPUs (see .github/workflows/gpu-multi.yml):
# the multi-rank tests with one GPU per rank, then any decomposed cases in
# the package (cases/<name>/, run with mpirun -np <processor dirs> vela
# -parallel and, for comparison, serially on one GPU).
# Expects /tmp/vela-multi.tgz (bin/, tests/, cases/). Results in /tmp/multi-out.
set -uo pipefail
export DEBIAN_FRONTEND=noninteractive
out=/tmp/multi-out; mkdir -p "$out"
apt-get update -qq && apt-get install -y -qq --no-install-recommends openmpi-bin libopenmpi3t64 python3 >/dev/null ||
    apt-get install -y -qq --no-install-recommends openmpi-bin libopenmpi-dev python3 >/dev/null
mkdir -p /opt/vm && tar -C /opt/vm -xzf /tmp/vela-multi.tgz
# NCCL (shipped in the package, loaded by vela at run time).
export LD_LIBRARY_PATH=/opt/vm/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
nvidia-smi --query-gpu=index,name,driver_version,memory.total --format=csv | tee "$out/gpus.csv"
ngpu=$(nvidia-smi -L | wc -l)
MPIRUN="mpirun --allow-run-as-root --oversubscribe --bind-to none -x LD_LIBRARY_PATH"
ompi_info --parsable --all 2>/dev/null | grep -i "mpi_built_with_cuda_support:value" | tee "$out/cuda-aware.txt"

fail=0
echo "== multi-rank tests on $ngpu GPUs" | tee -a "$out/summary.txt"
# Each test with NCCL (device-resident exchanges) and with MPI through the host.
for t in /opt/vm/tests/*; do
    n=$(basename "$t")
    for mode in nccl mpi; do
        nccl=1; [ $mode = mpi ] && nccl=0
        if timeout 600 $MPIRUN -np 2 -x VELA_NCCL=$nccl "$t" > "$out/$n.$mode.log" 2>&1; then
            echo "  $n (2 ranks, $mode): passed" | tee -a "$out/summary.txt"
        else
            echo "  $n (2 ranks, $mode): FAILED" | tee -a "$out/summary.txt"; tail -20 "$out/$n.$mode.log"; fail=1
        fi
        grep -h "^Exchanges" "$out/$n.$mode.log" | sed 's/^/    /' | tee -a "$out/summary.txt"
    done
done

for c in /opt/vm/cases/*/; do
    [ -d "$c" ] || continue
    name=$(basename "$c")
    np=$(ls -d "$c"/processor* 2>/dev/null | wc -l)
    [ "$np" -gt 0 ] || continue
    echo "== $name: $np processes" | tee -a "$out/summary.txt"
    s=/tmp/serial-$name; rm -rf "$s"; cp -r "$c" "$s"; rm -rf "$s"/processor*
    (cd "$c" && timeout 1800 $MPIRUN -np "$np" -x VELA_PROFILE=1 /opt/vm/bin/vela -parallel > "$out/$name.parallel.log" 2>&1) ||
        { echo "  parallel run FAILED" | tee -a "$out/summary.txt"; tail -30 "$out/$name.parallel.log"; fail=1; continue; }
    grep -h "^Exchanges" "$out/$name.parallel.log" | sed 's/^/  /' | tee -a "$out/summary.txt"
    # The same decomposed run with MPI through host memory, for comparison
    # (timing cases only: the gated case compares the NCCL run's fields).
    # Then the variants of $VARIANTS (;-separated sets of VAR=value), each
    # timed the same way.
    if [ ! -f "$c/GATE" ]; then
        vi=0
        IFS=';' read -ra vars <<< "VELA_NCCL=0${VARIANTS:+;$VARIANTS}"
        for v in "${vars[@]}"; do
            vi=$((vi + 1)); xs=""; for kv in $v; do xs="$xs -x $kv"; done
            m=/tmp/var-$name; rm -rf "$m"; cp -r "$c" "$m"
            (cd "$m" && timeout 1800 $MPIRUN -np "$np" -x VELA_PROFILE=1 $xs /opt/vm/bin/vela -parallel > "$out/$name.variant$vi.log" 2>&1) ||
                { echo "  variant '$v' FAILED" | tee -a "$out/summary.txt"; tail -30 "$out/$name.variant$vi.log"; fail=1; }
            echo "$v" > "$out/$name.variant$vi.env"
            rm -rf "$m"
        done
    fi
    # One serial reference per size (timing cases pitzDaily_k<k>_np<n>).
    base=${name%_np*}
    if [ ! -f "$c/GATE" ] && [ "$base" != "$name" ] && [ -f "$out/$base.serial.log" ]; then
        cp "$out/$base.serial.log" "$out/$name.serial.log"
    else
        (cd "$s" && VELA_PROFILE=1 timeout 1800 /opt/vm/bin/vela > "$out/$name.serial.log" 2>&1) ||
            { echo "  serial run FAILED" | tee -a "$out/summary.txt"; fail=1; }
        [ "$base" != "$name" ] && cp "$out/$name.serial.log" "$out/$base.serial.log"
    fi
    if [ ! -f "$c/GATE" ]; then
        echo "  (timing case: fields not compared)" | tee -a "$out/summary.txt"
    elif command -v python3 >/dev/null; then
        # Gate: the first write (10 iterations). The last write is reported
        # for information: 200 unconverged iterations can amplify round-off.
        # FIELDS lists the compared fields (region/field in multi-region cases).
        fields="U p k epsilon nut"; [ -f "$c/FIELDS" ] && fields=$(cat "$c/FIELDS")
        first=$(ls "$s" | grep -E '^[0-9.]+$' | grep -v '^0$' | sort -g | head -1)
        echo "  fields at $first (gate, rel 1e-6):" | tee -a "$out/summary.txt"
        COMPARE_TIME=$first python3 /tmp/compare_decomposed.py "$c" "$s" 1e-6 $fields 2>&1 | tee -a "$out/summary.txt" ||
            { echo "  decomposed vs serial: FIELDS DIFFER" | tee -a "$out/summary.txt"; fail=1; }
        echo "  fields at the last write (information):" | tee -a "$out/summary.txt"
        python3 /tmp/compare_decomposed.py "$c" "$s" 1e-5 $fields 2>&1 | sed 's/DIFFERS$/differs/' | tee -a "$out/summary.txt" || true
    else
        echo "  (no python3 on the pod: fields not compared)" | tee -a "$out/summary.txt"
    fi
    grep -h "^Timing\|ExecutionTime" "$out/$name.parallel.log" | tail -2 | sed 's/^/  parallel: /' | tee -a "$out/summary.txt"
    for f in "$out/$name".variant*.log; do
        [ -f "$f" ] || continue
        grep -h "^Timing" "$f" | tail -1 | sed "s/^/  [$(cat "${f%.log}.env")] : /" | tee -a "$out/summary.txt"
    done
    grep -h "^Timing\|ExecutionTime" "$out/$name.serial.log" | tail -2 | sed 's/^/  serial  : /' | tee -a "$out/summary.txt"
    # Per-phase profile (VELA_PROFILE=1: time, kernels, copies, MPI calls per iteration).
    sed -n '/^Profile/,/^$/p' "$out/$name.parallel.log" | sed 's/^/  parallel /' | tee -a "$out/summary.txt"
    sed -n '/^Profile/,/^$/p' "$out/$name.serial.log" | sed 's/^/  serial   /' | tee -a "$out/summary.txt"
    [ -f "$c/GATE" ] && tar -C "$c" -czf "$out/$name-processors.tgz" $(cd "$c" && ls -d processor*) 2>/dev/null || true
done
echo "exit $fail" | tee -a "$out/summary.txt"
exit $fail
