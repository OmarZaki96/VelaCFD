#!/usr/bin/env bash
# Runs ON the GPU pod: VelaCFD vs brae on identical cases (prepared by prepare.sh).
# Expects /tmp/vela-build.tgz (VelaCFD build + cases) and /tmp/brae-bundle.tgz (brae
# binaries + the CUDA libraries they link). brae is AGPL: it is only built and run.
# Env: CASE_TIMEOUT (s per run, default 1200). Results: /tmp/cmp-out/{logs,summary.tsv}.
set -uo pipefail
SUDO=""; [ "$(id -u)" -ne 0 ] && SUDO="sudo"
OUT=/tmp/cmp-out; mkdir -p "$OUT/logs"

echo "== GPU"; timeout 120 nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv || exit 1
$SUDO mkdir -p /opt/vela /opt/brae && $SUDO chown "$(id -u)" /opt/vela /opt/brae
tar -xzf /tmp/vela-build.tgz -C /opt/vela || exit 1
tar -xzf /tmp/brae-bundle.tgz -C /opt/brae || exit 1
echo "== Installing brae's runtime libraries (OpenMPI, SCOTCH)"
$SUDO apt-get update -qq 2>&1 | grep -vi 'legacy trusted.gpg' | tail -3
$SUDO DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends \
  libopenmpi-dev openmpi-bin libscotch-dev zlib1g bsdutils 2>&1 | tail -2
export LD_LIBRARY_PATH=/opt/brae/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 OMPI_MCA_btl_vader_single_copy_mechanism=none
cat /opt/brae/BUILD_INFO 2>/dev/null
ldd /opt/brae/bin/brae | grep -i 'not found' && echo "WARNING: brae has missing libraries"

# One run: label code case variant env... -> timestamped log, peak memory, summary row.
# Each output line of the solver is prefixed with the wall-clock time it was read.
runOne() {
  local code=$1 name=$2 variant=$3; shift 3
  local src=/opt/vela/cases/$name w=/tmp/cmp-run/$name tag="$name.$code${variant:+.$variant}"
  local log="$OUT/logs/$tag.log" kind; kind=$(awk -v n="$name" '$1==n{print $2}' /opt/vela/cases/cases.txt)
  local cmd
  case $code in
    vela) [ "$kind" = transient ] && cmd="/opt/vela/build/velaPimple -case $w" || cmd="/opt/vela/build/velaSimple -case $w" ;;
    brae) cmd="/opt/brae/bin/brae -case $w" ;;  # run with libcuda preloaded (see below)
  esac
  rm -rf /tmp/cmp-run; mkdir -p /tmp/cmp-run; cp -r "$src" "$w"
  echo "-- $tag: $* $cmd"
  local base; base=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits | head -1)
  # One nvidia-smi call per sample (its own -lms loop block-buffers into the file).
  ( while :; do nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null | head -1; sleep 0.25; done ) > "$OUT/logs/$tag.mem" &
  local mpid=$!
  local t0=$EPOCHREALTIME
  # Both codes flush their log after every iteration, so each line is timestamped as
  # it is printed. stdin is /dev/null so a solver can't read the case list below.
  env "$@" timeout "${CASE_TIMEOUT:-1200}" $cmd < /dev/null 2>&1 |
    while IFS= read -r l; do printf '%s %s\n' "$EPOCHREALTIME" "$l"; done > "$log"
  local rc=${PIPESTATUS[0]}
  local t1=$EPOCHREALTIME
  kill $mpid 2>/dev/null; wait $mpid 2>/dev/null
  local peak; peak=$(sort -n "$OUT/logs/$tag.mem" | tail -1)
  python3 - "$log" "$t0" "$t1" "$rc" "$base" "${peak:-0}" "$name" "$code" "${variant:--}" "$kind" <<'PY' >> "$OUT/summary.tsv"
import re, statistics, sys
log, t0, t1, rc, base, peak, name, code, variant, kind = sys.argv[1:]
t0, t1 = float(t0), float(t1)
times, res, exe, ncells, err = [], {}, None, "", ""
for line in open(log, errors="replace"):
    ts, _, text = line.rstrip("\n").partition(" ")
    if re.match(r"^Time = ", text): times.append(float(ts))
    m = re.search(r"Solving for (\w+), Initial residual = ([0-9.eE+-]+)", text)
    if m: res[m.group(1)] = m.group(2)
    m = re.match(r"^ExecutionTime = ([0-9.eE+-]+)", text)
    if m: exe = float(m.group(1))
    if ("FATAL" in text or "rror:" in text or "ERROR" in text) and not err: err = text.strip()[:80]
gaps = [b - a for a, b in zip(times, times[1:])]
win = gaps[10:60]  # gaps after iterations 11..60 (1-based)
med = statistics.median(win) if win else float("nan")
startup = (times[0] - t0) if times else float("nan")
status = "ok" if rc == "0" else ("timeout" if rc == "124" else f"exit {rc}")
row = [name, code, variant, kind, str(len(times)), f"{med:.5f}", f"{t1 - t0:.2f}", f"{startup:.2f}",
       f"{exe:.2f}" if exe is not None else "-", str(int(peak) - int(base)),
       res.get("p", "-"), res.get("Ux", "-"), res.get("Uy", "-"), res.get("k", "-"), res.get("epsilon", "-"),
       status + (f" ({err})" if err and rc != "0" else "")]
print("\t".join(row))
PY
  tail -n 1 "$OUT/summary.tsv"
}

command -v python3 >/dev/null || $SUDO apt-get install -y -qq python3 >/dev/null 2>&1
printf 'case\tcode\tvariant\tkind\titers\tmedian_s_per_it(11-60)\twall_s\tstartup_s\tlast_ExecutionTime_s\tpeak_GPU_MiB\tp_res\tUx_res\tUy_res\tk_res\teps_res\tstatus\n' > "$OUT/summary.tsv"
# brae calls CUDA driver API functions (cuLaunchKernel_ptsz, ...) that its binary
# leaves to be resolved at run time; preload the driver library so they resolve.
BRAE_ENV="BRAE_AMG_CACHE=0 LD_PRELOAD=libcuda.so.1"
echo "== brae smoke test"
ldd /opt/brae/bin/brae | grep -iE 'cuda|nv|not found'
ldconfig -p | grep -E 'libcuda\.so' | head -3
env $BRAE_ENV /opt/brae/bin/brae -help < /dev/null 2>&1 | head -n 15
echo "== GPU health check"
# Some packet.ai A100s are degraded (2026-12-03: every synchronised GPU operation took
# 1-2.5 ms instead of ~10 us, 1M cells ran at 0.23 s/it instead of 0.069). Time VelaCFD
# on the 1M laminar case first and stop before the long runs if the GPU is that slow.
if grep -q '^pitzDailyLaminar_r9 ' /opt/vela/cases/cases.txt; then
  runOne vela pitzDailyLaminar_r9 canary
  med=$(tail -n 1 "$OUT/summary.tsv" | cut -f6)
  if awk -v m="$med" -v lim="${CANARY_MAX_S:-0.12}" 'BEGIN{exit !(m == "nan" || m > lim)}'; then
    echo "DEGRADED GPU: VelaCFD 1M laminar took ${med} s/iteration (healthy A100: about 0.07). Stopping."
    exit 3
  fi
fi
echo "== Runs"
while read -r name kind; do
  [ -n "$name" ] || continue
  if [ "$kind" = transient ]; then
    runOne vela "$name" ""
    runOne brae "$name" "" $BRAE_ENV BRAE_GS_HOST_SMOOTHER=0
  else
    runOne vela "$name" ""
    runOne brae "$name" "" $BRAE_ENV
    if [ "$name" = pitzDailyLaminar_r9 ]; then
      runOne brae "$name" amgfp64 $BRAE_ENV BRAE_AMG_FP32=0
      runOne brae "$name" casePsolver $BRAE_ENV BRAE_PRESSURE_CASE_SOLVER=1
    fi
  fi
done < /opt/vela/cases/cases.txt
echo "== Summary"
column -t -s $'\t' "$OUT/summary.tsv" 2>/dev/null || cat "$OUT/summary.tsv"
