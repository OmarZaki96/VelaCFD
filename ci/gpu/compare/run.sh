#!/usr/bin/env bash
# Runs ON the GPU pod: VelaCFD vs brae on identical cases (prepared by prepare.sh).
# Expects /tmp/vela-build.tgz (VelaCFD build + cases) and /tmp/brae-bundle.tgz (brae
# binaries + the CUDA libraries they link). brae is AGPL: it is only built and run.
# For the full benchmark, RUN_CODES may also name spuma (needs /tmp/spuma-bundle.tgz
# from ci/gpu/bench/build-spuma.sh; GPL, only built and run) and openfoam (OpenFOAM
# v2412 from the openfoam.com packages, on all of the pod's CPU cores with MPI).
# Env: CASE_TIMEOUT (s per run, default 600), RUN_CODES (default "vela brae"),
# PROFILE_CASES (cases also run with VELA_PROFILE=1), CASE_VARIANTS (copies with a
# changed GAMG p solver, see below), EXTRA_RUNS (extra VelaCFD runs with env vars;
# BIN=<ref> runs the build of an alternative commit instead). Results: /tmp/cmp-out/{logs,summary.tsv}.
# If VelaCFD crashes on the 1M canary, a gdb backtrace is saved (logs/vela-crash-gdb.log)
# and only brae is run.
set -uo pipefail
SUDO=""; [ "$(id -u)" -ne 0 ] && SUDO="sudo"
OUT=/tmp/cmp-out; mkdir -p "$OUT/logs"
VELA_BIN=/opt/vela/build; VELA_TAG=""; SKIP_VELA=""  # VELA_TAG labels the vela variant

echo "== GPU"; timeout 120 nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv || exit 1
$SUDO mkdir -p /opt/vela /opt/brae && $SUDO chown "$(id -u)" /opt/vela /opt/brae
tar -xzf /tmp/vela-build.tgz -C /opt/vela || exit 1
has() { case " ${RUN_CODES:-vela brae} " in *" $1 "*) return 0 ;; esac; return 1; }
if has brae; then tar -xzf /tmp/brae-bundle.tgz -C /opt/brae || exit 1; fi
echo "== Installing brae's runtime libraries (OpenMPI, SCOTCH)"
$SUDO apt-get update -qq 2>&1 | grep -vi 'legacy trusted.gpg' | tail -3
$SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends \
  libopenmpi-dev openmpi-bin libscotch-dev zlib1g bsdutils python3 binutils gdb 2>&1 | tail -2
export LD_LIBRARY_PATH=/opt/brae/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 OMPI_MCA_btl_vader_single_copy_mechanism=none
cat /opt/brae/BUILD_INFO 2>/dev/null
ldd /opt/brae/bin/brae | grep -i 'not found' && echo "WARNING: brae has missing libraries"

# One run: label code case variant env... -> timestamped log, peak memory, summary row.
# Each output line of the solver is prefixed with the wall-clock time it was read.
runOne() {
  local code=$1 name=$2 variant=$3; shift 3
  [ "$code" = vela ] && [ -n "$VELA_TAG" ] && variant="${variant:+$variant-}$VELA_TAG"
  local src=/opt/vela/cases/$name w=/tmp/cmp-run/$name tag="$name.$code${variant:+.$variant}"
  local log="$OUT/logs/$tag.log" kind maxsteps
  kind=$(awk -v n="$name" '$1==n{print $2}' /opt/vela/cases/cases.txt)
  maxsteps=$(awk -v n="$name" '$1==n{print $3}' /opt/vela/cases/cases.txt)  # stop after N steps (optional)
  local cmd app
  case $kind in transient) app=velaPimple ;; rhosimple) app=velaRhoSimple ;; inter) app=velaInter ;; cli) app=vela ;; *) app=velaSimple ;; esac
  case $code in
    vela) cmd="$VELA_BIN/$app -case $w" ;;
    brae) cmd="stdbuf -oL -eL /opt/brae/bin/brae -case $w" ;;  # line-buffered: brae block-buffers a pipe  # run with libcuda preloaded (see below)
    # SPUMA: the case's own application, with the fixed-size device memory
    # pool its README asks for on GPUs.
    spuma) cmd="bash /tmp/spuma-run.sh $w" ;;
    # OpenFOAM: decomposed over every physical core (scotch), as a CPU user would
    # run it; openfoam1: serial on one core (capped at OF1_TIMEOUT seconds, default
    # 180: the median per-iteration time needs only the first iterations).
    openfoam) cmd="bash /tmp/openfoam-run.sh $w" ;;
    openfoam1) cmd="bash /tmp/openfoam1-run.sh $w" ;;
  esac
  rm -rf /tmp/cmp-run; mkdir -p /tmp/cmp-run; cp -r "$src" "$w"
  if [ "$code" = openfoam ]; then  # decomposition is set-up, not timed
    # One rank per OF_CELLS_PER_RANK cells (default 20000), at most one per
    # physical core: 128 ranks on a 12k-cell mesh spend their time in MPI.
    local nc np
    nc=$(grep -m1 -aoE 'nCells: *[0-9]+' "$w/constant/polyMesh/owner" | grep -oE '[0-9]+$')
    np=$(( (${nc:-0} + ${OF_CELLS_PER_RANK:-20000} - 1) / ${OF_CELLS_PER_RANK:-20000} ))
    [ "$np" -ge 1 ] || np=1; [ "$np" -le "$OF_NP" ] || np=$OF_NP
    echo "$np" > "$w/.of_np"
    echo "-- $tag: ${nc:-?} cells, $np ranks"
    if [ "$np" -gt 1 ]; then
      (set +u; source /usr/lib/openfoam/openfoam2412/etc/bashrc >/dev/null 2>&1
       printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains %s;\nmethod scotch;\n' "$np" > "$w/system/decomposeParDict"
       decomposePar -case "$w" > "$OUT/logs/$tag.decomposePar.log" 2>&1)
    fi
  fi
  echo "-- $tag: $* $cmd"
  local base; base=$(nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits | head -1)
  # One nvidia-smi call per sample (its own -lms loop block-buffers into the file).
  ( while :; do nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits 2>/dev/null | head -1; sleep 0.25; done ) > "$OUT/logs/$tag.mem" &
  local mpid=$!
  local t0=$EPOCHREALTIME
  # Both codes flush their log after every iteration, so each line is timestamped as
  # it is printed. stdin is /dev/null so a solver can't read the case list below.
  rm -f /tmp/cmp-stopped; local nsteps=0
  local limit=${CASE_TIMEOUT:-600}
  [ "$code" = openfoam1 ] && limit=${OF1_TIMEOUT:-180}
  env "$@" timeout "$limit" $cmd < /dev/null 2>&1 |
    while IFS= read -r l; do
      printf '%s %s\n' "$EPOCHREALTIME" "$l"
      # With a step cap (adjustable time steps), stop the solver when step N+1 starts. Both codes
      # print "Time = t" at the start of a step (brae's interFoam prints "  t = ...").
      if [ -n "$maxsteps" ] && [[ $l =~ ^(Time\ =|\ +t\ =) ]] && [ $((++nsteps)) -eq $((maxsteps + 1)) ]; then
        touch /tmp/cmp-stopped; pkill -TERM -f -- "-case $w" || true
      fi
    done > "$log"
  local rc=${PIPESTATUS[0]}
  [ -e /tmp/cmp-stopped ] && rc=0
  local t1=$EPOCHREALTIME
  kill $mpid 2>/dev/null; wait $mpid 2>/dev/null
  local peak; peak=$(sort -n "$OUT/logs/$tag.mem" | tail -1)
  # Cases prepared with "keep": the written times and the case's input, for a CPU comparison.
  if [ -e "$w/.keep" ]; then
    mkdir -p "$OUT/fields/$tag"
    (cd "$w" && ls -d [0-9]* | grep -vx 0 | xargs -r cp -r -t "$OUT/fields/$tag")
    [ -e "$OUT/fields/$name-input.tgz" ] || tar -C "$src" -czf "$OUT/fields/$name-input.tgz" .
  fi
  python3 - "$log" "$t0" "$t1" "$rc" "$base" "${peak:-0}" "$name" "$code" "${variant:--}" "$kind" <<'PY' >> "$OUT/summary.tsv"
import re, statistics, sys
log, t0, t1, rc, base, peak, name, code, variant, kind = sys.argv[1:]
t0, t1 = float(t0), float(t1)
times, res, exe, ncells, err = [], {}, None, "", ""
for line in open(log, errors="replace"):
    ts, _, text = line.rstrip("\n").partition(" ")
    if re.match(r"^(Time = |\s+t = )", text): times.append(float(ts))
    m = re.search(r"Solving for ([\w.]+), Initial residual = ([^,\s]+)", text)
    if m: res[m.group(1)] = m.group(2)
    m = re.match(r"^ExecutionTime = ([0-9.eE+-]+)", text)
    if m: exe = float(m.group(1))
    m = re.match(r"^SPUMA_NOT_AVAILABLE: (.*)", text)
    if m: err = "not available: " + m.group(1)
    if ("FATAL" in text or "rror:" in text or "ERROR" in text) and not err: err = text.strip()[:80]
gaps = [b - a for a, b in zip(times, times[1:])]
win = gaps[10:60]  # gaps after iterations 11..60 (1-based)
med = statistics.median(win) if win else float("nan")
startup = (times[0] - t0) if times else float("nan")
status = "ok" if rc == "0" else ("timeout" if rc == "124" else f"exit {rc}")
if err.startswith("not available"): status, err = err, ""  # the code lacks this solver: not a failure
row = [name, code, variant, kind, str(len(times)), f"{med:.5f}", f"{t1 - t0:.2f}", f"{startup:.2f}",
       f"{exe:.2f}" if exe is not None else "-", str(int(peak) - int(base)),
       res.get("p", res.get("p_rgh", "-")), res.get("Ux", res.get("alpha.water", "-")), res.get("Uy", "-"), res.get("k", "-"), res.get("epsilon", "-"),
       status + (f" ({err})" if err and rc != "0" else ""),
       " ".join(f"{k}={v}" for k, v in res.items()) or "-"]
print("\t".join(row))
PY
  tail -n 1 "$OUT/summary.tsv"
}

command -v python3 >/dev/null || $SUDO apt-get install -y -qq python3 >/dev/null 2>&1
cat > /tmp/spuma-run.sh <<'SH'
set +u
export LD_LIBRARY_PATH=/opt/spuma/nvlib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
source /opt/spuma/etc/bashrc > /dev/null  # its errors go to the run's log
app=$(sed -nE 's/^[[:space:]]*application[[:space:]]+([A-Za-z0-9_]+)[[:space:]]*;.*/\1/p' "$1/system/controlDict" | head -1)
[ -n "$app" ] || { echo "ERROR: no application in $1/system/controlDict"; exit 2; }
command -v "$app" > /dev/null || { echo "SPUMA_NOT_AVAILABLE: SPUMA has no $app"; exit 3; }
# SPUMA runs the classic smoothers and preconditioners (GaussSeidel,
# symGaussSeidel, DICGaussSeidel, DIC, DILU) on the CPU through unified
# memory, which made run 10 25-100x slower than serial OpenFOAM. Its GPU
# versions, used by its own tutorials, are twoStageGaussSeidel,
# twoStageSymGaussSeidel, aDIC and aDILU (DICGaussSeidel has none: it gets
# twoStageGaussSeidel). Swap them in on the run's copy of the case unless
# SPUMA_STOCK=1.
if [ "${SPUMA_STOCK:-0}" != 1 ]; then
  perl -pi -e 's/\b(smoother\s+)(?:GaussSeidel|DICGaussSeidel)\s*;/${1}twoStageGaussSeidel;/;
    s/\b(smoother\s+)symGaussSeidel\s*;/${1}twoStageSymGaussSeidel;/;
    s/\b(smoother|preconditioner)(\s+)(DIC|DILU)\s*;/$1$2a$3;/' "$1/system/fvSolution"
  echo "SPUMA solver settings (GPU-ported equivalents):"
  grep -nE '^\s*(solver|smoother|preconditioner)\s' "$1/system/fvSolution"
fi
exec "$app" -case "$1" -pool fixedSizeMemoryPool -poolSize "${SPUMA_POOL_GB:-40}"
SH
cat > /tmp/openfoam-run.sh <<'SH'
set +u
source /usr/lib/openfoam/openfoam2412/etc/bashrc > /dev/null 2>&1
app=$(sed -nE 's/^[[:space:]]*application[[:space:]]+([A-Za-z0-9_]+)[[:space:]]*;.*/\1/p' "$1/system/controlDict" | head -1)
np=$(cat "$1/.of_np" 2>/dev/null || echo 1)
[ "$np" -gt 1 ] || exec "$app" -case "$1"  # small mesh: one rank (serial)
exec mpirun --allow-run-as-root --bind-to core -np "$np" "$app" -parallel -case "$1"
SH
cat > /tmp/openfoam1-run.sh <<'SH'
set +u
source /usr/lib/openfoam/openfoam2412/etc/bashrc > /dev/null 2>&1
app=$(sed -nE 's/^[[:space:]]*application[[:space:]]+([A-Za-z0-9_]+)[[:space:]]*;.*/\1/p' "$1/system/controlDict" | head -1)
exec "$app" -case "$1"
SH
# Physical cores this pod may use (hyperthreads share a core's floating-point
# units, so OpenFOAM users run one process per physical core).
OF_NP=$(lscpu -p=Core,Socket 2>/dev/null | grep -v '^#' | sort -u | wc -l)
[ "$OF_NP" -ge 1 ] 2>/dev/null && [ "$OF_NP" -le "$(nproc)" ] || OF_NP=$(nproc)
# A container's CPU quota (cgroup v2 cpu.max, v1 cfs_quota) can be far below the
# host's core count that lscpu and nproc show: never run more ranks than it allows.
quota=""
if [ -r /sys/fs/cgroup/cpu.max ]; then
  read -r q per < /sys/fs/cgroup/cpu.max
  [ "$q" = max ] || quota=$(( q / per ))
elif [ -r /sys/fs/cgroup/cpu/cpu.cfs_quota_us ]; then
  q=$(cat /sys/fs/cgroup/cpu/cpu.cfs_quota_us); per=$(cat /sys/fs/cgroup/cpu/cpu.cfs_period_us)
  [ "$q" -gt 0 ] 2>/dev/null && quota=$(( q / per ))
fi
CPU_QUOTA=${quota:-none}
if [ -n "$quota" ] && [ "$quota" -ge 1 ] && [ "$quota" -lt "$OF_NP" ]; then OF_NP=$quota; fi
export OF_NP
printf 'case\tcode\tvariant\tkind\titers\tmedian_s_per_it(11-60)\twall_s\tstartup_s\tlast_ExecutionTime_s\tpeak_GPU_MiB\tp_res\tUx_res\tUy_res\tk_res\teps_res\tstatus\tall_last_initial_residuals\n' > "$OUT/summary.tsv"
# The pods' libcuda.so.1 is packet.ai's small forwarding library, not NVIDIA's driver
# library, and it lacks some symbols brae binds directly (e.g. cuLaunchKernel_ptsz,
# the per-thread-default-stream variants). VelaCFD is unaffected: its static CUDA
# runtime looks every driver function up through cuGetProcAddress. For brae, build a
# small preload library whose missing symbols jump to the function cuGetProcAddress
# returns (with the per-thread-stream flag for *_ptsz/*_ptds), as the runtime does.
# The forwarding libcuda also rejects CUDA graph conditional nodes ("API call is not
# supported"), which brae's device-resident PCG loop and device Gauss-Seidel use.
# BRAE_PCG_DEVICE=0 then selects its host-driven PCG loop (what a CUDA 12 build runs).
# (brae still fails there: it needs real per-thread default-stream semantics.)
# On a host with NVIDIA's own libcuda (e.g. RunPod) nothing is missing, no shim is built
# and brae runs with its defaults (device-resident PCG).
BRAE_ENV="BRAE_AMG_CACHE=0"
makeCudaShim() {
  command -v nm >/dev/null || $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends binutils >/dev/null 2>&1
  local lib; lib=$(ldconfig -p | awk '/libcuda\.so\.1 /{print $NF; exit}')
  nm -D --defined-only "$lib" | awk '{print $3}' | sed 's/@.*//' | sort -u > /tmp/cu-have.txt
  nm -D --undefined-only /opt/brae/bin/brae* | awk '{print $2}' |
    sed 's/@.*//' | grep -E '^cu[A-Z]' | sort -u | comm -23 - /tmp/cu-have.txt > /tmp/cu-missing.txt
  echo "libcuda: $lib ($(wc -l < /tmp/cu-have.txt) symbols); missing for brae: $(tr '\n' ' ' < /tmp/cu-missing.txt)"
  [ -s /tmp/cu-missing.txt ] || return 0
  $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends gcc libc6-dev >/dev/null 2>&1
  {
    echo '#include <dlfcn.h>'
    echo '#include <stdio.h>'
    echo '#include <string.h>'
    echo 'typedef int (*gpa2_t)(const char*, void**, int, unsigned long long, int*);'
    echo 'typedef int (*gpa1_t)(const char*, void**, int, unsigned long long);'
    while read -r sym; do
      echo "__attribute__((used)) static void* p_$sym;"
      echo "__attribute__((naked)) void $sym(void) { __asm__(\"jmp *p_$sym(%rip)\"); }"
    done < /tmp/cu-missing.txt
    echo 'static void resolve(const char* sym, void** out) {'
    echo '  char base[256]; strncpy(base, sym, 255); base[255] = 0;'
    echo '  unsigned long long flags = 0; size_t n = strlen(base);'
    echo '  if (n > 5 && (!strcmp(base + n - 5, "_ptsz") || !strcmp(base + n - 5, "_ptds"))) { base[n - 5] = 0; flags = 2; }'
    echo '  n = strlen(base); while (n > 0 && base[n - 1] >= 0x30 && base[n - 1] <= 0x39) n--;'
    echo '  if (n > 2 && base[n - 1] == 0x76 && base[n - 2] == 0x5f) base[n - 2] = 0;  /* drop _vN */'
    echo '  gpa2_t g2 = (gpa2_t)dlsym(RTLD_DEFAULT, "cuGetProcAddress_v2");'
    echo '  gpa1_t g1 = (gpa1_t)dlsym(RTLD_DEFAULT, "cuGetProcAddress");'
    echo '  int rc = g2 ? g2(base, out, 13000, flags, 0) : g1 ? g1(base, out, 13000, flags) : -1;'
    echo '  if (rc || !*out) fprintf(stderr, "cuda-shim: could not resolve %s (%s): %d\\n", sym, base, rc);'
    echo '}'
    echo '__attribute__((constructor)) static void init(void) {'
    while read -r sym; do echo "  resolve(\"$sym\", &p_$sym);"; done < /tmp/cu-missing.txt
    echo '}'
  } > /tmp/cuda-shim.c
  gcc -shared -fPIC -O1 -o /opt/brae/lib/libcuda-shim.so /tmp/cuda-shim.c "$lib" -ldl || { echo "cuda-shim build failed"; return 1; }
  BRAE_ENV="$BRAE_ENV BRAE_PCG_DEVICE=0 LD_PRELOAD=/opt/brae/lib/libcuda-shim.so"
}
makeCudaShim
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
  if tail -n 1 "$OUT/summary.tsv" | grep -qE 'exit (139|134|135)'; then
    echo "== VelaCFD crashed on the canary: gdb backtrace"
    rm -rf /tmp/cmp-run; mkdir -p /tmp/cmp-run; cp -r /opt/vela/cases/pitzDailyLaminar_r9 /tmp/cmp-run/
    timeout 600 gdb -q -batch -ex run -ex bt -ex 'info threads' -ex 'thread apply all bt 8' \
      --args "$VELA_BIN/velaSimple" -case /tmp/cmp-run/pitzDailyLaminar_r9 < /dev/null > "$OUT/logs/vela-crash-gdb.log" 2>&1
    grep -vE '^(Time =|smoothSolver|GAMG|DILUPBiCG|PCG|ExecutionTime|time step continuity|$)' "$OUT/logs/vela-crash-gdb.log" | tail -n 60
  fi
  if tail -n 1 "$OUT/summary.tsv" | grep -qE 'exit (1|139|134|135)'; then
    # VelaCFD itself failed (not a slow GPU): still measure brae on this machine.
    echo "VelaCFD failed on the canary; running brae only."
    SKIP_VELA=1
  elif awk -v m="$med" -v lim="${CANARY_MAX_S:-0.12}" 'BEGIN{exit !(m == "nan" || m > lim)}'; then
    echo "DEGRADED GPU: VelaCFD 1M laminar took ${med} s/iteration (healthy A100: about 0.07). Stopping."
    exit 3
  fi
fi
if has spuma; then
  echo "== SPUMA"
  tar -xzf /tmp/spuma-bundle.tgz -C /opt || exit 1
  cat /opt/spuma/BUILD_INFO
fi
if has openfoam || has openfoam1; then
  echo "== OpenFOAM v2412 (CPU reference: up to $OF_NP ranks, one per ${OF_CELLS_PER_RANK:-20000} cells; $(nproc) CPUs, cgroup CPU quota $CPU_QUOTA, $(lscpu | sed -n 's/^Model name: *//p' | head -1))"
  $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends curl ca-certificates >/dev/null 2>&1
  curl -fsSL https://dl.openfoam.com/add-debian-repo.sh | $SUDO bash >/dev/null 2>&1
  $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends openfoam2412-default 2>&1 | tail -1
  ls /usr/lib/openfoam/openfoam2412/etc/bashrc || { echo "OpenFOAM v2412 install failed; skipping it"; RUN_CODES=${RUN_CODES//openfoam1/}; RUN_CODES=${RUN_CODES//openfoam/}; }
fi
echo "== Runs (codes: ${RUN_CODES:-vela brae}; VELA_PROFILE=1 pass on: ${PROFILE_CASES:-none})"
# CASE_VARIANTS: "case:variant ..." copies of a case with the GAMG p solver changed
# (VelaCFD only), run as <case>-<variant>. Variants: mixed (mixedPrecision yes),
# pre1 (nPreSweeps 1), pcg (PCG preconditioned by GAMG, same tolerance and relTol).
for cv in ${CASE_VARIANTS:-}; do
  name=${cv%%:*}; v=${cv#*:}; src=/opt/vela/cases/$name; [ -d "$src" ] || continue
  dst=$src-$v; cp -r "$src" "$dst"; f=$dst/system/fvSolution
  head='(\n\s*"?p"?\s*\n\s*\{\s*\n\s*)solver\s+GAMG;'
  case $v in
    mixed) perl -0pi -e "s/$head/\${1}solver          GAMG;\n        mixedPrecision  yes;/" "$f" ;;
    pre1)  perl -0pi -e "s/$head/\${1}solver          GAMG;\n        nPreSweeps      1;/" "$f" ;;
    pcg)   perl -0pi -e "s/$head/\${1}solver          PCG;\n        preconditioner  { preconditioner GAMG; smoother GaussSeidel; }/" "$f" ;;
  esac
  if cmp -s "$src/system/fvSolution" "$f"; then
    echo "WARNING: could not apply variant $v to $name"; rm -rf "$dst"; continue
  fi
  echo "-- $name-$v p solver:"; perl -0ne 'print $1 if /(\n\s*"?p"?\s*\n\s*\{.*?\n\s*\})/s' "$f"; echo
  echo "$name-$v $(awk -v n="$name" '$1==n{print $2, $3}' /opt/vela/cases/cases.txt)" >> /opt/vela/cases/cases.txt
done
while read -r name kind _; do
  [ -n "$name" ] || continue
  [ -n "$SKIP_VELA" ] || runOne vela "$name" ""
  case " ${PROFILE_CASES:-} " in *" $name "*) [ -n "$SKIP_VELA" ] || runOne vela "$name" prof1 VELA_PROFILE=1 ;; esac
  case $name in *-mixed|*-pre1|*-pcg) continue ;; esac
  has spuma && runOne spuma "$name" ""
  has openfoam && runOne openfoam "$name" ""
  has openfoam1 && runOne openfoam1 "$name" ""
  has brae || continue
  [ "$kind" = cli ] && continue   # `vela` CLI cases: no brae equivalent wired up
  # brae's pimpleFoam sweeps U/k/epsilon Gauss-Seidel on one CPU thread unless told not to.
  if [ "$kind" = transient ]; then runOne brae "$name" "" $BRAE_ENV BRAE_GS_HOST_SMOOTHER=0
  else runOne brae "$name" "" $BRAE_ENV; fi
  if [ "$kind" = steady ] && [ "$name" = pitzDailyLaminar_r9 ]; then
    runOne brae "$name" amgfp64 $BRAE_ENV BRAE_AMG_FP32=0
    runOne brae "$name" casePsolver $BRAE_ENV BRAE_PRESSURE_CASE_SOLVER=1
  fi
done < /opt/vela/cases/cases.txt
# installPackage tag dir: downloads release <tag>'s CUDA .deb and its
# SHA256SUMS-cuda, checks the checksum, installs it (dpkg -i, else unpacks it)
# and makes dir hold velaSimple etc. that run the package's vela (which picks
# the solver from the case's controlDict).
installPackage() {
  local tag=$1 dir=$2 v=${1#v} url=https://github.com/OmarZaki96/VelaCFD/releases/download/$1 d=/tmp/pkg-$1
  local deb=velacfd-$v-linux-x86_64-cuda.deb
  mkdir -p "$d" && cd "$d" || return 1
  command -v curl > /dev/null || $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends curl ca-certificates > /dev/null 2>&1 \
    || { $SUDO apt-get update -qq > /dev/null 2>&1; $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends curl ca-certificates > /dev/null 2>&1; }
  curl -fsSL -o "$deb" "$url/$deb" && curl -fsSL -o SHA256SUMS-cuda "$url/SHA256SUMS-cuda" || { echo "PACKAGE $tag: download failed"; cd /; return 1; }
  if grep " $deb\$" SHA256SUMS-cuda | sha256sum -c -; then echo "PACKAGE $tag: checksum OK"; else echo "PACKAGE $tag: CHECKSUM MISMATCH"; cd /; return 1; fi
  local exe=""
  if $SUDO dpkg -i "$deb" > dpkg.log 2>&1; then
    exe=$(dpkg-deb -c "$deb" | awk '{print $NF}' | grep -m1 '/bin/vela$' | sed 's|^\.||')
    echo "PACKAGE $tag: package $(dpkg-deb -f "$deb" Package) $(dpkg-deb -f "$deb" Version)"
    echo "PACKAGE $tag: dpkg -i OK ($exe)"
  else
    echo "PACKAGE $tag: dpkg -i failed, unpacking instead:"; tail -3 dpkg.log
    dpkg-deb -x "$deb" root && exe=$(find "$d/root" -path '*/bin/vela' -type f | head -1)
  fi
  cd /
  [ -n "$exe" ] && [ -x "$exe" ] || { echo "PACKAGE $tag: no vela binary"; return 1; }
  mkdir -p "$dir"
  for a in vela velaSimple velaPimple velaRhoSimple velaInter; do printf '#!/bin/sh\nexec %s "$@"\n' "$exe" > "$dir/$a"; chmod +x "$dir/$a"; done
  "$exe" -version 2>&1 | head -2
}
# EXTRA_RUNS: extra VelaCFD runs, ";"-separated "case variant VAR=value ...".
if [ -z "$SKIP_VELA" ] && [ -n "${EXTRA_RUNS:-}" ]; then
  IFS=";" read -ra extra <<< "$EXTRA_RUNS"
  for e in "${extra[@]}"; do
    read -r xc xv xenv <<< "$e"; [ -n "$xc" ] || continue
    # BIN=<ref> picks an alternative build (workflow input vela_alt_refs).
    bin=/opt/vela/build; envs=()
    # PSET=key:value adds "key value;" to the p solver entry of a copy of the case.
    psets=()
    for kv in $xenv; do case $kv in BIN=*) bin=/opt/vela/build-${kv#BIN=} ;; PSET=*) psets+=("${kv#PSET=}") ;; *) envs+=("$kv") ;; esac; done
    # BIN=pkg-<tag> runs a published release's CUDA .deb (checksum checked,
    # installed once) instead of a source build.
    case $bin in /opt/vela/build-pkg-*) [ -x "$bin/velaSimple" ] || installPackage "${bin#/opt/vela/build-pkg-}" "$bin" ;; esac
    if [ ! -x "$bin/velaSimple" ]; then
      echo "WARNING: no build at $bin, skipping $e"
      # A release package that could not be installed fails the run.
      case $bin in /opt/vela/build-pkg-*) echo "FAIL $e: package not installed" >> "$OUT/package-check" ;; esac
      continue
    fi
    if [ ${#psets[@]} -gt 0 ]; then
      src=/opt/vela/cases/$xc; dst=$src-$xv; rm -rf "$dst"; cp -r "$src" "$dst"; f=$dst/system/fvSolution
      for ps in "${psets[@]}"; do
        perl -0pi -e "s/(\n\s*\"?p\"?\s*\n\s*\{\s*\n)/\${1}        ${ps%%:*} ${ps#*:};\n/" "$f"
      done
      if cmp -s "$src/system/fvSolution" "$f"; then echo "WARNING: PSET not applied to $xc, skipping $e"; rm -rf "$dst"; continue; fi
      echo "-- $xc-$xv p solver:"; perl -0ne 'print $1 if /(\n\s*"?p"?\s*\n\s*\{.*?\n\s*\})/s' "$f"; echo
      echo "$xc-$xv $(awk -v n="$xc" '$1==n{print $2, $3}' /opt/vela/cases/cases.txt)" >> /opt/vela/cases/cases.txt
      xc=$xc-$xv
    fi
    VELA_BIN=$bin runOne vela "$xc" "$xv" "${envs[@]}"
  done
fi
# A package run against the source build's run of the same case: the
# solver output (residuals and iteration counts) must be the same.
for f in "$OUT"/logs/*.vela.pkg*.log; do
  [ -f "$f" ] || continue
  b=${f%.vela.pkg*}.vela.log
  [ -f "$b" ] || { echo "FAIL $(basename "$f"): no source-build run of the same case to compare with" >> "$OUT/package-check"; continue; }
  if diff -q <(grep -E 'Solving for|^Time =' "$b" | sed 's/^[^ ]* //') <(grep -E 'Solving for|^Time =' "$f" | sed 's/^[^ ]* //') > /dev/null; then
    echo "PACKAGE COMPARE $(basename "$f"): IDENTICAL solver output to the source build"
    echo "OK $(basename "$f")" >> "$OUT/package-check"
  else
    echo "PACKAGE COMPARE $(basename "$f"): DIFFERS from the source build, first lines:"
    echo "FAIL $(basename "$f"): solver output differs from the source build" >> "$OUT/package-check"
    diff <(grep -E 'Solving for|^Time =' "$b" | sed 's/^[^ ]* //') <(grep -E 'Solving for|^Time =' "$f" | sed 's/^[^ ]* //') | head -6
  fi
done
echo "== Summary"
column -t -s $'\t' "$OUT/summary.tsv" 2>/dev/null || cat "$OUT/summary.tsv"
# Agreement: every code's last initial residuals of p and Ux against the
# reference (OpenFOAM on all cores, else serial). The codes run the same case
# files for the same number of iterations or steps, so their residuals should
# be close; a ratio outside 0.5-2 flags a run that did not solve the same
# problem the same way (or failed), and its timing should not be compared.
python3 - "$OUT/summary.tsv" <<'PY' | tee "$OUT/agreement.tsv"
import csv, math, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
def f(v):
    try: return float(v)
    except ValueError: return None
def finite(r):
    return all(f(r[k]) is not None and math.isfinite(f(r[k])) for k in ("p_res", "Ux_res"))
# Reference: OpenFOAM on all cores if it finished cleanly, else serial
# OpenFOAM if that did; a failed, timed-out or diverged run is never one.
ref = {}
for code in ("openfoam1", "openfoam"):
    for r in rows:
        if r["variant"] == "-" and r["code"] == code and r["status"] == "ok" and finite(r):
            ref[r["case"]] = r
print("case\tcode\tvariant\titers\treference\tp_ratio\tUx_ratio\tflag")
for r in rows:
    q = ref.get(r["case"])
    out = []
    for k in ("p_res", "Ux_res"):
        a, b = f(r[k]), f(q[k]) if q else None
        out.append(a / b if a is not None and b and math.isfinite(a) else None)
    if r["status"].startswith("not available"): flag = r["status"]
    elif r["code"] == "openfoam1" and r["status"].startswith("timeout"):
        flag = "partial: serial run stopped after " + r["iters"] + " iterations (timing only)"
    elif not r["status"].startswith("ok"): flag = "FAILED: " + r["status"]
    elif any(f(r[k]) is not None and not math.isfinite(f(r[k])) for k in ("p_res", "Ux_res")): flag = "DIVERGED (non-finite residual)"
    elif r["p_res"] == "-" and r["Ux_res"] == "-": flag = "no residuals parsed"
    elif not q: flag = "no reference"
    else: flag = "OK" if all(x is not None and 0.5 <= x <= 2 for x in out) else "CHECK"
    print("\t".join([r["case"], r["code"], r["variant"], r["iters"], q["code"] if q else "-"]
                    + [f"{x:.3g}" if x is not None else "-" for x in out] + [flag]))
PY
