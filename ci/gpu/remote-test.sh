#!/usr/bin/env bash
# Runs ON the packet.ai GPU pod. Nothing is compiled here: the build was done on
# a free GitHub runner, so paid GPU time is spent only on running tests.
# Expects /tmp/vela-build.tgz (copied in by the workflow).
# Env: CTEST_ARGS, TEST_TIMEOUT (s per test), CASE_TIMEOUT (s per timing case),
#      PROFILE=true to also run each case under Nsight Systems (reports in /tmp/prof).
set -uo pipefail
SUDO=""; [ "$(id -u)" -ne 0 ] && SUDO="sudo"

echo "== GPU"
timeout 120 nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv || exit 1

$SUDO mkdir -p /opt/vela && $SUDO chown "$(id -u)" /opt/vela
tar -xzf /tmp/vela-build.tgz -C /opt/vela || exit 1
if ! command -v ctest >/dev/null; then
  echo "== Installing ctest"
  $SUDO apt-get update -qq && $SUDO DEBIAN_FRONTEND=noninteractive apt-get install -y -qq cmake >/dev/null
fi

echo "== Tests"
cd /opt/vela/build
ctest --output-on-failure --timeout "${TEST_TIMEOUT:-900}" ${CTEST_ARGS:-}
rc=$?

# Solver timing cases, prepared on the build runner by prepare-cases.sh.
findNsys() {
  command -v nsys && return
  ls -d /opt/nvidia/nsight-systems*/*/bin/nsys /opt/nvidia/nsight-systems*/bin/nsys /usr/local/cuda*/bin/nsys \
    /usr/lib/nsight-systems/bin/nsys 2>/dev/null | sort -V | tail -1
}
if [ "${PROFILE:-}" = true ] && [ -s /opt/vela/cases/cases.txt ]; then
  NSYS=$(findNsys)
  if [ -z "$NSYS" ]; then
    echo "== Installing Nsight Systems"
    # Headless CLI first (NVIDIA devtools repo, signed with the same key as the CUDA
    # repo already on the image), then the CUDA repo's packages. Errors are shown.
    . /etc/os-release
    echo "deb https://developer.download.nvidia.com/devtools/repos/ubuntu${VERSION_ID/./}/$(dpkg --print-architecture) /" \
      | $SUDO tee /etc/apt/sources.list.d/nvidia-devtools.list >/dev/null
    $SUDO apt-get update -qq 2>&1 | grep -vi 'legacy trusted.gpg' | tail -5
    apt-cache search --names-only 'nsight-systems' | sort -V | tail -8
    for pkg in nsight-systems-cli \
        $(apt-cache search --names-only '^nsight-systems-20' | awk '{print $1}' | sort -V | tail -1) \
        $(apt-cache search --names-only '^cuda-nsight-systems' | awk '{print $1}' | sort -V | tail -1); do
      echo "trying $pkg"
      $SUDO DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends "$pkg" 2>&1 | tail -5
      NSYS=$(findNsys); [ -z "$NSYS" ] || break
    done
  fi
  echo "nsys: ${NSYS:-NOT AVAILABLE}"; [ -z "$NSYS" ] || "$NSYS" --version
  mkdir -p /tmp/prof
  for d in /opt/vela/cases/*/; do cp -r "$d" "${d%/}.prof"; done  # pristine copies for the profiled runs
fi

if [ -s /opt/vela/cases/cases.txt ]; then
  echo "== Timing cases"
  summary=""
  while read -r name solver; do
    [ -n "$name" ] || continue
    c=/opt/vela/cases/$name
    if [ ! -x "/opt/vela/build/$solver" ]; then
      echo "$name: /opt/vela/build/$solver not built, skipped"; continue
    fi
    echo "-- $name ($solver)"
    t0=$(date +%s.%N)
    timeout "${CASE_TIMEOUT:-600}" "/opt/vela/build/$solver" -case "$c" > "$c/log.$solver" 2>&1
    crc=$?
    t1=$(date +%s.%N)
    wall=$(awk "BEGIN{printf \"%.1f\", $t1-$t0}")
    iters=$(grep -cE '^Time = ' "$c/log.$solver")
    tail -n 25 "$c/log.$solver"
    echo "ExecutionTime/ClockTime (first 3 and last 3 iterations):"
    grep -E '^ExecutionTime' "$c/log.$solver" | sed -n '1,3p'
    echo "..."; grep -E '^ExecutionTime' "$c/log.$solver" | tail -3
    [ -d /tmp/prof ] && cp "$c/log.$solver" "/tmp/prof/$name.log.$solver"
    if [ -n "${NSYS:-}" ]; then
      echo "-- $name under nsys"
      ( cd "$c.prof" && timeout "${CASE_TIMEOUT:-600}" "$NSYS" profile --stats=false --trace=cuda,osrt \
          --force-overwrite=true -o "/tmp/prof/$name" "/opt/vela/build/$solver" -case "$c.prof" \
          > "/tmp/prof/$name.nsys-run.log" 2>&1 ) || echo "nsys profile run failed (see $name.nsys-run.log)"
      tail -n 5 "/tmp/prof/$name.nsys-run.log"
      if [ -f "/tmp/prof/$name.nsys-rep" ]; then
        for r in cuda_api_sum cuda_gpu_kern_sum cuda_gpu_mem_time_sum cuda_gpu_mem_size_sum; do
          "$NSYS" stats --force-export=true --report "$r" "/tmp/prof/$name.nsys-rep" > "/tmp/prof/$name.$r.txt" 2>&1
          echo "---- $name: $r"
          if [ "$r" = cuda_gpu_kern_sum ]; then head -n 32 "/tmp/prof/$name.$r.txt"; else cat "/tmp/prof/$name.$r.txt"; fi
        done
      fi
    fi
    if [ $crc -eq 124 ]; then status="TIMED OUT after ${CASE_TIMEOUT:-600}s"; rc=1
    elif [ $crc -ne 0 ]; then status="FAILED (exit $crc)"; rc=1
    else status="ok"; fi
    of=""
    if [ -s /opt/vela/cases/openfoam-times.txt ]; then
      read -r _ ofwall ofiters < <(grep "^$name " /opt/vela/cases/openfoam-times.txt) || true
      if [ -n "${ofwall:-}" ]; then
        of=$(awk -v w="$wall" -v n="$iters" -v ow="$ofwall" -v on="$ofiters" 'BEGIN{
          s = (n>0 && on>0) ? sprintf("%.1fx per iteration", (ow/on)/(w/n)) : "n/a";
          printf "| OpenFOAM 1 core %ss, %s it | speedup %.1fx total, %s", ow, on, ow/w, s}')
      fi
    fi
    summary+="$name  $solver  GPU ${wall}s, $iters it  $of  [$status]"$'\n'
  done < /opt/vela/cases/cases.txt
  echo "== Timing summary"
  printf '%s' "$summary"
fi
exit $rc
