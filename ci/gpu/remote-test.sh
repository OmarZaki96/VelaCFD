#!/usr/bin/env bash
# Runs ON the GPU pod (packet.ai or RunPod, as root or with sudo). Nothing is compiled here: the build was done on
# a free GitHub runner, so paid GPU time is spent only on running tests.
# Expects /tmp/vela-build.tgz (copied in by the workflow).
# Env: CTEST_ARGS, TEST_TIMEOUT (s per test), CASE_TIMEOUT (s per timing case),
#      PROFILE=true to also run each case with VELA_PROFILE=1, 2 and 3 (logs in /tmp/prof).
set -uo pipefail
SUDO=""; [ "$(id -u)" -ne 0 ] && SUDO="sudo"

echo "== GPU"
timeout 120 nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv || exit 1

$SUDO mkdir -p /opt/vela && $SUDO chown "$(id -u)" /opt/vela
tar -xzf /tmp/vela-build.tgz -C /opt/vela || exit 1
# ctest, and a host C++ compiler for the coded conditions and fvOptions
# (plain CUDA images, e.g. RunPod's, have neither).
pkgs=""
command -v ctest >/dev/null || pkgs="$pkgs cmake"
command -v c++ >/dev/null || pkgs="$pkgs g++"
# A build with MPI (gate runs) needs Open MPI's runtime and mpirun.
ldd /opt/vela/build/vela 2>/dev/null | grep -q 'libmpi.*not found' && pkgs="$pkgs openmpi-bin"
# decomposePar's scotch method (a gate build links Scotch).
ldd /opt/vela/build/vela 2>/dev/null | grep -q 'scotch.*not found' && pkgs="$pkgs libscotch-dev"
# Gate scripts make blockMesh dictionaries with m4 (mixerVessel2D and others).
[ -z "${GATES:-}" ] || command -v m4 >/dev/null || pkgs="$pkgs m4"
if [ -n "$pkgs" ]; then
  echo "== Installing$pkgs"
  $SUDO apt-get update -qq && $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq $pkgs >/dev/null
fi

echo "== Tests"
cd /opt/vela/build
ctest --output-on-failure --timeout "${TEST_TIMEOUT:-900}" ${CTEST_ARGS:-}
rc=$?

# Solver timing cases, prepared on the build runner by prepare-cases.sh.
if [ "${PROFILE:-}" = true ] && [ -s /opt/vela/cases/cases.txt ]; then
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
    grep -E '^Timing \(wall clock\)' "$c/log.$solver" || true
    [ -d /tmp/prof ] && cp "$c/log.$solver" "/tmp/prof/$name.log.$solver"
    if [ "${PROFILE:-}" = true ]; then  # the solver's own profiler, on pristine copies
      # VELA_PROFILE=1: per-phase times and counts. VELA_PROFILE=2: every kernel, copy and
      # allocation waits for the device, ending in a "Kernel timing" table (slower run).
      # VELA_PROFILE=3: as 2, with GAMG V-cycles run without CUDA graphs (per-level kernels).
      # Nsight Systems is not used: it segfaults at start on packet.ai pods (2026-12-02).
      for lvl in 1 2 3; do
        echo "-- $name with VELA_PROFILE=$lvl"
        rm -rf "$c.vprof"; cp -r "$c.prof" "$c.vprof"
        lg="/tmp/prof/$name.vprof$lvl.log.$solver"
        VELA_PROFILE=$lvl timeout "${CASE_TIMEOUT:-600}" "/opt/vela/build/$solver" -case "$c.vprof" > "$lg" 2>&1 \
          || echo "VELA_PROFILE=$lvl run failed"
        grep -E '^Timing \(wall clock\)' "$lg" || true
        if [ $lvl -eq 1 ]; then sed -n '/^Profile/,/^End/p' "$lg"; else sed -n '/^Kernel timing/,$p' "$lg"; fi
      done
      # GAMG with single-precision V-cycles (mixedPrecision yes), against the run above.
      echo "-- $name with mixedPrecision yes, VELA_PROFILE=1"
      rm -rf "$c.vprof"; cp -r "$c.prof" "$c.vprof"
      sed -i 's/^\([[:space:]]*solver[[:space:]]\+GAMG;\)/\1 mixedPrecision yes;/' "$c.vprof/system/fvSolution"
      lg="/tmp/prof/$name.mixed.log.$solver"
      VELA_PROFILE=1 timeout "${CASE_TIMEOUT:-600}" "/opt/vela/build/$solver" -case "$c.vprof" > "$lg" 2>&1 \
        || echo "mixedPrecision run failed"
      grep -E '^Timing \(wall clock\)' "$lg" || true
      grep -E '^ +pressure solve' "$lg" || true
      for f in "/tmp/prof/$name.vprof1.log.$solver" "$lg"; do
        grep -E 'Solving for p' "$f" | sed 's/.*Iterations //' | awk -v f="${f##*/}" '{s+=$1} END {print f ": " s " p iterations"}'
      done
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

# PKG_MPI: install the released CUDA .deb of this tag and run a cavity with
# mpirun -np 2 against a serial run (multi-GPU / multi-rank smoke test).
# PKG_MPI="<tag> [cells per side]".
if [ -n "${PKG_MPI:-}" ]; then
  bash /opt/vela/src/ci/gpu/package-mpi-check.sh $PKG_MPI || rc=1
fi

# GATES: OpenFOAM validation gates (names from ci/openfoam-gates/gates.toml) run
# with this GPU build against their stored OpenFOAM reference fields, so no
# OpenFOAM install is needed on the pod. Each gate gets GATE_TIMEOUT seconds
# (840: below the workflow's 900 s stall guard).
if [ -n "${GATES:-}" ]; then
  # Pods run as root; Open MPI refuses that unless told (the CPU runners are
  # not root, so the gate scripts don't all pass --allow-run-as-root).
  if [ "$(id -u)" = 0 ]; then export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1; fi
  command -v python3 >/dev/null || { $SUDO apt-get update -qq; $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq python3 >/dev/null; }
  # OpenFOAM v1912 as the CPU gate shards have it (the tutorials, the
  # utilities, bashrc): many gates copy a tutorial or prepare their case with
  # OpenFOAM's tools. Its solver runs are replayed from the CPU shards'
  # result cache (/tmp/of-cache.tgz, packed by the workflow) when the case is
  # unchanged, and run here on the CPU otherwise.
  echo "== Installing OpenFOAM v1912 for the gates"
  # The CUDA image excludes /usr/share/doc from packages; the tutorials live there.
  if $SUDO apt-get update -qq && $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq --no-install-recommends \
       -o Dpkg::Options::=--path-include='/usr/share/doc/openfoam-examples/*' openfoam openfoam-examples > /tmp/of-install.log 2>&1; then
    # shellcheck disable=SC1091
    set +u; source /usr/share/openfoam/etc/bashrc > /dev/null 2>&1; set -u
    export VELA_OF_CACHE_SALT="openfoam-$(dpkg-query -W -f='${Version}' openfoam)"
    if [ -f /tmp/of-cache.tgz ]; then
      tar -xzf /tmp/of-cache.tgz -C /tmp
      export VELA_OF_CACHE_DIR=/tmp/of-cache VELA_OF_CACHE_MODE=use
      python3 /opt/vela/src/ci/openfoam-gates/of_cache.py install /tmp/of-shim && export PATH="/tmp/of-shim:$PATH"
    fi
    echo "OpenFOAM: $(command -v blockMesh), $VELA_OF_CACHE_SALT, cached results: $(find /tmp/of-cache -name '*.tar.gz' 2>/dev/null | wc -l)"
  else
    echo "::warning::OpenFOAM could not be installed; gates that need it will fail"; tail -5 /tmp/of-install.log
  fi
  mkdir -p /tmp/gates
  gsum=""
  # An entry may carry environment settings for that run: name@VAR=value,VAR2=value.
  # GATES=all: every gate, shortest estimate first, so a run cut short by
  # GATES_DEADLINE (seconds from here) has covered the most gates.
  if [ "$GATES" = all ]; then
    GATES=$(python3 - <<'PY'
import tomllib
g = tomllib.load(open("/opt/vela/src/ci/openfoam-gates/gates.toml", "rb"))["gate"]
print(" ".join(x["name"] for x in sorted(g, key=lambda x: (x.get("estimate", 0), x["name"]))))
PY
)
  fi
  gstart=$(date +%s)
  for ge in $GATES; do
    g=${ge%%@*}; genv=""; [ "$ge" != "$g" ] && genv=${ge#*@}
    if [ -n "${GATES_DEADLINE:-}" ] && [ $(($(date +%s) - gstart)) -ge "$GATES_DEADLINE" ]; then
      gsum+="$ge  SKIPPED (deadline)"$'\n'; continue
    fi
    sc=$(python3 - "$g" <<'PY'
import re, sys
s = open("/opt/vela/src/ci/openfoam-gates/gates.toml").read()
for b in s.split("[[gate]]")[1:]:
    n = re.search(r'name = "([^"]+)"', b)
    if n and n.group(1) == sys.argv[1]:
        print(re.search(r'script = "([^"]+)"', b).group(1))
PY
)
    if [ -z "$sc" ]; then gsum+="$ge  NOT FOUND"$'\n'; continue; fi
    echo "== Gate $ge ($sc)"
    t0=$(date +%s)
    # shellcheck disable=SC2086 # genv is VAR=value words
    env ${genv//,/ } timeout "${GATE_TIMEOUT:-840}" bash "/opt/vela/src/$sc" /opt/vela/build "/tmp/gates/$g" > "/tmp/gates/$g.log" 2>&1
    grc=$?
    t1=$(date +%s)
    if [ $grc = 0 ]; then tail -n 12 "/tmp/gates/$g.log"; else
      # The failing lines of the whole log first: the tail can miss them.
      echo "-- failing lines:"; grep -nE -B2 'FAIL|DIFFER|differs|failed|rror' "/tmp/gates/$g.log" | grep -v 'must-fail\|must FAIL\|detected' | head -150 || true
      tail -n 400 "/tmp/gates/$g.log"
      # GATE_LOGS=<n>: also the first n lines of each solver log of a failing
      # gate (log.run / log.vela*), to compare with a CPU run.
      if [ "${GATE_LOGS:-0}" -gt 0 ]; then
        find "/tmp/gates/$g" \( -name log.run -o -name 'log.vela*' \) -not -path '*control*' | sort | head -6 |
          while read -r f; do echo "---- $f"; head -n "$GATE_LOGS" "$f"; done
      fi
    fi
    # VELA_PROFILE=1 entries (retest only): the profile block of every VelaCFD log.
    case $genv in *VELA_PROFILE=1*)
      find "/tmp/gates/$g" -name 'log.vela' -not -path '*control*' | sort | head -4 |
        while read -r f; do echo "---- profile $f"; sed -n '/Profile (VELA_PROFILE/,$p' "$f" | head -60; done ;;
    esac
    case $grc in 0) st=PASS ;; 124) st="TIMEOUT" ;; *) st="FAIL (rc $grc)" ;; esac
    gsum+="$ge  $st  $((t1 - t0)) s"$'\n'
    echo "GATE RESULT $ge  $st  $((t1 - t0)) s"
    rm -rf "/tmp/gates/$g"
  done
  echo "== Gate summary (GPU build vs stored OpenFOAM references)"
  printf '%s' "$gsum"
  [ -z "${VELA_OF_CACHE_DIR:-}" ] || python3 /opt/vela/src/ci/openfoam-gates/of_cache.py stats "$VELA_OF_CACHE_DIR"
fi
exit $rc
