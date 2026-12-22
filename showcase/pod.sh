#!/usr/bin/env bash
# Runs on the GPU pod: every case in turn, inside a fixed time budget (BUDGET seconds).
set -uo pipefail
end=$(( $(date +%s) + ${BUDGET:-1300} )); cd /tmp/show; nvidia-smi --query-gpu=name,driver_version --format=csv,noheader
export DEBIAN_FRONTEND=noninteractive; apt-get update -qq >/dev/null; apt-get install -y -qq --no-install-recommends python3-numpy zstd zlib1g >/dev/null 2>&1
tar -xzf /tmp/vela-build.tgz build/vela; tar --zstd -xf /tmp/cases.tzst; rm /tmp/cases.tzst; export VELA_SOLVER_SELECTION=auto
for c in $ORDER; do
  left=$(( end - $(date +%s) )); [ $left -lt 45 ] && { echo "== $c skipped, budget used"; continue; }
  t0=$(date +%s); cd /tmp/show/cases/$c
  [ -z "$(grep -s potentialFlow system/fvSolution)" ] || /tmp/show/build/vela -solver potentialFoam -writephi > log.potential 2>&1
  timeout $left stdbuf -oL /tmp/show/build/vela > log.vela 2>&1 & pid=$!
  python3 /tmp/show/showcase/pack.py /tmp/show/cases/$c $pid & pk=$!
  ( while kill -0 $pid 2>/dev/null; do sleep 20; echo "$c $(grep '^Time =' log.vela | tail -n1) steps $(grep -c '^Time =' log.vela) wall $(( $(date +%s)-t0 ))s"; done ) & w=$!
  wait $pid; rc=$?; wait $pk; kill $w 2>/dev/null
  echo "== $c exit $rc: $(grep -c '^Time =' log.vela) steps, $(( $(date +%s)-t0 )) s wall, $(ls frames | wc -l) frames"; grep -E "FATAL|unsupported|ignored\]" log.vela | head -5; [ $rc = 0 ] || tail -n 8 log.vela
  cd ..; tar -cf /tmp/out-$c.tar $c/frames $c/log.*; touch /tmp/$c.done; rm -rf $c/frames
done
