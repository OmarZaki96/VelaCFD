#!/usr/bin/env bash
# Compiler launcher for the GPU build: logs how long each translation unit
# takes, so a pathologically slow file shows by name in the job log.
src=""
for a in "$@"; do case "$a" in *.cpp|*.cu) src="$a" ;; esac; done
t0=$(date +%s)
"$@"
rc=$?
echo "[tu-time] $(( $(date +%s) - t0 ))s ${src##*/src/}"
exit $rc
