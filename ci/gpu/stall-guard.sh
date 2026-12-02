#!/usr/bin/env bash
# Usage: stall-guard.sh <idle-seconds> <command...>
# Runs the command and kills it (exit 124) if it prints nothing for <idle-seconds>.
# Used around the remote GPU run so a hung solver can't keep a paid machine busy.
set -uo pipefail
idle="$1"; shift
stamp=$(mktemp); flag=$(mktemp -u); fifo=$(mktemp -u); mkfifo "$fifo"
setsid "$@" > "$fifo" 2>&1 &
cmd=$!
( while kill -0 "$cmd" 2>/dev/null; do
    sleep 15
    if [ $(( $(date +%s) - $(stat -c %Y "$stamp") )) -gt "$idle" ]; then
      echo "::error::No output for ${idle}s; treating the run as stalled and stopping it."
      touch "$flag"; kill -TERM -- "-$cmd" 2>/dev/null; sleep 5; kill -KILL -- "-$cmd" 2>/dev/null
      exit 0
    fi
  done ) &
guard=$!
while IFS= read -r line; do printf '%s\n' "$line"; touch "$stamp"; done < "$fifo"
wait "$cmd"; rc=$?
kill "$guard" 2>/dev/null; rm -f "$fifo" "$stamp"
[ -e "$flag" ] && { rm -f "$flag"; exit 124; }
exit "$rc"
