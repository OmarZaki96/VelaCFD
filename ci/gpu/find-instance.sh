#!/usr/bin/env bash
# Print the id of the packet.ai instance with the given name (empty if none).
# Uses the REST API so we don't depend on the CLI's human-readable output.
set -euo pipefail
name="$1"
curl -fsS -H "Authorization: Bearer $PACKET_API_KEY" "${PACKET_API:-https://dash.packet.ai/api/v2}/instances" |
  jq -r --arg n "$name" '[.. | objects | select(.name? == $n) | .id] | first // empty'
