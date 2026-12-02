#!/usr/bin/env bash
# Print "id name created_at" for every live CI instance (name starts with velacfd-ci-).
set -euo pipefail
curl -fsS -H "Authorization: Bearer $PACKET_API_KEY" "${PACKET_API:-https://dash.packet.ai/api/v2}/instances" |
  jq -r '.. | objects | select((.name? // "") | startswith("velacfd-ci-"))
         | [.id, .name, (.created_at // .createdAt // "")] | @tsv'
