#!/usr/bin/env bash
# Runs ON the packet.ai GPU pod. Nothing is compiled here: the build was done on
# a free GitHub runner, so paid GPU time is spent only on running tests.
# Expects /tmp/vela-build.tgz (copied in by the workflow). Env: CTEST_ARGS, TEST_TIMEOUT.
set -euo pipefail
SUDO=""; [ "$(id -u)" -ne 0 ] && SUDO="sudo"

echo "== GPU"
timeout 120 nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv

$SUDO mkdir -p /opt/vela && $SUDO chown "$(id -u)" /opt/vela
tar -xzf /tmp/vela-build.tgz -C /opt/vela
if ! command -v ctest >/dev/null; then
  echo "== Installing ctest"
  $SUDO apt-get update -qq && $SUDO DEBIAN_FRONTEND=noninteractive apt-get install -y -qq cmake >/dev/null
fi

echo "== Tests"
cd /opt/vela/build
ctest --output-on-failure --timeout "${TEST_TIMEOUT:-900}" ${CTEST_ARGS:-}
