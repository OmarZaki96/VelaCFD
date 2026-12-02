#!/usr/bin/env bash
# Runs ON the packet.ai GPU machine. It does NOT compile anything: the build was
# done on a free GitHub runner, so paid GPU time is spent only on running tests.
# Inputs (env): ARTIFACT_URL, GH_TOKEN (short-lived, read-only), CTEST_ARGS,
#               TEST_TIMEOUT (seconds per test, default 900).
set -euo pipefail
: "${ARTIFACT_URL:?}" "${GH_TOKEN:?}"
SUDO=""; [ "$(id -u)" -ne 0 ] && SUDO="sudo"

echo "== GPU"
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv || {
  echo "nvidia-smi missing: no GPU driver on this image"; exit 1; }

echo "== Fetch build"
curl -fsSL -H "Authorization: Bearer $GH_TOKEN" -o /tmp/build.zip "$ARTIFACT_URL"
$SUDO rm -rf /opt/vela && $SUDO mkdir -p /opt/vela && $SUDO chown "$(id -u)" /opt/vela
python3 -m zipfile -e /tmp/build.zip /tmp/build-unzip
tar -xzf /tmp/build-unzip/vela-build.tgz -C /opt/vela
CTEST=/opt/vela/tools/ctest
"$CTEST" --version >/dev/null 2>&1 || { $SUDO apt-get update -qq && $SUDO apt-get install -y -qq cmake; CTEST=ctest; }

echo "== Tests"
cd /opt/vela/build
"$CTEST" --output-on-failure --timeout "${TEST_TIMEOUT:-900}" ${CTEST_ARGS:-}
