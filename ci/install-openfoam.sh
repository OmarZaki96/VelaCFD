#!/usr/bin/env bash
# Installs OpenFOAM v1912 and the build dependencies of the gate jobs.
#
# Packages are kept in $APT_ARCHIVES (restored from the Actions cache), so a
# job usually downloads only the package index. A mirror that stalls is
# retried with a fresh connection instead of holding the job until timeout.
set -euo pipefail
arch="${APT_ARCHIVES:-$HOME/apt-archives}"
mkdir -p "$arch/partial"
opts=(-o Acquire::Retries=3 -o Acquire::http::Timeout=30 -o Acquire::https::Timeout=30
      -o Dir::Cache::archives="$arch" -o APT::Keep-Downloaded-Packages=true)
pkgs=(openfoam openfoam-examples zlib1g-dev libopenmpi-dev openmpi-bin libscotch-dev)
for attempt in 1 2 3; do
  if timeout 300 sudo apt-get "${opts[@]}" update &&
     timeout 420 sudo apt-get "${opts[@]}" install -y "${pkgs[@]}"; then
    sudo chmod -R a+rX "$arch"
    exit 0
  fi
  echo "::warning::apt attempt $attempt failed or stalled; retrying"
done
echo "::error::could not install OpenFOAM after 3 attempts"
exit 1
