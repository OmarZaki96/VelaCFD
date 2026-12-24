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
# Partly downloaded packages stay in $arch, so each attempt carries on where
# the last stopped. From the second attempt the main Ubuntu archive is used,
# because the runner's default (Azure) mirror is sometimes slow for hours.
for attempt in 1 2 3 4; do
  if [ "$attempt" -ge 2 ]; then
    sudo sed -i -E 's#https?://[a-z.]*azure\.archive\.ubuntu\.com/ubuntu/?#http://archive.ubuntu.com/ubuntu/#g' \
      /etc/apt/sources.list.d/*.sources /etc/apt/sources.list 2>/dev/null || true
  fi
  if timeout 300 sudo apt-get "${opts[@]}" update &&
     timeout 480 sudo apt-get "${opts[@]}" install -y "${pkgs[@]}"; then
    sudo chmod -R a+rX "$arch"
    exit 0
  fi
  echo "::warning::apt attempt $attempt failed or stalled; retrying"
done
echo "::error::could not install OpenFOAM after 4 attempts"
exit 1
