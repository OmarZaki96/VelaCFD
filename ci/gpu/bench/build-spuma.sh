#!/usr/bin/env bash
# Builds SPUMA (CINECA's GPU port of OpenFOAM, GPL-3.0) for the benchmark,
# unmodified, inside the NVIDIA HPC SDK container. It is only built and run:
# none of it goes into VelaCFD.
#
# Usage (in nvcr.io/nvidia/nvhpc:*-devel-*): build-spuma.sh <src-dir> <out.tgz> [minutes]
# The build is resumable: when [minutes] (default 320) run out, the partial
# build stays in <src-dir> (the caller caches it) and the script exits 75; run
# it again on the same directory to continue. On success <out.tgz> holds the
# install (etc, bin, platforms) plus the NVHPC runtime libraries the
# binaries link, and BUILD_INFO.
# Env: SPUMA_REPO, SPUMA_REF (branch, tag or commit), NVARCH (default 80, A100),
# SPUMA_TP (nvc++ -tp CPU target, default haswell).
set -eo pipefail
SRC=${1:?usage: build-spuma.sh <src-dir> <out.tgz> [minutes]}
OUT=${2:?usage: build-spuma.sh <src-dir> <out.tgz> [minutes]}
MINUTES=${3:-320}
SPUMA_REPO=${SPUMA_REPO:-https://gitlab.hpc.cineca.it/exafoam/spuma.git}
export NVARCH=${NVARCH:-80}

export DEBIAN_FRONTEND=noninteractive
apt-get update -qq
apt-get install -y -qq --no-install-recommends git ca-certificates flex libfl-dev bison make cmake m4 \
  zlib1g-dev libfftw3-dev libscotch-dev libptscotch-dev libboost-system-dev libreadline-dev >/dev/null

if [ ! -f "$SRC/etc/bashrc" ]; then
  git clone -q "$SPUMA_REPO" "$SRC" ||
    { echo "clone of $SPUMA_REPO failed, trying the GitHub copy"; git clone -q https://github.com/issus/spuma.git "$SRC"; }
  [ -z "${SPUMA_REF:-}" ] || git -C "$SRC" checkout -q "$SPUMA_REF"
fi
echo "SPUMA $(git -C "$SRC" rev-parse HEAD) from $(git -C "$SRC" remote get-url origin)"

# As the SPUMA README says: the NVIDIA compilers, CUDA on, no FPE traps.
sed -i -E 's/^(export WM_COMPILER=).*/\1Nvidia/; s/^(export FOAM_SIGFPE=).*/\1false/' "$SRC/etc/bashrc"
grep -q '^export FOAM_SIGFPE=' "$SRC/etc/bashrc" || echo 'export FOAM_SIGFPE=false' >> "$SRC/etc/bashrc"
# nvc++ compiles for the build machine's CPU unless told otherwise (run 11
# was built on an Intel Granite Rapids runner, "-tp graniterapids", and every
# SPUMA run on the AMD Zen 3 pod died with SIGILL). Target Haswell (AVX2),
# which every runner and GPU-pod CPU supports.
for rules in "$SRC"/wmake/rules/linux64Nvidia/c "$SRC"/wmake/rules/linux64Nvidia/c++; do
  if [ -f "$rules" ]; then sed -i -E "s/^(c(\+\+)?ARCH[[:space:]]*:?=[[:space:]]*-m64)[[:space:]]*\$/\1 -tp=${SPUMA_TP:-haswell}/" "$rules"; fi
done
grep -hE '^c(\+\+)?ARCH' "$SRC"/wmake/rules/linux64Nvidia/c "$SRC"/wmake/rules/linux64Nvidia/c++ || true
export have_cuda=true
set +eu
# shellcheck disable=SC1091
source "$SRC/etc/bashrc"
set -e
echo "WM_COMPILER=$WM_COMPILER WM_PROJECT_VERSION=$WM_PROJECT_VERSION NVARCH=$NVARCH cores=$(nproc)"

rc=0
(cd "$SRC" && timeout "${MINUTES}m" ./Allwmake -j "$(nproc)" -s -q) > "$SRC/log.Allwmake" 2>&1 || rc=$?
tail -n 20 "$SRC/log.Allwmake"
if [ $rc -eq 124 ]; then echo "time budget used up; run again to continue"; exit 75; fi
# simpleFoam and pimpleFoam are required; SPUMA does not port every solver
# (no interFoam as of 1ff2d45), so the others are optional: run.sh reports
# their cases as "not available" for spuma.
for app in simpleFoam pimpleFoam; do
  command -v $app >/dev/null || { echo "$app was not built"; exit 1; }
done
apps="simpleFoam pimpleFoam decomposePar"
for app in interFoam rhoSimpleFoam; do
  if command -v $app >/dev/null; then apps="$apps $app"; else echo "WARNING: $app was not built (optional)"; fi
done

# Bundle: the install, and every non-system library the solvers link.
pkg=$(mktemp -d)
mkdir -p "$pkg/spuma" "$pkg/spuma/nvlib"
cp -a "$SRC/etc" "$SRC/bin" "$pkg/spuma/"
mkdir -p "$pkg/spuma/platforms/$WM_OPTIONS"
cp -a "$SRC/platforms/$WM_OPTIONS/bin" "$SRC/platforms/$WM_OPTIONS/lib" "$pkg/spuma/platforms/$WM_OPTIONS/"
for app in $apps; do ldd "$(command -v $app)"; done |
  awk '/=> \//{print $3}' | sort -u | grep -E '/opt/nvidia|/hpc_sdk|/cuda' | xargs -r -I{} cp -L {} "$pkg/spuma/nvlib/"
{ echo "SPUMA $(git -C "$SRC" rev-parse HEAD) ($WM_PROJECT_VERSION, $WM_OPTIONS, NVARCH $NVARCH)";
  nvc++ --version | head -2; ls "$pkg/spuma/nvlib"; } | tee "$pkg/spuma/BUILD_INFO"
tar -C "$pkg" -czf "$OUT" spuma
ls -la "$OUT"
