#!/usr/bin/env bash
# Installs a released CUDA .deb on the GPU pod and runs a small lid-driven
# cavity serial and decomposed (mpirun -np 2, both ranks on the pod's GPUs),
# then compares the reconstructed fields with the serial ones.
# Peak memory on each GPU is sampled with nvidia-smi during both runs.
#   bash package-mpi-check.sh <tag> [cells per side]      e.g. v0.9.0 1000
set -u
tag=$1; v=${tag#v}; N=${2:-64}
dt=$(awk -v n="$N" 'BEGIN{printf "%.6g", 0.064/n}')   # Courant number 0.64 with the 1 m/s lid
tol=1e-12; lim=1e-8; steps=100; psolver="PCG; preconditioner DIC"
# Large meshes: GAMG for p (what such cases use) and fewer steps.
[ "$N" -gt 200 ] && { tol=1e-9; lim=1e-5; steps=20; psolver="GAMG; smoother GaussSeidel"; }
SUDO=""; [ "$(id -u)" = 0 ] || SUDO=sudo
need=""
for p in curl:curl mpirun:openmpi-bin python3:python3; do command -v "${p%%:*}" >/dev/null || need="$need ${p#*:}"; done
[ -z "$need" ] || { $SUDO apt-get update -qq; $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq $need >/dev/null; }
d=/tmp/pkgmpi; rm -rf /tmp/pkgmpi; mkdir -p $d; cd $d || exit 1
deb=velacfd-$v-linux-x86_64-cuda.deb
base=https://github.com/OmarZaki96/VelaCFD/releases/download/$tag
curl -fsSL -O "$base/$deb" && curl -fsSL -O "$base/SHA256SUMS-cuda" || { echo "PKGMPI: download failed"; exit 1; }
grep " $deb\$" SHA256SUMS-cuda | sha256sum -c - || { echo "PKGMPI: checksum failed"; exit 1; }
$SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y -qq "./$deb" >/dev/null || { echo "PKGMPI: apt install failed"; exit 1; }
echo "PKGMPI: installed $(dpkg-query -W -f '${Package} ${Version}' velacfd-cuda), libmpi: $(ldd /usr/bin/vela | grep -o 'libmpi[^ ]*' | head -1)"
nvidia-smi -L

hdr() { printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"; }
c=$d/serial; mkdir -p $c/system $c/constant $c/0
{ hdr dictionary blockMeshDict; cat <<D
convertToMeters 0.1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) ($N $N 1) simpleGrading (1 1 1));
boundary
(
    lid { type wall; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
D
} > $c/system/blockMeshDict
{ hdr dictionary controlDict; cat <<D
application icoFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $(awk -v d="$dt" -v n="$steps" 'BEGIN{printf "%.6g", n*d}'); deltaT $dt;
writeControl timeStep; writeInterval $steps; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
D
} > $c/system/controlDict
{ hdr dictionary fvSchemes; cat <<'D'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
D
} > $c/system/fvSchemes
{ hdr dictionary fvSolution; cat <<D
solvers
{
    p { solver $psolver; tolerance $tol; relTol 0; }
    pFinal { \$p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance $tol; relTol 0; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
D
} > $c/system/fvSolution
{ hdr dictionary decomposeParDict; echo "numberOfSubdomains 2; method simple; coeffs { n (2 1 1); }"; } > $c/system/decomposeParDict
{ hdr dictionary transportProperties; echo "nu 0.01;"; } > $c/constant/transportProperties
{ hdr volVectorField U; cat <<'D'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { lid { type fixedValue; value uniform (1 0 0); } walls { type noSlip; } frontAndBack { type empty; } }
D
} > $c/0/U
{ hdr volScalarField p; cat <<'D'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField { lid { type zeroGradient; } walls { type zeroGradient; } frontAndBack { type empty; } }
D
} > $c/0/p
(cd $c && vela blockMesh > log.blockMesh 2>&1) || { echo "PKGMPI: blockMesh failed"; tail $c/log.blockMesh; exit 1; }
cp -r $c $d/par
# Peak used memory per GPU (MiB) while the command runs.
peakmem() {  # label command...
  local label=$1; shift
  nvidia-smi --query-gpu=index,memory.used --format=csv,noheader,nounits -lms 200 > $d/mem.$label 2>/dev/null &
  local mon=$!
  # A line a minute, so the workflow's no-output guard does not stop long runs.
  (while sleep 60; do echo "PKGMPI: $label running, $(grep -c '^Time =' $d/*/log.vela 2>/dev/null | tr '\n' ' ')"; done) &
  local beat=$!
  "$@"; local r=$?
  kill $mon $beat 2>/dev/null; wait $mon $beat 2>/dev/null
  awk -F', *' -v l="$label" '{ if ($2 > m[$1]) m[$1] = $2 } END { for (g in m) printf "PKGMPI: %s peak memory GPU %s: %d MiB\n", l, g, m[g] }' $d/mem.$label | sort
  return $r
}
echo "PKGMPI: cavity ${N}x${N} = $((N * N)) cells, deltaT $dt, $steps steps, p $psolver"
nvidia-smi --query-gpu=index,memory.used --format=csv,noheader | sed 's/^/PKGMPI: idle memory GPU /'
peakmem serial bash -c "cd $c && vela > log.vela 2>&1" || { echo "PKGMPI: serial run failed"; tail -20 $c/log.vela; exit 1; }
echo "PKGMPI: serial run OK"; grep -m3 -iE "device|gpu|backend|Timing" $c/log.vela
p=$d/par
(cd $p && vela decomposePar > log.decomposePar 2>&1) || { echo "PKGMPI: decomposePar failed"; tail $p/log.decomposePar; exit 1; }
MPIRUN="mpirun -np 2 --oversubscribe"; [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
peakmem parallel bash -c "cd $p && $MPIRUN vela -parallel > log.vela 2>&1 < /dev/null"; prc=$?
echo "PKGMPI: mpirun -np 2 vela -parallel rc=$prc"
grep -iE "rank|device|gpu|parallel|nProcs|processor|Timing" $p/log.vela | head -12
tail -5 $p/log.vela
[ $prc = 0 ] || exit 1
(cd $p && vela reconstructPar -latestTime > log.reconstructPar 2>&1) || { echo "PKGMPI: reconstructPar failed"; tail $p/log.reconstructPar; exit 1; }
last=$(cd $c && ls -d [0-9]* | sort -g | tail -1)
python3 - $c/$last $p/$last $lim <<'PY'
import re, sys
def vals(path):
    t = open(path).read()
    m = re.search(r'internalField\s+nonuniform\s+List<\w+>\s*\n?(\d+)\s*\(', t)
    body = t[m.end():t.index('boundaryField')]
    return [float(x) for x in re.findall(r'[-+0-9.eE]+', body)]
worst = 0.0
for f in ("U", "p"):
    a, b = vals(f"{sys.argv[1]}/{f}"), vals(f"{sys.argv[2]}/{f}")
    assert len(a) == len(b), f
    s = max(abs(x) for x in a) or 1.0
    d = max(abs(x - y) for x, y in zip(a, b)) / s
    worst = max(worst, d)
    print(f"PKGMPI: {f} decomposed vs serial max rel diff {d:.3e} ({len(a)} values)")
print("PKGMPI: RESULT", "MATCH" if worst < float(sys.argv[3]) else "DIFFERS", f"(limit {sys.argv[3]})")
PY
