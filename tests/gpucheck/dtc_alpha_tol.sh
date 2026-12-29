#!/bin/bash
# dtc_alpha_tol.sh <build dir> <work dir>: OpenFOAM 14 DTCHull on a 105k-cell mesh,
# 4000 LTS iterations, alpha.water tolerance ALPHA_TOL (default 1e-8); prints the
# final hull force. A one-off GPU check (colour-order sweeps), not a validation gate.
B=$1; W=$2; tol=${ALPHA_TOL:-1e-8}; here=$(cd "$(dirname "$0")" && pwd)
rm -rf "${W:?}"; mkdir -p "$W" && cd "$W" && tar xzf "$here/dtc105k.tar.gz" && cd dtc || exit 1
python3 - "$tol" <<'PY'
import sys
p = "system/fvSolution"; s = open(p).read()
s = s.replace("tolerance       1e-8;", "tolerance       %s;" % sys.argv[1], 1)
open(p, "w").write(s)
p = "system/controlDict"; s = open(p).read()
s = s.replace("writeInterval   1000;", "writeInterval   100000;")
open(p, "w").write(s)
PY
s=$(date +%s.%N)
"$B/vela" -case . > log.vela 2>&1; rc=$?
e=$(date +%s.%N)
f=postProcessing/forces/0/forces.dat
for it in 1000 2000 3000 4000; do
  grep -E "^$it[[:space:]]" "$f" | python3 -c "import sys,re;n=[float(x) for x in re.findall(r'[-+0-9.eE]+',sys.stdin.read())];print('ALPHA_TOL $tol it %d Fx %.4f Fz %.3f'%(n[0],n[1]+n[4],n[3]+n[6]))"
done | tail -2
grep -m1 'Solving for alpha' log.vela
echo "ALPHA_TOL $tol rc=$rc wall $(echo "$e - $s" | bc) s; $(grep -c 'Solving for alpha' log.vela) alpha solves, $(grep 'Solving for alpha' log.vela | awk -F'No Iterations ' '{s+=$2} END{print s}') sweeps"
exit $rc
