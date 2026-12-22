#!/usr/bin/env bash
# mesh.sh <vela> "<cases>": geometry, cases and meshes for the GPU run -> cases.tzst
set -euo pipefail
V=$1; cd "$(dirname "$0")"; mkdir -p geo cases; (cd geo; PYTHONPATH=.. python3 ../jet.py >/dev/null & PYTHONPATH=.. python3 ../car.py >/dev/null; wait)
PYTHONPATH=. python3 - "$2" <<'P'
import os,sys,struct,numpy as np,gen
def ascii_stl(src,dst):
    b=open(src,'rb').read(); n=struct.unpack('<I',b[80:84])[0]; a=np.frombuffer(b[84:],np.dtype([('v','<f4',12),('a','<u2')]),n)['v'].reshape(n,4,3); m=os.path.basename(dst)[:-4]
    with open(dst,'w') as o: o.write(f'solid {m}\n'+''.join('facet normal %g %g %g\nouter loop\nvertex %.7g %.7g %.7g\nvertex %.7g %.7g %.7g\nvertex %.7g %.7g %.7g\nendloop\nendfacet\n'%tuple(t.ravel()) for t in a)+f'endsolid {m}\n')
import pyvista as pv; pv.read('geo/jetR.vtp').save('geo/jetR.stl')
os.chdir('cases')
for c in sys.argv[1].split(): gen.GPU[c]()
for c,f in (('jet',{'jetR':'jet'}),('car',{k:k for k in ('carbody','wheel0','wheel1','wheel2','wheel3')})):
    if os.path.isdir(c):
        os.makedirs(c+'/constant/triSurface',exist_ok=True)
        for s,d in f.items(): ascii_stl(f'../geo/{s}.stl',f'{c}/constant/triSurface/{d}.stl')
P
cd cases; export OMP_NUM_THREADS=2
for c in $2; do ( cd $c; $V blockMesh > log.blockMesh 2>&1
  [ ! -f system/topoSetDict ] || { $V topoSet > log.topoSet 2>&1; $V subsetMesh c0 -patch walls -overwrite > log.subsetMesh 2>&1; }
  [ ! -f system/setFieldsDict ] || $V setFields > log.setFields 2>&1
  [ ! -f system/snappyHexMeshDict ] || $V snappyHexMesh -overwrite > log.snappy 2>&1; echo "$c $(grep -h 'cells:' log.snappy 2>/dev/null | tail -n1) $(grep nCells log.blockMesh)" ) & done; wait
cd ..; tar --zstd -cf ../cases.tzst cases; ls -la ../cases.tzst
