#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic ASCII STL for the snappyHexMesh2412 gate: a symmetric
four-digit aerofoil section (12% thickness formula, chord 0.9) extruded
from z = -0.2 to 0.2; with "regions", the upper and lower sides as the
solids (surface regions) "upper" and "lower".
Usage: make_snappy2412_foil.py <file.stl> [regions]"""
import math
import sys

c=0.9; n=60; x0=-0.45
xs=[c*(1-math.cos(math.pi*i/n))/2 for i in range(n+1)]
def yt(x):
    t=x/c; return 5*0.12*c*(0.2969*math.sqrt(t)-0.1260*t-0.3516*t*t+0.2843*t**3-0.1036*t**4)
up=[(x0+x,yt(x)) for x in xs]; lo=[(x0+x,-yt(x)) for x in xs[::-1]][1:-1]
ring=up+lo
z0,z1=-0.2,0.2
regions=len(sys.argv)>2 and sys.argv[2]=="regions"
out=[]
def tri(a,b,cc):
    ux,uy,uz=[b[i]-a[i] for i in range(3)]; vx,vy,vz=[cc[i]-a[i] for i in range(3)]
    nx,ny,nz=uy*vz-uz*vy,uz*vx-ux*vz,ux*vy-uy*vx; m=math.sqrt(nx*nx+ny*ny+nz*nz) or 1
    out.append(" facet normal %.9g %.9g %.9g\n  outer loop"%(nx/m,ny/m,nz/m))
    for p in (a,b,cc): out.append("   vertex %.9g %.9g %.9g"%p)
    out.append("  endloop\n endfacet")
parts=[("upper",range(0,n)),("lower",range(n,len(ring)))] if regions else [("foil",range(len(ring)))]
for name,segs in parts:
    out.append("solid "+name)
    for i in segs:
        p=ring[i]; q=ring[(i+1)%len(ring)]
        a=(p[0],p[1],z0); b=(q[0],q[1],z0); cc=(q[0],q[1],z1); d=(p[0],p[1],z1)
        tri(a,cc,b); tri(a,d,cc)
    out.append("endsolid "+name)
open(sys.argv[1],'w').write("\n".join(out)+"\n")
