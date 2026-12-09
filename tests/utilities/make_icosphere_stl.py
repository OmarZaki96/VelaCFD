#!/usr/bin/env python3
"""Write an icosphere STL (generated test geometry for the snappyHexMesh gate).

Usage: make_icosphere_stl.py <subdivisions> cx cy cz r [two]
With a sixth argument the triangles are split into solids top/bottom by z."""
import math, sys
# icosphere, subdivided n times, centre c, radius r; two solids split by z>cz
def ico(n):
    t=(1+5**0.5)/2
    v=[(-1,t,0),(1,t,0),(-1,-t,0),(1,-t,0),(0,-1,t),(0,1,t),(0,-1,-t),(0,1,-t),(t,0,-1),(t,0,1),(-t,0,-1),(-t,0,1)]
    v=[tuple(x/math.sqrt(sum(y*y for y in p)) for x in p) for p in v]
    f=[(0,11,5),(0,5,1),(0,1,7),(0,7,10),(0,10,11),(1,5,9),(5,11,4),(11,10,2),(10,7,6),(7,1,8),(3,9,4),(3,4,2),(3,2,6),(3,6,8),(3,8,9),(4,9,5),(2,4,11),(6,2,10),(8,6,7),(9,8,1)]
    for _ in range(n):
        cache={}; nf=[]
        def mid(a,b):
            k=(min(a,b),max(a,b))
            if k not in cache:
                p=[(v[a][i]+v[b][i])/2 for i in range(3)]; m=math.sqrt(sum(x*x for x in p))
                v.append(tuple(x/m for x in p)); cache[k]=len(v)-1
            return cache[k]
        for a,b,c in f:
            ab,bc,ca=mid(a,b),mid(b,c),mid(c,a)
            nf+= [(a,ab,ca),(b,bc,ab),(c,ca,bc),(ab,bc,ca)]
        f=nf
    return v,f
n=int(sys.argv[1]); cx,cy,cz,r=map(float,sys.argv[2:6]); two=len(sys.argv)>6
v,f=ico(n)
P=[(cx+r*a,cy+r*b,cz+r*c) for a,b,c in v]
def tri(fc):
    a,b,c=[P[i] for i in fc]
    return a,b,c
groups={'top':[],'bottom':[]} if two else {'ball':[]}
for fc in f:
    a,b,c=tri(fc)
    if two: groups['top' if (a[2]+b[2]+c[2])/3>cz else 'bottom'].append((a,b,c))
    else: groups['ball'].append((a,b,c))
for name,ts in groups.items():
    print("solid",name)
    for a,b,c in ts:
        print(" facet normal 0 0 0\n  outer loop")
        for p in (a,b,c): print("   vertex %.9g %.9g %.9g"%p)
        print("  endloop\n endfacet")
    print("endsolid",name)
