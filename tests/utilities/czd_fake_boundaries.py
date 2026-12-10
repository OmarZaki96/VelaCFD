#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Boundary files for createZeroDirectory checks on a multi-region case.

    czd_fake_boundaries.py <case>

createZeroDirectory reads only the boundary files, so the regions of
constant/regionProperties get one: a patch per literal name in the
region's caseProperties `patches` lists, two <region>_to_<other> mapped
walls and a zero-face patch (dropped by the tool).
"""
import os
import re
import sys

case = sys.argv[1]
rp = open(os.path.join(case, "constant/regionProperties")).read()
regions = re.findall(r"(fluid|solid)\s*\(([^)]*)\)", rp)
names = [n for _, ns in regions for n in ns.split()]
for t, ns in regions:
    for r in ns.split():
        props = open(os.path.join(case, "system", r, "caseProperties")).read()
        lit = []
        for lst in re.findall(r"patches\s*\(([^)]*)\)", props):
            for w in lst.split():
                if not w.startswith('"') and w not in lit:
                    lit.append(w)
        others = [o for o in names if o != r][:2]
        pats = [(n, "patch", "") for n in lit] + [
            (f"{r}_to_{o}", "mappedWall", f"        inGroups        1(wall);\n        sampleMode      nearestPatchFace;\n        sampleRegion    {o};\n        samplePatch     {o}_to_{r};\n") for o in others]
        pats.append(("unused", "patch", ""))
        out = ['FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       polyBoundaryMesh;\n    location    "constant/%s/polyMesh";\n    object      boundary;\n}\n\n%d\n(\n' % (r, len(pats))]
        start = 100
        for k, (n, ty, extra) in enumerate(pats):
            nf = 0 if n == "unused" else 10 + k
            out.append(f"    {n}\n    {{\n        type            {ty};\n{extra}        nFaces          {nf};\n        startFace       {start};\n    }}\n")
            start += nf
        out.append(")\n")
        d = os.path.join(case, "constant", r, "polyMesh")
        os.makedirs(d, exist_ok=True)
        open(os.path.join(d, "boundary"), "w").write("".join(out))
