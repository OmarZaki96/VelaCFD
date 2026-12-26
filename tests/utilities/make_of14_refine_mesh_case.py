#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""The case of of14_refine_mesh_validation.sh: an OpenFOAM 14 case with a
region `solid` meshed by blockMesh with `units [mm]` and refined by
refineMesh -region solid with hexRef8 and three zones (a box, then a
hemisphere and a smaller hemisphere inside it, so that the later zones
refine cells of level 1 and 2). Usage: make_of14_refine_mesh_case.py <dir>
[flip] (flip: the hemispheres' axis reversed, the must-fail control)."""
import os
import sys

d = sys.argv[1]
flip = len(sys.argv) > 2
B = '''/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  14
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
'''


def w(p, obj, body, loc):
    path = os.path.join(d, p)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(B + 'FoamFile\n{\n    format      ascii;\n    class       dictionary;\n    location    "%s";\n'
                '    object      %s;\n}\n\n' % (loc, obj) + body)


w('system/controlDict', 'controlDict', 'application foamRun;\nsolver solid;\nstartFrom startTime;\nstartTime 0;\n'
  'stopAt endTime;\nendTime 1;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\nwriteFormat binary;\n'
  'writePrecision 8;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\n', 'system')
w('system/solid/blockMeshDict', 'blockMeshDict', '''units [mm];
vertices ((-2 -2 -2) (2 -2 -2) (2 2 -2) (-2 2 -2) (-2 -2 2) (2 -2 2) (2 2 2) (-2 2 2));
blocks (hex (0 1 2 3 4 5 6 7) (8 8 8) simpleGrading (1 1 1));
boundary (
 walls {type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7));}
);
''', 'system/solid')
ax = '(0 0 -1)' if flip else '(0 0 1)'
w('system/solid/refineMeshDict', 'refineMeshDict', '''hexRef8 yes;

zones
{
    block
    {
        type    box;
        box     (-0.0021 -0.0021 0) (0.0021 0.0021 0.0021);
    }
    cap
    {
        type    hemisphere;
        centre  (0 0 0.0004);
        radius  0.0013;
        axis    %s;
    }
    tip
    {
        $cap;
        radius  0.0006;
    }
}
''' % ax, 'system/solid')
