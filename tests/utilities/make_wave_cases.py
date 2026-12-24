#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic cases for the setWaves gate (OpenFOAM 13).

Uses the warped hex meshes of make_post_process_cases.py (non-planar faces,
non-box cells) with the wave surface crossing many cells:

  airy2d     2-D, Airy wave of finite depth at t = 0.37 with a mean flow
             (drift), a `scale` table; inletOutlet, outletPhaseMeanVelocity,
             pressureInletOutletVelocity (tangentialVelocity), noSlip, empty
  stokes3d   3-D, binary, an oblique Stokes5 wave plus a Stokes2 wave given
             by its period, crossScale table, heightAboveWave; wave patches,
             a fixedValue/movingWallVelocity wall, symmetryPlane
  gas2d      2-D, a solitary wave plus a deep Airy wave given by its period;
             the gas fraction (`liquid false`) read from <field>.orig

Usage: make_wave_cases.py <out>
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_post_process_cases import mesh, write, write_mesh  # noqa: E402

CONTROL = """
application     foamRun;
startFrom       startTime;
startTime       {start};
stopAt          endTime;
endTime         10;
deltaT          0.01;
writeControl    timeStep;
writeInterval   1;
purgeWrite      0;
writeFormat     {fmt};
writePrecision  {prec};
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;
"""


def patch(name, body):
    return "    %s\n    {\n%s    }\n" % (name, body)


def entry(k, v):
    return "        %-15s %s;\n" % (k, v)


def field(case, time, cls, name, dims, internal, patches):
    body = "\ndimensions      %s;\n\ninternalField   %s;\n\nboundaryField\n{\n" % (dims, internal)
    body += "".join(patch(n, b) for n, b in patches) + "}\n"
    write(os.path.join(case, time, name), cls, time, name, body)


def make(out, name, two_d, patches, start, fmt, prec, g, props, set_dict, alpha_name, alpha_bcs, u_bcs, orig=False):
    case = os.path.join(out, name)
    if two_d:
        m = mesh(9, 7, 1, (2.0, 1.0, 0.1), True, 0.06)
    else:
        m = mesh(6, 5, 6, (2.0, 1.0, 1.0), False, 0.07)
    pts, faces, own, nei, old = m
    m = (pts, faces, own, nei, [(n, t, s, c) for (n, t), (_, _, s, c) in zip(patches, old)])
    write_mesh(case, m)
    sysd = os.path.join(case, "system")
    write(os.path.join(sysd, "controlDict"), "dictionary", "system", "controlDict",
          CONTROL.format(start=start, fmt=fmt, prec=prec))
    write(os.path.join(sysd, "setWavesDict"), "dictionary", "system", "setWavesDict", set_dict)
    write(os.path.join(case, "constant", "g"), "uniformDimensionedVectorField", "constant", "g",
          "\ndimensions      [0 1 -2 0 0 0 0];\nvalue           %s;\n" % g)
    write(os.path.join(case, "constant", "waveProperties"), "dictionary", "constant", "waveProperties", props)
    field(case, start, "volScalarField", alpha_name + (".orig" if orig else ""), "[0 0 0 0 0 0 0]", "uniform 0",
          alpha_bcs)
    field(case, start, "volVectorField", "U", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)", u_bcs)


WAVE_A = entry("type", "waveAlpha") + entry("libs", '("libwaves.so")')
WAVE_U = entry("type", "waveVelocity") + entry("libs", '("libwaves.so")')


def main():
    out = sys.argv[1]
    names2d = [("inlet", "patch"), ("outlet", "patch"), ("bottom", "wall"), ("atmosphere", "patch"),
               ("frontAndBack", "empty")]
    make(out, "airy2d", True, names2d, "0.37", "ascii", 8, "(0 -9.81 0)",
         """
origin          (0 0.55 0);
direction       (1 0 0);
waves
(
    Airy
    {
        length      1.3;
        amplitude   0.07;
        depth       0.55;
        phase       0.4;
        angle       0;
    }
);
UMean           (0.3 0 0);
scale           table ((0.5 1) (1.8 0.2));
""", "\nalpha   alpha.water;\n", "alpha.water",
         [("inlet", WAVE_A),
          ("outlet", entry("type", "inletOutlet") + entry("inletValue", "uniform 0") + entry("value", "uniform 0")),
          ("bottom", entry("type", "zeroGradient")),
          ("atmosphere", entry("type", "inletOutlet") + entry("inletValue", "uniform 0") + entry("value", "uniform 0")),
          ("frontAndBack", entry("type", "empty"))],
         [("inlet", WAVE_U),
          ("outlet", entry("type", "outletPhaseMeanVelocity") + entry("UnMean", "0.3") + entry("alpha", "alpha.water")),
          ("bottom", entry("type", "noSlip")),
          ("atmosphere", entry("type", "pressureInletOutletVelocity")
           + entry("tangentialVelocity", "uniform (0.3 0 0)") + entry("value", "uniform (0 0 0)")),
          ("frontAndBack", entry("type", "empty"))])

    names3d = [("inlet", "patch"), ("outlet", "patch"), ("side", "wall"), ("far", "symmetryPlane"),
               ("bed", "wall")]
    make(out, "stokes3d", False, names3d, "0", "binary", 12, "(0 0 -9.81)",
         """
origin          (0 0 0.6);
direction       (1 1 0);
waves
(
    Stokes5
    {
        length      1.1;
        amplitude   0.05;
        depth       0.6;
        phase       0.2;
        angle       0.3;
    }
    Stokes2
    {
        period      0.9;
        amplitude   0.02;
        depth       0.6;
        phase       0;
        angle       -0.5;
    }
);
UMean           (0 0 0);
crossScale      table ((-1 0) (-0.2 1) (0.4 0.5));
heightAboveWave true;
""", "\nalpha   alpha.water;\n", "alpha.water",
         [("inlet", WAVE_A), ("outlet", WAVE_A),
          ("side", entry("type", "fixedValue") + entry("value", "uniform 0.3")),
          ("far", entry("type", "symmetryPlane")),
          ("bed", entry("type", "zeroGradient"))],
         [("inlet", WAVE_U), ("outlet", entry("type", "fixedValue") + entry("value", "uniform (0 0 0)")),
          ("side", entry("type", "movingWallVelocity") + entry("value", "uniform (0.1 0 0)")),
          ("far", entry("type", "symmetryPlane")),
          ("bed", entry("type", "noSlip"))])

    make(out, "gas2d", True, names2d, "0", "ascii", 10, "(0 -9.81 0)",
         """
origin          (0 0.5 0);
direction       (1 0 0);
waves
(
    solitary
    {
        amplitude   0.06;
        depth       0.5;
        offset      0.8;
        angle       0;
    }
    Airy
    {
        period      0.7;
        amplitude   0.01;
        phase       1;
        angle       0;
    }
);
UMean           (0 0 0);
""", "\nalpha   alpha.air;\nliquid  false;\n", "alpha.air",
         [("inlet", WAVE_A + entry("liquid", "false")),
          ("outlet", WAVE_A + entry("liquid", "false")),
          ("bottom", entry("type", "zeroGradient")),
          ("atmosphere", entry("type", "inletOutlet") + entry("inletValue", "uniform 1") + entry("value", "uniform 1")),
          ("frontAndBack", entry("type", "empty"))],
         [("inlet", WAVE_U), ("outlet", WAVE_U), ("bottom", entry("type", "noSlip")),
          ("atmosphere", entry("type", "pressureInletOutletVelocity") + entry("value", "uniform (0 0 0)")),
          ("frontAndBack", entry("type", "empty"))], orig=True)


if __name__ == "__main__":
    main()
