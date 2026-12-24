#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""OpenFOAM 13 `streamlines` function dictionaries for the streamlines gate.

Writes into <case>/system, for a case from make_post_process_cases.py (seed
lines at height <z>):

  streamlinesBoth    cellPoint, both directions, nSubCycle 5, fields (U T)
  streamlinesLength  cell values, forward, trackLength 0.05, no age,
                     U only among the fields, lifeTime 300
  streamlinesBack    cellPoint, backward, nSubCycle 3, lifeTime 40 (tracks
                     that run out of life), U not among the fields
  streamlinesRandom  cellPoint, both directions, nSubCycle 4, seeds from a
                     boundaryRandom set on top and the wall group (no patch
                     matches "inlet": a warning)

Usage: make_streamlines_funcs.py <case> <z>
"""
import os
import sys

HEADER = """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      %s;
}
"""
COMMON = 'type streamlines;\nlibs ("libfieldFunctionObjects.so");\nwriteControl writeTime;\nsetFormat vtk;\n'


def seed(s, e, n):
    return "seedSampleSet\n{\n    type    lineUniform;\n    start   (%g %g %g);\n    end     (%g %g %g);\n    nPoints %d;\n}\n" % (
        s + e + (n,))


def main():
    case, z = sys.argv[1], float(sys.argv[2])
    funcs = {
        "streamlinesBoth": COMMON + "lifeTime 10000;\nnSubCycle 5;\ndirection both;\nfields (U T);\n"
        + seed((0.2, 0.1, z), (0.3, 0.9, z), 7),
        "streamlinesLength": COMMON + "lifeTime 300;\ntrackLength 0.05;\ndirection forward;\n"
        "interpolationScheme cell;\nwriteAge no;\nfields (T U Tb);\n" + seed((0.5, 0.2, z), (1.5, 0.8, z), 5),
        "streamlinesBack": COMMON + "lifeTime 40;\nnSubCycle 3;\ndirection backward;\nfields (Tb);\n"
        + seed((1.9, 0.05, z), (1.2, 0.95, z), 6),
        "streamlinesRandom": COMMON + "lifeTime 10000;\nnSubCycle 4;\ndirection both;\nfields (U T);\n"
        "seedSampleSet\n{\n    type    boundaryRandom;\n    patches (top inlet wall);\n    nPoints 9;\n}\n",
    }
    for name, body in funcs.items():
        with open(os.path.join(case, "system", name), "w") as f:
            f.write(HEADER % name + body)


if __name__ == "__main__":
    main()
