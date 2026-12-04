#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Writes <case>/0/R = (2/3) k I from the internal field of <case>/0/k, for
starting a Reynolds-stress model (LRR, SSG) from a k-epsilon solution of the
pitzDaily case: fixedValue inlet (k = 0.375), kqRWallFunction walls,
zeroGradient outlet, empty front and back.

Usage: reynolds_stress_start.py <case>
"""
import re
import sys


def main():
    case = sys.argv[1]
    with open(case + "/0/k") as f:
        text = f.read()
    body = text[text.index("internalField"):]
    m = re.search(r"nonuniform List<scalar>\s*(\d+)\s*\(", body)
    n = int(m.group(1))
    k = body[m.end():].split(")")[0].split()[:n]
    rows = "\n".join("(%r 0 0 %r 0 %r)" % ((2.0 / 3.0 * float(v),) * 3) for v in k)
    kin = 2.0 / 3.0 * 0.375
    with open(case + "/0/R", "w") as f:
        f.write(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       volSymmTensorField;
    object      R;
}}
dimensions      [0 2 -2 0 0 0 0];
internalField   nonuniform List<symmTensor> {n}
(
{rows}
)
;
boundaryField
{{
    inlet        {{ type fixedValue; value uniform ({kin} 0 0 {kin} 0 {kin}); }}
    outlet       {{ type zeroGradient; }}
    upperWall    {{ type kqRWallFunction; value uniform (0 0 0 0 0 0); }}
    lowerWall    {{ type kqRWallFunction; value uniform (0 0 0 0 0 0); }}
    frontAndBack {{ type empty; }}
}}
""")


if __name__ == "__main__":
    main()
