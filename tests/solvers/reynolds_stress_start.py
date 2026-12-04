#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Writes <case>/0/R = (2/3) k I from the internal field of <case>/0/k, for
starting a Reynolds-stress model (LRR, SSG, DeardorffDiffStress) from a
k-epsilon or kEqn solution of the pitzDaily case: fixedValue inlet with the
given inlet k, the given wall condition, the given outlet condition, empty
front and back.

Usage: reynolds_stress_start.py <case> [kInlet [wall [outlet]]]
  wall:   kqRWallFunction (default) or fixedValue (R = 0)
  outlet: zeroGradient (default) or inletOutlet (inletValue 0)
"""
import re
import sys


def main():
    case = sys.argv[1]
    kin = 2.0 / 3.0 * (float(sys.argv[2]) if len(sys.argv) > 2 else 0.375)
    wall = sys.argv[3] if len(sys.argv) > 3 else "kqRWallFunction"
    outlet = sys.argv[4] if len(sys.argv) > 4 else "zeroGradient"
    zero = "uniform (0 0 0 0 0 0)"
    wallBC = f"type {wall}; value {zero};"
    outletBC = "type zeroGradient;" if outlet == "zeroGradient" else f"type inletOutlet; inletValue {zero}; value {zero};"
    with open(case + "/0/k") as f:
        text = f.read()
    body = text[text.index("internalField"):]
    m = re.search(r"nonuniform List<scalar>\s*(\d+)\s*\(", body)
    n = int(m.group(1))
    k = body[m.end():].split(")")[0].split()[:n]
    rows = "\n".join("(%r 0 0 %r 0 %r)" % ((2.0 / 3.0 * float(v),) * 3) for v in k)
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
    outlet       {{ {outletBC} }}
    upperWall    {{ {wallBC} }}
    lowerWall    {{ {wallBC} }}
    frontAndBack {{ type empty; }}
}}
""")


if __name__ == "__main__":
    main()
