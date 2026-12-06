#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Writes uniform turbulence start fields into <case>/0 for any mesh: each
# field gets a wall condition on the patches of type wall, the constraint
# condition on constraint patches (empty, wedge, symmetry, symmetryPlane,
# cyclic, cyclicAMI) and zeroGradient elsewhere.
#
# Usage: turbulence_fields.py <case> name:value:wallType[:wallValue] ...
# Dimensions and classes come from the field name (k, epsilon, omega, nut,
# nuTilda, v2, f, phit, ReThetat, gammaInt, R, flm, fmm). A wallValue gives
# the wall condition a "value uniform <wallValue>" entry (fixedValue
# walls); wall functions get the internal value.
import re
import sys

DIMS = {
    "k": "[0 2 -2 0 0 0 0]", "epsilon": "[0 2 -3 0 0 0 0]", "omega": "[0 0 -1 0 0 0 0]",
    "nut": "[0 2 -1 0 0 0 0]", "nuTilda": "[0 2 -1 0 0 0 0]", "v2": "[0 2 -2 0 0 0 0]",
    "f": "[0 0 -1 0 0 0 0]", "phit": "[0 0 0 0 0 0 0]", "ReThetat": "[0 0 0 0 0 0 0]",
    "gammaInt": "[0 0 0 0 0 0 0]", "R": "[0 2 -2 0 0 0 0]", "flm": "[0 4 -4 0 0 0 0]",
    "fmm": "[0 4 -4 0 0 0 0]",
}
CONSTRAINT = {"empty", "wedge", "symmetry", "symmetryPlane", "cyclic", "cyclicAMI"}


def patches(case):
    text = open(case + "/constant/polyMesh/boundary").read()
    body = text[text.index("(", text.index("}")) + 1:]
    return re.findall(r"(\w+)\s*\{[^}]*?type\s+(\w+);", body)


def main():
    case = sys.argv[1]
    for spec in sys.argv[2:]:
        parts = spec.split(":")
        name, value, wall = parts[0], parts[1], parts[2]
        wallValue = parts[3] if len(parts) > 3 else None
        cls = "volSymmTensorField" if name == "R" else "volScalarField"
        uni = f"uniform {value}"
        if name == "R":
            v = float(value)
            uni = f"uniform ({v} 0 0 {v} 0 {v})"
        out = [f"FoamFile {{ version 2.0; format ascii; class {cls}; object {name}; }}",
               f"dimensions {DIMS[name]};", f"internalField {uni};", "boundaryField", "{"]
        for p, t in patches(case):
            if t in CONSTRAINT:
                out.append(f"    {p} {{ type {t}; }}")
            elif t == "wall":
                val = uni if wallValue is None else ("uniform " + wallValue if name != "R" else
                                                     f"uniform ({wallValue} 0 0 {wallValue} 0 {wallValue})")
                out.append(f"    {p} {{ type {wall}; value {val}; }}")
            else:
                out.append(f"    {p} {{ type zeroGradient; }}" if name != "nut" else
                           f"    {p} {{ type calculated; value {uni}; }}")
        out.append("}")
        open(f"{case}/0/{name}", "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
