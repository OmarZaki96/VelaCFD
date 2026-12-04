#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# check_field_ops.py <vela time dir> <OpenFOAM time dir>
#
# Lambda2: VelaCFD's field against minus the middle eigenvalue of
# S&S + W&W computed here from OpenFOAM's grad(U) (OpenFOAM v1912's own
# Lambda2 differs from that in part of the cells: its eigenvalue solver).
# div(phi): both fields are round-off (continuity residual) next to the
# cell flux scale |U|/cbrt(V); checked to be so.
import re
import sys

import numpy as np


def internal(path):
    text = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", text)
    n = int(m.group(2))
    body = text[m.end():]
    if m.group(1) == "scalar":
        return np.array(body.split(")", 1)[0].split()[:n], float)
    rows = re.findall(r"\(([^()]*)\)", body)[:n]
    return np.array([[float(x) for x in r.split()] for r in rows])


def main():
    vela, ref = sys.argv[1], sys.argv[2]
    ok = True
    G = internal(f"{ref}/grad(U)").reshape(-1, 3, 3)
    S = 0.5 * (G + G.transpose(0, 2, 1))
    W = 0.5 * (G - G.transpose(0, 2, 1))
    expected = -np.linalg.eigvalsh(S @ S + W @ W)[:, 1]
    L = internal(f"{vela}/Lambda2")
    rel = np.max(np.abs(L - expected)) / np.max(np.abs(expected))
    print(f"  Lambda2 vs eigenvalues of OpenFOAM's grad(U): rel {rel:.2e}", "OK" if rel < 1e-8 else "FAILED")
    ok = ok and rel < 1e-8
    U = internal(f"{vela}/U")
    V = internal(f"{vela}/V")
    scale = np.max(np.linalg.norm(U, axis=1) / np.cbrt(V))
    for name, d in (("vela", internal(f"{vela}/div(phi)")), ("OpenFOAM", internal(f"{ref}/div(phi)"))):
        r = np.max(np.abs(d)) / scale
        print(f"  div(phi) ({name}) relative to |U|/cbrt(V): {r:.2e}", "OK" if r < 1e-6 else "FAILED")
        ok = ok and r < 1e-6
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
