#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compares the rigid-body state of two runs, <time>/uniform/
# sixDoFRigidBodyMotionState or rigidBodyMotionState (whichever the
# reference has): every entry (vectors, tensors and lists such as q, qDot,
# qDdot; also the uniform-list form "3 { 0 }") must agree to within tol
# times the entry's largest reference component (at least 1e-12 absolute).
#
# Usage: compare_body_state.py <time-dir> <reference-time-dir> <tol>
import os
import re
import sys

NAMES = ("sixDoFRigidBodyMotionState", "rigidBodyMotionState")


def read_state(path):
    state = {}
    with open(path) as f:
        text = f.read()
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    text = re.sub(r"FoamFile\s*\{[^}]*\}", "", text)
    for m in re.finditer(r"(\w+)\s+(\d+\s*)?([({])([^)}]*)[)}]\s*;", text):
        vals = [float(x) for x in m.group(4).split()]
        if m.group(3) == "{":  # uniform list: n { value }
            vals = vals * int(m.group(2))
        state[m.group(1)] = vals
    return state


def main():
    a, b, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    name = next((n for n in NAMES if os.path.exists(f"{b}/uniform/{n}")), None)
    if name is None:
        print(f"  body state: no state file in {b}/uniform")
        sys.exit(1)
    sb = read_state(f"{b}/uniform/{name}")
    try:
        sa = read_state(f"{a}/uniform/{name}")
    except OSError:
        print(f"  body state: {a}/uniform/{name} missing")
        sys.exit(1)
    ok = True
    for key, ref in sb.items():
        if key not in sa or len(sa[key]) != len(ref):
            print(f"  body state: {key} missing or of another size")
            ok = False
            continue
        diff = max((abs(x - y) for x, y in zip(sa[key], ref)), default=0.0)
        top = max((abs(x) for x in ref), default=0.0)
        flag = diff > tol * max(top, 1e-12 / tol)
        print(f"  body {key}: max |diff| = {diff:.3e} (max |ref| = {top:.3e})" + ("  FAILED" if flag else ""))
        ok = ok and not flag
    sys.exit(0 if ok else 1)


main()
