#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compares <time>/uniform/sixDoFRigidBodyMotionState of two runs: every
# entry (centreOfRotation, orientation, velocity, acceleration,
# angularMomentum, torque) must agree to within tol times the entry's
# largest reference component (at least 1e-12 absolute).
#
# Usage: compare_sixdof_state.py <time-dir> <reference-time-dir> <tol>
import re
import sys


def read_state(time_dir):
    path = time_dir + "/uniform/sixDoFRigidBodyMotionState"
    state = {}
    with open(path) as f:
        for line in f:
            m = re.match(r"\s*(\w+)\s+\(([^)]*)\)\s*;", line)
            if m:
                state[m.group(1)] = [float(x) for x in m.group(2).split()]
    return state


def main():
    a, b, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    sa, sb = read_state(a), read_state(b)
    ok = True
    for key, ref in sb.items():
        if key not in sa:
            print(f"  sixDoF state: {key} missing")
            ok = False
            continue
        diff = max(abs(x - y) for x, y in zip(sa[key], ref))
        scale = max(max(abs(x) for x in ref), 1e-12 / tol)
        flag = diff > tol * scale
        print(f"  sixDoF {key}: max |diff| = {diff:.3e} (max |ref| = {max(abs(x) for x in ref):.3e})"
              + ("  FAILED" if flag else ""))
        ok = ok and not flag
    sys.exit(0 if ok else 1)


main()
