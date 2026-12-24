#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the boundary values of a scalar or vector field (each component)
# on named patches of two
# ASCII OpenFOAM time directories:
#   compare_patch_values.py <timeDirA> <timeDirB> <rtol> <field> <patch>...
# The largest difference must be below rtol times the largest magnitude
# in the reference (B) on that patch. Exit code 0 when all patches pass.
import re
import sys


def patch_values(path, patch):
    text = open(path).read()
    body = text[text.index("boundaryField"):]
    m = re.search(r"\b" + re.escape(patch) + r"\s*\{", body)
    if not m:
        raise ValueError(f"{path}: no patch {patch}")
    body = body[m.end():]
    # The patch's own entries, up to its closing brace (a patch may hold
    # sub-dictionaries, such as a coded h).
    depth = 1
    for i, ch in enumerate(body):
        depth += {"{": 1, "}": -1}.get(ch, 0)
        if depth == 0:
            body = body[:i]
            break
    v = re.search(r"\bvalue\s+(uniform|nonuniform)\s+", body)
    if not v:
        raise ValueError(f"{path}: patch {patch} has no value")
    rest = body[v.end():]
    if v.group(1) == "uniform":
        return [float(x) for x in rest[: rest.index(";")].strip().strip("()").split()]
    if rest.startswith("List<"):  # else an empty list: "nonuniform 0()"
        rest = rest[rest.index(">") + 1:]
    n = int(re.match(r"\s*(\d+)", rest).group(1))
    inner = rest[rest.index("(") + 1:]
    if inner.lstrip().startswith("("):  # vectors: their components in turn
        tuples = re.findall(r"\(([^()]*)\)", inner)[:n]
        if len(tuples) != n:
            raise ValueError(f"{path}: patch {patch}: expected {n} values, read {len(tuples)}")
        return [float(x) for t in tuples for x in t.split()]
    vals = [float(x) for x in inner.split(")")[0].split()[:n]]
    if len(vals) != n:
        raise ValueError(f"{path}: patch {patch}: expected {n} values, read {len(vals)}")
    return vals


def main():
    a, b, rtol, field = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
    ok = True
    for patch in sys.argv[5:]:
        A, B = patch_values(f"{a}/{field}", patch), patch_values(f"{b}/{field}", patch)
        if len(A) == 1 and len(B) > 1:
            A = A * len(B)
        if len(B) == 1 and len(A) > 1:
            B = B * len(A)
        if len(A) != len(B):
            print(f"  {field} on {patch}: {len(A)} values against {len(B)}")
            ok = False
            continue
        if not B:
            print(f"  {field} on {patch}: no faces (both)")
            continue
        ref = max(abs(x) for x in B)
        diff = max(abs(x - y) for x, y in zip(A, B))
        rel = diff / ref if ref > 0 else diff
        good = rel <= rtol
        ok = ok and good
        print(f"  {field} on {patch}: max |diff| = {diff:.3e} (max |ref| = {ref:.3e}, rel {rel:.2e})"
              + ("" if good else "  FAIL"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
