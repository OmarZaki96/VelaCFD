#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Checks the fields that the coded function objects of two v1912 tutorials
# write in VelaCFD against the same formulas evaluated here, from OpenFOAM's
# cell centres (postProcess -func writeCellCentres):
#   check_tutorial_code.py cylinder <case> <C file> <rtol>
#     potentialFoam cylinder codeEnd: UA (analytic potential flow round the
#     cylinder, with the inlet U from the first face of the left patch and
#     the radius from the first face centre of the cylinder) and error = |U - UA|/|UA| from Vela's U
#   check_tutorial_code.py rutland <case> <C file> <rtol>
#     rhoPimpleAdiabaticFoam rutlandVortex2D system/preProcess codeWrite: the
#     vortex U, p and T, with rho = p/(R T) of the start fields (perfect gas)
# Exit code 0 when every value agrees to rtol (relative to the field's
# largest magnitude).
import math
import os
import re
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "solvers"))
from compare_fields import read_internal  # noqa: E402


def patch_values(path, patch):
    """Values of the `value` entry of one patch (None if it has none)."""
    s = open(path).read()
    s = s[s.index("boundaryField"):]
    m = re.search(r"\b" + re.escape(patch) + r"\s*\{", s)
    if not m:
        raise ValueError(f"{path}: no patch {patch}")
    body = s[m.end():]
    depth, i = 1, 0
    while depth:
        depth += {"{": 1, "}": -1}.get(body[i], 0)
        i += 1
    body = body[:i]
    v = re.search(r"\bvalue\s+(uniform|nonuniform)\s+", body)
    if not v:
        return None
    rest = body[v.end():]
    if v.group(1) == "uniform":
        return [[float(x) for x in rest[: rest.index(";")].strip().strip("()").split()]]
    rest = rest[rest.index(">") + 1:]
    n = int(re.match(r"\s*(\d+)", rest).group(1))
    inner = rest[rest.index("(") + 1:]
    if inner.lstrip().startswith("("):
        return [[float(x) for x in t.group(1).split()] for t in re.finditer(r"\(([^()]*)\)", inner)][:n]
    return [[float(x)] for x in inner.split(")")[0].split()[:n]]


def first_face_centre(case, patch):
    """Centre of a patch's first face, as OpenFOAM's face::centre (triangles
    about the point average, weighted by their area normals' projections)."""
    mesh = f"{case}/constant/polyMesh"

    def body(name):
        t = re.sub(r"//.*", "", open(f"{mesh}/{name}").read())
        t = t[t.index("}", t.index("FoamFile")) + 1:]
        return t

    pts = [[float(x) for x in m.group(1).split()] for m in re.finditer(r"\(([^()]*)\)", body("points"))]
    b = body("boundary")
    m = re.search(r"\b" + re.escape(patch) + r"\s*\{([^}]*)\}", b)
    start = int(re.search(r"startFace\s+(\d+)", m.group(1)).group(1))
    faces = body("faces")
    faces = faces[faces.index("(") + 1:]
    f = [int(x) for x in list(re.finditer(r"\d+\(([^()]*)\)", faces))[start].group(1).split()]
    P = [pts[i] for i in f]
    if len(P) == 3:
        return [sum(c) / 3 for c in zip(*P)]
    ce = [sum(c) / len(P) for c in zip(*P)]

    def sub(a, b):
        return [x - y for x, y in zip(a, b)]

    def cross(a, b):
        return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]

    tris = [(P[i], P[(i + 1) % len(P)]) for i in range(len(P))]
    sumN = [0.0] * 3
    for a, bb in tris:
        sumN = [x + y for x, y in zip(sumN, cross(sub(bb, a), sub(ce, a)))]
    sumA, sumAc = 0.0, [0.0] * 3
    for a, bb in tris:
        c = [x + y + z for x, y, z in zip(a, bb, ce)]
        n = cross(sub(bb, a), sub(ce, a))
        ai = sum(x * y for x, y in zip(n, sumN))
        sumA += ai
        sumAc = [x + ai * y for x, y in zip(sumAc, c)]
    return [x / (3 * sumA) for x in sumAc]


def compare(name, got, want, rtol):
    if len(got) != len(want):
        print(f"  {name}: {len(got)} values, expected {len(want)}  FAILED")
        return False
    scale = max(max(abs(x) for x in v) for v in want) or 1.0
    err = max(max(abs(a - b) for a, b in zip(g, w)) for g, w in zip(got, want)) / scale
    ok = err <= rtol
    print(f"  {name}: max rel diff {err:.3e} (tol {rtol:g})  {'ok' if ok else 'FAILED'}")
    return ok


def cylinder(case, cfile, rtol):
    C = read_internal(cfile)
    U = read_internal(f"{case}/0/U")
    u_inf = patch_values(f"{case}/0/U", "left")[0][0]
    r = math.sqrt(sum(x * x for x in first_face_centre(case, "cylinder")))
    UA, err = [], []
    for c, u in zip(C, U):
        m = math.sqrt(sum(x * x for x in c))
        th = math.acos(c[0] / m)
        cs = (math.cos(2 * th), math.sin(2 * th), 0.0)
        f = (r / m) ** 2
        ua = [u_inf * (e - f * k) for e, k in zip((1.0, 0.0, 0.0), cs)]
        UA.append(ua)
        err.append([math.sqrt(sum((a - b) ** 2 for a, b in zip(u, ua))) / math.sqrt(sum(a * a for a in ua))])
    ok = compare("UA", read_internal(f"{case}/0/UA"), UA, rtol)
    return compare("error", read_internal(f"{case}/0/error"), err, rtol) and ok


def rutland(case, cfile, rtol):
    C = read_internal(cfile)
    D, u_inf, p_inf, t_inf, gamma = 0.57, 50.0, 101325.0, 224.0, 1.4
    A = -0.3 * D * u_inf
    # OpenFOAM v1912: R = 1e3 NA k (k from etc/controlDict), perfect gas rho = p/(R/W T) of the start
    # fields (uniform p_inf, T_inf).
    W = 28.970278977370906
    R = 1e3 * 6.0221417930e23 * 1.38065e-23 / W
    rho = p_inf / (R * t_inf)
    r2 = (0.5 * D / math.sqrt(math.log(10.0))) ** 2
    U, p, T = [], [], []
    for c in C:
        x, y = c[0], c[1]
        psi = A * math.exp(-0.5 / r2 * (x * x + y * y))
        U.append([u_inf - 1 / rho * psi / r2 * y, 1 / rho * psi / r2 * x, 0.0])
        pc = p_inf - 0.5 / rho * psi * psi / r2
        p.append([pc])
        T.append([(pc / p_inf) ** ((gamma - 1) / gamma) * t_inf])
    ok = compare("U", read_internal(f"{case}/0/U"), U, rtol)
    ok = compare("p", read_internal(f"{case}/0/p"), p, rtol) and ok
    return compare("T", read_internal(f"{case}/0/T"), T, rtol) and ok


def main():
    mode, case, cfile, rtol = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    ok = {"cylinder": cylinder, "rutland": rutland}[mode](case, cfile, rtol)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
