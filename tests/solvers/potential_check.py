#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Independent checks of potentialFoam results against OpenFOAM v1912:
#   potential_check.py U <openfoam-case> <vela-case> <rtol>
#   potential_check.py p <openfoam-case> <vela-case> <rtol>   (orthogonal mesh)
# Both rebuild, from OpenFOAM's phi (-writephi) and U at time 0, a field in
# two variants:
#  U: fvc::reconstruct(phi) = inv(sum SfHat Sf) & sum SfHat phi;
#  p: the approximate Euler pressure (-writep)
#       laplacian(p) + div(F & div(phi, U)) = 0,  F = U U/(|U|^2 + 1e-15 avg|U|^2)
#     with div(phi,U) "bounded Gauss linear" and div(div(phi,U)) "Gauss linear".
# The "exact" variant is the formula; the "v1912" variant is what the Debian
# v1912 build computes: its vectorised symmTensor & vector loop
# (restrict-qualified, with the result reusing the vector's storage) reads
# the already-updated x component when it computes y (and x, y for z) in
# every odd cell. Wherever the tensor has off-diagonal components (skewed
# cells for U, any flow not along an axis for p) that changes the result.
# The check requires the v1912 variant to reproduce OpenFOAM, the exact one
# to reproduce Vela, and OpenFOAM and Vela to differ (so it sees the defect).
# Exit code 0 when all three hold.
import re
import sys


def read_text(path):
    with open(path) as f:
        return f.read()


def strip(s):
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.DOTALL)
    s = re.sub(r"//[^\n]*", "", s)
    return s[s.index("}", s.index("FoamFile")) + 1:]


def read_list(path, kind):
    s = strip(read_text(path))
    m = re.search(r"(\d+)\s*\(", s)
    n = int(m.group(1))
    body = s[m.end():]
    if kind == "label":
        return [int(x) for x in body[: body.rindex(")")].split()[:n]]
    if kind == "vector":
        return [tuple(float(x) for x in v.split()) for v in re.findall(r"\(([^()]*)\)", body)[:n]]
    return [[int(x) for x in v.split()] for v in re.findall(r"\d+\s*\(([^()]*)\)", body)[:n]]


def internal(path, vector):
    s = read_text(path)
    i = s.index("internalField")
    m = re.search(r"(\d+)\s*\(", s[i:])
    n = int(m.group(1))
    body = s[i + m.end():]
    if vector:
        return [tuple(float(x) for x in v.split()) for v in re.findall(r"\(([^()]*)\)", body)[:n]]
    return [float(x) for x in body.split()[:n]]


def patch_entry(path, patch):
    s = strip(read_text(path))
    b = s[s.index("boundaryField"):]
    m = re.search(r"\b" + patch + r"\s*\{([^{}]*)\}", b)
    body = m.group(1)
    t = re.search(r"type\s+(\w+)", body).group(1)
    v = re.search(r"value\s+uniform\s+(\([^)]*\)|[^;\s]+)", body)
    val = None
    if v:
        val = tuple(float(x) for x in v.group(1).strip("()").split())
    return t, val


def patch_values(path, patch, n):
    s = strip(read_text(path))
    b = s[s.index("boundaryField"):]
    body = re.search(r"\b" + patch + r"\s*\{([^{}]*)\}", b).group(1)
    m = re.search(r"value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\)", body)
    if m:
        return [float(x) for x in m.group(2).split()]
    m = re.search(r"value\s+uniform\s+([^;\s]+)", body)
    return [float(m.group(1)) if m else 0.0] * n


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def read_mesh(case):
    pm = case + "/constant/polyMesh/"
    pts = read_list(pm + "points", "vector")
    faces = read_list(pm + "faces", "face")
    own = read_list(pm + "owner", "label")
    nei = read_list(pm + "neighbour", "label")
    nI, nF, nc = len(nei), len(faces), max(own) + 1
    Sf, Cf = [], []
    for f in faces:
        p = [pts[i] for i in f]
        c = tuple(sum(x[k] for x in p) / len(p) for k in range(3))
        s = (0.0, 0.0, 0.0)
        for k in range(len(p)):
            t = cross(sub(p[k], c), sub(p[(k + 1) % len(p)], c))
            s = (s[0] + 0.5 * t[0], s[1] + 0.5 * t[1], s[2] + 0.5 * t[2])
        Sf.append(s)
        Cf.append(c)
    V = [0.0] * nc
    acc = [[0.0, 0.0, 0.0] for _ in range(nc)]
    cnt = [0] * nc
    for f in range(nF):
        for c, sg in ((own[f], 1), (nei[f], -1)) if f < nI else ((own[f], 1),):
            V[c] += sg * dot(Sf[f], Cf[f]) / 3
            cnt[c] += 1
            for k in range(3):
                acc[c][k] += Cf[f][k]
    C = [tuple(a[k] / n for k in range(3)) for a, n in zip(acc, cnt)]
    bnd = strip(read_text(pm + "boundary"))
    patches = []
    for name, body in re.findall(r"(\w+)\s*\{([^{}]*)\}", bnd):
        if "nFaces" not in body:
            continue
        patches.append((name, re.search(r"type\s+(\w+)", body).group(1),
                        int(re.search(r"nFaces\s+(\d+)", body).group(1)),
                        int(re.search(r"startFace\s+(\d+)", body).group(1))))
    return pts, own, nei, nI, nF, nc, Sf, Cf, V, C, patches


def reconstruct(case, variant):
    """fvc::reconstruct(phi) = inv(sum SfHat Sf) & sum SfHat phi, over the
    non-empty faces of each cell. v1912's inv adds 1 to the diagonal
    components that are negligible in the first cell, inverts and subtracts
    1 again; the v1912 variant also aliases the product in odd cells."""
    _, own, nei, nI, nF, nc, Sf, _, _, _, patches = read_mesh(case)
    phi = internal(case + "/0/phi", False) + [0.0] * (nF - nI)
    active = [True] * nF
    for name, ptype, n, start in patches:
        if ptype == "empty":
            active[start:start + n] = [False] * n
        else:
            phi[start:start + n] = patch_values(case + "/0/phi", name, n)
    T = [[0.0] * 6 for _ in range(nc)]  # xx xy xz yy yz zz
    R = [[0.0] * 3 for _ in range(nc)]
    for f in range(nF):
        if not active[f]:
            continue
        m = dot(Sf[f], Sf[f]) ** 0.5
        h = tuple(x / m for x in Sf[f])
        t = (h[0] * Sf[f][0], h[0] * Sf[f][1], h[0] * Sf[f][2], h[1] * Sf[f][1], h[1] * Sf[f][2], h[2] * Sf[f][2])
        for c in ((own[f], nei[f]) if f < nI else (own[f],)):
            for k in range(6):
                T[c][k] += t[k]
            for k in range(3):
                R[c][k] += h[k] * phi[f]
    t0 = T[0]
    scale = t0[0] ** 2 + t0[3] ** 2 + t0[5] ** 2 + 2 * (t0[1] ** 2 + t0[2] ** 2 + t0[4] ** 2)
    removed = [t0[i] ** 2 / scale < 1e-15 for i in (0, 3, 5)]
    U = []
    for c in range(nc):
        xx, xy, xz, yy, yz, zz = T[c]
        xx, yy, zz = xx + removed[0], yy + removed[1], zz + removed[2]
        det = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz)
        inv = [[(yy * zz - yz * yz) / det, (xz * yz - xy * zz) / det, (xy * yz - xz * yy) / det],
               [0.0, (xx * zz - xz * xz) / det, (xy * xz - xx * yz) / det], [0.0, 0.0, (xx * yy - xy * xy) / det]]
        inv[1][0], inv[2][0], inv[2][1] = inv[0][1], inv[0][2], inv[1][2]
        for i in range(3):
            inv[i][i] -= removed[i]
        v = list(R[c])
        if variant == "v1912" and c % 2 == 1:
            for i in range(3):
                v[i] = sum(inv[i][j] * v[j] for j in range(3))
        else:
            v = [sum(inv[i][j] * R[c][j] for j in range(3)) for i in range(3)]
        U.append(tuple(v))
    return U


def solve_pressure(case, variant):
    _, own, nei, nI, nF, nc, Sf, Cf, V, C, patches = read_mesh(case)
    U = internal(case + "/0/U", True)
    Ub = [(0.0, 0.0, 0.0)] * nF
    active = [True] * nF
    pFixed = {}
    for name, ptype, n, start in patches:
        if ptype == "empty":
            for f in range(start, start + n):
                active[f] = False
            continue
        ut, uv = patch_entry(case + "/0/U", name)
        pt, pv = patch_entry(case + "/0/p", name)
        for f in range(start, start + n):
            if ut in ("fixedValue",):
                Ub[f] = uv
            elif ut in ("noSlip",):
                Ub[f] = (0.0, 0.0, 0.0)
            elif ut == "zeroGradient":
                Ub[f] = U[own[f]]
            else:
                sys.exit(f"potential_pressure.py: U type {ut} not handled")
            if pt == "fixedValue":
                pFixed[f] = pv[0]
            elif pt != "zeroGradient":
                sys.exit(f"potential_pressure.py: p type {pt} not handled")
    for f in range(nI):  # orthogonal mesh only
        d = sub(C[nei[f]], C[own[f]])
        if abs(abs(dot(d, Sf[f])) - (dot(d, d) * dot(Sf[f], Sf[f])) ** 0.5) > 1e-9 * abs(dot(d, Sf[f])):
            sys.exit("potential_pressure.py: the mesh is not orthogonal")
    w = [1.0] * nF
    for f in range(nI):
        dO = abs(dot(Sf[f], sub(Cf[f], C[own[f]])))
        dN = abs(dot(Sf[f], sub(C[nei[f]], Cf[f])))
        w[f] = dN / (dO + dN)

    def face_value(x, xb, f):
        if f < nI:
            a, b = x[own[f]], x[nei[f]]
            return tuple(w[f] * a[k] + (1 - w[f]) * b[k] for k in range(3))
        return xb[f]

    def surface_integrate(flux):  # flux: list of 3-tuples per face
        out = [[0.0, 0.0, 0.0] for _ in range(nc)]
        for f in range(nF):
            if not active[f]:
                continue
            for k in range(3):
                out[own[f]][k] += flux[f][k]
                if f < nI:
                    out[nei[f]][k] -= flux[f][k]
        return [tuple(o[k] / V[c] for k in range(3)) for c, o in enumerate(out)]

    Uf = [face_value(U, Ub, f) for f in range(nF)]
    phi = internal(case + "/0/phi", False) + [0.0] * (nF - nI)
    for name, ptype, n, start in patches:
        if ptype != "empty":
            phi[start:start + n] = patch_values(case + "/0/phi", name, n)
    divPhiU = surface_integrate([tuple(phi[f] * Uf[f][k] for k in range(3)) for f in range(nF)])
    divPhi = [x[0] for x in surface_integrate([(phi[f], 0.0, 0.0) for f in range(nF)])]
    divb = [tuple(divPhiU[c][k] - divPhi[c] * U[c][k] for k in range(3)) for c in range(nc)]
    avg = sum(dot(u, u) for u in U) / nc

    def filtered(u, d, alias):
        den = dot(u, u) + 1e-15 * avg
        T = [[u[i] * u[j] / den for j in range(3)] for i in range(3)]
        if not alias:
            return tuple(sum(T[i][j] * d[j] for j in range(3)) for i in range(3))
        v = list(d)
        for i in range(3):
            v[i] = sum(T[i][j] * v[j] for j in range(3))
        return tuple(v)

    FD = [filtered(U[c], divb[c], variant == "v1912" and c % 2 == 1) for c in range(nc)]
    FDb = [(0.0, 0.0, 0.0)] * nF
    for f in range(nI, nF):
        if active[f]:
            FDb[f] = filtered(Ub[f], divb[own[f]], False)
    src = [x[0] for x in surface_integrate(
        [(dot(face_value(FD, FDb, f), Sf[f]), 0.0, 0.0) for f in range(nF)])]
    # -laplacian(p) = src: symmetric positive definite, solved by CG.
    diag = [0.0] * nc
    rhs = [src[c] * V[c] for c in range(nc)]
    off = []
    for f in range(nI):
        g = dot(Sf[f], Sf[f]) / abs(dot(Sf[f], sub(C[nei[f]], C[own[f]])))
        off.append((own[f], nei[f], g))
        diag[own[f]] += g
        diag[nei[f]] += g
    for f, val in pFixed.items():
        g = dot(Sf[f], Sf[f]) / abs(dot(Sf[f], sub(Cf[f], C[own[f]])))
        diag[own[f]] += g
        rhs[own[f]] += g * val

    def apply(x):
        y = [diag[c] * x[c] for c in range(nc)]
        for a, b, g in off:
            y[a] -= g * x[b]
            y[b] -= g * x[a]
        return y

    x = [0.0] * nc
    r = rhs[:]
    p = r[:]
    rr = dot_n(r, r)
    norm = rr ** 0.5
    for _ in range(20 * nc):
        if rr ** 0.5 <= 1e-15 * norm:
            break
        Ap = apply(p)
        alpha = rr / dot_n(p, Ap)
        x = [xi + alpha * pi for xi, pi in zip(x, p)]
        r = [ri - alpha * api for ri, api in zip(r, Ap)]
        rr2 = dot_n(r, r)
        p = [ri + (rr2 / rr) * pi for ri, pi in zip(r, p)]
        rr = rr2
    return x


def dot_n(a, b):
    return sum(x * y for x, y in zip(a, b))


def main():
    what, of_case, vela_case, rtol = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    ok = True
    if what == "p":
        ref_of = [(x,) for x in internal(of_case + "/0/p", False)]
        ref_vela = [(x,) for x in internal(vela_case + "/0/p", False)]

        def compute(v):
            return [(x,) for x in solve_pressure(of_case, v)]
        defect = "aliased F & v"
    else:
        ref_of = internal(of_case + "/0/U", True)
        ref_vela = internal(vela_case + "/0/U", True)

        def compute(v):
            return reconstruct(of_case, v)
        defect = "aliased inv(T) & v"
    scale = max(abs(x) for v in ref_vela for x in v)  # OpenFOAM's U can be huge

    def diff(a, b):
        return max(abs(x - y) for u, v in zip(a, b) for x, y in zip(u, v))
    for label, variant, ref in ((f"v1912 ({defect}) vs OpenFOAM", "v1912", ref_of), ("exact vs Vela", "exact", ref_vela)):
        d = diff(compute(variant), ref)
        good = d <= rtol * scale
        ok = ok and good
        print(f"  {what}, {label}: max |diff| = {d:.3e} (rel {d / scale:.2e}){'' if good else '  FAILED'}")
    d = diff(ref_of, ref_vela)
    if d <= rtol * scale:
        print(f"  {what}, OpenFOAM vs Vela agree, so this check cannot see the v1912 defect  FAILED")
        ok = False
    else:
        print(f"  {what}, OpenFOAM vs Vela: {d / scale:.2e} (the v1912 defect, as expected)")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
