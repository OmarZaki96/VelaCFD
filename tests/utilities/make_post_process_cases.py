#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic cases for the foamPostProcess gate (OpenFOAM 13 `sets`).

Writes, under <out>/<case>, a structured hex mesh bent by a smooth
interior distortion (so faces are warped and cells are not boxes; the
boundary planes stay planar), and nonuniform scalar, vector and symmTensor
fields at two times, with every function dictionary the gate runs:

  box3d  3-D: symmetryPlane, wall, patch and fixed-value patches
  slab2d 2-D: one cell deep between empty patches, a symmetryPlane

Usage: make_post_process_cases.py <out>
"""
import math
import os
import sys

HEADER = """FoamFile
{{
    format      ascii;
    class       {cls};
    location    "{loc}";
    object      {obj};
}}
"""


def write(path, cls, loc, obj, body):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(HEADER.format(cls=cls, loc=loc, obj=obj))
        f.write(body)


def num(x):
    return repr(float(x)) if x != int(x) else str(int(x))


def vec(v):
    return "(" + " ".join(num(c) for c in v) + ")"


def mesh(nx, ny, nz, size, two_d, a):
    """Points, faces, owner, neighbour, patches [(name, type, start, n)]."""
    lx, ly, lz = size

    def pid(i, j, k):
        return i + (nx + 1) * (j + (ny + 1) * k)

    def cid(i, j, k):
        return i + nx * (j + ny * k)

    pts = []
    for k in range(nz + 1):
        for j in range(ny + 1):
            for i in range(nx + 1):
                x, y, z = i / nx, j / ny, k / nz
                s = math.sin(math.pi * x) * math.sin(math.pi * y)
                w = 1.0 if two_d else math.sin(math.pi * z) + 0.5
                dx = a * s * w * math.cos(2.1 * y + 0.3)
                dy = a * s * w * math.sin(1.7 * x + 0.2)
                dz = 0.0 if two_d else a * s * math.sin(math.pi * z) * math.cos(1.3 * x)
                pts.append(((x + dx) * lx, (y + dy) * ly, (z + dz) * lz))

    def fx(i, j, k):  # normal +x, at x index i
        return [pid(i, j, k), pid(i, j + 1, k), pid(i, j + 1, k + 1), pid(i, j, k + 1)]

    def fy(i, j, k):
        return [pid(i, j, k), pid(i, j, k + 1), pid(i + 1, j, k + 1), pid(i + 1, j, k)]

    def fz(i, j, k):
        return [pid(i, j, k), pid(i + 1, j, k), pid(i + 1, j + 1, k), pid(i, j + 1, k)]

    faces, own, nei = [], [], []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                c = cid(i, j, k)
                if i + 1 < nx:
                    faces.append(fx(i + 1, j, k)); own.append(c); nei.append(cid(i + 1, j, k))
                if j + 1 < ny:
                    faces.append(fy(i, j + 1, k)); own.append(c); nei.append(cid(i, j + 1, k))
                if k + 1 < nz:
                    faces.append(fz(i, j, k + 1)); own.append(c); nei.append(cid(i, j, k + 1))
    groups = [
        ("sym", "symmetryPlane", [(list(reversed(fx(0, j, k))), cid(0, j, k)) for k in range(nz) for j in range(ny)]),
        ("outlet", "patch", [(fx(nx, j, k), cid(nx - 1, j, k)) for k in range(nz) for j in range(ny)]),
        ("bottom", "wall", [(list(reversed(fy(i, 0, k))), cid(i, 0, k)) for k in range(nz) for i in range(nx)]),
        ("top", "patch", [(fy(i, ny, k), cid(i, ny - 1, k)) for k in range(nz) for i in range(nx)]),
        ("frontAndBack", "empty" if two_d else "wall",
         [(list(reversed(fz(i, j, 0))), cid(i, j, 0)) for j in range(ny) for i in range(nx)]
         + [(fz(i, j, nz), cid(i, j, nz - 1)) for j in range(ny) for i in range(nx)]),
    ]
    patches = []
    for name, typ, fl in groups:
        patches.append((name, typ, len(faces), len(fl)))
        for f, c in fl:
            faces.append(f); own.append(c)
    return pts, faces, own, nei, patches


def write_mesh(case, m):
    pts, faces, own, nei, patches = m
    d = os.path.join(case, "constant", "polyMesh")
    write(os.path.join(d, "points"), "vectorField", "constant/polyMesh", "points",
          "\n%d\n(\n%s\n)\n" % (len(pts), "\n".join(vec(p) for p in pts)))
    write(os.path.join(d, "faces"), "faceList", "constant/polyMesh", "faces",
          "\n%d\n(\n%s\n)\n" % (len(faces), "\n".join("4(%s)" % " ".join(map(str, f)) for f in faces)))
    for name, lst in (("owner", own), ("neighbour", nei)):
        write(os.path.join(d, name), "labelList", "constant/polyMesh", name,
              "\n%d\n(\n%s\n)\n" % (len(lst), "\n".join(map(str, lst))))
    body = "\n%d\n(\n" % len(patches)
    for name, typ, start, n in patches:
        extra = "        inGroups        List<word> 1(wall);\n" if typ == "wall" else ""
        body += "    %s\n    {\n        type            %s;\n%s        nFaces          %d;\n        startFace       %d;\n    }\n" % (
            name, typ, extra, n, start)
    write(os.path.join(d, "boundary"), "polyBoundaryMesh", "constant/polyMesh", "boundary", body + ")\n")


def centres(m):
    pts, faces, own, nei, _ = m
    n = max(own) + 1
    acc = [[0.0, 0.0, 0.0, 0] for _ in range(n)]
    for f, c in zip(faces, own):
        for p in f:
            for d in range(3):
                acc[c][d] += pts[p][d]
            acc[c][3] += 1
    return [(a[0] / a[3], a[1] / a[3], a[2] / a[3]) for a in acc]


def write_fields(case, time, m, two_d, with_sig):
    cc = centres(m)
    loc = time
    t = [math.sin(2 * x + 0.5) * math.cos(3 * y) + 0.7 * z + 0.1 * time_f(time) for x, y, z in cc]
    u = [(math.cos(x + y) + 0.2 * time_f(time), math.sin(2 * y) * x, 0.0 if two_d else math.cos(3 * z) * y) for x, y, z in cc]
    s = [(x * x + 1, x * y, 0.0 if two_d else y * z, math.cos(y), 0.0 if two_d else x * z, 2 - z) for x, y, z in cc]
    empty = "empty" if two_d else None

    def bc(kind, fixed):
        out = "\nboundaryField\n{\n"
        out += "    sym\n    {\n        type            symmetryPlane;\n    }\n"
        out += "    outlet\n    {\n        type            fixedValue;\n        value           uniform %s;\n    }\n" % fixed
        out += "    bottom\n    {\n        type            zeroGradient;\n    }\n"
        out += "    top\n    {\n        type            fixedValue;\n        value           uniform %s;\n    }\n" % fixed
        if empty:
            out += "    frontAndBack\n    {\n        type            empty;\n    }\n"
        else:
            out += "    frontAndBack\n    {\n        type            zeroGradient;\n    }\n"
        return out + "}\n"

    def internal(kind, vals):
        if kind == "scalar":
            items = "\n".join(num(round(v, 12)) for v in vals)
        else:
            items = "\n".join(vec(tuple(round(c, 12) for c in v)) for v in vals)
        return "\ndimensions      [0 0 0 0 0 0 0];\n\ninternalField   nonuniform List<%s> \n%d\n(\n%s\n)\n;\n" % (kind, len(vals), items)

    d = os.path.join(case, time)
    write(os.path.join(d, "T"), "volScalarField", loc, "T", internal("scalar", t) + bc("scalar", "1.5"))
    write(os.path.join(d, "U"), "volVectorField", loc, "U", internal("vector", u) + bc("vector", "(0.5 -0.25 0)"))
    tt = [v * 0.5 - 1 for v in t]
    write(os.path.join(d, "Tb"), "volScalarField", loc, "Tb", internal("scalar", tt) + bc("scalar", "-2"))
    if with_sig:
        write(os.path.join(d, "sig"), "volSymmTensorField", loc, "sig",
              internal("symmTensor", s) + bc("symmTensor", "(1 0 0 2 0 3)"))


def time_f(time):
    return float(time)


CONTROL = """
application     foamPostProcess;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
purgeWrite      0;
writeFormat     ascii;
writePrecision  {prec};
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;
"""

SCHEMES = """
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
"""


def sets_dict(interp, fields, sets):
    body = "\ntype            sets;\nlibs            (\"libsampling.so\");\n"
    body += "interpolationScheme %s;\nsetFormat       raw;\nwriteControl    writeTime;\n" % interp
    body += "fields          (%s);\nsets\n{\n" % " ".join(fields)
    for name, typ, axis, start, end, n in sets:
        body += "    %s\n    {\n        type    %s;\n" % (name, typ)
        if axis:
            body += "        axis    %s;\n" % axis
        body += "        start   %s;\n        end     %s;\n" % (vec(start), vec(end))
        if n:
            body += "        nPoints %d;\n" % n
        body += "    }\n"
    return body + "}\n"


def make_case(out, name, two_d, prec):
    case = os.path.join(out, name)
    if two_d:
        m = mesh(9, 7, 1, (2.0, 1.0, 0.1), True, 0.06)
        z = 0.05
    else:
        m = mesh(6, 5, 4, (2.0, 1.0, 1.0), False, 0.07)
        z = 0.43
    write_mesh(case, m)
    write(os.path.join(case, "system", "controlDict"), "dictionary", "system", "controlDict", CONTROL.format(prec=prec))
    write(os.path.join(case, "system", "fvSchemes"), "dictionary", "system", "fvSchemes", SCHEMES)
    write(os.path.join(case, "system", "fvSolution"), "dictionary", "system", "fvSolution", "\n")
    write_fields(case, "0", m, two_d, False)
    write_fields(case, "1", m, two_d, True)
    lines = [
        ("uni", "lineUniform", "x", (0.0, 0.31, z), (2.0, 0.37, z), 23),
        ("unid", "lineUniform", "distance", (0.11, 0.02, z), (1.93, 0.97, z), 17),
        ("unixyz", "lineUniform", "xyz", (0.0, 0.5, z), (0.0, 0.9, z), 6),
        ("unidef", "lineUniform", None, (0.3, 0.0, z), (0.4, 1.0, z), 9),
        ("outside", "lineUniform", "y", (0.7, -0.4, z), (0.75, 1.3, z), 13),
        ("fc", "lineFace", "x", (0.0, 0.43, z), (2.0, 0.61, z), 0),
        ("cl", "lineCell", "y", (0.83, 0.0, z), (1.27, 1.0, z), 0),
        ("clf", "lineCellFace", "distance", (0.05, 0.15, z), (1.95, 0.85, z), 0),
        ("clfout", "lineCellFace", "x", (-0.5, 0.52, z), (2.5, 0.48, z), 0),
    ]
    if not two_d:
        lines.append(("diag", "lineCell", "xyz", (0.02, 0.03, 0.04), (1.97, 0.96, 0.95), 0))
        lines.append(("diagu", "lineUniform", "z", (0.6, 0.4, 0.0), (0.6, 0.4, 1.0), 11))
    funcs = {
        "setsCell": ("cell", ["T", "U", "Tb"], lines),
        "setsCellPoint": ("cellPoint", ["U", "Tb", "T"], lines),
        "setsCellPointFace": ("cellPointFace", ["T", "U"], lines),
        "setsTensor": ("cell", ["sig", "T"], lines[:3]),
        "setsMissing": ("cellPoint", ["T", "nosuch", "U"], lines[:2]),
    }
    for fn, (interp, fields, sets) in funcs.items():
        write(os.path.join(case, "system", fn), "dictionary", "system", fn, sets_dict(interp, fields, sets))
    # the last probe lies outside the mesh (a warning, -vGreat values)
    probes = [(0.13, 0.21, z), (1.71, 0.88, z), (0.97, 0.52, z), (1.999, 0.001, z), (0.5, 0.75, z), (2.7, 0.4, z)]
    body = "\ntype            probes;\nlibs            (\"libsampling.so\");\n"
    body += "fields          (T U Tb);\nprobeLocations\n(\n"
    body += "".join("    %s\n" % vec(p) for p in probes) + ");\n"
    write(os.path.join(case, "system", "probesCell"), "dictionary", "system", "probesCell", body)


def main():
    out = sys.argv[1]
    make_case(out, "box3d", False, 8)
    make_case(out, "slab2d", True, 6)


if __name__ == "__main__":
    main()
