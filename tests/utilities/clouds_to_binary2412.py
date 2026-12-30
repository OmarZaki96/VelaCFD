# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Rewrites the ASCII cloud files of processor<p>/0.1/lagrangian/kinematicCloud
# (reconstruct_par_clouds2412_validation.sh) in OpenFOAM v2412's binary
# layout (label 32, scalar 64 bits) and adds a second cloud without
# particles, referredParticleCloud, as parallel collision runs leave one.
#
# Usage: python3 clouds_to_binary2412.py <case>

import os
import re
import struct
import sys

d = sys.argv[1]
SEP = b"// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //\n"
FOOT = b"\n\n// ************************************************************************* //\n"


def split(path):
    t = open(path).read()
    head = t[: t.index("// * * *")]
    body = t[t.index("\n", t.index("// * * *")) + 1 : t.rindex("// ****")]
    body = "\n".join(l for l in body.splitlines() if not l.strip().startswith("//"))
    return head, body


def items(body):
    """The top-level items of an ASCII list, as text."""
    i = body.index("(")
    depth, out, cur = 0, [], ""
    for ch in body[i + 1 : body.rindex(")")]:
        if ch == "(":
            depth += 1
        if ch == ")":
            depth -= 1
        if depth == 0 and ch in " \n":
            if cur.strip():
                out.append(cur.strip())
            cur = ""
        else:
            cur += ch
    if cur.strip():
        out.append(cur.strip())
    return out


def nums(x):
    return [float(v) for v in x.replace("(", " ").replace(")", " ").split()]


def raw(vals, label):
    return b"".join(struct.pack("<i", int(v)) if label else struct.pack("<d", v) for v in vals)


def write(path, head, data):
    head = head.replace("format      ascii;", "format      binary;")
    open(path, "wb").write(head.encode() + SEP + data + FOOT)


for p in range(2):
    c = f"{d}/processor{p}/0.1/lagrangian/kinematicCloud"
    for f in sorted(os.listdir(c)):
        head, body = split(f"{c}/{f}")
        cls = re.search(r"class\s+(\S+);", head).group(1)
        it = items(body)
        if f == "coordinates":
            # (One particle per line: "(a b c d) cell face tetPt".)
            inner = body[body.index("(") + 1 : body.rindex(")")]
            it = [l.strip() for l in inner.splitlines() if l.strip()]
            data = b"\n" + str(len(it)).encode() + b"\n(\n"
            for x in it:
                v = nums(x)
                data += b"(" + raw(v[:4], False) + raw(v[4:], True) + b")\n"
            write(f"{c}/{f}", head, data + b")\n")
        elif cls.endswith("FieldField"):
            off, vals = [0], []
            for x in it:
                n = int(x[: x.index("(")])
                inner = x[x.index("(") + 1 : x.rindex(")")]
                if "(" in inner:
                    sub = [nums(y) for y in re.findall(r"\([^()]*\)", inner)]
                else:
                    sub = [[float(y)] for y in inner.split()]
                vals += sub
                off.append(off[-1] + n)
            label = cls.startswith("label")
            head = head.replace(cls, cls[: -len("FieldField")] + "FieldCompactField")
            data = b"\n\n" + str(len(off)).encode() + b"\n(" + raw(off, True) + b")\n"
            data += str(len(vals)).encode() + b"\n(" + b"".join(raw(v, label) for v in vals) + b")"
            write(f"{c}/{f}", head, data)
        else:
            label = cls.startswith("label")
            data = b"\n\n" + str(len(it)).encode() + b"\n(" + b"".join(raw(nums(x), label) for x in it) + b")"
            write(f"{c}/{f}", head, data)
    e = f"{d}/processor{p}/0.1/lagrangian/referredParticleCloud"
    os.makedirs(e, exist_ok=True)

    def h(cls, obj):
        return (
            "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       " + cls + ";\n"
            '    location    "0.1/lagrangian/referredParticleCloud";\n    object      ' + obj + ";\n}\n"
        )

    write(f"{e}/coordinates", h("Cloud<basicKinematicCollidingParcel>", "coordinates"), b"\n0\n(\n)\n")
    write(f"{e}/positions", h("Cloud<basicKinematicCollidingParcel>", "positions"), b"\n0\n(\n)\n")
    write(f"{e}/d", h("scalarField", "d"), b"\n\n0\n")
    write(
        f"{e}/collisionRecordsPairAccessed",
        h("labelFieldCompactField", "collisionRecordsPairAccessed"),
        b"\n\n1\n(" + raw([0], True) + b")\n0\n",
    )
