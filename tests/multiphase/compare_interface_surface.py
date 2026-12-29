#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the output of a surfaces function object with `type interface`
# surfaces (OpenFOAM v2412 geometricVoF) between a VelaCFD case and stored
# OpenFOAM results:
#   compare_interface_surface.py <velaPostProcessing> <refPostProcessing> <rtol>
#
# raw files go through compare_postprocessing.py's raw reader (headers
# exactly, rows within rtol of the row scale). vtp files (XML PolyData):
# the tag lines must agree exactly, except the point count; every polygon
# must have the same corners in the same cyclic order; and each data array
# must agree within rtol of its largest value. The interface polygons do
# not share points. v2412 orders the corners of each polygon by their angle
# about the face centre, so where two corners lie at -180 and +180 degrees
# round-off decides which one comes first, and whether both are kept (the
# first corner is then repeated at the end). The comparison therefore drops
# a last corner equal to the first and starts every polygon at its smallest
# corner.
import base64
import re
import struct
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "functionObjects"))
import compare_postprocessing as cp  # noqa: E402

PATTERN = r"<DataArray type='(\w+)' Name='([^']+)'([^>]*)format='(\w+)'>(.*?)</DataArray>"


def read_vtp(path):
    text = open(path).read()
    tags = [re.sub(r"NumberOfPoints='\d+'", "NumberOfPoints=''", ln.strip())
            for ln in text.splitlines() if ln.strip().startswith("<")]
    data = {}
    for m in re.finditer(PATTERN, text, re.S):
        typ, name, attrs, fmt, body = m.groups()
        nc = re.search(r"NumberOfComponents='(\d+)'", attrs)
        nc = int(nc.group(1)) if nc else 1
        if fmt == "binary":
            raw = base64.b64decode(body.strip())[8:]
            code = {"Float32": "f", "Float64": "d", "Int32": "i", "Int64": "q"}[typ]
            vals = list(struct.unpack("<" + code * (len(raw) // struct.calcsize(code)), raw))
        else:
            vals = [float(x) if typ.startswith("Float") else int(x) for x in body.split()]
        data[name] = [vals[i:i + nc] for i in range(0, len(vals), nc)]
    pts = [tuple(p) for p in data.get("Points", [])]
    conn = [c[0] for c in data.get("connectivity", [])]
    polys, start = [], 0
    for (end,) in data.get("offsets", []):
        poly = [pts[v] for v in conn[start:end]]
        start = end
        if len(poly) > 1 and poly[-1] == poly[0]:
            poly.pop()
        if poly:
            m = poly.index(min(poly))
            poly = poly[m:] + poly[:m]
        polys.append(poly)
    arrays = {k: v for k, v in data.items() if k not in ("Points", "connectivity", "offsets")}
    return tags, polys, arrays


def compare_vtp(vela, ref, rtol, name):
    tv, pv, av = read_vtp(vela)
    tr, pr, ar = read_vtp(ref)
    if tv != tr:
        print(f"  {name}: tag lines differ")
        for a, b in zip(tv, tr):
            if a != b:
                print(f"    vela: {a!r}\n    ref : {b!r}")
        return False
    if len(pv) != len(pr):
        print(f"  {name}: {len(pv)} polygons, reference {len(pr)}")
        return False
    scale = max((abs(x) for poly in pr for p in poly for x in p), default=1.0)
    worst = 0.0
    for k, (a, b) in enumerate(zip(pv, pr)):
        if len(a) != len(b):
            print(f"  {name}: polygon {k} has {len(a)} corners, reference {len(b)}")
            return False
        for p, q in zip(a, b):
            worst = max(worst, max(abs(x - y) for x, y in zip(p, q)) / scale)
    ok = worst <= max(rtol, 1e-6)  # Float32 corners
    for key in ar:
        if key not in av or len(av[key]) != len(ar[key]):
            print(f"  {name}: array {key} missing or of another size")
            return False
        s = max((abs(x) for t in ar[key] for x in t), default=0.0) or 1.0
        d = max((abs(x - y) for t, u in zip(av[key], ar[key]) for x, y in zip(t, u)), default=0.0) / s
        if d > max(rtol, 1e-6):
            print(f"  {name}: array {key} differs (relative {d:.1e})")
            ok = False
        worst = max(worst, d)
    print(f"  {name}: {len(pr)} polygons, {'OK' if ok else 'FAILED'} (max relative difference {worst:.1e})")
    return ok


def main():
    vela, ref, rtol = Path(sys.argv[1]), Path(sys.argv[2]), float(sys.argv[3])
    files = sorted(f for f in ref.rglob("*") if f.is_file() and f.suffix in (".raw", ".vtp"))
    if not files:
        print("  no reference files")
        return 1
    ok = True
    for f in files:
        rel = f.relative_to(ref)
        if not (vela / rel).exists():
            print(f"  {rel}: missing in the VelaCFD case")
            ok = False
            continue
        if f.suffix == ".vtp":
            ok = compare_vtp(vela / rel, f, rtol, str(rel)) and ok
        else:
            ok = cp.compare_dat(vela / rel, f, rtol, str(rel)) and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
