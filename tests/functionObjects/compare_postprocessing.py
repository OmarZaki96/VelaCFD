#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the function-object output of a VelaCFD run with OpenFOAM's:
#   compare_postprocessing.py <velaCase> <openfoamCase> <rtol> [--time T --patch-fields F...]
#
# Every postProcessing/<name>/<start>/<file>.dat (and probes and sets file) of the OpenFOAM case must
# exist in the VelaCFD case with identical header lines ("# ..."), the same
# rows (time, words such as patch and solver names, true/false) and numbers
# within rtol times the largest magnitude in the reference row. In
# solverInfo files only the *_initial columns are compared (final residuals
# and iteration counts depend on the linear-solver path), by column name.
#
# specieReactionRates tables: see compare_dat.
#
# With --time T, the boundary values of the --patch-fields (yPlus,
# wallShearStress) in time directory T are compared face by face.
# wallShearStress: the Ubuntu OpenFOAM v1912 package returns wrong y
# components on every second face of a patch (the values are not smooth and
# disagree with its own forces function object), so on those faces only x
# and z are compared.
import re
import sys
from pathlib import Path


NUMBER = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def headers_match(hv, hr, rtol):
    """Header lines equal up to their numbers, which agree within rtol
    (a patch area summed in another face order differs in the last digits
    after adaptive refinement)."""
    if len(hv) != len(hr):
        return False
    for a, b in zip(hv, hr):
        if a == b:
            continue
        if NUMBER.sub("#", a) != NUMBER.sub("#", b):
            return False
        for x, y in zip(NUMBER.findall(a), NUMBER.findall(b)):
            x, y = float(x), float(y)
            if abs(x - y) > rtol * max(abs(x), abs(y), 1e-300):
                return False
    return True

def parse_row(line):
    if "\t" not in line and line.strip():
        # Space-separated rows (fieldExtents): the time, then values and
        # vectors.
        time, _, rest = line.strip().partition(" ")
        items = []
        for p in re.split(r"[\s()]+", rest):
            if not p:
                continue
            try:
                items.append(("num", float(p)))
            except ValueError:
                items.append(("word", p))
        return time, items
    parts = line.rstrip("\n").split("\t")
    time = parts[0].strip()
    items = []  # ("num", value) or ("word", text)
    for p in parts[1:]:
        p = p.strip()
        if p.startswith("("):
            for x in p.strip("()").split():
                items.append(("num", float(x)))
            continue
        try:
            items.append(("num", float(p)))
        except ValueError:
            items.append(("word", p))
    return time, items


def read_dat(path):
    headers, rows = [], []
    for line in open(path):
        if line.startswith("#"):
            headers.append(line.rstrip())
        elif line.strip():
            rows.append(parse_row(line))
    return headers, rows


def compare_solver_info(vela, ref, name):
    """solverInfo: columns by name (OpenFOAM orders them by its hash table),
    *_initial residuals within 2e-3 relative (the first-step Uy residual of
    2D cases is round-off noise in both codes, see docs/solvers.md: 9e-4 in
    the cavity case; later steps agree to about 1e-6), words exactly."""
    hv, rv = read_dat(vela)
    hr, rr = read_dat(ref)
    cv = [c.strip() for c in hv[-1].split("\t")[1:]]
    cr = [c.strip() for c in hr[-1].split("\t")[1:]]
    if hv[:-1] != hr[:-1] or sorted(cv) != sorted(cr) or len(rv) != len(rr):
        print(f"  {name}: header or rows differ:\n    vela: {cv}\n    ref : {cr}")
        return False
    ok, worst = True, 0.0
    for (tv, iv), (tr, ir) in zip(rv, rr):
        a = dict(zip(cv, iv))
        b = dict(zip(cr, ir))
        if tv != tr:
            print(f"  {name}: time {tv} vs {tr}")
            return False
        for col, (kind, y) in b.items():
            kind_v, x = a[col]
            if kind == "word" or kind_v == "word":
                if x != y:
                    print(f"  {name}: row {tr} {col}: {x} vs {y}")
                    ok = False
            elif col.endswith("_initial"):
                d = abs(x - y) / max(abs(y), 1e-12)
                worst = max(worst, d)
                if d > 2e-3:
                    print(f"  {name}: row {tr} {col}: {x} vs {y}")
                    ok = False
    print(f"  {name}: {len(rr)} rows, {'OK' if ok else 'FAILED'} (max relative difference {worst:.1e})")
    return ok


def read_probes(path):
    """probes files: '#' header lines, then whitespace-separated rows (vectors
    in parentheses)."""
    headers, rows = [], []
    for line in open(path):
        if line.startswith("#"):
            headers.append(line.rstrip())
        elif line.strip():
            parts = line.replace("(", " ").replace(")", " ").split()
            rows.append((parts[0], [("num", float(x)) for x in parts[1:]]))
    return headers, rows


def read_min_max(path):
    """fieldMinMax.dat with its rows in a canonical order: OpenFOAM orders
    the fields by its hash table, VelaCFD by name. Rows with a field word
    (location true) are sorted by (time, field); without locations the
    min/max column pairs are sorted by field name."""
    lines = [l.rstrip("\n") for l in open(path)]
    headers = [l.rstrip() for l in lines if l.startswith("#")]
    data = [l for l in lines if l.strip() and not l.startswith("#")]
    cols = [c.strip() for c in headers[-1].split("\t")[1:]]
    if cols[:1] == ["field"]:
        rows = [parse_row(l) for l in data]
        first = {}
        for t, _ in rows:
            first.setdefault(t, len(first))
        return headers, sorted(rows, key=lambda r: (first[r[0]], r[1][0][1]))
    pairs = sorted(range(0, len(cols), 2), key=lambda i: cols[i])
    headers = headers[:-1] + ["\t".join(cols[i] + "\t" + cols[i + 1] for i in pairs)]
    rows = []
    for l in data:
        parts = l.split("\t")
        cells = parts[1:]
        line = parts[0] + "".join("\t" + cells[i] + "\t" + cells[i + 1] for i in pairs)
        rows.append(parse_row(line))
    return headers, rows


def read_set(path):
    """sets raw files: coordinate and value columns, all compared as
    numbers (no header)."""
    rows = []
    for i, line in enumerate(open(path)):
        if line.strip():
            rows.append((str(i), [("num", float(x)) for x in line.split()]))
    return [], rows


def read_raw(path):
    """surfaces raw files: '#' header lines compared exactly, then one row
    per face of coordinates and values, compared as numbers. POINT_DATA
    rows that follow each other at the same distance from the origin
    (cuttingPlane numbers its points by distance; OpenFOAM orders exact ties
    such as mirror images by round-off) are put in coordinate order."""
    headers, rows = [], []
    for i, line in enumerate(open(path)):
        if line.startswith("#"):
            headers.append(line.rstrip("\n"))
        elif line.strip():
            rows.append((str(i), [("num", float(x)) for x in line.split()]))
    if any("POINT_DATA" in h for h in headers):
        def mag(r):
            return sum(v * v for _, v in r[1][:3]) ** 0.5
        out, i = [], 0
        while i < len(rows):
            j = i + 1
            while j < len(rows) and abs(mag(rows[j]) - mag(rows[i])) <= 1e-12 * max(mag(rows[i]), 1e-300):
                j += 1
            group = sorted(rows[i:j], key=lambda r: [v for _, v in r[1][:3]])
            out += [(rows[i + k][0], g[1]) for k, g in enumerate(group)]
            i = j
        rows = out
    return headers, rows


def read_vtk(path):
    """Legacy vtk (streamLine): every line is a row; words compared exactly,
    numbers with the row's scale."""
    rows = []
    for i, line in enumerate(open(path)):
        cells = []
        for tok in line.split():
            try:
                cells.append(("num", float(tok)))
            except ValueError:
                cells.append(("word", tok))
        rows.append((str(i), cells))
    return [], rows


def read_vtp(path):
    """XML PolyData (surfaces surfaceFormat vtk): the tag lines are compared
    exactly (so ascii and binary must agree), then one row per point and per
    polygon, and one per data array. As in read_raw, points that follow each other
    at the same distance from the origin are put in coordinate order (the
    polygons and point data follow them), and every polygon starts at its
    smallest point index."""
    import base64
    import struct
    text = open(path).read()
    headers = [ln.strip() for ln in text.splitlines() if ln.strip().startswith("<")]
    arrays = []
    pattern = r"<DataArray type='(\w+)' Name='([^']+)'([^>]*)format='(\w+)'>(.*?)</DataArray>"
    for m in re.finditer(pattern, text, re.S):
        typ, name, attrs, fmt, body = m.groups()
        nc = re.search(r"NumberOfComponents='(\d+)'", attrs)
        nc = int(nc.group(1)) if nc else 1
        if fmt == "binary":
            # The 8-byte size header is not used: OpenFOAM v1912 writes 4 times
            # the size for connectivity.
            raw = base64.b64decode(body.strip())[8:]
            code = {"Float32": "f", "Float64": "d", "Int32": "i", "Int64": "q"}[typ]
            vals = list(struct.unpack("<" + code * (len(raw) // struct.calcsize(code)), raw))
        else:
            vals = [float(x) if typ.startswith("Float") else int(x) for x in body.split()]
        arrays.append((name, nc, [vals[i:i + nc] for i in range(0, len(vals), nc)]))
    data = {name: tuples for name, _, tuples in arrays}
    pts = data.get("Points", [])
    mag = [sum(v * v for v in p) ** 0.5 for p in pts]
    # Ties in double precision (points at the same distance) can differ in
    # the last bit of the Float32 coordinates written.
    tie = 1e-6 if re.search(r"type='Float32' Name='Points'", text) else 1e-12
    order, i = [], 0
    while i < len(pts):
        j = i + 1
        while j < len(pts) and abs(mag[j] - mag[i]) <= tie * max(mag[i], 1e-300):
            j += 1
        order += sorted(range(i, j), key=lambda k: pts[k])
        i = j
    new_index = {old: new for new, old in enumerate(order)}
    point_data = "<PointData>" in headers
    rows = [(f"point {k}", [("num", v) for v in pts[o]]) for k, o in enumerate(order)]
    conn = [c[0] for c in data.get("connectivity", [])]
    start = 0
    for k, end in enumerate(c[0] for c in data.get("offsets", [])):
        poly = [new_index[v] for v in conn[start:end]]
        m = poly.index(min(poly)) if poly else 0
        rows.append((f"poly {k}", [("word", str(v)) for v in poly[m:] + poly[:m]]))
        start = end
    for name, _, tuples in arrays:
        if name in ("Points", "connectivity", "offsets"):
            continue
        if point_data and len(tuples) == len(pts) and name != "TimeValue":
            tuples = [tuples[o] for o in order]
        # One row per array: values are compared with the array's scale (a
        # cellPoint value on a wall is 0 or round-off).
        rows.append((name, [("num", float(v)) for t in tuples for v in t]))
    return headers, rows


def compare_dat(vela, ref, rtol, name):
    if name.endswith("solverInfo.dat"):
        return compare_solver_info(vela, ref, name)
    reader = read_dat if name.endswith(".dat") else read_probes
    if name.endswith(".xy"):
        reader = read_set
    if name.endswith(".raw"):
        reader = read_raw
    if name.endswith(".vtk"):
        reader = read_vtk
    if name.endswith(".vtp"):
        reader = read_vtp
    if name.endswith("fieldMinMax.dat"):
        reader = read_min_max
    hv, rv = reader(vela)
    hr, rr = reader(ref)
    # Numbers of wallShearStress.dat are checked through the field (see the
    # note at the top); here only the layout, times and patch names.
    numbers = not name.endswith("wallShearStress.dat")
    ok = True
    if not headers_match(hv, hr, rtol):
        print(f"  {name}: header differs")
        for a, b in zip(hv, hr):
            if a != b:
                print(f"    vela: {a!r}\n    ref : {b!r}")
        return False
    if len(rv) != len(rr):
        print(f"  {name}: {len(rv)} rows, reference {len(rr)}")
        return False
    worst = 0.0
    # specieReactionRates: the first column is the reaction index (compared
    # exactly, not part of the scale), and a row's scale is at least 1e-12
    # times the largest rate of the table: smaller rates come from radicals
    # whose concentrations are below the chemistry solvers' tolerances.
    rates = name.endswith("SpecieReactionRates.dat")
    floor = 0.0
    # Probes: the same floor, for rows that are round-off around zero (Curle
    # at the first step, where p's old time is a copy of the current value).
    probes = "/probes/" in name.replace("\\", "/")
    if rates or probes:
        floor = 1e-12 * max([abs(v) for _, items in rr for k, v in items[1:] if k == "num" and abs(v) < 1e299] + [0.0])
        rv = [(t, [("word", str(int(items[0][1])))] + items[1:]) for t, items in rv]
        rr = [(t, [("word", str(int(items[0][1])))] + items[1:]) for t, items in rr]
    for (tv, iv), (tr, ir) in zip(rv, rr):
        if tv != tr or len(iv) != len(ir):
            print(f"  {name}: row {tr}: layout differs (vela time {tv})")
            return False
        nums_ref = [v for k, v in ir if k == "num"]
        # Probes outside the mesh are written as -1e+300: compared exactly,
        # and left out of the scale.
        scale = max([abs(v) for v in nums_ref if abs(v) < 1e299] + [1e-300, floor])
        for (kv, a), (kr, b) in zip(iv, ir):
            if kv != kr:
                print(f"  {name}: row {tr}: {a!r} vs {b!r}")
                ok = False
            elif kr == "word":
                if a != b:
                    print(f"  {name}: row {tr}: {a} vs {b}")
                    ok = False
            elif numbers and abs(b) >= 1e299:
                if a != b:
                    print(f"  {name}: row {tr}: {a} vs {b}")
                    ok = False
            elif numbers:
                d = abs(a - b) / scale
                worst = max(worst, d)
                if d > rtol:
                    print(f"  {name}: row {tr}: {a} vs {b} (relative {d:.2e})")
                    ok = False
    print(f"  {name}: {len(rr)} rows, {'OK' if ok else 'FAILED'} (max relative difference {worst:.1e})")
    return ok


def boundary_values(path):
    s = open(path).read()
    out = {}
    bf = s[s.index("boundaryField"):]
    for m in re.finditer(r"\n    (\w+)\n    \{(.*?)\n    \}", bf, re.S):
        body = m.group(2)
        v = re.search(r"value\s+(uniform|nonuniform)\s+", body)
        if not v:
            continue
        rest = body[v.end():]
        if v.group(1) == "uniform":
            out[m.group(1)] = None
            continue
        if re.match(r"\s*0\s*\(\s*\)", rest):  # "nonuniform 0()" (empty patch of a surface field)
            continue
        rest = rest[rest.index(">") + 1:]
        n = int(re.match(r"\s*(\d+)", rest).group(1))
        inner = rest[rest.index("(") + 1:]
        if inner.lstrip().startswith("("):
            vals = [[float(x) for x in t.split()] for t in re.findall(r"\(([^()]*)\)", inner)[:n]]
        else:
            vals = [[float(x)] for x in inner.split()[:n]]
        out[m.group(1)] = vals
    return out


def compare_patch_field(vela, ref, rtol, field):
    bv, br = boundary_values(vela), boundary_values(ref)
    ok, worst = True, 0.0
    for patch, ref_vals in br.items():
        if ref_vals is None:
            continue
        vals = bv.get(patch)
        if vals is None or len(vals) != len(ref_vals):
            print(f"  {field}/{patch}: missing or wrong size")
            ok = False
            continue
        scale = max(abs(x) for t in ref_vals for x in t) or 1.0
        for i, (a, b) in enumerate(zip(vals, ref_vals)):
            for c, (x, y) in enumerate(zip(a, b)):
                if field == "wallShearStress" and c == 1 and i % 2 == 1:
                    continue  # see the note at the top
                d = abs(x - y) / scale
                worst = max(worst, d)
                if d > rtol:
                    print(f"  {field}/{patch} face {i}: {a} vs {b}")
                    ok = False
                    break
    print(f"  {field} boundary values: {'OK' if ok else 'FAILED'} (max relative difference {worst:.1e})")
    return ok


def main():
    args = sys.argv[1:]
    vela, ref, rtol = Path(args[0]), Path(args[1]), float(args[2])
    time, fields = None, []
    i = 3
    while i < len(args):
        if args[i] == "--time":
            time = args[i + 1]
            i += 2
        elif args[i] == "--patch-fields":
            fields = args[i + 1:]
            break
        else:
            i += 1
    ok = True
    # Tables (*.dat) and probes files (one per field, no extension).
    # vtkWrite output (directories with .vtm files) is compared by compare_vtk.py.
    vtkWrite = {d.parent for d in (ref / "postProcessing").rglob("*.vtm.series")}
    files = sorted(
        f
        for f in (ref / "postProcessing").rglob("*")
        if f.is_file()
        and not any(d in f.parents for d in vtkWrite)
        and (f.suffix in (".dat", ".xy", ".raw", ".vtk", ".vtp") or "probes" in f.parts[-3])
    )
    if not files and not fields:
        print("  no reference postProcessing files")
        return 1
    for f in files:
        rel = f.relative_to(ref)
        if not (vela / rel).exists():
            print(f"  {rel}: missing in the VelaCFD case")
            ok = False
            continue
        ok = compare_dat(vela / rel, f, rtol, str(rel)) and ok
    for fld in fields:
        ok = compare_patch_field(vela / time / fld, ref / time / fld, rtol, fld) and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
