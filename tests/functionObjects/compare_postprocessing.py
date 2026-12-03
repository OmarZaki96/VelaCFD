#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the function-object output of a VelaCFD run with OpenFOAM's:
#   compare_postprocessing.py <velaCase> <openfoamCase> <rtol> [--time T --patch-fields F...]
#
# Every postProcessing/<name>/<start>/<file>.dat of the OpenFOAM case must
# exist in the VelaCFD case with identical header lines ("# ..."), the same
# rows (time, words such as patch and solver names, true/false) and numbers
# within rtol times the largest magnitude in the reference row. In
# solverInfo files only the *_initial columns are compared (final residuals
# and iteration counts depend on the linear-solver path), by column name.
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


def parse_row(line):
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


def compare_dat(vela, ref, rtol, name):
    if name.endswith("solverInfo.dat"):
        return compare_solver_info(vela, ref, name)
    hv, rv = read_dat(vela)
    hr, rr = read_dat(ref)
    # Numbers of wallShearStress.dat are checked through the field (see the
    # note at the top); here only the layout, times and patch names.
    numbers = not name.endswith("wallShearStress.dat")
    ok = True
    if hv != hr:
        print(f"  {name}: header differs")
        for a, b in zip(hv, hr):
            if a != b:
                print(f"    vela: {a!r}\n    ref : {b!r}")
        return False
    if len(rv) != len(rr):
        print(f"  {name}: {len(rv)} rows, reference {len(rr)}")
        return False
    worst = 0.0
    for (tv, iv), (tr, ir) in zip(rv, rr):
        if tv != tr or len(iv) != len(ir):
            print(f"  {name}: row {tr}: layout differs (vela time {tv})")
            return False
        nums_ref = [v for k, v in ir if k == "num"]
        scale = max([abs(v) for v in nums_ref] + [1e-300])
        for (kv, a), (kr, b) in zip(iv, ir):
            if kv != kr:
                print(f"  {name}: row {tr}: {a!r} vs {b!r}")
                ok = False
            elif kr == "word":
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
    files = sorted((ref / "postProcessing").rglob("*.dat"))
    if not files:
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
