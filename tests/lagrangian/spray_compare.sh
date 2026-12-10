# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Spray cloud comparisons shared by spray_validation.sh and
# spray_dym_validation.sh (sourced). Needs COMPARE (compare_cloud.py),
# CLOUD and FIELDS set by the caller.

# Per-step cloud summary numbers (the momentum and energy lines included).
compareSummary() {  # of-log vela-log tol
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
def nums(p):
    out, on = [], False
    for line in open(p):
        if line.startswith("Cloud: ") and "injector" not in line:
            on = True
        elif line.startswith(("ExecutionTime", "Timing", "diagonal", "DILU", "DIC", "smooth", "GAMG", "PIMPLE",
                              "Solving", "Courant", "deltaT", "Time =", "T gas", "rho ")):
            on = False
        elif on and line.strip():
            out.append((line.strip().split("=")[0].strip(),
                        [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", line)]))
    return out
a, b = nums(sys.argv[1]), nums(sys.argv[2])
if len(a) != len(b) or not a:
    sys.exit("cloud summaries differ in length: %d vs %d lines" % (len(a), len(b)))
# SprayCloud::penetration is discontinuous: OpenFOAM interpolates between
# the parcel where the cumulative mass crosses the limit and the next one, so
# a round-off change of a parcel mass that moves the crossing to the
# neighbouring parcel makes it jump by a fraction of the parcel spacing
# It is compared to 1e-2.
worst, worstLine, worstPen, worstLoose, nLoose = 0.0, "", 0.0, 0.0, 0
loose = False
for (lx, x), (ly, y) in zip(a, b):
    if len(x) != len(y) or lx != ly:
        sys.exit("cloud summary lines differ: %s %s vs %s %s" % (lx, x, ly, y))
    if lx == "Current number of parcels":
        # A parcel at the critical temperature vanishes at its next
        # sub-step; a round-off sub-step of ~1e-21 s (stepFraction
        # 1 - 1e-16) can move that one step (seen on the CI runner). In a
        # step where the counts differ by one, the number-weighted means
        # (D10, D32, average particles per parcel) differ by ~1/nParcels:
        # that step is compared to 1e-3.
        loose = x != y and abs(x[0] - y[0]) <= 1
        nLoose += loose
        if loose:
            continue
    # Vector lines (momentum) relative to their largest component: a
    # component near zero carries the round-off of the others.
    scale = max([abs(t) for t in x + y] + [1e-300])
    for u, v in zip(x, y):
        r = abs(u - v) / (scale if lx == "Linear momentum" else max(abs(u), abs(v), 1e-300))
        if lx.startswith("Liquid penetration"):
            worstPen = max(worstPen, r)
        elif loose:
            worstLoose = max(worstLoose, r)
        elif r > worst:
            worst, worstLine = r, lx
print("cloud summary: %d lines, max relative difference %.3e (%s), penetration %.3e, %d step(s) one parcel "
      "apart (max %.3e)" % (len(a), worst, worstLine, worstPen, nLoose, worstLoose))
sys.exit(0 if worst <= float(sys.argv[3]) and worstPen <= max(1e-2, float(sys.argv[3]))
         and worstLoose <= max(1e-3, float(sys.argv[3])) else 1)
PY
}
# Carrier fields (internal values) to a tolerance relative to each field's
# largest value.
compareCarrier() {  # of-time-dir vela-time-dir tol
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
def read(p):
    s = open(p).read()
    i = s.index("internalField")
    m = re.match(r"internalField\s+uniform\s+([^;]+);", s[i:])
    if m:
        return [float(x) for x in m.group(1).strip("()").split()]
    j = s.index("(", i)
    body = s[j + 1:s.index("\n)", j)]
    return [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", body)]
worst = 0.0
import os
for f in ("U", "T", "p", "rho", "phi", "k", "epsilon", "C7H16", "O2", "N2", "CO2", "H2O"):
    if not os.path.exists(sys.argv[2] + "/" + f) and f in ("CO2", "H2O"):
        continue
    a, b = read(sys.argv[1] + "/" + f), read(sys.argv[2] + "/" + f)
    if len(a) != len(b):
        if len(a) in (1, 3):
            a = a * (len(b) // len(a))
        elif len(b) in (1, 3):
            b = b * (len(a) // len(b))
    if len(a) != len(b):
        sys.exit("carrier %s: %d vs %d values" % (f, len(a), len(b)))
    scale = max([abs(x) for x in a] + [1e-300])
    d = max(abs(x - y) for x, y in zip(a, b)) / scale
    print("carrier %-8s max difference %.3e of its largest value %.3e" % (f, d, scale))
    worst = max(worst, d)
sys.exit(0 if worst <= float(sys.argv[3]) else 1)
PY
}
# Cloud source fields, each to a tolerance relative to its largest value.
compareSources() {  # of-time-dir vela-time-dir tol
    python3 - "$1" "$2" "$3" "$CLOUD" <<'PY'
import glob, os, re, sys
def read(p):
    s = open(p).read()
    s = s[s.index("value"):]
    m = re.match(r"value\s+uniform\s+\(?([^;()]+)\)?;", s)
    if m:
        return [float(x) for x in m.group(1).split()], True
    body = s[s.index("(") + 1:s.rindex(")")]
    return [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", body)], False
names = sorted(os.path.basename(p) for p in glob.glob(sys.argv[1] + "/" + sys.argv[4] + ":*"))
worst = 0.0
for n in names:
    (a, ua), (b, ub) = read(sys.argv[1] + "/" + n), read(sys.argv[2] + "/" + n)
    if ua and not ub:
        a = a * (len(b) // len(a))
    if ub and not ua:
        b = b * (len(a) // len(b))
    if len(a) != len(b):
        sys.exit("%s: %d vs %d values" % (n, len(a), len(b)))
    scale = max([abs(x) for x in a] + [1e-300])
    d = max(abs(x - y) for x, y in zip(a, b)) / scale if scale > 1e-300 else max(abs(y) for y in b)
    print("source %-28s max difference %.3e of its largest value %.3e" % (n, d, scale))
    worst = max(worst, d)
if not names:
    sys.exit("no cloud source fields in " + sys.argv[1])
sys.exit(0 if worst <= float(sys.argv[3]) else 1)
PY
}
# Tolerances of compareTime/compareCase (parcels, carrier, sources, summary).
TOLP=1e-8 TOLC=1e-9 TOLS=1e-8 TOLSUM=1e-8
compareTime() {  # of-case vela-case time
    local ok=0
    echo "-- $(basename "$2"), t = $3"
    python3 "$COMPARE" "$1/$3/lagrangian/$CLOUD" "$2/$3/lagrangian/$CLOUD" "$TOLP" "$FIELDS" || ok=1
    python3 "$COMPARE" "$1/$3/lagrangian/$CLOUD" "$2/$3/lagrangian/$CLOUD" 0.25 tMom || ok=1
    compareCarrier "$1/$3" "$2/$3" "$TOLC" || ok=1
    compareSources "$1/$3" "$2/$3" "$TOLS" || ok=1
    return $ok
}
