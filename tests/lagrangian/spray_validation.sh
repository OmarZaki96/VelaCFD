#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of sprayFoam: VelaCFD (the `vela` command) against a real
# OpenFOAM installation on the aachenBomb tutorial (copied at run time), an
# n-heptane spray injected by a cone nozzle (Table flow rate, RosinRammler
# sizes) into 800 K air at 5 MPa, with SprayParcels two-way coupled to the
# carrier (psiReactionThermo, kEpsilon): liquidEvaporationBoil phase change,
# RanzMarshall heat transfer with the Bird correction, ReitzDiwakar breakup,
# sphereDrag, gravity, cellValueSourceCorrection on.
#
# Changes to the tutorial (the same in both codes):
#   - the mesh coarsened 41x41x100 -> 11x11x25 cells (CI time);
#   - chemistry off and combustionModel none (the spray only; the tutorial
#     reads CHEMKIN files, converted here with chemkinToFoam to OpenFOAM's
#     own format, which VelaCFD reads);
#   - every linear solver converged to 1e-14 (absolute), relTol 0, p with
#     PCG/DIC and the asymmetric equations with PBiCGStab/DILU (the
#     tutorial's relative tolerances make the result solver-dependent);
#   - ASCII output with 17 digits, the particleDistribution function object
#     removed.
#
# Cases:
#   full     1 ms (the first 80% of the injection, ~19,000 parcels injected,
#            ~1,800 left in the domain after evaporation), written
#            every 0.25 ms: the carrier (U, T, p, rho, species, k, epsilon,
#            phi) to 1e-9 of each field's largest value, every parcel by
#            origId (position, U, d, T, nParticle, Cp, rho, mass0, sigma, mu,
#            d0, Y, age, the spray state) to 1e-8, the cloud's source fields
#            to 1e-8 of their largest value, and the per-step cloud summary
#            (parcels, mass, penetration, D10/D32/Dmax) to 1e-8
#   plain    0.5 ms with breakup none, BirdCorrection false and
#            cellValueSourceCorrection off, compared as `full`
#   restart  restarted at 0.5 ms from OpenFOAM's own `full` output, to 1 ms,
#            compared as `full`
#   chem     the tutorial's chemistry (PaSR, seulex ODE with eps 0.05) on,
#            0.5 ms, before ignition: carrier (CO2, H2O included) and
#            sources to 1e-7, parcels to 1e-6, the summary to 1e-5 (the ODE
#            solutions agree to ~1e-9; the heat capacity of parcels near
#            the critical temperature amplifies that to ~1e-6)
#   ignition chemistry on, 2 ms (ignition at ~0.6 ms): max and mean T and
#            the CO2 mass at 1 and 2 ms to 5e-4 (they agree to ~1e-4). The
#            runs cannot stay together parcel by parcel through ignition:
#            a parcel that reaches the critical temperature is evaporated
#            whole at its next sub-step, and whether a step ends with one
#            more sub-step (stepFraction 1 - 1e-16 instead of 1, set by
#            round-off of the parcel velocity) decides the step in which it
#            vanishes. The PaSR model with Cmix 0.5 instead of 1 (1e-3 to
#            6e-3 apart) must fail this comparison.
#   etab     ETAB breakup (k1 0.25, k2 0.15, WeTransition 80), written every
#            20 steps to 0.26 ms, compared as `full`; k1 0.25025 must fail.
#            With the tutorial's adjustableRunTime writes a parcel takes a
#            ~1e-21 s sub-step in OpenFOAM only (round-off), ends in another
#            cell, and ETAB's size jump (not scaled by the sub-step) parts
#            the runs at ~0.07 ms.
#   pe       PilchErdman breakup (B1 0.4), 0.5 ms, compared as `full`;
#            B1 0.4004 must fail.
#   khrt     ReitzKHRT breakup (child parcels; the tutorial's commented-out
#            coefficients), 0.5 ms: the carrier to 1e-6 (agrees to ~6e-8),
#            the per-step summary (parcels within 0.5% + 2, mass, kinetic
#            energy, phase change, penetration to 1e-4, D10/D32/Dmax to
#            2e-3; they agree to ~2e-7 and 1.4e-4). Parcel by parcel the runs
#            part: v1912 adds the whole mass stripped since injection to ms
#            at every sub-step, so a ~1e-21 s sub-step that round-off gives
#            only one code moves the moment a child parcel is made. B1 40.4
#            instead of 40 must fail.
#   bs/lisa  liquid-core atomization (blobsSheetAtomization B 2000,
#            LISA Cl 1000 method2) with ReitzDiwakar breakup, 0.5 ms,
#            compared as `full` (agree to ~1e-11); B 2020 and lisaExp
#            0.6006 must fail.
#   shf      SHF breakup (bag breakup and shear breakup into child parcels;
#            chosen coefficients, v1912 has no defaults) in 450 K gas,
#            0.15 ms, compared as `full` (agree to ~4e-14 with ~950 child
#            parcels); corePerc 0.1 -> 0.1001 must fail.
#   tab/tab1 TAB breakup with SMDCalculationMethod method2 / method1 in 450 K
#            gas (at 800 K the TAB drops evaporate within a few steps),
#            0.15 ms, compared as `full`; WeCrit 12 -> 12.012 must fail.
#            Later the runs part: OpenFOAM's own TAB run moves by 1e-2
#            within 0.3 ms for a 1e-11 change of the injection temperature
#            (product sizes are drawn against thresholds).
# tMom (the momentum relaxation time the breakup model is given; not used by
# ReitzDiwakar) is compared to 25%: it is the value of a parcel's last
# sub-step, and whether a step ends with one more sub-step of ~1e-21 s
# (stepFraction 1 - 1e-16 instead of 1, decided by round-off) changes the
# cell it is taken from.
#
# Must-fail control: the full comparison at 0.25 ms is repeated with the
# injection temperature changed by 0.1% (320 -> 320.32 K) in the VelaCFD copy;
# it must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/spray_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: spray_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v sprayFoam >/dev/null || { echo "OpenFOAM is not sourced (sprayFoam not found)"; exit 1; }
command -v chemkinToFoam >/dev/null || { echo "OpenFOAM's chemkinToFoam not found"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_cloud.py"
CLOUD=sprayCloud
FIELDS="positions,U,d,T,nParticle,Cp,rho,mass0,sigma,mu,d0,YC7H16(l),age,ms,liquidCore,KHindex,y,yDot,tc,injector,user"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/sprayFoam/aachenBomb" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/sprayFoam/aachenBomb"
echo "== OpenFOAM: $(command -v sprayFoam), tutorial: $TUT, work dir: $WORK"

# edit <file> <python expression on s>: rewrites a file with a substitution.
edit() {
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = eval(expr, {"re": re, "s": s})
if s2 == s:
    sys.exit("edit had no effect on " + p + ": " + expr)
open(p, "w").write(s2)
PY
}
setControl() {  # case endTime writeInterval
    edit "$1/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime $2;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval $3;', s)"
}

base="$WORK/aachenBomb"
rm -rf "${base:?}"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.* "$base"/[1-9]* "$base"/0.[0-9]* "$base/constant/polyMesh"
edit "$base/system/blockMeshDict" "s.replace('(41 41 100)', '(11 11 25)')"
edit "$base/system/controlDict" "re.sub(r'\nwriteFormat\s+[^;]*;', '\nwriteFormat ascii;', s)"
edit "$base/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 17;', s)"
edit "$base/system/controlDict" "re.sub(r'\nfunctions\s*\{.*\}\s*\n', '\n', s, flags=re.S)"
edit "$base/constant/chemistryProperties" "re.sub(r'\nchemistry\s+on;', '\nchemistry off;', s)"
edit "$base/constant/combustionProperties" "re.sub(r'\ncombustionModel\s+\w+;', '\ncombustionModel none;', s)"
edit "$base/constant/thermophysicalProperties" "re.sub(r'\nCHEMKIN\w*\s+[^;]*;', '', s)"
edit "$base/constant/thermophysicalProperties" "re.sub(r'\n(inertSpecie\s)', '\nchemistryReader foamChemistryReader;\nfoamChemistryFile \"<constant>/reactions\";\nfoamChemistryThermoFile \"<constant>/thermo.compressibleGas\";\n' + r'\n\g<1>', s)"
edit "$base/system/fvSolution" "re.sub(r'solver\s+GAMG;', 'solver PCG; preconditioner DIC;', s)"
edit "$base/system/fvSolution" "re.sub(r'solver\s+smoothSolver;', 'solver PBiCGStab; preconditioner DILU;', s)"
edit "$base/system/fvSolution" "re.sub(r'smoother\s+\w+;', '', s)"
edit "$base/system/fvSolution" "re.sub(r'tolerance\s+[^;]+;', 'tolerance 1e-14;', s)"
edit "$base/system/fvSolution" "re.sub(r'relTol\s+[^;]+;', 'relTol 0;', s)"
(cd "$base" && chemkinToFoam chemkin/chem.inp chemkin/therm.dat chemkin/transportProperties \
    constant/reactions constant/thermo.compressibleGas > log.chemkinToFoam 2>&1) ||
    { echo "chemkinToFoam failed"; tail "$base/log.chemkinToFoam"; exit 1; }
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }

mk() {  # name: copies the base case
    rm -rf "${WORK:?}/$1"
    cp -r "$base" "$WORK/$1"
}
mk full
setControl "$WORK/full" 1e-3 2.5e-4
mk plain
setControl "$WORK/plain" 5e-4 2.5e-4
edit "$WORK/plain/constant/${CLOUD}Properties" "re.sub(r'(\n\s*breakupModel\s+)\w+;', r'\g<1>none;', s)"
edit "$WORK/plain/constant/${CLOUD}Properties" "re.sub(r'(\n\s*BirdCorrection\s+)\w+;', r'\g<1>false;', s)"
edit "$WORK/plain/constant/${CLOUD}Properties" "re.sub(r'(\n\s*cellValueSourceCorrection\s+)\w+;', r'\g<1>off;', s)"
# Chemistry on (the tutorial's PaSR combustion, seulex ODE chemistry).
for c in chem ignition; do
    mk $c
    cp "$TUT/constant/chemistryProperties" "$TUT/constant/combustionProperties" "$WORK/$c/constant/"
    chmod u+w "$WORK/$c/constant/chemistryProperties" "$WORK/$c/constant/combustionProperties"
done
setControl "$WORK/chem" 5e-4 2.5e-4
setControl "$WORK/ignition" 2e-3 1e-3
for c in full plain chem ignition; do
    rm -rf "${WORK:?}/${c}_vela"
    cp -r "$WORK/$c" "$WORK/${c}_vela"
done
rm -rf "${WORK:?}/control"
cp -r "$WORK/full" "$WORK/control"
edit "$WORK/control/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime 2.5e-4;', s)"
edit "$WORK/control/constant/${CLOUD}Properties" "re.sub(r'(\n\s*T0\s+)320;', r'\g<1>320.32;', s)"
rm -rf "${WORK:?}/ignition_control"
cp -r "$WORK/ignition_vela" "$WORK/ignition_control"
edit "$WORK/ignition_control/constant/combustionProperties" "re.sub(r'(\n\s*Cmix\s+)[^;]+;', r'\g<1>0.5;', s)"
# TAB breakup (random child sizes), both SMD methods, in 450 K gas (at
# 800 K the small TAB drops evaporate within a few steps).
for c in tab tab1; do
    mk $c
    setControl "$WORK/$c" 1.5e-4 7.5e-5
    edit "$WORK/$c/0/T" "re.sub(r'\ninternalField\s+uniform\s+800;', '\ninternalField uniform 450;', s)"
    edit "$WORK/$c/constant/${CLOUD}Properties" "re.sub(r'(\n\s*breakupModel\s+)\w+;', r'\g<1>TAB;', s)"
done
edit "$WORK/tab/constant/${CLOUD}Properties" "re.sub(r'(TABCoeffs\s*\{)', r'\1\n        SMDCalculationMethod method2;', s)"
edit "$WORK/tab1/constant/${CLOUD}Properties" "re.sub(r'(TABCoeffs\s*\{)', r'\1\n        SMDCalculationMethod method1;', s)"
for c in tab tab1; do
    rm -rf "${WORK:?}/${c}_vela"
    cp -r "$WORK/$c" "$WORK/${c}_vela"
done
# ETAB and PilchErdman breakup with non-default coefficients (the tutorial
# has none for them). ETAB writes every 20 steps: with the tutorial's
# adjustableRunTime write control a parcel takes a ~1e-21 s sub-step in
# OpenFOAM and not in VelaCFD (round-off), lands in another cell, and the
# ETAB breakup (its size jump does not scale with the sub-step) parts the
# runs at ~0.07 ms.
mk etab
setControl "$WORK/etab" 2.6e-4 20
edit "$WORK/etab/system/controlDict" "re.sub(r'\nwriteControl\s+[^;]*;', '\nwriteControl timeStep;', s)"
edit "$WORK/etab/constant/${CLOUD}Properties" "re.sub(r'(\n\s*breakupModel\s+)\w+;', r'\g<1>ETAB;', s)"
edit "$WORK/etab/constant/${CLOUD}Properties" "re.sub(r'(\n    TABCoeffs\n)', '\n    ETABCoeffs\n    {\n        k1 0.25;\n        k2 0.15;\n        WeTransition 80;\n    }\n' + r'\1', s, count=1)"
mk pe
setControl "$WORK/pe" 5e-4 2.5e-4
edit "$WORK/pe/constant/${CLOUD}Properties" "re.sub(r'(\n\s*breakupModel\s+)\w+;', r'\g<1>PilchErdman;', s)"
edit "$WORK/pe/constant/${CLOUD}Properties" "re.sub(r'(\n    TABCoeffs\n)', '\n    PilchErdmanCoeffs\n    {\n        B1 0.4;\n        B2 0.2274;\n    }\n' + r'\1', s, count=1)"
for c in etab pe; do
    rm -rf "${WORK:?}/${c}_vela" "${WORK:?}/${c}_control"
    cp -r "$WORK/$c" "$WORK/${c}_vela"
    cp -r "$WORK/$c" "$WORK/${c}_control"
done
edit "$WORK/etab_control/constant/${CLOUD}Properties" "re.sub(r'(\n\s*k1\s+)0.25;', r'\g<1>0.25025;', s)"
edit "$WORK/pe_control/constant/${CLOUD}Properties" "re.sub(r'(\n\s*B1\s+)0.4;', r'\g<1>0.4004;', s)"
# ReitzKHRT breakup (child parcels), the tutorial's commented-out
# coefficients, 0.5 ms.
mk khrt
setControl "$WORK/khrt" 5e-4 2.5e-4
edit "$WORK/khrt/constant/${CLOUD}Properties" "re.sub(r'(\n\s*breakupModel\s+)\w+;', r'\g<1>ReitzKHRT;', s)"
edit "$WORK/khrt/constant/${CLOUD}Properties" "s.replace('/*\n    ReitzKHRTCoeffs', '    ReitzKHRTCoeffs').replace('WeberLimit      6;\n    }\n*/', 'WeberLimit      6;\n    }\n')"
for c in khrt_vela khrt_control; do
    rm -rf "${WORK:?}/$c"
    cp -r "$WORK/khrt" "$WORK/$c"
done
edit "$WORK/khrt_control/constant/${CLOUD}Properties" "re.sub(r'(\n\s*B1\s+)40;', r'\g<1>40.4;', s)"
# Liquid-core atomization (blobsSheetAtomization, LISA) with the tutorial's ReitzDiwakar
# breakup, 0.5 ms. B 2000 and Cl 1000 keep the liquid-core parcels alive
# for many steps (with the usual values they atomize in the first step).
mk bs
setControl "$WORK/bs" 5e-4 2.5e-4
edit "$WORK/bs/constant/${CLOUD}Properties" "re.sub(r'(\n\s*atomizationModel\s+)\w+;', r'\g<1>blobsSheetAtomization;', s)"
edit "$WORK/bs/constant/${CLOUD}Properties" "re.sub(r'(\n    TABCoeffs\n)', '\n    blobsSheetAtomizationCoeffs\n    {\n        B 2000;\n        angle 10;\n    }\n' + r'\1', s, count=1)"
mk lisa
setControl "$WORK/lisa" 5e-4 2.5e-4
edit "$WORK/lisa/constant/${CLOUD}Properties" "re.sub(r'(\n\s*atomizationModel\s+)\w+;', r'\g<1>LISA;', s)"
edit "$WORK/lisa/constant/${CLOUD}Properties" "re.sub(r'(\n    TABCoeffs\n)', '\n    LISACoeffs\n    {\n        Cl 1000;\n        cTau 12;\n        Q 0;\n        lisaExp 0.6;\n        injectorDirection (0 -1 0);\n        SMDCalculationMethod method2;\n    }\n' + r'\1', s, count=1)"
for c in bs lisa; do
    rm -rf "${WORK:?}/${c}_vela" "${WORK:?}/${c}_control"
    cp -r "$WORK/$c" "$WORK/${c}_vela"
    cp -r "$WORK/$c" "$WORK/${c}_control"
done
edit "$WORK/bs_control/constant/${CLOUD}Properties" "re.sub(r'(\n\s*B\s+)2000;', r'\g<1>2020;', s)"
edit "$WORK/lisa_control/constant/${CLOUD}Properties" "re.sub(r'(\n\s*lisaExp\s+)0.6;', r'\g<1>0.6006;', s)"
# SHF breakup (v1912 has no default coefficients and no tutorial for it):
# Schmehl-like constants chosen so that bag breakup and shear breakup with
# child parcels both happen and the shear child size stays positive, in
# 450 K gas (at 800 K small drops reach the boiling point and vanish in
# a ~1e-21 s round-off sub-step that only one code takes).
mk shf
setControl "$WORK/shf" 1.5e-4 7.5e-5
edit "$WORK/shf/0/T" "re.sub(r'\ninternalField\s+uniform\s+800;', '\ninternalField uniform 450;', s)"
edit "$WORK/shf/constant/${CLOUD}Properties" "re.sub(r'(\n\s*breakupModel\s+)\w+;', r'\g<1>SHF;', s)"
edit "$WORK/shf/constant/${CLOUD}Properties" "re.sub(r'(\n    TABCoeffs\n)', '\n    SHFCoeffs\n    {\n        weCorrCoeff 0.5; weBuCrit 12; weBuBag 18; weBuMM 300;\n        ohnCoeffCrit 1.077; ohnCoeffBag 1.0; ohnCoeffMM 0.05;\n        ohnExpCrit 1.6; ohnExpBag 1.6; ohnExpMM 1.6;\n        Cinit 0.2; C1 6; C2 2.45; C3 14.1; Cexp1 -0.25; Cexp2 0.25; Cexp3 -0.25;\n        Weconst 200; Wecrit1 400; Wecrit2 3000;\n        CoeffD 0.05; OnExpD 0.2; WeExpD -0.25;\n        mu 1.0; sigma 0.35; d32Coeff 0.8; cDmaxBM 3; cDmaxS 3; corePerc 0.1;\n    }\n' + r'\1', s, count=1)"
rm -rf "${WORK:?}/shf_vela" "${WORK:?}/shf_control"
cp -r "$WORK/shf" "$WORK/shf_vela"
cp -r "$WORK/shf" "$WORK/shf_control"
edit "$WORK/shf_control/constant/${CLOUD}Properties" "s.replace('corePerc 0.1;', 'corePerc 0.1001;')"
rm -rf "${WORK:?}/tab_control"
cp -r "$WORK/tab_vela" "$WORK/tab_control"
edit "$WORK/tab_control/constant/${CLOUD}Properties" "re.sub(r'(\n\s*WeCrit\s+)12;', r'\g<1>12.012;', s)"

fail=0
runOF() {
    (cd "$1" && sprayFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
runVela() {
    "$BUILD/vela" -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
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
compareCase() {  # name times...
    local name=$1 ok=1
    shift
    for t in "$@"; do
        compareTime "$WORK/$name" "$WORK/${name}_vela" "$t" || ok=0
    done
    compareSummary "$WORK/$name/log.of" "$WORK/${name}_vela/log.vela" "$TOLSUM" || ok=0
    [ "$ok" = 1 ] && echo "== $name: PASS" || { echo "== $name: FAIL"; fail=1; }
}

runOF "$WORK/full"
runVela "$WORK/full_vela"
grep -q "^VelaCFD .* vela (sprayFoam)" "$WORK/full_vela/log.vela" ||
    { echo "vela did not run sprayFoam"; fail=1; }
compareCase full 0.00025 0.0005 0.00075 0.001
python3 - "$WORK/full/0.001/lagrangian/$CLOUD/d" "$WORK/full/0.001/lagrangian/$CLOUD/d0" <<'PY' ||
import re, sys
def vals(p):
    s = open(p).read()
    return [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", s[s.index("(", s.index("}")):])]
d, d0 = vals(sys.argv[1]), vals(sys.argv[2])
broken = sum(1 for a, b in zip(d, d0) if a < 0.9 * b)
print("full case: %d of %d parcels broken up (d < 0.9 d0)" % (broken, len(d)))
sys.exit(0 if len(d) > 1000 and broken > 100 else 1)
PY
    { echo "full case: too few parcels or no breakup (the case does not test the spray)"; fail=1; }
grep -q "Mass transfer phase change *= [1-9]" "$WORK/full/log.of" ||
    { echo "full case: no phase change (the case does not test evaporation)"; fail=1; }

runOF "$WORK/plain"
runVela "$WORK/plain_vela"
compareCase plain 0.00025 0.0005

# Restart from OpenFOAM's 0.5 ms output.
for c in restart restart_vela; do
    rm -rf "${WORK:?}/$c"
    mkdir "$WORK/$c"
    cp -r "$WORK/full/0" "$WORK/full/0.0005" "$WORK/full/constant" "$WORK/full/system" "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
runOF "$WORK/restart"
runVela "$WORK/restart_vela"
compareCase restart 0.00075 0.001
python3 - "$WORK/restart/0.001/uniform/lagrangian/$CLOUD/${CLOUD}OutputProperties" \
    "$WORK/restart_vela/0.001/uniform/lagrangian/$CLOUD/${CLOUD}OutputProperties" <<'PY' || fail=1
import re, sys
def nums(p):
    s = open(p).read()
    s = s[s.index("injectionModel"):]
    return [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", s)]
a, b = nums(sys.argv[1]), nums(sys.argv[2])
worst = max(abs(x - y) / max(abs(x), abs(y), 1e-300) for x, y in zip(a, b)) if len(a) == len(b) and a else 1
print("restart OutputProperties: max relative difference %.3e" % worst)
sys.exit(0 if worst <= 1e-9 else 1)
PY

# Chemistry before ignition: the ODE integration (seulex, eps 0.05) agrees
# to ~1e-9.
runOF "$WORK/chem"
runVela "$WORK/chem_vela"
TOLP=1e-6 TOLC=1e-7 TOLS=1e-7 TOLSUM=1e-5
compareCase chem 0.00025 0.0005
TOLP=1e-8 TOLC=1e-9 TOLS=1e-8 TOLSUM=1e-8

# Ignition, compared through global quantities.
runOF "$WORK/ignition"
runVela "$WORK/ignition_vela"
runVela "$WORK/ignition_control"
compareGlobals() {  # of-case vela-case tol
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
def read(p):
    s = open(p).read()
    i = s.index("internalField")
    j = s.index("(", i)
    return [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", s[j + 1:s.index("\n)", j)])]
worst = 0.0
for t in ("0.001", "0.002"):
    v = {}
    for name, case in (("OpenFOAM", sys.argv[1]), ("VelaCFD", sys.argv[2])):
        d = case + "/" + t
        T, rho, co2 = read(d + "/T"), read(d + "/rho"), read(d + "/CO2")
        v[name] = (max(T), sum(T) / len(T), sum(r * y for r, y in zip(rho, co2)))
    for k, a, b in zip(("max T", "mean T", "CO2 mass"), v["OpenFOAM"], v["VelaCFD"]):
        d = abs(a - b) / abs(a)
        print("t = %s %-9s OpenFOAM %.9e VelaCFD %.9e relative difference %.2e" % (t, k, a, b, d))
        worst = max(worst, d)
if v["OpenFOAM"][0] < 2000:
    sys.exit("no ignition by 2 ms (max T %g): the case does not test combustion" % v["OpenFOAM"][0])
sys.exit(0 if worst <= float(sys.argv[3]) else 1)
PY
}
echo "-- ignition (global quantities at 1 and 2 ms)"
compareGlobals "$WORK/ignition" "$WORK/ignition_vela" 5e-4 && echo "== ignition: PASS" || { echo "== ignition: FAIL"; fail=1; }
echo "-- ignition control (PaSR Cmix 0.5), must FAIL"
if compareGlobals "$WORK/ignition" "$WORK/ignition_control" 5e-4; then
    echo "== ignition control: the comparison did not detect Cmix 1 -> 0.5"
    fail=1
else
    echo "== ignition control: detected (PASS)"
fi

TOLP=1e-8 TOLC=1e-9 TOLS=1e-8 TOLSUM=1e-8
for c in tab tab1; do
    runOF "$WORK/$c"
    runVela "$WORK/${c}_vela"
    compareCase $c 7.5e-05 0.00015
done
grep -q "Added [1-9]" "$WORK/tab/log.of" && [ -d "$WORK/tab/0.00015/lagrangian/$CLOUD" ] ||
    { echo "tab case: no parcels left (the case does not test the breakup)"; fail=1; }
runOF "$WORK/shf"
runVela "$WORK/shf_vela"
compareCase shf 7.5e-05 0.00015
python3 - "$WORK/shf/0.00015/lagrangian/$CLOUD" <<'PY' || { echo "shf case: no broken drops or child parcels (the case does not test SHF)"; fail=1; }
import re, sys
def read(f):
    s = re.sub(r"//.*", "", open(sys.argv[1] + "/" + f).read())
    s = s[s.index("}") + 1:]
    m = re.match(r"\s*(\d+)\s*\{\s*([^}]*)\}", s)
    if m:
        return [float(m.group(2))] * int(m.group(1))
    return [float(x) for x in re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", s[s.index("("):])]
tc, age, ms = read("tc"), read("age"), read("ms")
broken = sum(1 for a, b in zip(tc, age) if a < 0.999 * b)
children = sum(1 for m in ms if m < -1e14)  # a child starts with ms = -GREAT
print("shf case: %d parcels, %d broken up, %d child parcels" % (len(tc), broken, children))
sys.exit(0 if broken > 0 and children > 0 else 1)
PY
runOF "$WORK/etab"
runVela "$WORK/etab_vela"
compareCase etab 0.000120432 0.000187286 0.000255318
runOF "$WORK/pe"
runVela "$WORK/pe_vela"
compareCase pe 0.00025 0.0005
for c in etab pe; do
    grep -q "^VelaCFD .* vela (sprayFoam)" "$WORK/${c}_vela/log.vela" || { echo "vela did not run sprayFoam in $c"; fail=1; }
done
runVela "$WORK/etab_control"
runVela "$WORK/pe_control"
echo "-- etab control (k1 0.25025), pe control (B1 0.4004), must FAIL"
if compareTime "$WORK/etab" "$WORK/etab_control" 0.000120432; then
    echo "== etab control: the comparison did not detect a 0.1% k1 change"
    fail=1
else
    echo "== etab control: detected (PASS)"
fi
if compareTime "$WORK/pe" "$WORK/pe_control" 0.00025; then
    echo "== pe control: the comparison did not detect a 0.1% B1 change"
    fail=1
else
    echo "== pe control: detected (PASS)"
fi
compareSprayGlobals() {  # of-log vela-log carrier-dir-of carrier-dir-vela
    python3 - "$1" "$2" <<'PY' || return 1
import sys
def rows(p, key):
    out = []
    for l in open(p):
        if key in l:
            out.append([float(x) for x in l.split("=", 1)[1].replace(",", " ").split()])
    return out
ok = True
for key, tol in (("Current number of parcels", 0.005), ("Current mass in system", 1e-4),
                 ("Linear kinetic energy", 1e-4), ("Mass transfer phase change", 1e-4),
                 ("Liquid penetration", 1e-4), ("D10, D32, Dmax", 2e-3)):
    a, b = rows(sys.argv[1], key), rows(sys.argv[2], key)
    if len(a) != len(b) or not a:
        print("%s: %d vs %d steps" % (key, len(a), len(b)))
        ok = False
        continue
    worst = 0.0
    for ra, rb in zip(a, b):
        for x, y in zip(ra, rb):
            d = abs(x - y)
            if key.startswith("Current number"):
                d = max(0.0, d - 2)  # two parcels apart allowed
            worst = max(worst, d / (abs(x) + 1e-300))
    print("%-28s %d steps, max relative difference %.3e (allowed %.0e)" % (key, len(a), worst, tol))
    ok = ok and worst <= tol
sys.exit(0 if ok else 1)
PY
    compareCarrier "$3" "$4" 1e-6
}
# ReitzKHRT: v1912 adds the whole stripped mass since injection to ms at
# every sub-step, so the ~1e-21 s sub-steps that round-off gives one code
# and not the other change when a child parcel is made; the runs are
# compared by the per-step cloud summary and the carrier.
runOF "$WORK/khrt"
runVela "$WORK/khrt_vela"
runVela "$WORK/khrt_control"
ok=1
for t in 0.00025 0.0005; do
    echo "-- khrt_vela, t = $t"
    compareCarrier "$WORK/khrt/$t" "$WORK/khrt_vela/$t" 1e-6 || ok=0
done
compareSprayGlobals "$WORK/khrt/log.of" "$WORK/khrt_vela/log.vela" "$WORK/khrt/0.0005" "$WORK/khrt_vela/0.0005" || ok=0
python3 - "$WORK/khrt" <<'PY' || { echo "khrt case: no child parcels (the case does not test ReitzKHRT)"; ok=0; }
import re, sys
added = sum(int(m) for m in re.findall(r"Added (\d+) new parcels", open(sys.argv[1] + "/log.of").read()))
s = open(sys.argv[1] + "/0.0005/lagrangian/sprayCloud/origId").read()
ids = [int(x) for x in re.findall(r"\d+", s[s.index("(", s.index("}")):])]
print("khrt case: %d parcels injected, largest origId %d" % (added, max(ids)))
sys.exit(0 if max(ids) > added + 1000 else 1)
PY
[ "$ok" = 1 ] && echo "== khrt: PASS" || { echo "== khrt: FAIL"; fail=1; }
echo "-- khrt control (B1 40.4), must FAIL"
if compareSprayGlobals "$WORK/khrt/log.of" "$WORK/khrt_control/log.vela" "$WORK/khrt/0.0005" "$WORK/khrt_control/0.0005"; then
    echo "== khrt control: the comparison did not detect a 1% B1 change"
    fail=1
else
    echo "== khrt control: detected (PASS)"
fi
for c in bs lisa; do
    runOF "$WORK/$c"
    runVela "$WORK/${c}_vela"
    compareCase $c 0.00025 0.0005
    python3 - "$WORK/$c/0.00025/lagrangian/$CLOUD/liquidCore" <<'PY' || { echo "$c case: no liquid-core parcels at 0.25 ms (the case does not test atomization)"; fail=1; }
import re, sys
s = open(sys.argv[1]).read()
body = s[s.index("(", s.index("}")):]
vals = [float(x) for x in re.findall(r"[-+0-9.eE]+", body)]
n = sum(1 for v in vals if v > 0.5)
print("liquid-core parcels at 0.25 ms: %d of %d" % (n, len(vals)))
sys.exit(0 if 0 < n < len(vals) else 1)
PY
    runVela "$WORK/${c}_control"
done
echo "-- bs control (B 2020), lisa control (lisaExp 0.6006), must FAIL"
for c in bs lisa; do
    if compareTime "$WORK/$c" "$WORK/${c}_control" 0.00025; then
        echo "== $c control: the comparison did not detect the coefficient change"
        fail=1
    else
        echo "== $c control: detected (PASS)"
    fi
done
runVela "$WORK/tab_control"
runVela "$WORK/shf_control"
echo "-- shf control (corePerc 0.1001), must FAIL"
if compareTime "$WORK/shf" "$WORK/shf_control" 0.00015; then
    echo "== shf control: the comparison did not detect a 0.1% corePerc change"
    fail=1
else
    echo "== shf control: detected (PASS)"
fi
echo "-- tab control (WeCrit 12.012), must FAIL"
if compareTime "$WORK/tab" "$WORK/tab_control" 0.00015; then
    echo "== tab control: the comparison did not detect a 0.1% WeCrit change"
    fail=1
else
    echo "== tab control: detected (PASS)"
fi

# Must-fail control.
runVela "$WORK/control"
echo "-- control (T0 320.32 K), must FAIL"
if compareTime "$WORK/full" "$WORK/control" 0.00025; then
    echo "== control: the comparison did not detect a 0.1% injection temperature change"
    fail=1
else
    echo "== control: detected (PASS)"
fi

[ "$fail" = 0 ] && echo "ALL PASS" || { echo "FAILED"; exit 1; }
