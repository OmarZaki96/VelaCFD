#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Builds the chemFoam h2LH case: the h2 tutorial with the three species
# that the LangmuirHinshelwood reaction rate reads (CO, C3H6 and NO; inert
# here, so they only inhibit) and two reactions rewritten as
# LangmuirHinshelwood reactions, one reversible, one irreversible.
#
#   add_langmuir_hinshelwood.py chemkin <case> <chemFoam-tutorials>
#       adds CO, C3H6, NO to chemkin/chem.inp and their NASA polynomials to
#       chemkin/therm.dat (CO and C3H6 from nc7h16, NO from gri), and their
#       mole fractions to constant/initialConditions;
#   add_langmuir_hinshelwood.py reactions <constant/reactions>
#       rewrites the converted reactions (run after chemkinToFoam).
#
# The coefficients keep each rewritten reaction's rate near its Arrhenius
# value at 1500 K and make every inhibition term of order 0.1 to 1 at the
# initial concentrations (about 0.024 kmol/m^3 in total; the fractions are
# relative to the tutorial's H2 1, O2 1, N2 3.76), so that all five (A, Ta)
# pairs matter and the mixture still ignites.
import os
import re
import sys

NEW = {"CO": ("nc7h16", 0.06), "C3H6": ("nc7h16", 0.012), "NO": ("gri", 0.012)}


def thermBlock(path, name):
    lines = open(path).read().splitlines()
    for i, l in enumerate(lines):
        if l.split()[:1] == [name] and l.rstrip().endswith("1"):
            return "\n".join(lines[i : i + 4])
    sys.exit(f"{name} not found in {path}")


def chemkin(case, tut):
    inp = os.path.join(case, "chemkin", "chem.inp")
    s = open(inp).read()
    s = re.sub(r"(SPECIES\s*\n[^\n]*)", lambda m: m.group(1) + " " + " ".join(NEW), s, count=1)
    open(inp, "w").write(s)
    th = os.path.join(case, "chemkin", "therm.dat")
    s = open(th).read()
    blocks = "\n".join(thermBlock(os.path.join(tut, src, "chemkin", "therm.dat"), n) for n, (src, _) in NEW.items())
    i = s.rindex("END")
    open(th, "w").write(s[:i] + blocks + "\n" + s[i:])
    ic = os.path.join(case, "constant", "initialConditions")
    s = open(ic).read()
    add = "".join(f"    {n:<16}{x};\n" for n, (_, x) in NEW.items())
    s = re.sub(r"(fractions\s*\{[^}]*?)(\})", lambda m: m.group(1) + add + m.group(2), s, count=1)
    open(ic, "w").write(s)


def reactions(path):
    s = open(path).read()

    def rewrite(name, typ):
        m = re.search(r"(\n    " + re.escape(name) + r"\n    \{\n)(.*?)(\n    \})", s, re.S)
        b = m.group(2)
        eq = re.search(r"reaction\s+([^;]+);", b).group(1)
        A = float(re.search(r"\bA\s+([^;]+);", b).group(1))
        beta = float(re.search(r"\bbeta\s+([^;]+);", b).group(1))
        Ta = float(re.search(r"\bTa\s+([^;]+);", b).group(1))
        A0 = A * 1500.0 ** (beta + 1)
        coeffs = f"(({A0!r} {Ta!r}) (2000 -300) (5000 200) (1e15 100) (300 -150))"
        body = f"        type            {typ};\n        reaction        {eq};\n        coeffs          {coeffs};"
        return s[: m.start(2)] + body + s[m.end(2) :]

    s = rewrite("un-named-reaction-0", "reversibleLangmuirHinshelwoodReaction")
    s = rewrite("un-named-reaction-2", "irreversibleLangmuirHinshelwoodReaction")
    open(path, "w").write(s)
    print("  rewrote 2 reactions as LangmuirHinshelwood")


if sys.argv[1] == "chemkin":
    chemkin(sys.argv[2], sys.argv[3])
else:
    reactions(sys.argv[2])
