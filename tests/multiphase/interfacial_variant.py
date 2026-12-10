#!/usr/bin/env python3
"""Swap the drag, swarm correction and aspect ratio models of a laminar
bubbleColumn case (reactingTwoPhaseEulerFoam, twoPhaseEulerFoam or a
reactingMultiphaseEulerFoam column with phases air and water).

Usage: interfacial_variant.py a|b|c|d|e|f|g <case-dir>

  a: IshiiZuber with the Tomiyama swarm correction (air in water), Lain (water in air);
     aspect ratios VakhrushevEfremov (air in water), Wellek (water in air)
  b: TomiyamaAnalytic with the Tomiyama aspect ratio (air in
     water), SyamlalOBrien (water in air)
  c: TomiyamaCorrelated (air in water), GidaspowSchillerNaumann (water in air)
  d: TomiyamaKataokaZunSakaguchi (air in water), Beetstra (water in air)
     (reacting solvers only)
  e: Gibilaro (air in water), Tenneti (water in air) (reacting solvers only)
  f: SchillerNaumann drag; Lamb virtual mass on both sides (aspect ratios
     VakhrushevEfremov and Wellek), spherical (air in water) and constantNu
     (water in air) heat transfer, hyperbolic blending (reacting solvers)
  g: the same for twoPhaseEulerFoam: spherical heat transfer on both sides,
     hyperbolic blending with maxDispersedAlpha

The segregated "(air and water)" entry, where the case has one, is kept.
"""
import re
import sys

kind, case = sys.argv[1], sys.argv[2]
pp = case + "/constant/phaseProperties"
s = open(pp).read()

none = "swarmCorrection { type none; }"
drag = {
    "a": ("IshiiZuber; swarmCorrection { type Tomiyama; residualAlpha 1e-3; l 1.7; }",
          "Lain; " + none),
    "b": ("TomiyamaAnalytic; residualRe 1e-3; residualEo 1e-3; residualE 1e-3; " + none,
          "SyamlalOBrien; " + none),
    "c": ("TomiyamaCorrelated; A 24; " + none, "GidaspowSchillerNaumann; residualRe 1e-3; " + none),
    "d": ("TomiyamaKataokaZunSakaguchi; residualRe 1e-3; residualEo 1e-3; " + none,
          "Beetstra; residualRe 1e-3; " + none),
    "e": ("Gibilaro; " + none, "Tenneti; residualRe 1e-3; " + none),
    "f": ("SchillerNaumann; residualRe 1e-3; " + none, "SchillerNaumann; residualRe 1e-3; " + none),
}
drag["g"] = drag["f"]
drag = drag[kind]
aspect = {
    "a": ("VakhrushevEfremov;", "Wellek;"),
    "b": ("Tomiyama;", "constant; E0 1.0;"),
    "f": ("VakhrushevEfremov;", "Wellek;"),
    "g": ("VakhrushevEfremov;", "Wellek;"),
}.get(kind, ("constant; E0 1.0;", "constant; E0 1.0;"))


def table(s, key):
    m = re.search(r"\n%s\n\((.*?)\n\);" % key, s, flags=re.S)
    assert m, key
    return m


m = table(s, "drag")
seg = re.search(r"\n    \((air|water) and (air|water)\)\n    \{.*?\n    \}", m.group(1), flags=re.S)
body = ("    (air in water) { type %s }\n    (water in air) { type %s }" % drag) + (seg.group(0) if seg else "")
s = s[:m.start()] + "\ndrag\n(\n" + body + "\n);" + s[m.end():]

m = table(s, "aspectRatio")
s = s[:m.start()] + "\naspectRatio\n(\n    (air in water) { type %s }\n    (water in air) { type %s }\n);" % aspect + \
    s[m.end():]

if kind in ("f", "g"):
    m = table(s, "virtualMass")
    s = s[:m.start()] + "\nvirtualMass\n(\n    (air in water) { type Lamb; }\n    (water in air) { type Lamb; }\n);" + \
        s[m.end():]
    m = table(s, "heatTransfer")
    second = "constantNu; Nu 8;" if kind == "f" else "spherical;"
    s = s[:m.start()] + ("\nheatTransfer\n(\n    (air in water) { type spherical; residualAlpha 1e-4; }\n"
                         "    (water in air) { type %s residualAlpha 1e-4; }\n);" % second) + s[m.end():]
    if kind == "f":
        body = ("type hyperbolic; transitionAlphaScale 0.3; minContinuousAlpha.air 0.6; "
                "minContinuousAlpha.water 0.6;")
    else:
        body = "type hyperbolic; transitionAlphaScale 0.4; maxDispersedAlpha.air 0.5; maxDispersedAlpha.water 0.5;"
    t = re.sub(r"\nblending\n\{.*?\n\}\n", "\nblending\n{\n    default { %s }\n}\n" % body, s, count=1, flags=re.S)
    assert t != s, "blending"
    s = t
open(pp, "w").write(s)
