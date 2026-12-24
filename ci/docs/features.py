#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Writes docs/features.md, the supported-features matrix, from the code.

  features.py <vela> [--check]

Sources, so the page follows the code without hand edits:
  - `vela -help`: applications, utilities, momentum transport models,
    boundary conditions, fvOptions, schemes and linear solvers;
  - src/functionObjects/function_object.cpp: the function object types
    `vela` constructs;
  - tests/*/*.sh: which validation gate (run against OpenFOAM v1912 in CI)
    exercises each application and utility;
  - ci/docs/openfoam-v1912-executables.txt: OpenFOAM v1912's executables,
    for the "not yet supported" lists.

--check exits 1 if docs/features.md is out of date (CI reports it as a
warning; the release PR regenerates the page).
"""

import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/features.md"
OF_LIST = ROOT / "ci/docs/openfoam-v1912-executables.txt"


def help_sections(vela):
    text = subprocess.run([vela, "-help"], capture_output=True, text=True, check=True).stdout
    sections, current = {}, None
    for line in text.splitlines():
        if line and not line.startswith(" ") and line.rstrip().endswith(":") or \
                line.startswith("Utilities ("):
            current = line.split(" (")[0].rstrip(":").strip()
            sections[current] = []
        elif current and line.startswith("  ") and line.strip():
            if line.startswith("    ") or line.startswith("   ") and sections[current]:
                # continuation of the previous item
                sections[current][-1] += " " + line.strip()
            else:
                sections[current].append(line.strip())
        elif not line.strip():
            current = None if current and sections.get(current) else current
    return sections


def split_item(item):
    """'name: note' or 'name   note' -> (name, note)."""
    if ": " in item and " " not in item.split(": ")[0]:
        name, note = item.split(": ", 1)
        return name, note
    parts = re.split(r"\s{2,}|\s(?=[a-z0-9(])", item, maxsplit=1)
    return parts[0], parts[1] if len(parts) > 1 else ""


def function_objects():
    src = (ROOT / "src/functionObjects/function_object.cpp").read_text()
    # runTimePostProcessing is accepted but does nothing (listed as not supported).
    found = set(re.findall(r'type == "([A-Za-z0-9_:]+)"', src)) - {"runTimePostProcessing"}
    return sorted(found, key=str.lower)


def gates():
    """{word: [gate scripts mentioning it]} over the validation gates."""
    scripts = sorted(p for p in (ROOT / "tests").glob("*/*.sh"))
    texts = {p.relative_to(ROOT).as_posix(): p.read_text(errors="replace") for p in scripts}
    return texts


def gate_links(name, texts, prefer):
    """The gates (validation scripts) that mention name; those under a
    preferred tests/ directory first (for an application, the utilities
    gate only mentions it in tutorial paths)."""
    pat = re.compile(r"(?<![A-Za-z0-9_])" + re.escape(name) + r"(?![A-Za-z0-9_])")
    hits = [s for s, t in texts.items() if pat.search(t) and ("validation" in s or "compat" in s)]
    good = [h for h in hits if prefer(h)] or hits
    good.sort(key=lambda h: (not h.startswith("tests/utilities/"), h))
    shown = good[:3]
    link = ", ".join(f"[`{pathlib.Path(h).parent.name}/{pathlib.Path(h).name}`](../{h})" for h in shown)
    return link + (f" and {len(good) - 3} more" if len(good) > 3 else "")


def names_and_notes(items):
    """'name (note)' items -> [(name, note)]. 'a, b (note)' gives a row per
    name; a group 'wall functions (a, b, c) as ...' gives one row per name
    in the parentheses, with the group as its note."""
    out = []
    for it in items:
        m = re.match(r"^([^(]*?)\s*\(([^()]*)\)\s*(.*)$", it)
        head, note, tail = (m.group(1), m.group(2), m.group(3)) if m else (it, "", "")
        if " " in head and "," not in head and "," in note:
            for n in re.split(r",\s*", note):
                out.append((n.strip(), (head + " " + tail).strip()))
        else:
            for n in re.split(r",\s*", head):
                out.append((n.strip(), (note + (" " + tail if tail else "")).strip()))
    return out


def table(rows, header):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for r in rows:
        out.append("| " + " | ".join(c.replace("|", "\\|") for c in r) + " |")
    return out


def columns(items, n=4):
    """A compact n-column table of names."""
    items = list(items)
    rows = [items[i:i + n] for i in range(0, len(items), n)]
    out = ["|" + " |" * n, "|" + "---|" * n]
    for r in rows:
        r = r + [""] * (n - len(r))
        out.append("| " + " | ".join(f"`{x}`" if x else "" for x in r) + " |")
    return out


def render(vela):
    s = help_sections(vela)
    texts = gates()
    of = [l.strip() for l in OF_LIST.read_text().splitlines() if l.strip() and not l.startswith("#")]
    of_solvers = [x for x in of if x.endswith("Foam") and "ToFoam" not in x and x != "paraFoam"]
    of_utils = [x for x in of if x not in of_solvers]

    apps = [split_item(i) for i in s.get("Applications", [])]
    utils = [split_item(i) for i in s.get("Utilities", [])]
    app_names = {a for a, _ in apps}
    util_names = {u for u, _ in utils}
    v1912_apps = [a for a in app_names if a in of_solvers]

    L = ["<!-- Generated by ci/docs/features.py from `vela -help` and the code; do not edit by hand. -->",
         "",
         "# Supported features",
         "",
         "What `vela` runs and reads, generated from the code (`vela -help`, the",
         "function-object dispatch and the validation gates), so it matches the",
         "build it was made from. Anything a case uses that is not listed here is",
         "either reported as a notice (*ignored*, *approximated*, *unread*) or stops",
         "the run with a named `unsupported [...]` error, never skipped silently: see",
         "[Migrating from OpenFOAM](migrating-from-openfoam.md#what-happens-with-unsupported-settings).",
         "",
         f"**Coverage of OpenFOAM v1912:** {len(v1912_apps)} of its {len(of_solvers)} solver applications "
         f"and {len([u for u in util_names | app_names if u in of_utils])} of its {len(of_utils)} utilities.",
         "",
         "## Applications",
         "",
         "`vela -case <dir>` runs the application named by `application` in",
         "`system/controlDict`. The validation column names the gate that runs the",
         "application and OpenFOAM v1912 on the same cases in CI and compares the",
         "fields (`tests/`).",
         ""]
    not_utilities = lambda h: not h.startswith("tests/utilities/")
    only_utilities = lambda h: h.startswith(("tests/utilities/", "tests/io/", "tests/parallel/"))
    L += table([(f"`{a}`", n, gate_links(a, texts, not_utilities) or "unit tests")
                for a, n in sorted(apps, key=lambda x: x[0].lower())],
               ["Application", "What it solves", "Validation against OpenFOAM"])
    missing = sorted((x for x in of_solvers if x not in app_names), key=str.lower)
    L += ["", f"### OpenFOAM v1912 solvers not supported yet ({len(missing)})", "",
          "A case naming one of these stops with `unsupported [application]`. Many are",
          "variants (`*DyMFoam`) or rarely used; the [roadmap](roadmap.md) says what",
          "is planned.", ""]
    L += columns(missing)
    L += ["", "## Utilities", "",
          "`vela <utility>` writes the same files as the OpenFOAM utility of that name,",
          "so a case can be meshed, set up and post-processed without OpenFOAM. See",
          "[utilities.md](utilities.md).", ""]
    L += table([(f"`{u}`", n, gate_links(u, texts, only_utilities) or "")
                for u, n in sorted(utils, key=lambda x: x[0].lower())],
               ["Utility", "What it does", "Validation against OpenFOAM"])
    # moveMesh and the like are v1912 utilities that vela lists as applications.
    umissing = sorted((x for x in of_utils if x not in util_names | app_names), key=str.lower)
    L += ["", f"### OpenFOAM v1912 utilities not ported yet ({len(umissing)})", "",
          "Use OpenFOAM's own for these: VelaCFD reads and writes the same files.", ""]
    L += columns(umissing)

    def named(title, key, note):
        rows = names_and_notes(s.get(key, []))
        rows.sort(key=lambda r: r[0].lower())
        return (["", f"## {title}", "", f"{len(rows)} types. {note}", ""] +
                table([(f"`{n}`", t) for n, t in rows], ["Type", "Notes"]))

    L += named("Boundary conditions", "Boundary conditions",
               "Patch field types (`type` in `0/` files). An unknown type stops the run "
               "with the list of supported ones. See [numerics.md](numerics.md#boundary-conditions).")
    models = {}
    for m in s.get("Momentum transport models", []):
        kind, _, name = m.partition(" ")
        models.setdefault(kind, []).append(name or kind)
    L += ["", "## Turbulence and momentum transport models", "",
          f"{sum(len(v) for v in models.values())} models. `simulationType` and the model in `constant/momentumTransport` (or "
          "`turbulenceProperties`). See [solvers.md](solvers.md#turbulence-models).", ""]
    L += table([(k, ", ".join(f"`{x}`" for x in v)) for k, v in models.items()], ["Type", "Models"])
    L += named("fvOptions sources and constraints", "fvOptions sources and constraints",
               "`constant/fvOptions` and `system/fvOptions` types. Unsupported types or settings "
               "stop with `unsupported [fvOptions]`. See [fv-options.md](fv-options.md).")
    fos = function_objects()
    L += ["", "## Function objects", "",
          f"{len(fos)} types. `functions` in `system/controlDict`, and `vela -postProcess -func ...`. A type "
          "not listed is reported as *ignored* and not run. See "
          "[function-objects.md](function-objects.md).", ""]
    L += columns(fos, 3)
    L += ["", "Not supported: `runTimePostProcessing` (OpenFOAM v2412). The case runs, but VelaCFD does not "
          "render these images and says so in the log; ParaView can make them from the written results."]
    L += ["", "## Discretisation schemes", "", "`fvSchemes` entries. See [numerics.md](numerics.md#schemes-fvschemes).", ""]
    L += table([tuple(x.split(": ", 1)) if ": " in x else (x, "") for x in s.get("Schemes", [])],
               ["Dictionary", "Supported"])
    ls = s.get("Linear solvers", [])
    L += ["", "## Linear solvers", "", "`fvSolution` solvers. See [numerics.md](numerics.md#linear-solvers-fvsolution).", ""]
    L += [f"- {x}" for x in ls]
    return "\n".join(L).rstrip() + "\n"


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    text = render(sys.argv[1])
    if "--check" in sys.argv[2:]:
        if not OUT.exists() or OUT.read_text() != text:
            print("docs/features.md is out of date: run ci/docs/features.py <build>/vela")
            return 1
        print("docs/features.md is up to date")
        return 0
    OUT.write_text(text)
    print(f"wrote {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
