#!/usr/bin/env python3
"""Fold changelog.d/ fragments into CHANGELOG.md.

Each PR adds one file to changelog.d/ instead of editing CHANGELOG.md, so
parallel PRs never conflict on the changelog. A fragment is named

    changelog.d/<topic>.<section>.md

where <section> is one of: added, changed, deprecated, removed, fixed,
security, performance. Its content is one or more Markdown bullets ("- ...").

Usage:
    ci/changelog/collect.py --check     validate fragment names and content
    ci/changelog/collect.py --preview   print the pending entries, change nothing
    ci/changelog/collect.py             append fragments under ## [Unreleased]
                                        in CHANGELOG.md and delete them
"""
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
FRAG_DIR = ROOT / "changelog.d"
CHANGELOG = ROOT / "CHANGELOG.md"
SECTIONS = ["added", "changed", "deprecated", "removed", "fixed", "security", "performance"]
NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*\.(%s)\.md$" % "|".join(SECTIONS))


def fragments():
    out, errors = {s: [] for s in SECTIONS}, []
    for path in sorted(FRAG_DIR.glob("*")):
        if path.name in ("README.md", ".gitkeep"):
            continue
        m = NAME_RE.match(path.name)
        if not m:
            errors.append(f"{path.name}: name must be <topic>.<section>.md, section one of {', '.join(SECTIONS)}")
            continue
        text = path.read_text(encoding="utf-8").strip()
        if not text.startswith("- "):
            errors.append(f"{path.name}: content must be Markdown bullets starting with '- '")
            continue
        if re.search(r"^#", text, re.M):
            errors.append(f"{path.name}: no headings in fragments; the file name picks the section")
            continue
        out[m.group(1)].append((path, text))
    return out, errors


def collect(frags):
    lines = CHANGELOG.read_text(encoding="utf-8").split("\n")
    try:
        start = lines.index("## [Unreleased]")
    except ValueError:
        sys.exit("CHANGELOG.md has no '## [Unreleased]' heading")
    end = next((i for i in range(start + 1, len(lines))
                if lines[i].startswith("## ") or lines[i].startswith("[Unreleased]:")), len(lines))
    for section in SECTIONS:
        if not frags[section]:
            continue
        heading = "### " + section.capitalize()
        block = "\n".join(text for _, text in frags[section]).split("\n")
        if heading in lines[start:end]:
            h = lines.index(heading, start, end)
            nxt = next((i for i in range(h + 1, end) if lines[i].startswith("### ")), end)
            while nxt - 1 > h and lines[nxt - 1].strip() == "":
                nxt -= 1
            lines[nxt:nxt] = block
            end += len(block)
        else:
            # insert a new section before the first later section, else at the end of [Unreleased]
            order = SECTIONS.index(section)
            later = [i for i in range(start, end) if lines[i].startswith("### ")
                     and lines[i][4:].lower() in SECTIONS
                     and SECTIONS.index(lines[i][4:].lower()) > order]
            at = later[0] if later else end
            while not later and at - 1 > start and lines[at - 1].strip() == "":
                at -= 1
            new = [heading, ""] + block + [""]
            if not later:
                new = [""] + new
            lines[at:at] = new
            end += len(new)
    text = re.sub(r"\n{3,}", "\n\n", "\n".join(lines))
    CHANGELOG.write_text(text, encoding="utf-8")
    for section in SECTIONS:
        for path, _ in frags[section]:
            path.unlink()


def main():
    frags, errors = fragments()
    if errors:
        print("\n".join("error: " + e for e in errors), file=sys.stderr)
        sys.exit(1)
    count = sum(len(v) for v in frags.values())
    if "--check" in sys.argv:
        print(f"{count} changelog fragment(s) OK")
    elif "--preview" in sys.argv:
        for section in SECTIONS:
            if frags[section]:
                print(f"### {section.capitalize()}\n")
                print("\n".join(text for _, text in frags[section]) + "\n")
    else:
        collect(frags)
        print(f"folded {count} fragment(s) into CHANGELOG.md")


if __name__ == "__main__":
    main()
