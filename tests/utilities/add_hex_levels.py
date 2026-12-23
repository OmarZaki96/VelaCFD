#!/usr/bin/env python3
"""Add synthetic hexRef8 data (cellLevel, pointLevel, level0Edge) to a
polyMesh directory, sized from its owner file's note, so a utility that maps
these files (renumberMesh) has varied values to reorder.

Usage: add_hex_levels.py <polyMesh dir>
"""
import re
import sys
from pathlib import Path

HEADER = """FoamFile
{{
    format      ascii;
    class       {cls};
    location    "{loc}";
    object      {obj};
}}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

"""


def main():
    d = Path(sys.argv[1])
    note = re.search(r"nPoints:\s*(\d+)\s+nCells:\s*(\d+)", (d / "owner").read_text())
    n_points, n_cells = int(note.group(1)), int(note.group(2))
    parts = d.resolve().parts
    loc = "/".join(parts[len(parts) - 1 - parts[::-1].index("constant") :])

    def label_list(name, values):
        body = "%d\n(\n%s\n)\n" % (len(values), "\n".join(str(v) for v in values))
        (d / name).write_text(HEADER.format(cls="labelList", loc=loc, obj=name) + body)

    # Varied levels: renumbering must carry each value with its cell.
    label_list("cellLevel", [(7 * c) % 5 for c in range(n_cells)])
    label_list("pointLevel", [(3 * p) % 4 for p in range(n_points)])
    (d / "level0Edge").write_text(
        HEADER.format(cls="uniformDimensionedScalarField", loc=loc, obj="level0Edge")
        + "dimensions      [0 1 0 0 0 0 0];\nvalue           0.125;\n"
    )


if __name__ == "__main__":
    main()
