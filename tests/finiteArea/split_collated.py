#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Split collated files (decomposedBlockData, OpenFOAM v1912 or v2412+
# layout) into per-processor files:
#   split_collated.py <processors<N> dir> <out dir> rel...
# writes <out dir>/processor<p>/<rel> for each block of <dir>/<rel>: the
# block's text after its FoamFile header (blocks after the first have none),
# without leading separator or blank lines, so that files written by
# different programs compare as text.
import os
import re
import sys

BLOCK = re.compile(rb"\s*(?://[^\n]*\n\s*)*(\d+)\s*\(")


def blocks(path):
    data = open(path, "rb").read()
    i = data.index(b"FoamFile")
    i = data.index(b"}", i) + 1
    out = []
    while True:
        m = BLOCK.match(data, i)
        if not m:
            break
        n = int(m.group(1))
        s = m.end()
        out.append(data[s:s + n])
        i = s + n + 1
    if not out:
        raise SystemExit(path + ": no decomposedBlockData blocks")
    return out


def body(block):
    i = block.find(b"FoamFile")
    if i >= 0:
        block = block[block.index(b"}", i) + 1:]
    lines = block.split(b"\n")
    while lines and (not lines[0].strip() or lines[0].startswith(b"//")):
        lines.pop(0)
    return b"\n".join(lines)


def main():
    src, dst = sys.argv[1], sys.argv[2]
    for rel in sys.argv[3:]:
        for p, b in enumerate(blocks(os.path.join(src, rel))):
            out = os.path.join(dst, "processor%d" % p, rel)
            os.makedirs(os.path.dirname(out), exist_ok=True)
            # (a header line compare_decomposed.py can find the entries after)
            open(out, "wb").write(b"FoamFile { }\n" + body(b))


if __name__ == "__main__":
    main()
