#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""case_bundle.py <case> <out> [dir...]: one file holding the case's files.

Each regular file under the given directories (default: everything but
log.* files) is written as "=== <path>\\n" and its bytes from the FoamFile
line on (the banner differs between OpenFOAM and VelaCFD); a symbolic link
as "=== <path> -> <target>". Paths are sorted, so two cases with the same
files give the same bundle.
"""
import os
import sys


def main():
    root, out = sys.argv[1], sys.argv[2]
    tops = sys.argv[3:] or ["."]
    entries = []
    for top in tops:
        base = os.path.join(root, top)
        if os.path.islink(base) or os.path.isfile(base):
            entries.append(os.path.normpath(top))
            continue
        for d, dirs, files in os.walk(base):
            for n in list(dirs):
                if os.path.islink(os.path.join(d, n)):
                    files.append(n)
                    dirs.remove(n)
            for n in files:
                rel = os.path.normpath(os.path.relpath(os.path.join(d, n), root))
                if os.path.basename(rel).startswith("log.") or rel.endswith("args"):
                    continue
                entries.append(rel)
    with open(out, "wb") as f:
        for rel in sorted(entries):
            p = os.path.join(root, rel)
            if os.path.islink(p):
                f.write(f"=== {rel} -> {os.readlink(p)}\n".encode())
                continue
            data = open(p, "rb").read()
            at = data.find(b"FoamFile")
            f.write(f"=== {rel}\n".encode())
            f.write(data[at:] if at >= 0 else data)


if __name__ == "__main__":
    main()
