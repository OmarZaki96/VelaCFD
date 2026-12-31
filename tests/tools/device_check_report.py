#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Source lines of VELA_DEVICE_CHECK findings (see docs/development.md).

  device_check_report.py <log file or directory> ... [--depth N]

Reads what the check printed, or the files it left in VELA_DEVICE_CHECK_LOG,
looks the addresses up with addr2line (build with -g1 for file and line) and
prints each distinct finding once, most frequent first, with its first N calls
inside VelaCFD's sources.
"""
import argparse
import collections
import pathlib
import re
import subprocess

p = argparse.ArgumentParser()
p.add_argument("logs", nargs="+")
p.add_argument("--depth", type=int, default=4)
a = p.parse_args()

files = [f for l in map(pathlib.Path, a.logs) for f in (sorted(l.rglob("*.log")) if l.is_dir() else [l])]
finds, wanted = [], collections.defaultdict(set)
for f in files:
    for line in f.read_text(errors="replace").splitlines():
        if m := re.match(r"VELA_DEVICE_CHECK \d+: (.*)", line):
            finds.append((m.group(1), [], f))
        elif finds and (m := re.match(r"(.+?)\((?:[^()+]*)\+?(0x[0-9a-f]+)?\) ?\[(0x[0-9a-f]+)\]", line)):
            finds[-1][1].append((m.group(1), m.group(2)))
            if m.group(2):
                wanted[m.group(1)].add(m.group(2))
names = {}
for obj, addrs in wanted.items():
    addrs = sorted(addrs)
    # The address after a call: one byte back is inside it.
    q = "\n".join(hex(int(x, 16) - 1) for x in addrs)
    out = subprocess.run(["addr2line", "-a", "-f", "-C", "-i", "-e", obj], input=q, text=True, capture_output=True).stdout
    for x, block in zip(addrs, re.split(r"^0x[0-9a-f]+\n", out, flags=re.M)[1:]):
        l = block.splitlines()
        names[obj, x] = [(l[i], l[i + 1].split(" (disc")[0]) for i in range(0, len(l) - 1, 2)]
groups = collections.OrderedDict()
for kind, frames, f in finds:
    calls = []
    for fr in frames:
        for fn, at in names.get(fr, []):
            if m := re.search(r"/((?:src|include/vela|apps|tests)/.*)", at):
                if "core/exec.hpp" not in at and "core/memory" not in at:
                    calls.append((m.group(1), re.sub(r"\(.*", "", fn)[:70]))
    key = (kind, tuple(calls[: a.depth]))
    groups.setdefault(key, set()).add(f.name)
for (kind, calls), fs in sorted(groups.items(), key=lambda g: -len(g[1])):
    print(f"{kind} ({len(fs)} runs, {sorted(fs)[0]})")
    for at, fn in calls or [("(no source line)", "")]:
        print(f"    {at}  {fn}")
