#!/usr/bin/env python3
"""Compares the per-step cloud summaries of two solver logs.

usage: compare_cloud_log.py <reference log> <other log> [--to T] [--tol TOL] [--min-steps N]

Takes every step of the other log (up to time T) and compares it with the
same time step of the reference: the move-collide sub-cycle count exactly,
the linear momentum (components and magnitude) relative to the magnitude,
and the kinetic energies (linear and rotational) relative to their sum, so
that quantities at round-off level (the momentum normal to a 2-D case, the
rotational energy before the first tangential contact) are not compared
with themselves. Exits non-zero when a difference is above TOL (1e-9).
"""
import re
import sys

NUM = r"-?\d+\.?\d*(?:e[-+]?\d+)?"


def steps(path, to):
    out, t = {}, None
    for line in open(path):
        m = re.match(r"^Time = (\S+)", line)
        if m:
            t = m.group(1)
            if to is not None and float(t) > to + 1e-12:
                break
            out[t] = {}
            continue
        if t is None:
            continue
        s = out[t]
        if "move-collide subCycles" in line:
            s["sub"] = int(line.split()[0])
        elif line.strip().startswith("Linear momentum"):
            s["p"] = [float(x) for x in re.findall(NUM, line.split("=")[1])]
        elif line.strip().startswith("|Linear momentum|"):
            s["|p|"] = float(line.split("=")[1])
        elif line.strip().startswith("Linear kinetic energy"):
            s["KE"] = float(line.split("=")[1])
        elif line.strip().startswith("Rotational kinetic energy"):
            s["KErot"] = float(line.split("=")[1])
        elif line.strip().startswith("Current number of parcels"):
            s["parcels"] = float(line.split("=")[1])
        elif line.strip().startswith("Current mass in system"):
            s["mass"] = float(line.split("=")[1])
        elif line.strip().startswith("- parcels added"):
            s.setdefault("added", []).append(float(line.split("=")[1]))
        elif line.strip().startswith("- mass introduced"):
            s.setdefault("massIn", []).append(float(line.split("=")[1]))
    return out


def main():
    args = sys.argv[1:]
    opts = {"--to": None, "--tol": "1e-9", "--min-steps": "1"}
    for k in list(opts):
        if k in args:
            i = args.index(k)
            opts[k] = args[i + 1]
            del args[i:i + 2]
    to = float(opts["--to"]) if opts["--to"] is not None else None
    a, b = steps(args[0], to), steps(args[1], to)
    if len(b) < int(opts["--min-steps"]):
        sys.exit("only %d steps in %s" % (len(b), args[1]))
    worst, where = 0.0, ""
    for t, sb in b.items():
        sa = a.get(t)
        if sa is None:
            sys.exit("time %s is not in %s" % (t, args[0]))
        if set(sa) != set(sb):
            sys.exit("t = %s: different summary lines: %s vs %s" % (t, sorted(sa), sorted(sb)))
        if sa.get("sub") != sb.get("sub"):
            sys.exit("t = %s: %s vs %s move-collide sub-cycles" % (t, sa.get("sub"), sb.get("sub")))
        diffs = []
        if "p" in sa:
            scale = max(sa["|p|"], 1e-300)
            diffs += [abs(x - y) / scale for x, y in zip(sa["p"] + [sa["|p|"]], sb["p"] + [sb["|p|"]])]
        if "KE" in sa:
            scale = max(sa["KE"] + sa.get("KErot", 0.0), 1e-300)
            diffs += [abs(sa[k] - sb[k]) / scale for k in ("KE", "KErot") if k in sa]
        if sa.get("parcels") != sb.get("parcels") or sa.get("added") != sb.get("added"):
            sys.exit("t = %s: parcels %s vs %s, added by the injectors %s vs %s" %
                     (t, sa.get("parcels"), sb.get("parcels"), sa.get("added"), sb.get("added")))
        for k in ("mass",):
            if k in sa:
                diffs.append(abs(sa[k] - sb[k]) / max(abs(sa[k]), 1e-300))
        if "massIn" in sa:
            if len(sa["massIn"]) != len(sb["massIn"]):
                sys.exit("t = %s: %d vs %d injectors" % (t, len(sa["massIn"]), len(sb["massIn"])))
            diffs += [abs(x - y) / max(abs(x), 1e-300) for x, y in zip(sa["massIn"], sb["massIn"])]
        for d in diffs:
            if d > worst:
                worst, where = d, t
    print("cloud summary, %d steps: max relative difference %.3e%s" % (len(b), worst, " (t = %s)" % where if where else ""))
    return 0 if worst < float(opts["--tol"]) else 1


if __name__ == "__main__":
    sys.exit(main())
