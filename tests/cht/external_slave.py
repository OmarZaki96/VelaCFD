#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# A deterministic external program for the externalCoupled gate
# (tests/cht/cht_validation.sh), the counterpart of the externalSolver
# script of OpenFOAM's externalCoupledHeater tutorial:
#   external_slave.py <case-dir> <field> <data-dir relative to comms> <patches> <init value> [<n>:<action>]
# <patches> lists the group's patches in file order as nFaces:type
# (fixedValue, mixed, externalCoupled or externalCoupledTemperature), comma
# separated. It writes the first <field>.in (every face "init 0 1" on a
# fixedValue or externalCoupledTemperature patch, "init 0 init 0 1" on a
# mixed or externalCoupled one), creates the lock file, and then, each time
# the lock file is gone and <field>.out exists, archives <field>.out to
# comms/archive/<field>.<n>.out and answers "value+10 -50 0.5" per face of a
# fixedValue patch, "value snGrad value+10 -50 0.5" per face of a mixed or
# externalCoupled one and "T+10 -50 0.5" per face of an
# externalCoupledTemperature one (its line "area T qDot htc"), until the
# lock file says status=done. With <n>:<action> (writeNow, noWriteNow or
# nextWrite) the lock file of the n-th answer reads action=<action>.
import os
import sys
import time

T0 = time.time()
TRACE = os.environ.get("VELA_SLAVE_TRACE")


def trace(msg):
    if TRACE:
        print("%.2f %s" % (time.time() - T0, msg), file=sys.stderr, flush=True)

case, field, data, spec, init = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5])
stop_n, stop_action = (int(sys.argv[6].split(":")[0]), sys.argv[6].split(":")[1]) if len(sys.argv) > 6 else (-1, "")
types = []
for item in spec.split(","):
    n, t = item.split(":")
    if t not in ("fixedValue", "mixed", "externalCoupled", "externalCoupledTemperature"):
        sys.exit("external_slave: patch type " + t)
    types += [t] * int(n)
n_faces = len(types)
comms = os.path.join(case, "comms")
lock = os.path.join(comms, "OpenFOAM.lock")
d = os.path.join(comms, data)
os.makedirs(d, exist_ok=True)
os.makedirs(os.path.join(comms, "archive"), exist_ok=True)
if os.path.exists(lock):
    os.remove(lock)


def write_in(rows):
    tmp = os.path.join(d, field + ".in.tmp")
    with open(tmp, "w") as f:
        for r in rows:
            f.write(" ".join("%.17g" % x for x in r) + "\n")
    os.replace(tmp, os.path.join(d, field + ".in"))


def use_master(action=""):
    trace("lock created " + action)
    tmp = lock + ".tmp"
    with open(tmp, "w") as f:
        f.write("action=%s\n" % action if action else "status=openfoam\n")
    # The solver rewrites the lock file at the end (status=done), also when
    # it runs as another user.
    os.chmod(tmp, 0o666)
    os.replace(tmp, lock)


FIVE = ("mixed", "externalCoupled")
write_in([(init, 0.0, init, 0.0, 1.0) if t in FIVE else (init, 0.0, 1.0) for t in types])
use_master()
step = 0
# No wall-clock limit on the run as a whole (a loaded machine can take many
# minutes for the solver's start-up, which once made a fixed 600 s limit
# fail the gate): the program follows the solver process (VELA_SLAVE_PID)
# and gives up only after 1800 s without an exchange.
solver_pid = int(os.environ.get("VELA_SLAVE_PID", "0") or 0)


def solver_alive():
    if solver_pid <= 0:
        return True
    try:
        os.kill(solver_pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        pass
    return True


deadline = time.time() + 1800
while time.time() < deadline:
    if not solver_alive():
        # (its last act may be the lock file's status=done: read it first)
        try:
            with open(lock) as f:
                if "status=done" in f.read():
                    break
        except FileNotFoundError:
            pass
        sys.exit("external_slave: the solver exited after %d exchanges" % step)
    if os.path.exists(lock):
        try:
            with open(lock) as f:
                if "status=done" in f.read():
                    break
        except FileNotFoundError:
            pass
        time.sleep(0.01)
        continue
    trace("lock gone")
    out = os.path.join(d, field + ".out")
    # The solver writes <field>.out before it removes the lock file; before
    # the first exchange (initByExternal) it removes the lock file and waits
    # for it without writing (the file may then be missing or empty):
    # signal again.
    lines, text = [], ""
    for _ in range(100):
        time.sleep(0.02)
        if os.path.exists(out):
            with open(out) as f:
                text = f.read()
            lines = [l for l in text.splitlines() if l.strip() and not l.lstrip().startswith("#")]
            if len(lines) == n_faces and text.endswith("\n"):
                break
    else:
        if step == 0:
            use_master()
            continue
        sys.exit("external_slave: %s has %d values, expected %d" % (out, len(lines), n_faces))
    step += 1
    with open(os.path.join(comms, "archive", "%s.%d.out" % (field, step)), "w") as f:
        f.write(text)
    rows = []
    for l, t in zip(lines, types):
        v = [float(x) for x in l.split()]
        if len(v) != (5 if t in FIVE else 4 if t == "externalCoupledTemperature" else 2):
            sys.exit("external_slave: %s: %d columns on a %s face" % (out, len(v), t))
        if t in FIVE:
            rows.append((v[0], v[1], v[0] + 10, -50.0, 0.5))
        elif t == "externalCoupledTemperature":
            rows.append((v[1] + 10, -50.0, 0.5))
        else:
            rows.append((v[0] + 10, -50.0, 0.5))
    write_in(rows)
    use_master(stop_action if step == stop_n else "")
    deadline = time.time() + 1800
else:
    sys.exit("external_slave: timed out")
print("external_slave: %d exchanges" % step)
