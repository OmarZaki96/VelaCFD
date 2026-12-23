#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Result cache for OpenFOAM solver runs in CI.

The validation gates run OpenFOAM v1912 on each case and compare VelaCFD
with it. OpenFOAM's results only change when the case or OpenFOAM changes,
so pull requests can reuse the results that runs on main recorded.

  of_cache.py install <shim-dir>
      Puts a shim for every OpenFOAM solver (each *Foam executable on PATH)
      in <shim-dir>; put <shim-dir> first on PATH (after sourcing
      OpenFOAM's bashrc) for the gates to go through it.

  <shim-dir>/<solver> [args]     (what the gates call)
      Keys the run on the solver, its arguments, every file of the case
      (path and bytes) and VELA_OF_CACHE_SALT (the OpenFOAM package
      version). Mode VELA_OF_CACHE_MODE:
        record  always runs OpenFOAM and stores the result (runs on main)
        use     replays a stored result when the key matches: the files
                the run wrote or removed, its output and its exit status;
                otherwise runs OpenFOAM and stores the result
        off     runs OpenFOAM
      Never cached: -parallel runs (MPI ranks), runs that fail, cases that
      couple with another process (externalCoupled) or write by clock
      time, and cases that #include files outside the case (those files
      would not be in the key).

  of_cache.py stats <cache-dir>
      Prints hits and misses of this job (written to <cache-dir>/stats.log).

Environment: VELA_OF_CACHE_DIR (the cache), VELA_OF_CACHE_MODE,
VELA_OF_CACHE_SALT, VELA_OF_CACHE_REAL (written by install: the real
solver paths).
"""

import hashlib
import io
import json
import os
import re
import stat
import subprocess
import sys
import tarfile
import tempfile
import time

SCHEMA = "3"  # 2: directories (empty ones too) are part of the key and the result; 3: logs left out
SKIP_APPS = {"paraFoam"}  # scripts, not solvers
INCLUDE_RE = re.compile(rb'#include\s+"([^"]*)"')
UNCACHEABLE_RE = re.compile(rb"externalCoupled|commsDir|clockTime|cpuTime")


def install(shim_dir):
    os.makedirs(shim_dir, exist_ok=True)
    me = os.path.abspath(__file__)
    os.chmod(me, os.stat(me).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    shim_abs = os.path.abspath(shim_dir)
    real = {}
    for d in os.environ.get("PATH", "").split(os.pathsep):
        if not d or os.path.abspath(d) == shim_abs or not os.path.isdir(d):
            continue
        for name in sorted(os.listdir(d)):
            p = os.path.join(d, name)
            if (name.endswith("Foam") and name not in SKIP_APPS and name not in real
                    and os.path.isfile(p) and os.access(p, os.X_OK)):
                real[name] = p
    with open(os.path.join(shim_dir, "real.json"), "w") as f:
        json.dump(real, f, indent=1, sort_keys=True)
    for name in real:
        link = os.path.join(shim_dir, name)
        if os.path.lexists(link):
            os.remove(link)
        os.symlink(me, link)
    print(f"of_cache: {len(real)} OpenFOAM solvers shimmed in {shim_dir}")
    # A restored cache carries the tally of the job that recorded it; start
    # this job's tally afresh so `stats` reports this job alone.
    cache = os.environ.get("VELA_OF_CACHE_DIR", "")
    if cache:
        try:
            os.remove(os.path.join(cache, "stats.log"))
        except OSError:
            pass


def case_dir(args):
    for i, a in enumerate(args[:-1]):
        if a == "-case":
            return os.path.abspath(args[i + 1])
    return os.getcwd()


# Bytes that differ between two runs of the same case and that no solver
# reads: the logs of earlier steps (log.blockMesh: date, host, PID, times)
# and the date line of the OBJ files surfaceFeatureExtract writes. Keeping
# them in the key made nearly every OpenFOAM run miss the cache.
OBJ_DATE_RE = re.compile(rb"^# Wavefront OBJ file written [^\n]*\n", re.M)


def is_log(name):
    return name.startswith("log.") or name == "log"


def scan(root):
    """{relative path: sha256} of every file under root (symlinks followed),
    and {relative path: "dir"} of every directory below root, so that cases
    differing only by an (empty) directory get different keys. Log files are
    left out and OBJ date lines ignored (see OBJ_DATE_RE)."""
    out = {}
    for d, dirs, files in os.walk(root, followlinks=True):
        dirs.sort()
        for sub in dirs:
            out[os.path.relpath(os.path.join(d, sub), root) + os.sep] = "dir"
        for f in sorted(files):
            if is_log(f):
                continue
            p = os.path.join(d, f)
            try:
                with open(p, "rb") as fh:
                    data = fh.read()
                if f.endswith(".obj"):
                    data = OBJ_DATE_RE.sub(b"", data, count=1)
                out[os.path.relpath(p, root)] = hashlib.sha256(data).hexdigest()
            except OSError:
                pass
    return out


def cacheable(root, files):
    for rel in files:
        if rel.endswith(os.sep):
            continue
        if not ("system" in rel.split(os.sep) or "constant" in rel.split(os.sep)
                or rel.split(os.sep)[0].replace(".", "").isdigit()):
            continue
        try:
            with open(os.path.join(root, rel), "rb") as fh:
                data = fh.read(1 << 20)
        except OSError:
            continue
        if UNCACHEABLE_RE.search(data):
            return False
        for inc in INCLUDE_RE.findall(data):
            s = inc.decode(errors="replace")
            if s.startswith("/") or ".." in s or "$" in s and "$FOAM_CASE" not in s:
                return False
    return True


def log_stat(cache, app, what, seconds):
    try:
        os.makedirs(cache, exist_ok=True)
        with open(os.path.join(cache, "stats.log"), "a") as f:
            f.write(f"{what} {seconds:.1f} {app}\n")
    except OSError:
        pass


def run_real(real, args, merged):
    """Runs the real solver; returns (status, stdout bytes, stderr bytes)."""
    with tempfile.TemporaryFile() as out, tempfile.TemporaryFile() as err:
        rc = subprocess.call([real] + args, stdout=out, stderr=subprocess.STDOUT if merged else err)
        out.seek(0)
        err.seek(0)
        return rc, out.read(), err.read()


def emit(out, err):
    sys.stdout.buffer.write(out)
    sys.stdout.buffer.flush()
    sys.stderr.buffer.write(err)
    sys.stderr.buffer.flush()


def shim(app, args):
    here = os.path.dirname(os.path.abspath(sys.argv[0]))
    with open(os.path.join(here, "real.json")) as f:
        real = json.load(f)[app]
    mode = os.environ.get("VELA_OF_CACHE_MODE", "off")
    cache = os.environ.get("VELA_OF_CACHE_DIR", "")
    if mode == "off" or not cache or "-parallel" in args:
        os.execv(real, [real] + args)
    root = case_dir(args)
    before = scan(root)
    if not cacheable(root, before):
        os.execv(real, [real] + args)
    # stdout and stderr going to the same file (2>&1): capture them merged,
    # so the replayed log has the same interleaving.
    try:
        a, b = os.fstat(1), os.fstat(2)
        merged = (a.st_dev, a.st_ino) == (b.st_dev, b.st_ino)
    except OSError:
        merged = False
    key_src = json.dumps([SCHEMA, os.environ.get("VELA_OF_CACHE_SALT", ""), app, args,
                          os.path.relpath(os.getcwd(), root) if os.getcwd() != root else ".",
                          merged, sorted(before.items())])
    key = hashlib.sha256(key_src.encode()).hexdigest()
    entry = os.path.join(cache, key[:2], key + ".tar.gz")

    if mode == "use" and os.path.isfile(entry):
        t0 = time.monotonic()
        with tarfile.open(entry, "r:gz") as tar:
            meta = json.load(tar.extractfile("meta.json"))
            for rel in meta["removed"]:
                p = os.path.join(root, rel)
                if os.path.isfile(p) or os.path.islink(p):
                    os.remove(p)
            for rel in sorted(meta.get("removed_dirs", []), reverse=True):
                p = os.path.join(root, rel)
                if os.path.isdir(p) and not os.listdir(p):
                    os.rmdir(p)
            for rel in meta.get("created_dirs", []):
                os.makedirs(os.path.join(root, rel), exist_ok=True)
            members = [m for m in tar.getmembers() if m.name.startswith("files/")]
            for m in members:
                m.name = m.name[len("files/"):]
            tar.extractall(root, members=members, filter="data")
            out = tar.extractfile("stdout").read()
            err = tar.extractfile("stderr").read()
        emit(out, err)
        log_stat(cache, app, "hit", time.monotonic() - t0)
        sys.exit(meta["status"])

    t0 = time.monotonic()
    rc, out, err = run_real(real, args, merged)
    dt = time.monotonic() - t0
    emit(out, err)
    log_stat(cache, app, "miss", dt)
    if rc == 0:
        after = scan(root)
        changed = sorted(r for r, h in after.items() if h != "dir" and before.get(r) != h)
        removed = sorted(r for r, h in before.items() if h != "dir" and r not in after)
        created_dirs = sorted(r for r, h in after.items() if h == "dir" and r not in before)
        removed_dirs = sorted(r for r, h in before.items() if h == "dir" and r not in after)
        os.makedirs(os.path.dirname(entry), exist_ok=True)
        tmp = f"{entry}.{os.getpid()}.tmp"
        with tarfile.open(tmp, "w:gz") as tar:
            def add(name, data):
                ti = tarfile.TarInfo(name)
                ti.size = len(data)
                tar.addfile(ti, io.BytesIO(data))
            add("meta.json", json.dumps({"status": rc, "removed": removed, "app": app,
                                         "created_dirs": created_dirs, "removed_dirs": removed_dirs,
                                         "args": args, "seconds": round(dt, 1)}).encode())
            add("stdout", out)
            add("stderr", err)
            for rel in changed:
                tar.add(os.path.join(root, rel), arcname="files/" + rel, recursive=False)
        os.replace(tmp, entry)
    sys.exit(rc)


def stats(cache):
    hits = misses = 0
    saved = spent = 0.0
    try:
        lines = open(os.path.join(cache, "stats.log")).read().split("\n")
    except OSError:
        lines = []
    for line in lines:
        parts = line.split(" ", 2)
        if len(parts) < 3:
            continue
        if parts[0] == "hit":
            hits += 1
            saved += float(parts[1])
        else:
            misses += 1
            spent += float(parts[1])
    print(f"of_cache: {hits} OpenFOAM runs replayed ({saved:.0f} s), {misses} run ({spent:.0f} s)")


def main():
    app = os.path.basename(sys.argv[0])
    if app.endswith("Foam"):
        shim(app, sys.argv[1:])
    elif len(sys.argv) == 3 and sys.argv[1] == "install":
        install(sys.argv[2])
    elif len(sys.argv) == 3 and sys.argv[1] == "stats":
        stats(sys.argv[2])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
