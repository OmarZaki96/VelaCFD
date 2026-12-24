#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Runs the OpenFOAM validation gates of one CI shard (ci/openfoam-gates/gates.toml).

  run_gates.py --check
      Checks the gate list: names are unique, every shard is in ci.yml's
      openfoam-gates matrix, every gate script under tests/ is listed
      here or run by a job of its own in ci.yml, and the required
      openfoam-compat job waits on every job that needs gates-build.

  run_gates.py <shard> --build <build-dir> --work <work-dir> [--jobs N]
      Runs the shard's gates, N at a time (default: the shard's value in
      [shards]; longest estimate first), each with
      its output in <work-dir>/<name>.log. Source OpenFOAM's etc/bashrc
      first: the gates inherit its environment. A gate's log
      is printed when it finishes; the step fails if any gate failed.
"""

import argparse
import os
import pathlib
import re
import subprocess
import sys
import threading
import time
import tomllib

ROOT = pathlib.Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "ci/openfoam-gates/gates.toml"
WORKFLOW = ROOT / ".github/workflows/ci.yml"


def load():
    data = tomllib.loads(MANIFEST.read_text())
    gates, shards = data["gate"], data.get("shards", {})
    for g in gates:
        for key in ("name", "title", "shard", "script", "estimate"):
            if key not in g:
                sys.exit(f"{MANIFEST}: gate {g.get('name', '?')} has no {key}")
    return gates, shards


def check(gates, jobs):
    errors = []
    names = [g["name"] for g in gates]
    for n in sorted({n for n in names if names.count(n) > 1}):
        errors.append(f"gate name {n} is used twice")
    workflow = WORKFLOW.read_text()
    m = re.search(r"\n  openfoam-gates:\n(?:.*\n)*?\s+shard: \[([^\]]*)\]", workflow)
    if not m:
        errors.append("ci.yml has no openfoam-gates job with a 'shard: [...]' matrix")
        shards = set()
    else:
        shards = {s.strip() for s in m.group(1).split(",") if s.strip()}
    for s in sorted({g["shard"] for g in gates} - shards):
        errors.append(f"shard {s} is not in ci.yml's openfoam-gates matrix (its gates would never run)")
    for s in sorted(shards - {g["shard"] for g in gates}):
        errors.append(f"ci.yml's openfoam-gates matrix has shard {s}, which has no gates")
    for s in sorted(shards ^ set(jobs)):
        errors.append(f"shard {s} must be both in [shards] and in ci.yml's openfoam-gates matrix")
    listed = {g["script"] for g in gates}
    for g in gates:
        if not (ROOT / g["script"]).is_file():
            errors.append(f"{g['name']}: {g['script']} does not exist")
    scripts = sorted(p.relative_to(ROOT).as_posix() for p in (ROOT / "tests").glob("*/*.sh")
                     if "validation" in p.name or p.name == "openfoam_compat.sh")
    for s in scripts:
        if s not in listed and s not in workflow:
            errors.append(f"{s} is not run by CI: add it to {MANIFEST.relative_to(ROOT)}")
    errors += check_required(workflow)
    errors += check_references(gates)
    for e in errors:
        print(f"::error file={MANIFEST.relative_to(ROOT)}::{e}")
    if errors:
        return 1
    print(f"{len(gates)} gates in {len(shards)} shards; every gate script under tests/ runs in CI")
    return 0


def check_required(workflow):
    """Every job that needs gates-build (a gate) must be in the needs of
    openfoam-compat, the one required check: a gate it does not wait on can
    fail without blocking a merge."""
    jobs = {}
    for m in re.finditer(r"^  ([A-Za-z0-9_-]+):\n((?:(?:    .*)?\n)*)", workflow, re.M):
        needs = re.search(r"^    needs: *(\[[^\]]*\]|\S+)", m.group(2), re.M)
        jobs[m.group(1)] = {n.strip() for n in needs.group(1).strip("[]").split(",")} if needs else set()
    if "openfoam-compat" not in jobs:
        return ["ci.yml has no openfoam-compat job (the required check)"]
    gate_jobs = {j for j, needs in jobs.items() if "gates-build" in needs and j != "openfoam-compat"}
    return [f"ci.yml job {j} runs gates but openfoam-compat does not need it: "
            "a failure there would not block a merge" for j in sorted(gate_jobs - jobs["openfoam-compat"])]


def check_references(gates):
    """Stored references keep OpenFOAM's names (postProcessing/, processor*/,
    *.log), which .gitignore ignores elsewhere: a reference left out of git
    makes its gate fail on CI, or pass without comparing anything. Checks that
    .gitignore keeps tests/*/data/ in git, and that every tests/<dir>/data/<name>
    a gate script names exists and holds files."""
    errors = []
    probes = ["postProcessing/0/a.dat", "processor0/0/U", "log.run.log", "case/postProcessing/x/0/b.dat"]
    for probe in probes:
        path = f"tests/io/data/gateRefProbe/{probe}"
        r = subprocess.run(["git", "check-ignore", "-q", "--no-index", path], cwd=ROOT)
        if r.returncode == 0:
            errors.append(f".gitignore ignores {path}: stored gate references would be left out of git")
    for g in gates:
        script = ROOT / g["script"]
        if not script.is_file():
            continue
        here = script.parent
        for name in sorted(set(re.findall(r"\$\{?HERE\}?/data/([A-Za-z0-9_.-]+)", script.read_text(errors="replace")))):
            ref = here / "data" / name
            if not ref.exists() and not any(here.glob(f"data/{name}*")):
                errors.append(f"{g['name']}: {ref.relative_to(ROOT)} is missing")
            elif ref.is_dir() and not any(f.is_file() for f in ref.rglob("*")):
                errors.append(f"{g['name']}: {ref.relative_to(ROOT)} holds no files")
    return errors


def fmt(seconds):
    m, s = divmod(int(round(seconds)), 60)
    return f"{m}m{s:02d}s"


def run(gates, shard, build, work, jobs):
    mine = sorted((g for g in gates if g["shard"] == shard), key=lambda g: -g["estimate"])
    if not mine:
        sys.exit(f"no gates in shard {shard}")
    if not os.environ.get("WM_PROJECT_DIR"):
        print("note: WM_PROJECT_DIR is not set; source OpenFOAM's etc/bashrc first", flush=True)
    work.mkdir(parents=True, exist_ok=True)
    print(f"== shard {shard}: {len(mine)} gates, {jobs} at a time", flush=True)
    queue = list(mine)
    lock = threading.Lock()
    results = []

    def worker():
        while True:
            with lock:
                if not queue:
                    return
                g = queue.pop(0)
                print(f"   start {g['name']}", flush=True)
            env = dict(os.environ)
            # Gates check OpenFOAM's iteration path; the solverSelection gate
            # sets auto itself.
            env.setdefault("VELA_SOLVER_SELECTION", "exact")
            for k, v in g.get("env", {}).items():
                env[k] = os.path.expandvars(str(v))
            log = work / f"{g['name']}.log"
            cmd = ["bash", str(ROOT / g["script"]), str(build), str(work / g["name"])]
            t0 = time.monotonic()
            with open(log, "w") as out:
                rc = subprocess.call(cmd, cwd=ROOT, env=env, stdout=out, stderr=subprocess.STDOUT)
            dt = time.monotonic() - t0
            with lock:
                results.append((g, rc, dt))
                status = "PASS" if rc == 0 else f"FAIL (exit {rc})"
                print(f"::group::{g['name']}: {status}, {fmt(dt)} - {g['title']}", flush=True)
                text = log.read_text(errors="replace")
                sys.stdout.write(text if text else "(the gate printed nothing)\n")
                print("::endgroup::", flush=True)
                if rc != 0:
                    tail = log.read_text(errors="replace").splitlines()[-40:]
                    print(f"::error title={g['name']} failed::{g['title']} (exit {rc})")
                    print(f"---- last lines of {g['name']} ----")
                    print("\n".join(tail), flush=True)

    t0 = time.monotonic()
    threads = [threading.Thread(target=worker) for _ in range(max(1, jobs))]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    wall = time.monotonic() - t0

    failed = [g["name"] for g, rc, _ in results if rc != 0]
    lines = [f"### OpenFOAM gates, shard {shard}: {'FAILED' if failed else 'passed'} in {fmt(wall)}", "",
             "| gate | result | time | estimate |", "|---|---|---|---|"]
    for g, rc, dt in sorted(results, key=lambda r: -r[2]):
        lines.append(f"| {g['name']} | {'pass' if rc == 0 else '**FAIL**'} | {fmt(dt)} | {fmt(g['estimate'])} |")
    print("\n".join(lines))
    summary = os.environ.get("GITHUB_STEP_SUMMARY")
    if summary:
        with open(summary, "a") as f:
            f.write("\n".join(lines) + "\n")
    if failed:
        print(f"== shard {shard}: FAILED: {' '.join(failed)}")
        return 1
    print(f"== shard {shard}: all {len(results)} gates passed")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("shard", nargs="?")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--build", type=pathlib.Path)
    ap.add_argument("--work", type=pathlib.Path)
    ap.add_argument("--jobs", type=int, help="gates at a time (default: the shard's [shards] value)")
    a = ap.parse_args()
    gates, jobs = load()
    if a.check:
        return check(gates, jobs)
    if not (a.shard and a.build and a.work):
        ap.error("give a shard, --build and --work (or --check)")
    return run(gates, a.shard, a.build.resolve(), a.work.resolve(), a.jobs or jobs.get(a.shard, 1))


if __name__ == "__main__":
    sys.exit(main())
