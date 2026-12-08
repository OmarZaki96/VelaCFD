#!/usr/bin/env python3
"""Throwaway: compile this shard's variants with nvcc, a timeout each.

usage: run_shard.py BUILD VARDIR SHARD NSHARDS [TIMEOUT] [JOBS]
"""
import concurrent.futures as cf, json, os, shlex, subprocess, sys, time

build, vardir, shard, nsh = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
tmo = int(sys.argv[5]) if len(sys.argv) > 5 else 600
jobs = int(sys.argv[6]) if len(sys.argv) > 6 else 3
cc = json.load(open(os.path.join(build, "compile_commands.json")))
src_dir = os.path.abspath("src/solvers")
cmds = {}
for e in cc:
    if os.path.basename(e["file"]).startswith("reacting_multiphase_"):
        cmds[os.path.splitext(os.path.basename(e["file"]))[0]] = e
files = sorted(f for f in os.listdir(vardir) if f.endswith(".cpp"))
mine = [f for i, f in enumerate(files) if i % nsh == shard]

def run(f):
    stem = f.split("__")[0]
    e = cmds[stem]
    args = shlex.split(e["command"]) if "command" in e else list(e["arguments"])
    out = []
    skip = False
    for a in args:
        if skip:
            skip = False; out.append("/tmp/" + f + ".o"); continue
        if a == "-o":
            skip = True; out.append(a); continue
        if a == "-Werror" or "Werror" in a:
            continue
        if a == e["file"] or a.endswith("src/solvers/" + stem + ".cpp"):
            out.append(os.path.abspath(os.path.join(vardir, f))); continue
        out.append(a)
    out.insert(1, "-I" + src_dir)
    t = time.time()
    try:
        p = subprocess.run(out, cwd=e["directory"], capture_output=True, text=True, timeout=tmo)
        st = "ok" if p.returncode == 0 else "error"
        msg = (p.stderr or "")[-600:]
    except subprocess.TimeoutExpired:
        st, msg = "TIMEOUT", ""
    return f, st, time.time() - t, msg

with cf.ThreadPoolExecutor(jobs) as ex:
    for f, st, dt, msg in ex.map(run, mine):
        print(f"RESULT {st:8s} {dt:7.1f}s {f}", flush=True)
        if st == "error":
            print(msg)
