#!/usr/bin/env python3
"""Minimal RunPod REST client for VelaCFD CI (stdlib only).

API: https://docs.runpod.io/api-reference-v2 (base https://api.runpod.io/v2,
"Authorization: Bearer <key>"). Used where a GPU with NVIDIA's own driver library is
needed (packet.ai pods forward CUDA through their own libcuda, which brae can't use).
Every CI pod is named velacfd-ci-*, so the reaper can find leftovers.

The pod runs a plain CUDA image and starts sshd itself from PUBLIC_KEY (a per-run key),
so nothing is registered on the account.

Subcommands
  catalog                                     print GPU availability (diagnostics only)
  launch-any <name> <pubkey-file> "<gpu1>|<gpu2>"  first GPU type accepted wins;
                                              print "pod_id usd_per_hr gpu"
  wait <id> <timeout-s>                       wait until running with SSH; print "user ip port"
  terminate <id>                              terminate (idempotent) and confirm it is gone
  find <name>                                 print ids of live pods with this name
  reap <max-age-s>                            terminate velacfd-ci-* pods older than max-age
"""
import datetime as dt
import json
import os
import sys
import time
import urllib.error
import urllib.request

BASE = os.environ.get("RUNPOD_API", "https://api.runpod.io/v2")
KEY = os.environ.get("RUNPOD_API_KEY", "")
IMAGE = os.environ.get("RUNPOD_IMAGE", "nvidia/cuda:12.6.3-base-ubuntu24.04")
# GPUs per pod (multi-GPU runs of decomposed cases use 2).
GPU_COUNT = int(os.environ.get("RUNPOD_GPU_COUNT", "1"))
DEAD = {"TERMINATED"}

# Starts sshd in a plain CUDA image (the NVIDIA runtime mounts nvidia-smi and libcuda).
SSHD = ("set -e; export DEBIAN_FRONTEND=noninteractive; apt-get update -qq; "
        "apt-get install -y -qq --no-install-recommends openssh-server >/dev/null; "
        "mkdir -p /root/.ssh /run/sshd; chmod 700 /root/.ssh; "
        'printf "%s\\n" "$PUBLIC_KEY" > /root/.ssh/authorized_keys; chmod 600 /root/.ssh/authorized_keys; '
        "exec /usr/sbin/sshd -D -e")


class Refused(Exception):
    """This GPU type can't be placed now (capacity, access or concurrency): try the next."""


def api(method, path, body=None, ok404=False, tries=4):
    data = json.dumps(body).encode() if body is not None else None
    h = {"Authorization": f"Bearer {KEY}", "Accept": "application/json",
         "User-Agent": "velacfd-ci/1.0"}
    if data is not None:
        h["Content-Type"] = "application/json"
    for attempt in range(tries):
        req = urllib.request.Request(BASE + path, data=data, method=method, headers=h)
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                raw = r.read()
                return json.loads(raw) if raw.strip() else {}
        except urllib.error.HTTPError as e:
            msg = e.read().decode(errors="replace")[:600]
            if e.code == 404 and ok404:
                return None
            if method == "POST" and e.code in (400, 403, 409):
                raise Refused(f"HTTP {e.code}: {msg}")
            if e.code == 402:
                sys.exit(f"RunPod: insufficient balance (HTTP 402): {msg}")
            # A create is never retried blindly (no idempotency key): the caller checks by name.
            if e.code in (429, 500, 502, 503, 504) and attempt < tries - 1 and method != "POST":
                wait = int(e.headers.get("Retry-After") or 5 * (attempt + 1))
                time.sleep(min(wait, 60))
                continue
            sys.exit(f"RunPod {method} {path} -> HTTP {e.code}: {msg}")
        except (urllib.error.URLError, TimeoutError) as e:
            if attempt < tries - 1 and method != "POST":
                time.sleep(5 * (attempt + 1))
                continue
            sys.exit(f"RunPod {method} {path} failed: {e}")


def pods():
    r = api("GET", "/pods")
    if isinstance(r, list):
        return r
    for k in ("pods", "items", "data"):
        if isinstance(r.get(k), list):
            return r[k]
    return []


def cmd_catalog(out=sys.stdout):
    r = api("GET", "/catalog/gpus?include=AVAILABILITY&product=POD")
    print("catalog: " + json.dumps(r)[:4000], file=out)


def cmd_available(gpus, wait="0"):
    """Print the first of gpus ('|'-separated ids) the catalog lists with
    Secure Cloud availability, polling every 2 minutes for up to wait
    seconds; exit 1 when none frees up. Rents nothing."""
    want = [g.strip() for g in gpus.split("|") if g.strip()]
    end = time.time() + float(wait)
    while True:
        try:
            r = api("GET", "/catalog/gpus?include=AVAILABILITY&product=POD")
            for g in r.get("gpus", []):
                if g.get("id") in want and g.get("secure") and g.get("availability") not in (None, "NONE"):
                    print(f"{g['id']} {g.get('availability')} ${(g.get('price') or {}).get('secure')}/h")
                    return
            print(f"{time.strftime('%H:%M:%S')}: none of {want} free", file=sys.stderr)
        except SystemExit as e:
            print(f"catalog: {e}", file=sys.stderr)
        if time.time() >= end:
            sys.exit(1)
        time.sleep(120)


def live_by_name(name):
    return [p for p in pods() if p.get("name") == name and p.get("status") not in DEAD]


def cmd_launch_any(name, pubfile, gpus):
    with open(pubfile) as f:
        pub = f.read().strip()
    try:
        cmd_catalog(sys.stderr)
    except SystemExit as e:
        print(f"catalog: {e}", file=sys.stderr)
    for gpu in [g.strip() for g in gpus.split("|") if g.strip()]:
        if live_by_name(name):
            sys.exit(f"a pod named {name} already exists; not creating another")
        body = {"name": name, "image": IMAGE, "cloud": "SECURE",
                "gpu": {"id": gpu, "count": GPU_COUNT, "minCudaVersion": "13.0"},
                "disk": 60, "ports": ["22/tcp"], "env": {"PUBLIC_KEY": pub},
                "entrypoint": ["bash", "-c"], "cmd": [SSHD]}
        try:
            p = api("POST", "/pods", body)
        except Refused as e:
            print(f"{gpu}: refused: {e}", file=sys.stderr)
            continue
        except SystemExit as e:
            # The create may still have happened (timeout, 5xx): look for it by name.
            live = live_by_name(name)
            if live:
                p = live[0]
            else:
                print(f"{gpu}: {e}", file=sys.stderr)
                continue
        pid = p.get("id")
        if not pid:
            live = live_by_name(name)
            pid = live[0]["id"] if live else None
        if not pid:
            sys.exit(f"create returned no pod id: {json.dumps(p)[:600]}")
        print(f"launched {gpu}: {json.dumps({k: p.get(k) for k in ('id', 'status', 'cost', 'dataCenterId', 'cudaVersion')})}",
              file=sys.stderr)
        print(pid, p.get("cost"), gpu.replace(" ", "_"))
        return
    sys.exit(f"No RunPod capacity for any of: {gpus}. Nothing was rented; try again later.")


def ssh_of(p):
    d = (p.get("ssh") or {}).get("direct") or {}
    if d.get("host") and d.get("port"):
        return d.get("username") or "root", d["host"], d["port"]
    for port in ((p.get("runtime") or {}).get("ports") or []):
        if port.get("private") == 22 and port.get("public") and port.get("ip"):
            return "root", port["ip"], port["public"]
    return None


def cmd_wait(pid, timeout):
    end = time.time() + float(timeout)
    last = None
    while time.time() < end:
        p = api("GET", f"/pods/{pid}")
        st = p.get("status")
        if st != last:
            print(f"pod {pid}: {st}", file=sys.stderr, flush=True)
            last = st
        if st in ("ERROR", "EXITED", "TERMINATED"):
            sys.exit(f"pod {pid} is {st}")
        conn = ssh_of(p) if st == "RUNNING" else None
        if conn:
            print(*conn)
            return
        time.sleep(10)
    sys.exit(f"pod {pid} not running with SSH after {timeout}s")


def cmd_terminate(pid):
    p = api("GET", f"/pods/{pid}", ok404=True)
    if p is None or p.get("status") in DEAD:
        print(f"pod {pid} already gone")
        return
    api("DELETE", f"/pods/{pid}", ok404=True)
    for _ in range(18):
        p = api("GET", f"/pods/{pid}", ok404=True)
        if p is None or p.get("status") in DEAD:
            print(f"pod {pid} terminated")
            return
        time.sleep(5)
    sys.exit(f"pod {pid} still {p.get('status')} after terminate")


def cmd_find(name):
    for p in live_by_name(name):
        print(p["id"])


def cmd_reap(max_age):
    now = dt.datetime.now(dt.timezone.utc)
    bad = 0
    for p in pods():
        if not (p.get("name") or "").startswith("velacfd-ci-") or p.get("status") in DEAD:
            continue
        try:
            created = dt.datetime.fromisoformat(p["createdAt"].replace("Z", "+00:00"))
            age = (now - created).total_seconds()
        except Exception:
            age = float("inf")
        if age > float(max_age):
            print(f"reaping {p['name']} ({p['id']}), status {p.get('status')}, age {age:.0f}s")
            try:
                cmd_terminate(p["id"])
            except SystemExit as e:
                print(e)
                bad = 1
        else:
            print(f"keeping {p['name']} ({p['id']}), age {age:.0f}s")
    sys.exit(bad)


if __name__ == "__main__":
    if not KEY:
        sys.exit("RUNPOD_API_KEY is not set")
    cmd, *args = sys.argv[1:] or ["help"]
    fn = globals().get("cmd_" + cmd.replace("-", "_"))
    if not fn:
        sys.exit(__doc__)
    fn(*args)
