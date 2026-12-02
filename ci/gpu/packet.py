#!/usr/bin/env python3
"""Minimal packet.ai REST client for VelaCFD CI (stdlib only).

API: https://dash.packet.ai/llms-full.txt  (base /api/v2, X-API-Key header).
Every CI pod is named velacfd-ci-*, so the reaper can find leftovers.

Subcommands
  pick <name-substring>            print "product_id region1,region2,.. price_cents name" of the
                                   cheapest available hourly 1-GPU product matching
  sshkey-add <name> <pubkey-file>  register an SSH public key, print its id
  sshkey-del <id>                  remove an SSH key (ignores 404)
  launch <name> <product> <regions> <sshkey-id>  launch in the first region that accepts, print id
  launch-any <name> <sshkey-id> "<pat1>|<pat2>"  first pattern with capacity wins; print "id cents name"
  wait <id> <timeout-s>            wait until state is running (exit 1 on failed/timeout)
  conn <id>                        print "username ip port"
  terminate <id>                   terminate (idempotent) and confirm it is going away
  find <name>                      print id of a live pod with this name
  reap <max-age-s>                 terminate velacfd-ci-* pods older than max-age
  wallet                           print the wallet balance in dollars
"""
import datetime as dt
import json
import os
import sys
import time
import urllib.error
import urllib.request
import uuid

BASE = os.environ.get("PACKET_API", "https://dash.packet.ai/api/v2")
KEY = os.environ.get("PACKET_API_KEY", "")
DEAD = {"terminating", "terminated"}


class RegionRefused(Exception):
    """The platform said this product can't be deployed in the chosen region."""


def api(method, path, body=None, headers=None, ok404=False, tries=4):
    data = json.dumps(body).encode() if body is not None else None
    # A custom User-Agent: Cloudflare in front of the API blocks Python-urllib's default (error 1010).
    h = {"X-API-Key": KEY, "Accept": "application/json", "User-Agent": "velacfd-ci/1.0 (+curl-compatible)"}
    if data is not None:
        h["Content-Type"] = "application/json"
    h.update(headers or {})
    for attempt in range(tries):
        req = urllib.request.Request(BASE + path, data=data, method=method, headers=h)
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                raw = r.read()
                return json.loads(raw) if raw.strip() else {}
        except urllib.error.HTTPError as e:
            msg = e.read().decode(errors="replace")[:500]
            if e.code == 404 and ok404:
                return None
            # Retry only transient errors; 409 = same Idempotency-Key still in flight.
            if e.code == 409 and "region" in msg.lower():
                raise RegionRefused(msg)
            if e.code in (409, 429, 500, 502, 503, 504) and attempt < tries - 1:
                time.sleep(5 * (attempt + 1))
                continue
            sys.exit(f"packet.ai {method} {path} -> HTTP {e.code}: {msg}")
        except (urllib.error.URLError, TimeoutError) as e:
            if attempt < tries - 1:
                time.sleep(5 * (attempt + 1))
                continue
            sys.exit(f"packet.ai {method} {path} failed: {e}")


def pods():
    return api("GET", "/instances").get("instances", [])


def gpu_count(p):
    if p.get("gpuCount"):
        return int(p["gpuCount"])
    head = (p.get("name") or "").strip().split(" x ", 1)[0]  # names look like "1 x NVIDIA RTX 4090 Dynamic"
    return int(head) if head.isdigit() else 1


def cmd_pick(pattern):
    opts = api("GET", "/instances/launch-options")
    pat = pattern.lower().replace(" ", "")
    prods = []
    for p in opts.get("products", []):
        if pat not in (p.get("name") or "").lower().replace(" ", ""):
            continue
        why = []
        if p.get("available") is False:
            why.append("not available")
        if (p.get("billingType") or "hourly") == "monthly":
            why.append("monthly")
        if gpu_count(p) != 1:
            why.append(f"{gpu_count(p)} GPUs")
        if not p.get("pricePerHourCents"):
            why.append("no hourly price")
        fields = {k: p.get(k) for k in ("name", "available", "billingType", "gpuCount", "pricePerHourCents", "serviceId")}
        print(("skip " + ", ".join(why) + ": " if why else "candidate: ") + json.dumps(fields), file=sys.stderr)
        if not why:
            prods.append(p)
    if not prods:
        names = sorted({(p.get("name") or "").strip() for p in opts.get("products", [])})
        sys.exit(f"No usable hourly 1-GPU product matches '{pattern}'. Products: {names}")
    all_regions = [r["id"] for r in opts.get("regions", [])]
    for p in sorted(prods, key=lambda p: p.get("pricePerHourCents") or 1e9):
        sid = p.get("serviceId")
        regions = list(all_regions)
        if sid:
            chk = api("GET", f"/instances/category-check?serviceId={sid}") or {}
            print("category-check: " + json.dumps(chk)[:800], file=sys.stderr)
            served = []
            for r in (chk.get("serviceRegions") or {}).get(sid) or []:
                rid = r.get("id") if isinstance(r, dict) else r
                if rid is not None:
                    served.append(int(rid))
            free = {int(r): (n or 0) for r, n in ((chk.get("freeSlots") or {}).get(sid) or {}).items()}
            if served:
                regions = served
            if free:
                # Regions with free slots first (most slots first); sold-out regions dropped
                # unless the check itself failed.
                with_slots = sorted([r for r in regions if free.get(r, 0) > 0], key=lambda r: -free[r])
                with_slots += [r for r, n in sorted(free.items(), key=lambda kv: -kv[1]) if n > 0 and r not in with_slots]
                regions = with_slots if (with_slots or not chk.get("checkFailed")) else regions
        if regions:
            print(p["id"], ",".join(str(r) for r in regions), p.get("pricePerHourCents"), p.get("name"))
            return
    sys.exit(f"Products matching '{pattern}' exist but none has free capacity right now.")


def cmd_sshkey_add(name, pubfile):
    with open(pubfile) as f:
        pub = f.read().strip()
    r = api("POST", "/account/ssh-keys", {"name": name, "publicKey": pub})
    print(r["key"]["id"])


def cmd_sshkey_del(kid):
    api("DELETE", f"/account/ssh-keys?id={kid}", ok404=True)


def cmd_launch(name, product, regions, sshkey):
    """Launch in the first region that accepts; regions is a comma-separated list."""
    for region in regions.split(","):
        body = {"product_id": product, "region_id": int(region), "name": name,
                "ssh_key_ids": [sshkey]}
        # Fixed key per (pod name, region): a retried launch never creates a second pod.
        key = str(uuid.uuid5(uuid.NAMESPACE_URL, f"velacfd/{name}/{region}"))
        try:
            pid = api("POST", "/instances", body, headers={"Idempotency-Key": key})["id"]
        except RegionRefused as e:
            print(f"region {region} refused: {e}", file=sys.stderr)
            continue
        print(f"launched in region {region}", file=sys.stderr)
        print(pid)
        return
    sys.exit(f"No region accepted product {product} (tried {regions}).")


def cmd_launch_any(name, sshkey, patterns):
    """Try each '|'-separated product pattern in order (cheapest product first within
    a pattern, every region with capacity) and launch the first that is accepted.
    Prints "pod_id price_cents product name"."""
    import contextlib
    import io
    for pat in [x.strip() for x in patterns.split("|") if x.strip()]:
        out = io.StringIO()
        try:
            with contextlib.redirect_stdout(out):
                cmd_pick(pat)
        except SystemExit as e:
            print(f"{pat}: {e}", file=sys.stderr)
            continue
        product, regions, cents, pname = out.getvalue().strip().split(" ", 3)
        out = io.StringIO()
        try:
            with contextlib.redirect_stdout(out):
                cmd_launch(name, product, regions, sshkey)
        except SystemExit as e:
            print(f"{pname}: {e}", file=sys.stderr)
            continue
        print(out.getvalue().strip(), cents, pname)
        return
    sys.exit(f"No GPU capacity for any of: {patterns}. Nothing was rented; try again later.")


def cmd_wait(pid, timeout):
    end = time.time() + float(timeout)
    last = None
    while time.time() < end:
        p = api("GET", f"/instances/{pid}")
        st = p.get("state")
        if st != last:
            print(f"pod {pid}: {st}", flush=True)
            last = st
        if st == "running":
            return
        if st in ("failed", "terminated", "terminating", "stopped"):
            sys.exit(f"pod {pid} is {st}: {p.get('failure_reason') or ''}")
        time.sleep(10)
    sys.exit(f"pod {pid} not running after {timeout}s")


def cmd_conn(pid):
    c = api("GET", f"/instances/{pid}/connection")
    print(c["username"], c["ip"], c["port"])


def cmd_terminate(pid):
    p = api("GET", f"/instances/{pid}", ok404=True)
    if p is None or p.get("state") in DEAD:
        print(f"pod {pid} already gone")
        return
    api("DELETE", f"/instances/{pid}", ok404=True)
    for _ in range(18):
        p = api("GET", f"/instances/{pid}", ok404=True)
        if p is None or p.get("state") in DEAD:
            print(f"pod {pid} terminated")
            return
        time.sleep(5)
    sys.exit(f"pod {pid} still {p.get('state')} after terminate")


def cmd_find(name):
    for p in pods():
        if p.get("name") == name and p.get("state") not in DEAD:
            print(p["id"])
            return


def cmd_reap(max_age):
    now = dt.datetime.now(dt.timezone.utc)
    bad = 0
    for p in pods():
        if not (p.get("name") or "").startswith("velacfd-ci-") or p.get("state") in DEAD:
            continue
        try:
            created = dt.datetime.fromisoformat(p["created_at"].replace("Z", "+00:00"))
            age = (now - created).total_seconds()
        except Exception:
            age = float("inf")
        if age > float(max_age):
            print(f"reaping {p['name']} ({p['id']}), state {p.get('state')}, age {age:.0f}s")
            try:
                cmd_terminate(p["id"])
            except SystemExit as e:
                print(e)
                bad = 1
        else:
            print(f"keeping {p['name']} ({p['id']}), age {age:.0f}s")
    # Stale CI SSH keys (a crashed run may have left one).
    for k in api("GET", "/account/ssh-keys").get("keys", []):
        if (k.get("name") or "").startswith("velacfd-ci-"):
            try:
                created = dt.datetime.fromisoformat(k["createdAt"].replace("Z", "+00:00"))
                if (now - created).total_seconds() > float(max_age):
                    cmd_sshkey_del(k["id"])
                    print(f"removed stale ssh key {k['name']}")
            except Exception:
                pass
    sys.exit(bad)


def cmd_wallet():
    w = api("GET", "/wallet")
    print(f"{w.get('balance_cents', 0) / 100:.2f}")


if __name__ == "__main__":
    if not KEY:
        sys.exit("PACKET_API_KEY is not set")
    cmd, *args = sys.argv[1:] or ["help"]
    fn = globals().get("cmd_" + cmd.replace("-", "_"))
    if not fn:
        sys.exit(__doc__)
    fn(*args)
