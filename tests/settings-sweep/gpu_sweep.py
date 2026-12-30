#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Settings sweep against stored results (see gpu_sweep.sh).

  gpu_sweep.py <vela> <data-dir> <work-dir> [i/n]

Each row of <data-dir>/rows.tsv is one setting on one small case. The case is
<data-dir>/bases/<base> with the row's files from rows/<id>/init laid over it
(rows/<id>/deleted lists files the setting removes). It runs for 3 steps, and
its end-time fields are compared with rows/<id>/cpu/<time>: what the CPU build
wrote with the GPU's smoother order. The CPU build with that order was checked
against OpenFOAM v2412 when the data was made (columns cpu_vs_of, of_noise).

GPU_SWEEP_ONLY=<regex> runs only the rows whose id matches; GPU_SWEEP_DETAIL=1
prints every field above 1e-8 at every stored time, with the worst cell.

Status per row: match (largest difference over the fields at most 1e-8 of the
field's largest value), close (at most 1e-5, or ten times the CPU run's
difference from OpenFOAM where that is larger: round-off amplified by a limiter
or a wall-function switch), DIFFERS or FAILS (the run
stopped where the CPU run did not). Exits 1 if any row DIFFERS or FAILS.
"""
import os, re, shlex, shutil, subprocess, sys, time

NUM = re.compile(rb'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|nan|inf', re.I)
SKIP = re.compile(r'(ddt0|ddtCorrDdt0)\(|.*_0$|Qdot$')
LAG_SKIP = {'positions', 'coordinates', 'origId', 'origProcId'}


def nums(b):
    return [float(x) for x in NUM.findall(b)]


def internal(path):
    s = open(path, 'rb').read()
    m = re.search(rb'internalField\s+uniform\s+([^;]+);', s)
    if m:
        return ('u', nums(m.group(1)))
    m = re.search(rb'internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\{([^}]*)\}', s)
    if m:
        return ('u', nums(m.group(2)))
    m = re.search(rb'internalField\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(', s)
    if not m:
        return None
    return ('n', nums(s[m.end():s.find(b'\n)', m.end())]))


def cloudList(path):
    s = open(path, 'rb').read()
    i = s.find(b'FoamFile')
    j = s.find(b'}', i) if i >= 0 else 0
    m = re.search(rb'\n\s*(\d+)\s*\(', s[j:])
    if not m:
        m = re.search(rb'\n\s*(\d+)\s*\{([^}]*)\}', s[j:])
        return [float(x) for x in NUM.findall(m.group(2))] * int(m.group(1)) if m else None
    body = s[j + m.end():]
    return nums(body[:body.rfind(b')')])


def relDiff(a, b):
    if len(a) != len(b):
        if len(a) and len(b) % len(a) == 0:
            a = a * (len(b) // len(a))
        elif len(b) and len(a) % len(b) == 0:
            b = b * (len(a) // len(b))
        else:
            return 1.0
    ref = max([abs(x) for x in b] + [1e-12])
    d = max([abs(x - y) for x, y in zip(a, b)] + [0.0]) / ref
    return d if d == d and d != float('inf') else 1.0


def lastTime(case):
    ts = []
    for d in os.listdir(case):
        try:
            if float(d) > 0 and os.path.isdir(os.path.join(case, d)):
                ts.append((float(d), d))
        except ValueError:
            pass
    return max(ts)[1] if ts else None


def allTimes(case):
    ts = []
    for d in os.listdir(case):
        try:
            if float(d) > 0 and os.path.isdir(os.path.join(case, d)):
                ts.append((float(d), d))
        except ValueError:
            pass
    return [d for _, d in sorted(ts)]


def detail(run, ref):
    """Every field at every stored time: one line per time, fields with a difference above 1e-8."""
    out = []
    for tr in allTimes(ref):
        if not os.path.isdir(os.path.join(run, tr)):
            out.append('%s: not written' % tr)
            continue
        ds = []
        for f in sorted(os.listdir(os.path.join(ref, tr))):
            pa, pb = os.path.join(run, tr, f), os.path.join(ref, tr, f)
            if SKIP.match(f) or not os.path.isfile(pb) or not os.path.isfile(pa):
                continue
            a, b = internal(pa), internal(pb)
            if a is None or b is None:
                continue
            d = relDiff(a[1], b[1])
            if d > 1e-8:
                # where: the cell (or face) with the largest difference
                aa, bb = a[1], b[1]
                if len(aa) == len(bb) and aa:
                    i = max(range(len(aa)), key=lambda k: abs(aa[k] - bb[k]))
                    ds.append('%s %.2e [%d: %.6g vs %.6g]' % (f, d, i, aa[i], bb[i]))
                else:
                    ds.append('%s %.2e' % (f, d))
        out.append('%s: %s' % (tr, '; '.join(ds) if ds else 'all within 1e-8'))
    return out


def compare(run, ref):
    t, tr = lastTime(run), lastTime(ref)
    if t is None:
        return 1.0, 'no output'
    if abs(float(t) - float(tr)) > 1e-9 * max(1.0, abs(float(tr))):
        return 1.0, 'end time %s vs %s' % (t, tr)
    worst, wf = 0.0, ''
    for f in sorted(os.listdir(os.path.join(ref, tr))):
        pb = os.path.join(ref, tr, f)
        pa = os.path.join(run, t, f)
        if SKIP.match(f) or not os.path.isfile(pb):
            continue
        if not os.path.isfile(pa):
            return 1.0, f + ' not written'
        a, b = internal(pa), internal(pb)
        if a is None or b is None:
            continue
        d = relDiff(a[1], b[1])
        if d > worst:
            worst, wf = d, f
    lo = os.path.join(ref, tr, 'lagrangian')
    if os.path.isdir(lo):
        for cl in sorted(os.listdir(lo)):
            for f in sorted(os.listdir(os.path.join(lo, cl))):
                if f in LAG_SKIP or f.startswith('collisionRecords'):
                    continue
                pa, pb = os.path.join(run, t, 'lagrangian', cl, f), os.path.join(lo, cl, f)
                if not os.path.isfile(pa):
                    continue
                if b'class       vol' in open(pb, 'rb').read(600):
                    continue
                a, b = cloudList(pa), cloudList(pb)
                if a is None or b is None:
                    continue
                if len(a) != len(b):
                    return 1.0, '%s/%s size %d vs %d' % (cl, f, len(a), len(b))
                d = relDiff(a, b)
                if d > worst:
                    worst, wf = d, cl + '/' + f
    return worst, wf


def main():
    vela, data, work = sys.argv[1:4]
    shard = sys.argv[4] if len(sys.argv) > 4 else '1/1'
    k, n = (int(x) for x in shard.split('/'))
    lines = open(os.path.join(data, 'rows.tsv')).read().splitlines()
    cols = lines[0].split('\t')
    rows = [dict(zip(cols, l.split('\t'))) for l in lines[1:] if l.strip()]
    rows = [r for i, r in enumerate(rows) if i % n == k - 1]
    only = os.environ.get('GPU_SWEEP_ONLY')
    if only:
        rows = [r for r in rows if re.search(only, r['id'])]
    env = dict(os.environ, VELA_SOLVER_SELECTION='exact', VELA_NATURAL_DIC='0', VELA_GAMG_DIC='0',
               VELA_GAMG_LOCAL_ORDER='0', OMP_NUM_THREADS='1')
    tmo = float(os.environ.get('GPU_SWEEP_ROW_TIMEOUT', '120'))
    count = {}
    bad = []
    t0 = time.time()
    print('%-62s %-7s %-9s %-24s %s' % ('row', 'status', 'diff', 'field', 'cpu_vs_of'), flush=True)
    for r in rows:
        case = os.path.join(work, r['id'])
        shutil.rmtree(case, ignore_errors=True)
        shutil.copytree(os.path.join(data, 'bases', r['base']), case, symlinks=True)
        ov = os.path.join(data, 'rows', r['id'], 'init')
        if os.path.isdir(ov):
            shutil.copytree(ov, case, symlinks=True, dirs_exist_ok=True)
        dl = os.path.join(data, 'rows', r['id'], 'deleted')
        if os.path.isfile(dl):
            for p in open(dl).read().split('\n'):
                q = os.path.join(case, p)
                if p and os.path.isdir(q):
                    shutil.rmtree(q)
                elif p and os.path.exists(q):
                    os.remove(q)
        try:
            launch = shlex.split(os.environ.get('GPU_SWEEP_LAUNCHER', ''))
            p = subprocess.run(launch + [vela, '-case', case], env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                               timeout=tmo)
            rc, out = p.returncode, p.stdout
        except subprocess.TimeoutExpired as e:
            rc, out = 124, (e.stdout or b'') + b'\ntimed out'
        if rc != 0:
            st, d, f = 'FAILS', 1.0, out.decode(errors='replace').strip().splitlines()[-1:][0][:60] if out else ''
        else:
            d, f = compare(case, os.path.join(data, 'rows', r['id'], 'cpu'))
            # Where the GPU's order already moves the CPU result away from
            # OpenFOAM (limiter switches amplifying round-off), the GPU's own
            # round-off can move it as far: allow ten times that.
            try:
                cvo = float(r.get('cpu_vs_of', '').split()[1])
            except (IndexError, ValueError):
                cvo = 0.0
            st = 'match' if d <= 1e-8 else ('close' if d <= max(1e-5, 10 * cvo) else 'DIFFERS')
        count[st] = count.get(st, 0) + 1
        print('%-62s %-7s %-9.2e %-24s %s' % (r['id'][:62], st, d, f[:24], r.get('cpu_vs_of', '')), flush=True)
        if os.environ.get('GPU_SWEEP_DETAIL') == '1' and rc == 0:
            for l in detail(case, os.path.join(data, 'rows', r['id'], 'cpu')):
                print('    . ' + l, flush=True)
        if os.environ.get('GPU_SWEEP_LOG_GREP'):
            pat = re.compile(os.environ['GPU_SWEEP_LOG_GREP'])
            for l in out.decode(errors='replace').splitlines():
                if pat.search(l):
                    print('    > ' + l[:300], flush=True)
        if st in ('DIFFERS', 'FAILS'):
            bad.append(r['id'])
            tail = out.decode(errors='replace').strip().splitlines()[-15:]
            print('    | ' + '\n    | '.join(tail), flush=True)
        shutil.rmtree(case, ignore_errors=True)
    print('== GPU settings sweep shard %s: %d rows in %.0f s: %s' %
          (shard, len(rows), time.time() - t0, ', '.join('%d %s' % (v, s) for s, v in sorted(count.items()))))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
