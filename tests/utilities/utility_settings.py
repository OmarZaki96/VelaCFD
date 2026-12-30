#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Utility settings cases found by the utility settings sweep (one option or
dictionary setting at a time for blockMesh, decomposePar, setFields, topoSet
and mapFields, in v2412 and OpenFOAM 13).

Each stored case holds the prepared case (base/), the mapFields source case
(src/) when there is one, the steps it runs (steps), every file OpenFOAM
wrote or changed (of/) and OpenFOAM's log with run-specific lines dropped
(log).  `check` runs the steps with VelaCFD on a copy of base/ and compares:
the same files written (numbers within the tolerance of the column scale)
and the same log lines.

usage: utility_settings.py check <vela> <data-dir> <work-dir> [case...]
       utility_settings.py pack <sweep-run-dir> <data-dir> <tree-case>...
       (pack reads a run of the settings sweep harness: base/, of/, of.log,
       steps; see the gate script.)"""
import filecmp, io, os, re, shlex, shutil, subprocess, sys, tarfile

TOL = 1e-9
NUM = re.compile(r'^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$')

def tokens(line):
    return re.findall(r'[^\s(),]+|[(),]', line)

def body(path):
    t = open(path, errors='replace').read()
    if t.startswith('/*'):
        i = t.find('*/')
        if i >= 0: t = t[i + 2:]
    skip = lambda l: 'Version' in l or 'Website' in l or 'OpenFOAM' in l or 'VelaCFD' in l
    return [l for l in t.splitlines() if not skip(l)]

def cmpText(a, b, name):
    la, lb = body(a), body(b)
    if len(la) != len(lb): return '%s: %d lines, OpenFOAM %d' % (name, len(lb), len(la))
    scale, rows = {}, []
    for x, y in zip(la, lb):
        ta, tb = tokens(x), tokens(y)
        if len(ta) != len(tb): return '%s: "%s" vs OpenFOAM "%s"' % (name, y[:120], x[:120])
        rows.append((ta, tb, x, y))
        for i, t in enumerate(ta):
            if NUM.match(t): scale[i] = max(scale.get(i, 0.0), abs(float(t)))
    for ta, tb, x, y in rows:
        rowScale = max([abs(float(t)) for t in ta[1:] if NUM.match(t)] or [0.0])
        for i, (s, t) in enumerate(zip(ta, tb)):
            if NUM.match(s) and NUM.match(t):
                d = abs(float(s) - float(t)) / max(scale.get(i, 0.0), 1e-4 * rowScale, 1e-300)
                if d > TOL: return '%s: "%s" vs OpenFOAM "%s" (rel %.1e)' % (name, y.strip()[:120], x.strip()[:120], d)
            elif s != t:
                return '%s: "%s" vs OpenFOAM "%s"' % (name, y.strip()[:120], x.strip()[:120])
    return None

SKIPLOG = re.compile(r'Build|Arch|Exec|Date|Host|PID|I/O|Case|nProcs|Pstream|fileModificationChecking|'
                     r'allowSystemOperations|ExecutionTime|ClockTime|Version|Website|OpenFOAM|VelaCFD|\\\\|/\*|\*/|'
                     r'^\s*$|^\s*\\\\|trapFpe|fileHandler|Allowing user-supplied|floatTransfer|commsType|polling|'
                     r'nProcsSimpleSum|Roots|^Slaves|^\(|^\)|^"|^\s*"|^[0-9]+$|Create time|^End|^Finalising|'
                     r'Overriding|^\s*\.\.\.|Disallowing|cpuInfo|^\s*-\s*$|SIGFPE|SIGINT|SIGQUIT|Unit')

def logLines(t, case):
    """Log lines without each run's banner, timings, hosts and the case path."""
    out, inBanner = [], False
    for l in t.splitlines():
        if l.startswith('/*'): inBanner = True
        if inBanner:
            if l.startswith('// * *'): inBanner = False
            continue
        if l.startswith('// * *') or re.match(r'^(Time|Date|Host|PID|Exec|Build|Arch|Case|nProcs|I/O)\s*:', l): continue
        if SKIPLOG.search(l): continue
        l = re.sub(r'in [-+0-9.eE]+ s\b', 'in T s', l)
        l = re.sub(r'^(\s*(read mesh|read fields|decompose|cell-cells|renumber|write)\s*:)\s*[-+0-9.eE]+$', r'\1 T', l)
        l = re.sub(r'^TotalTime = .*', 'TotalTime', l)
        l = re.sub(r'\b\d+ kB\b', 'N kB', l)
        l = re.sub(r'(Wrote in|End:|VTK mesh topology:) [-+0-9.eE]+ s', r'\1 T s', l)
        l = re.sub(r' in = [-+0-9.eE]+ s', ' in = T s', l)
        l = l.replace(case, 'CASE').replace('"%s"' % os.path.basename(case), '"CASE"')
        l = l.replace(os.path.dirname(case), 'RUN')
        # (whitespace kept: OpenFOAM's column alignment is compared too)
        out.append(l.rstrip())
    # Lines each process prints itself ("[N] ..."): when they arrive among
    # the master's is the scheduler's choice, so they are compared apart,
    # in rank order, after the rest.
    own = [l for l in out if re.match(r'^\[\d+\]', l)]
    out = [l for l in out if not re.match(r'^\[\d+\]', l)]
    out += sorted(own, key=lambda l: int(re.match(r'^\[(\d+)\]', l).group(1)))
    return out

def snapshot(case):
    out = {}
    for root, _, fs in os.walk(case):
        for f in fs:
            p = os.path.join(root, f); rel = os.path.relpath(p, case)
            if rel.startswith('log') or rel.endswith('.log'): continue
            out[rel] = p
    return out

def pack(run, data, names):
    for name in names:
        w = os.path.join(run, name)
        steps = open(os.path.join(w, 'steps')).read()
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode='w:gz') as tf:
            tf.add(os.path.join(w, 'base'), 'base')
            if os.path.isdir(os.path.join(w, 'src')):
                tf.add(os.path.join(w, 'src'), 'src')
            # (the sweep runs each code in a directory named "case")
            ofDir = os.path.join(w, 'of', 'case') if os.path.isdir(os.path.join(w, 'of', 'case')) else os.path.join(w, 'of')
            b, o = snapshot(os.path.join(w, 'base')), snapshot(ofDir)
            for k, p in sorted(o.items()):
                # a file rewritten with the base's very bytes counts as written
                if (k not in b or not filecmp.cmp(b[k], p, shallow=False) or
                        os.path.getmtime(p) > os.path.getmtime(b[k]) + 1e-3):
                    tf.add(p, 'of/' + k)
            for arc, text in (('steps', steps), ('log', '\n'.join(logLines(open(w + '/of.log').read(), ofDir)) + '\n')):
                data_ = text.encode(); ti = tarfile.TarInfo(arc); ti.size = len(data_)
                tf.addfile(ti, io.BytesIO(data_))
        open(os.path.join(data, name + '.tar.gz'), 'wb').write(buf.getvalue())
        print('packed', name, len(buf.getvalue()), 'bytes')

def check(vela, data, work, names):
    env = dict(os.environ, VELA_SOLVER_SELECTION='exact', OMP_NUM_THREADS='1')
    for k in ('WM_PROJECT_DIR', 'FOAM_ETC', 'VELA_V1912_FORMS'): env.pop(k, None)
    names = names or sorted(f[:-7] for f in os.listdir(data) if f.endswith('.tar.gz'))
    bad = 0
    for name in names:
        w = os.path.join(work, name)
        shutil.rmtree(w, ignore_errors=True); os.makedirs(w)
        with tarfile.open(os.path.join(data, name + '.tar.gz')) as tf:
            tf.extractall(w)
        # VelaCFD runs in a directory named "case", the mapFields source
        # beside it (file names such as foamToVTK's carry the case name)
        v = os.path.join(w, 'v', 'case')
        shutil.copytree(os.path.join(w, 'base'), v, symlinks=True)
        if os.path.isdir(os.path.join(w, 'src')):
            shutil.copytree(os.path.join(w, 'src'), os.path.join(w, 'v', 'src'), symlinks=True)
        log, rc = '', 0
        for st in open(os.path.join(w, 'steps')).read().splitlines():
            if not st.strip(): continue
            words = shlex.split(st)
            # "@np2 <utility> -parallel": a decomposed run on 2 processes
            cmd = ([os.environ.get('MPIRUN', 'mpirun'), '--allow-run-as-root', '--oversubscribe', '-np', '2', vela]
                   + words[1:] if words[0] == '@np2' else [vela] + words)
            p = subprocess.run(cmd, cwd=v, env=env, capture_output=True, text=True)
            log += p.stdout + p.stderr; rc = p.returncode
            if rc: break
        open(os.path.join(w, 'v.log'), 'w').write(log)
        msgs = []
        if rc:
            msgs.append('VelaCFD failed (rc %d): %s' % (rc, re.sub(r'\s+', ' ', log[-300:])))
        else:
            b, mine = snapshot(os.path.join(w, 'base')), snapshot(v)
            ref = snapshot(os.path.join(w, 'of'))
            wrote = {k for k, p in mine.items() if k not in b or not filecmp.cmp(b[k], p, shallow=False)}
            for k in sorted(set(ref) - set(mine)): msgs.append('missing in VelaCFD: ' + k)
            for k in sorted(wrote - set(ref)): msgs.append('extra in VelaCFD: ' + k)
            for k in sorted(set(ref) & set(mine)):
                try:
                    m = cmpText(ref[k], mine[k], k)
                except UnicodeDecodeError:
                    m = None if filecmp.cmp(ref[k], mine[k], shallow=False) else k + ': binary differs'
                if m: msgs.append(m)
            lo = open(os.path.join(w, 'log')).read().strip('\n').splitlines()
            lv = logLines(log, v)
            if lo != lv:
                import difflib
                d = [l for l in difflib.unified_diff(lo, lv, 'OpenFOAM', 'VelaCFD', lineterm='', n=0)
                     if not l.startswith(('---', '+++', '@@'))]
                msgs.append('log: ' + ' / '.join(d[:6]))
        if msgs:
            bad += 1
            print('FAIL %s' % name)
            for m in msgs[:8]: print('    ' + m)
        else:
            print('ok   %s' % name)
    return 1 if bad else 0

if __name__ == '__main__':
    if len(sys.argv) >= 5 and sys.argv[1] == 'check':
        sys.exit(check(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:]))
    if len(sys.argv) >= 4 and sys.argv[1] == 'pack':
        pack(sys.argv[2], sys.argv[3], sys.argv[4:]); sys.exit(0)
    sys.exit(__doc__)
