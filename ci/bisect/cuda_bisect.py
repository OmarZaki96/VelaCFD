#!/usr/bin/env python3
"""Throwaway: write variants of a .cpp with VELA_LAMBDA bodies stubbed.

usage: cuda_bisect.py SRC OUTDIR  -> writes OUTDIR/<stem>__<variant>.cpp
variants: orig, stub_all, only_K (all but K stubbed), drop_K (only K stubbed)
"""
import os, re, sys

def lambdas(text):
    out = []
    for m in re.finditer(r"VELA_LAMBDA\s*\(", text):
        i = m.end(); depth = 1
        while depth:
            depth += {"(": 1, ")": -1}.get(text[i], 0); i += 1
        j = text.index("{", i)
        k = j; depth = 0
        while True:
            ch = text[k]
            if ch == "{": depth += 1
            elif ch == "}":
                depth -= 1
                if depth == 0: break
            k += 1
        pre = text[max(0, m.start() - 80):m.start()]
        ret = "parallel_sum<" in pre or "parallel_max<" in pre or "parallel_min<" in pre
        out.append((j, k + 1, ret, text.count("\n", 0, m.start()) + 1))
    return out

def render(text, ls, stub):
    res, pos = [], 0
    for idx, (a, b, ret, _) in enumerate(ls):
        res.append(text[pos:a])
        res.append(((f"{{ return scalar({idx}); }}" if ret else f"{{ volatile int vela_stub = {idx}; (void)vela_stub; }}")) if idx in stub else text[a:b])
        pos = b
    res.append(text[pos:])
    return "".join(res)

src, outdir = sys.argv[1], sys.argv[2]
text = open(src).read()
ls = lambdas(text)
# nested lambdas: skip variants for lambdas inside another lambda body
top = [i for i, (a, b, _, _) in enumerate(ls) if not any(a2 < a < b2 for (a2, b2, _, _) in ls)]
stem = os.path.splitext(os.path.basename(src))[0]
allset = set(top)
vs = {"orig": set(), "stub_all": allset}
for i in top:
    vs[f"only_{ls[i][3]}"] = allset - {i}
    vs[f"drop_{ls[i][3]}"] = {i}
os.makedirs(outdir, exist_ok=True)
for name, stub in vs.items():
    with open(os.path.join(outdir, f"{stem}__{name}.cpp"), "w") as f:
        f.write(f'#line 1 "{os.path.abspath(src)}"\n' if False else "")
        f.write(render(text, ls, stub))
print(len(ls), "lambdas,", len(top), "top-level,", len(vs), "variants for", stem)
