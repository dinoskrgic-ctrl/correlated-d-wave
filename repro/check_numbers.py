"""Checks every number printed in the paper against the outputs of this package.
A number counts as reproduced if some number in outputs/*.txt (printed by run_all.sh) equals it to the
precision printed in the paper. Numbers found only in the stored solver tables under data/ (the saddle-point
runs, which take days to redo) are reported as 'stored solver output'. Published inputs, parameters we chose,
and identifiers are listed in NOT_COMPUTED with the reason. Anything else is UNEXPLAINED (target: none).
Caveat: the match is by value, so a coincidental match is possible; NUMBERS.md gives the specific source of each result."""
import re, glob, os, bisect, sys
ROOT = os.path.dirname(os.path.abspath(__file__))
TEX = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "..", "manuscript", "correlated_bath_pairing.tex")
def build(files):
    pool = {}
    for f in files:
        if os.path.basename(f) in ("check_numbers.txt", "ENVIRONMENT.txt"): continue
        for x in re.findall(r"\d*\.\d+(?:[eE][-+]?\d+)?|\d+(?:[eE][-+]?\d+)?", open(f, errors="ignore").read()):
            try: pool.setdefault(abs(float(x)), set()).add(os.path.relpath(f, ROOT))
            except ValueError: pass
    return pool, sorted(pool)
computed = build(sorted(glob.glob(os.path.join(ROOT, "outputs", "*.txt"))))
stored = build(sorted(glob.glob(os.path.join(ROOT, "data", "**", "*.txt"), recursive=True)
                      + glob.glob(os.path.join(ROOT, "data", "**", "*.md"), recursive=True)))
def where(tok, P):
    pool, keys = P; v = float(tok)
    d = len(tok.split(".")[1]) if "." in tok else 0; h = 0.5*10**(-d) + 1e-12*max(1, abs(v))
    i = bisect.bisect_left(keys, v - h); out = set()
    while i < len(keys) and keys[i] <= v + h: out |= pool[keys[i]]; i += 1
    return out
NOT_COMPUTED = {}
exec(open(os.path.join(ROOT, "not_computed.py")).read())
tex = open(TEX).read()
body = tex[tex.index("\\begin{abstract}"):]
body = body[:body.index("\\bibliography")] if "\\bibliography" in body else body
body = re.sub(r"(?<!\\)%.*", "", body); body = re.sub(r"\\(label|ref|eqref|cite|citep|citet|includegraphics)(\[[^]]*\])?\{[^}]*\}", "", body)
body = re.sub(r"\\begin\{tabular\}\{[^}]*\}", "", body)
seen, n_c, n_s, n_nc, bad = [], 0, 0, 0, []
for m in re.finditer(r"(?<![\d.^_{a-zA-Z])(\d+\.\d+|\d+)(?![\d.\w}])", body):
    t = m.group(1)
    if ("." not in t and int(t) <= 12) or t in seen: continue
    seen.append(t)
    if where(t, computed): n_c += 1
    elif where(t, stored): n_s += 1
    elif t in NOT_COMPUTED: n_nc += 1
    else: bad.append((t, body[max(0, m.start()-60):m.end()+25].replace("\n", " ")))
print(f"distinct numbers in the paper (integers above 12 and all decimals): {len(seen)}")
print(f"  printed by run_all.sh (outputs/): {n_c}")
print(f"  stored solver output (data/): {n_s}")
print(f"  not computed (published inputs, parameters, identifiers): {n_nc}")
print(f"  UNEXPLAINED: {len(bad)}")
for t, c in bad: print(f"    {t:>9} | {c}")
print("\nper-number sources:")
for t in sorted(seen, key=float):
    w = where(t, computed) or where(t, stored)
    print(f"  {t:>10}  " + (", ".join(sorted(w))[:140] if w else "not computed: " + NOT_COMPUTED.get(t, "UNEXPLAINED")))
