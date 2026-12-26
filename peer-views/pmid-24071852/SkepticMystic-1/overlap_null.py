"""Own rebuild of the cross-lineage overlap, its sensitivity rules and a within-arm shuffle.
usage: python -I overlap_null.py TABLE3.xlsx cytoBand.txt.gz [draws]"""
import gzip, re, sys, warnings
from collections import defaultdict
import numpy as np, openpyxl
warnings.filterwarnings("ignore")
draws = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
cen, size = {}, {}
for l in gzip.open(sys.argv[2], "rt"):
    c, a, b, band, _ = l.split()
    size[c] = max(size.get(c, 0), int(b))
    if band[0] == "p": cen[c] = max(cen.get(c, 0), int(b))
L, P = [], []
for w in openpyxl.load_workbook(sys.argv[1], data_only=True, read_only=True).worksheets:
    m = re.match(r"(amp|del)_genes\.(?:annotated\.(\w+)\.txt|(All_cancer))$", w.title)
    if not m: continue
    for v in list(next(w.iter_rows(min_row=4, max_row=4, values_only=True)))[1:]:
        if v:
            c, a, b = re.match(r"(chr\w+):(\d+)-(\d+)", v).groups()
            (P if m.group(3) else L).append((m.group(1), c, int(a), int(b), m.group(2) or "pool"))
print("lineage intervals", len(L), "pooled", len(P))
G = defaultdict(list); [G[(x[0], x[1])].append(i) for i, x in enumerate(L)]
s = np.array([x[2] for x in L]); e = np.array([x[3] for x in L]); wd = e - s + 1; lin = np.array([x[4] for x in L])
cc = np.array([cen[x[1]] for x in L]); zz = np.array([size[x[1]] for x in L])
arm = np.where(e <= cc, 0, np.where(s > cc, 1, 2)); whole = wd == zz
print("cross the p/q split:", int((arm == 2).sum()), "; longer than either arm:", int((wd > np.maximum(cc, zz - cc)).sum()), "; whole chromosome:", int(whole.sum()))
def hits(st, use, frac=0.0, skip=None):
    """st: starts (n, k). Returns per-draw number of intervals in `use` that meet one from another lineage."""
    tot = np.zeros(st.shape[1], int)
    for idx in G.values():
        idx = [i for i in idx if use[i]]
        S = st[idx]; W = wd[idx][:, None]; E = S + W - 1
        for a in range(len(idx)):
            o = [b for b in range(len(idx)) if lin[idx[b]] != lin[idx[a]] and not (skip is not None and skip[idx[b]])]
            if not o: continue
            inter = np.minimum(E[a], E[o]) - np.maximum(S[a], S[o]) + 1
            need = np.maximum(1, frac * np.maximum(W[a], W[o]))
            tot += (inter >= need).any(axis=0)
    return tot
allu = np.ones(len(L), bool); keep = arm != 2; S0 = s[:, None]
for f in (0, .1, .25, .5, .75): print(f"  reciprocal share >= {f}: {hits(S0, allu, f)[0]}/770")
print("hits that rest only on whole-chromosome partners:", int(hits(S0, allu)[0] - hits(S0, allu, 0, whole)[0]))
print("leave one lineage out (any overlap):", {k: round(100 * hits(S0, lin != k)[0] / int((lin != k).sum()), 2) for k in sorted(set(lin))})
un = [i for i, x in enumerate(L) if not any(p[0] == x[0] and p[1] == x[1] and p[2] <= x[3] and x[2] <= p[3] for p in P)]
pts = ch = 0
for k in G:
    I = sorted((e[i], s[i]) for i in un if (L[i][0], L[i][1]) == k); last = -1
    for b, a in I:
        if a > last: pts += 1; last = b
    I = sorted((s[i], e[i]) for i in un if (L[i][0], L[i][1]) == k); last = -1
    for a, b in I:
        ch += a > last; last = max(last, b)
print(f"no pooled overlap: {len(un)}; points needed to stab them: {pts}; merged chains: {ch}   (paper: 229)")
rng = np.random.default_rng(20261226)
lo = np.where(arm == 0, 1, cc + 1); hi = np.where(arm == 0, cc, zz) - wd + 1
res = defaultdict(list)
for _ in range(0, draws, 1000):
    st = np.repeat(S0, 1000, axis=1); m = arm != 2
    st[m] = rng.integers(lo[m][:, None], hi[m][:, None] + 1, size=(int(m.sum()), 1000))
    for nm, use, f in (("any, crossing fixed", allu, 0), ("any, crossing dropped", keep, 0), ("half, crossing fixed", allu, .5), ("half, crossing dropped", keep, .5)): res[(nm, f)].append(hits(st, use, f))
for (nm, f), v in res.items():
    v = np.concatenate(v); use = keep if "dropped" in nm else allu; ob = hits(S0, use, f)[0]
    print(f"  {nm:24s} observed {ob}/{int(use.sum())}, shuffled mean {v.mean():.2f}, max {v.max()}, draws >= observed {int((v >= ob).sum())}/{len(v)}")
