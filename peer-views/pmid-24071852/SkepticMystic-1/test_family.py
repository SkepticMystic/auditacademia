"""How many tests produced the q values in Supplementary Table 4, and which set of
regions gives that many pairs?  usage: python -I test_family.py TABLE2.xlsx TABLE4.xlsx"""
import re, sys, warnings
from collections import Counter
from itertools import combinations
import numpy as np, openpyxl
warnings.filterwarnings("ignore")
ws = openpyxl.load_workbook(sys.argv[1], data_only=True).worksheets[0]
R = {}
for r in ws.iter_rows(min_row=6, values_only=True):
    if isinstance(r[1], (int, float)):
        i = len(R) + 1
        R[i] = dict(name=str(r[0]), chrom=re.match(r"chr(\w+):", str(r[3])).group(1), genes=int(r[5]))
wb = openpyxl.load_workbook(sys.argv[2], data_only=True)
S = {}
for w in wb.worksheets:
    if "orrelations" not in w.title: continue
    S[w.title.strip()] = [(float(a), int(b), int(c), float(q)) for a, b, c, q, *_ in w.iter_rows(values_only=True)
                          if isinstance(a, (int, float)) and isinstance(b, (int, float)) and isinstance(q, (int, float))]
eps = 5e-7
for t, e in S.items():
    e = sorted(e, key=lambda x: (x[0], x[3])); n = len(e)
    lo = max((i * (q - eps) / (p + eps)) for i, (p, _, _, q) in enumerate(e, 1))
    # an integer m fits if the running minimum of m*p/i rebuilds every q within rounding,
    # taking the lists as complete from the smallest p up (later, unlisted p values taken as large)
    fits = []
    for m in range(max(n, int(lo) - 3), int(lo) + 60):
        lo_v = np.array([m * max(p - eps, 0) / i for i, (p, *_ ) in enumerate(e, 1)])
        hi_v = np.array([m * (p + eps) / i for i, (p, *_ ) in enumerate(e, 1)])
        lm = np.minimum.accumulate(lo_v[::-1])[::-1]; hm = np.minimum.accumulate(hi_v[::-1])[::-1]
        q = np.array([x[3] for x in e])
        if np.all((q >= lm - eps) & (q <= hm + eps)): fits.append(m)
    print(f"{t}: {n} rows, lower bound {lo:.4f}, family sizes that rebuild every q: {fits[:6]}{'...' if len(fits) > 6 else ''}")

def npairs(ids):
    c = Counter(R[i]["chrom"] for i in ids); n = len(ids)
    return n * (n - 1) // 2 - sum(v * (v - 1) // 2 for v in c.values())
small = [i for i in R if R[i]["genes"] < 25]
print("regions <25 genes:", len(small), "cross-chromosome pairs:", npairs(small))
print("all 140 regions:", npairs(list(R)))
used = Counter(); [used.update(x[1:3]) for e in S.values() for x in e]
big = sorted((i for i in used if i not in small), key=lambda i: i)
print("larger regions that appear in the lists:", [(i, R[i]["name"], R[i]["genes"], used[i]) for i in big])
print("small regions never listed in any list:", [(i, R[i]["name"], R[i]["genes"], R[i]["chrom"]) for i in small if i not in used])
base = sorted(set(small) | set(big))
print("small + those larger regions:", len(base), "regions,", npairs(base), "pairs; surplus over 6052 =", npairs(base) - 6052)
for k in (1, 2, 3):
    hits = [c for c in combinations([i for i in base if i not in used], k) if npairs([i for i in base if i not in c]) == 6052]
    print(f"  drop {k} never-listed region(s) to reach exactly 6052:", [[(i, R[i]['name']) for i in c] for c in hits][:12])
hits = [i for i in base if npairs([j for j in base if j != i]) == 6052]
print("  drop any one region to reach exactly 6052:", [(i, R[i]["name"], used[i]) for i in hits])
rest = [i for i in R if i not in small]
print("  small + any one larger region = 6052:", [(i, R[i]["name"], R[i]["genes"]) for i in rest if npairs(small + [i]) == 6052])
print("  small + any two larger regions = 6052:", [[(i, R[i]["name"], R[i]["genes"]) for i in c] for c in combinations(rest, 2) if npairs(small + list(c)) == 6052])
