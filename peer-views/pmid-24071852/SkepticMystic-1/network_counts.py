"""Filters on the released pair lists, Fig. 4f, the WGD association lists, and the leave-one-out range of Supp. Fig. 1e.
usage: python -I network_counts.py TABLE2.xlsx TABLE4.xlsx FIG4.jpg"""
import sys, warnings
from collections import Counter
from math import comb
import numpy as np, openpyxl
from PIL import Image
from scipy import ndimage as nd, stats
warnings.filterwarnings("ignore")
n = [int(r[5]) for r in openpyxl.load_workbook(sys.argv[1], data_only=True).worksheets[0].iter_rows(min_row=6, values_only=True) if isinstance(r[1], (int, float))]
assert len(n) == 140; n = dict(enumerate(n, 1)); small = {i for i in n if n[i] < 25}
wb = openpyxl.load_workbook(sys.argv[2], data_only=True); E = {}
for s in ("Anti_correlations_all_SCNAs", "Correlations_all_SCNAs", "Anti_correlations_high_level", "Correlations_high_level"):
    E[s] = [(float(q), int(a), int(b)) for _, a, b, q, *_ in wb[s].iter_rows(min_row=2, values_only=True) if isinstance(a, (int, float))]
    e = E[s]; ok = [a in small and b in small for _, a, b in e]
    print(f"{s}: listed {len(e)}, q<0.25 {sum(q < .25 for q, *_ in e)}, both ends <25 genes {sum(ok)}, both rules {sum(o and q < .25 for o, (q, *_) in zip(ok, e))}")
e = E["Anti_correlations_all_SCNAs"]; print(f"  share of the 5906 eligible pairs: 396 -> {396/5906:.4f}, 358 -> {358/5906:.4f}")
def deg(f):
    d = Counter(); [d.update((a, b)) for q, a, b in e if f(q, a, b)]; return [d[i] for i in sorted(small)]
full = deg(lambda *_: True)
for nm, f in (("all listed edges", lambda *_: True), ("both ends small", lambda q, a, b: a in small and b in small), ("both small and q<0.25", lambda q, a, b: a in small and b in small and q < .25)):
    print(f"  {nm}: regions with fewer than three partners {sum(x < 3 for x in deg(f))} of 112 (paper: 28)")
im = np.asarray(Image.open(sys.argv[3]).convert("RGB")).astype(int)[1395:1975, 1040:1700]
lab, k = nd.label((im[..., 0] > 200) & (im[..., 1] < 70) & (im[..., 2] < 70)); size = nd.sum(lab > 0, lab, range(1, k + 1)); c = nd.center_of_mass(lab > 0, lab, range(1, k + 1))
dots = sorted((x, y) for (y, x), z in zip(c, size) if 80 < z < 200 and not (300 < x < 335 and y < 270))
y0 = np.median(sorted(y for _, y in dots)[-12:]); step = (1964 - 1421) / 30
read = [int(round((y0 - y) / step)) for _, y in dots]; want = [Counter(full)[i] for i in range(len(read))]
print(f"Fig. 4f red dots found {len(read)}; heights read {read}\n  degree counts in Table 4      {want}\n  bins that agree: {sum(a == b for a, b in zip(read, want))} of {len(read)}; largest rounding residual {max(abs((y0 - y) / step - r) for (_, y), r in zip(dots, read)):.2f}")
print("Mutations and peaks associated with genome doubling (Table 4 gives p values only; Methods: 200 genes tested)")
pos = [("TP53", .001), ("PPP2R1A", .008)]; neg = [("PIK3CA", .002), ("CTCF", .004), ("MAP3K1", .004), ("ATM", .006)]
rows = [str(r[0]) for w in ("Correlates with WGD", "Anticorrelates with WGD") for r in wb[next(x for x in wb.sheetnames if x.strip().replace("_", " ") == w)].iter_rows(values_only=True) if r[0]]
assert all(g in rows for g, _ in pos + neg)
def bh(ps, m, name):
    s = sorted(ps, key=lambda x: x[1]); q = [m * p / i for i, (_, p) in enumerate(s, 1)]; j = [g for g, _ in s].index(name); return min(1, min(q[j:]))
print(f"  PPP2R1A p=0.008: smallest possible BH q over 200 genes, positive direction {bh(pos, 200, 'PPP2R1A'):.2f}; both directions {bh(pos + neg, 400, 'PPP2R1A'):.2f}")
print(f"  expected number of 200 null genes with p <= 0.008 in one direction: {200*.008:.1f}; chance of at least one: {1-.992**200:.2f}; chance of at least one besides TP53 with p<=0.008: {1-.992**199:.2f}")
print(f"  PPP2R2A deletion p=0.00012: Bonferroni over 140 regions and two directions {280*.00012:.3f}; CCNE1 amplification the same")
d = [.326, .384, .438, .476, .413, .500, .472, .505, .578, .575]; a = [.355, .381, .413, .411, .496, .449, .498, .512, .548, .602]
loo = [np.corrcoef(np.delete(d, i), np.delete(a, i))[0, 1] for i in range(10)]
print(f"Supp. Fig. 1e: r {np.corrcoef(d, a)[0,1]:.4f}, leaving one lineage out {min(loo):.3f} to {max(loo):.3f}; mean share before doubling {np.mean(d):.2f} deletions, {np.mean(a):.2f} amplifications; 95% CI for r (Fisher) {np.tanh(np.arctanh(.8454)-1.96/7**.5):.2f} to {np.tanh(np.arctanh(.8454)+1.96/7**.5):.2f}")
