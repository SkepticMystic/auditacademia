"""Check of the report's forced-crossing bounds (check 6.7): how many tumours must the printed ISAR line put above 1.30
at a locus whose observed ratio is exactly 1?
usage: python -I margin_check.py FIG1.jpg gdc_absolute.txt cases.tsv
Part 1 reads LUAD and LUSC (the only two lineages with a non-zero bound) from the manuscript JPEG.
Part 2 uses tumours whose purity and ploidy are paired in the later GDC release."""
import sys
import numpy as np, pandas as pd
from PIL import Image
from scipy import ndimage as nd
h = 1.30; cut = lambda t: (t - 2) / (h * t - 2)            # printed value > h at R = 1 exactly when tau > 2 and purity < cut(tau)
im = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int); R, G, B = im[..., 0], im[..., 1], im[..., 2]
yp = lambda y: (259.5 - y) / (259.5 - 54.5); yt = lambda y: 2 + (745 - y) / 150      # axis ticks: purity 0 and 1, ploidy 1 to 4
black = (np.abs(R - B) < 25) & (R + G + B < 240)
for nm, k, n, wgd, rep in (("LUAD", 0, 292, 171, 27), ("LUSC", 1, 261, 167, 30)):
    x0 = 176.5 + 96.6 * k; X, Y = [], []
    for x in range(int(x0) + 4, int(x0 + 96.6) - 4):
        r = np.where(black[50:236, x])[0] + 50; run = max(np.split(r, np.where(np.diff(r) > 1)[0] + 1), key=len) if len(r) else []   # longest dark run is the curve
        if 7 <= len(run) <= 45: X.append((x - x0) / 96.6); Y.append(yp(np.mean(run)))
    X, Y = np.array(X), np.array(Y); fr = lambda a: float(np.interp(a, np.maximum.accumulate(Y), X))
    p = slice(284, 893); xs = slice(int(x0) + 2, int(x0 + 96.6) - 2)
    mark = ((R > 170) & (G < 130) & (B < 130) | (G > 120) & (R < 120) & (B < 170))[p, xs]
    lab, m = nd.label(mark); s = nd.sum(mark, lab, range(1, m + 1)); c = nd.center_of_mass(mark, lab, range(1, m + 1))
    t = np.array([yt(284 + q[0]) for q in c]); one = np.median(s[(s >= 10) & (s <= 30)]); w = np.where(s >= 6, np.maximum(1, np.round(s / one)), 0)
    best = max(((wgd - w[t < q].sum()) + n * fr(cut(q)) - n, q) for q in np.arange(2.6, 3.4, .01))
    q = best[1]; print(f"{nm}: at ploidy {q:.2f}, about {wgd - w[t < q].sum():.0f} of {n} tumours lie above it and {n*fr(cut(q)):.0f} have purity below {cut(q):.3f}; forced crossings about {best[0]:.0f} (report {rep})")
ab = pd.read_csv(sys.argv[2], sep="\t"); ab[["case", "stype"]] = ab["array"].str.extract(r"(TCGA-\w\w-\w{4})-(\d\d)")
cs = pd.read_csv(sys.argv[3], sep="\t"); cs.columns = [c.split(".")[-1] for c in cs.columns]
ab["lin"] = ab["case"].map(dict(zip(cs["submitter_id"], cs["project_id"].str[5:]))).replace({"COAD": "CRC", "READ": "CRC"})
S1 = dict(BLCA=90, BRCA=745, CRC=496, GBM=485, HNSC=270, KIRC=373, LUAD=292, LUSC=261, OV=459, UCEC=376); up = dn = 0
print("\nlater release, tumours with paired purity and ploidy: share put above 1.30, below 0.70 (observed ratio 1, target 1)")
for l, n in S1.items():
    g = ab[(ab.lin == l) & (ab.stype == "01")].dropna(subset=["purity", "ploidy"]); a, t = g["purity"].to_numpy(), g["ploidy"].to_numpy()
    f = 1 / a - 2 * (1 - a) / (a * t); D = a * t + 2 * (1 - a); u, d = (f > 1.3).mean(), (f < .7).mean(); up += n * u; dn += n * d
    print(f"  {l:5s} {len(g):4d} tumours  {100*u:5.1f}%  {100*d:4.1f}%")
print(f"  at the 2013 lineage sizes: {up:.0f} of 3847 above 1.30 and {dn:.0f} below 0.70 (report's lower bound above 1.30: 54 to 57)")
