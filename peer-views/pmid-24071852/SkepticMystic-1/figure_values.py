"""Read plotted values back from the figures.

usage: python -I figure_values.py SUPPFIG_P1.svg SUPPFIG_P3.svg SUPPFIG_P7.svg FIG2.jpg
The SVGs come from: pdftocairo -svg -f N -l N NIHMS517488-supplement-2.pdf
FIG2.jpg is the 744 x 2100 image embedded in the author manuscript (pdfimages -j -f 22 -l 22).
Label positions in the scatter plots are the centres of the printed lineage names.
"""
import re, sys
import numpy as np
from PIL import Image
from scipy import stats
s1, s3, s7 = (open(p).read() for p in sys.argv[1:4])


def bars(svg, colour):
    out = []
    for m in re.finditer(r"<path ([^>]*)/>", svg):
        a = m.group(1)
        if colour not in a: continue
        t = [float(x) for x in re.search(r"matrix\(([^)]*)\)", a).group(1).split(",")] if "matrix(" in a else [1, 0, 0, 1, 0, 0]
        v = [float(x) for x in re.findall(r"-?\d+\.?\d*", re.search(r'(?<![\w-])d="([^"]*)"', a).group(1))]
        X = [t[0] * x + t[4] for x in v[0::2]]; Y = [t[3] * y + t[5] for y in v[1::2]]
        out.append((min(X), max(X), min(Y), max(Y)))
    return out


print("== Supplementary Fig. 1e: fraction of focal events before WGD ==")
unit = (1594.6937 - 1336.764) / 0.7
get = lambda c: np.array([(b[3] - b[2]) / unit for b in bars(s1, c) if abs(b[3] - 1595.34) < 1])
de, am = get("rgb(17.64679%, 20.391846%, 49.411011%)"), get("rgb(49.803162%, 8.627319%, 10.195923%)")
order = "OV BLCA COAD LUAD UCEC HNSC LUSC BRCA KIRC GBM".split()
for o, a, b in zip(order, de, am): print(f"  {o:5s} deletions {a:.3f} amplifications {b:.3f}")
r = stats.pearsonr(de, am)
print(f"  Pearson r = {r.statistic:.3f} (r squared {r.statistic**2:.3f}, p {r.pvalue:.4f}); Spearman {stats.spearmanr(de, am).statistic:.3f}; printed R=0.64")

print("\n== Supplementary Fig. 4f: high-level PPI overlap in permuted networks ==")
h = bars(s7, "rgb(16.078186%, 18.431091%, 50.196838%)")
x0, x40 = 1091.23, 1774.26                       # axis line; labels 0 and 40 sit at its ends
per = (2135.23 - 1627.09) / 800                   # axis top is the 800 tick
k = [round(((a + b) / 2 - 3.16 - x0) / (x40 - x0) * 40.55) for a, b, *_ in h]
c = [(b[3] - b[2]) / per for b in h]
tot = sum(c)
print(f"  bars {len(h)}; plotted permutations {tot:.0f}; mean {sum(a*b for a,b in zip(k,c))/tot:.2f}")
print("  bin: count  ", ", ".join(f"{a}:{b:.0f}" for a, b in zip(k, c)))
for t in (24, 25, 26, 27, 28): print(f"  share of permutations with >= {t} overlaps: {sum(b for a, b in zip(k, c) if a >= t)/tot:.4f}")
print("  printed: arrow at 25, p=0.006")


def label(pdftext, xy): return xy


print("\n== Supplementary Fig. 2d scatter (axes: SCNA rate, chromothripsis rate; labels read with pdftotext -bbox) ==")
L = dict(GBM=(191.5249, 223.4169, 955.5772), BRCA=(347.4149, 386.3069, 1094.8352), LUAD=(318.0849, 355.4229, 1115.8492), UCEC=(257.9549, 297.6169, 1162.3992),
         HNSC=(253.6709, 293.3329, 1174.0052), KIRC=(123.1769, 156.6229, 1178.3872), OV=(496.1229, 516.3529, 1135.5332), BLCA=(377.6689, 414.2369, 1140.2512),
         COAD=(206.8269, 247.2729, 1145.5152), LUSC=(343.5229, 380.8609, 1167.8172))
X = {k: ((a + b) / 2 - 80.47) / (508.34 - 80.47) * 100 for k, (a, b, _) in L.items()}
Y = {k: (1184.6438 - t) / (1184.6438 - 892.7858) * .2 for k, (_, _, t) in L.items()}
print("  ", {k: (round(X[k], 1), round(Y[k], 3)) for k in L})
r = stats.pearsonr([X[k] for k in L], [Y[k] for k in L])
print(f"  Pearson r = {r.statistic:.3f}, two-sided p = {r.pvalue:.3f} (n=10); printed r=0.13, p=0.3")
for n in (10, 11): 
    t = .13 * ((n - 2) / (1 - .13 ** 2)) ** .5
    print(f"  r=0.13 with n={n}: two-sided p {2*stats.t.sf(t, n-2):.3f}, one-sided {stats.t.sf(t, n-2):.3f}")
print("  n at which r=0.13 gives two-sided p=0.3:", next(n for n in range(5, 500) if 2 * stats.t.sf(.13 * ((n - 2) / (1 - .13 ** 2)) ** .5, n - 2) <= .3))

print("\n== Fig. 2a: slope of the length curves ==")
im = np.asarray(Image.open(sys.argv[4]).convert("RGB")).astype(int)
R, G, B = im[..., 0], im[..., 1], im[..., 2]
# x axis: 0 at 142, 1 at 736; y axis: 10^3 at 42, 10^-4 at 533 (tick-label centres, linear in log10)
fx = lambda x: (x - 142) / (736 - 142); fy = lambda y: 3 - 7 * (y - 42) / (533 - 42)
green = (G > R + 60) & (G > B + 60); black = (R < 70) & (G < 70) & (B < 70)
def curve(mask, ylo, yhi, skipbox=(360, 640, 140, 220)):
    out = []
    for x in range(146, 697):
        ys = [y for y in range(ylo, yhi) if mask[y, x] and not (skipbox[0] < x < skipbox[1] and skipbox[2] < y < skipbox[3])]
        if ys: out.append((fx(x), fy(np.mean(ys))))
    return np.array(out)
g = curve(green, 44, 528); b = curve(black, 230, 528)
for nm, z in (("internal (green)", g), ("telomere-bounded (black)", b)):
    print(" ", nm, "log10 value at L =", {l: round(float(np.interp(l, z[:, 0], z[:, 1])), 2) for l in (.03, .06, .1, .2, .3, .4, .5, .6, .7, .8)})
    for lo, hi in ((.05, .8), (.1, .4), (.1, .8), (.03, .3)):
        q = np.linspace(np.log10(lo), np.log10(hi), 40)
        sl = np.polyfit(q, np.interp(10 ** q, z[:, 0], z[:, 1]), 1)[0]
        print(f"    slope d log10(rate)/d log10(length), {lo}-{hi} of chromosome: {sl:.2f}")
print("  printed: internal events 'inversely proportional to their lengths' (slope -1); Supplementary Fig. 2a-b legends give -1.12 and -1.15")
print("\n== Supplementary Fig. 1c ==\n  dots drawn:", len(re.findall(r'<path [^>]*fill="rgb\(22\.744751%, 32\.548523%, 64\.31427%\)"[^>]*/>', s1)), "; caption: 3735 cancers")
