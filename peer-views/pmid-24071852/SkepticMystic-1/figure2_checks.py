"""Fig. 2a: are the tick labels powers of ten? Fig. 2b: which tumours are in the denominator?
usage: python -I figure2_checks.py FIG2.jpg   (the 744 x 2100 JPEG embedded in the author manuscript)"""
import sys
import numpy as np
from PIL import Image
im = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int); R, G, B = im[..., 0], im[..., 1], im[..., 2]
# tick text centres (px), read by eye from the image: 10^3 at y=41 ... 10^-4 at y=528; x: 0 at 142, 0.2 at 262 ... 1 at 740
ticks = np.array([41, 111, 181, 250, 320, 390, 459, 528]); val = np.arange(3, -5, -1); m, c = np.polyfit(ticks, val, 1)
green = (G > 150) & (R < 150) & (B < 120); black = (R + G + B < 200)
xs = np.arange(142, 697)
def curve(mask, lo, hi):
    y = []
    for x in xs:
        r = np.where(mask[lo:hi, x])[0]; y.append(np.nan if not len(r) else lo + r.mean())
    return np.array(y)
g = curve(green, 45, 480); k = curve(black & ~green, 290, 400)
k[:5] = np.nan; g[:5] = np.nan                               # the axis line itself
green[180:222, 360:640] = False; g = curve(green, 45, 480)   # drop the legend swatch
g[:5] = np.nan
w = (695 - 142) / 31                                         # 31 segments, 32 plotted lengths (one vertex per 17.8 px)
print("tick fit residual (decades):", np.round(np.abs(np.polyval((m, c), ticks) - val).max(), 3))
def vertices(y):
    out = []
    for i in range(32):
        a = 142 + i * w; s = (xs >= a - 1.5) & (xs <= a + 1.5) & ~np.isnan(y)
        if i == 0:                                           # vertex hidden by the axis: extend the first segment to x = 142
            s = (xs >= 147) & (xs <= 157) & ~np.isnan(y); out.append(np.polyval((m, c), np.polyval(np.polyfit(xs[s], y[s], 1), 142))); continue
        out.append(np.polyval((m, c), np.nanmean(y[s])) if s.any() else np.nan)
    return np.array(out)
v = {"internal": vertices(g), "telomere-bounded": vertices(k)}
for n, z in v.items(): print(f"  {n:17s} plotted heights:", np.round(z, 2).tolist())
print("Sum over the 32 plotted lengths (SCNAs per sample, as the axis is labelled) and the telomere-bounded share:")
for nm, f in (("ticks read as powers of 10", lambda z: 10 ** z), ("ticks read as powers of e", np.exp)):
    a, b = np.nansum(f(v["internal"])), np.nansum(f(v["telomere-bounded"])); print(f"  {nm}: internal {a:.1f}, telomere-bounded {b:.2f}, total {a+b:.1f}, telomere share {100*b/(a+b):.1f}%")
A, De = [(2311 * a + 1536 * b) / 3847 for a, b in ((16.9, 34.0), (11.7, 26.2))]   # overall focal bars of Fig. 1b, figure1b_bars.txt
print(f"  expected: Fig. 1b overall bars give {A+De:.1f} focal SCNAs per tumour; the text's 12% of focal amplifications and 26% of deletions give a telomere share of {100*(.12*A+.26*De)/(A+De):.1f}%")
L = (np.arange(32) + .5) / 33.4                               # bin centres as a fraction of the chromosome (x = 1 at 736 px)
sl = np.polyfit(np.log10(L[1:14]), v["internal"][1:14], 1)[0]
print(f"  log-log slope of the internal curve, lengths {L[1]:.2f} to {L[13]:.2f}: {sl:.2f} as labelled, {sl/np.log(10):.2f} with natural logs; Supp. Fig. 2a-b legends give -1.12 and -1.15")
h = {}
base, top = 1222, 741                                        # Fig. 2b axis: 0 and 0.16
blue = (B > 100) & (R < 60) & (G < 60)
names = "BLCA BRCA COAD GBM HNSC KIRC LUAD LUSC OV UCEC".split(); cx = np.linspace(187, 692, 10)
for n, x in zip(names, cx):
    col = np.where(blue[700:1221, int(x) - 6:int(x) + 7].mean(axis=1) > .5)[0]; h[n] = 0 if not len(col) else (base - (700 + col.min())) / (base - top) * .16
called = dict(BLCA=(90, 56), BRCA=(745, 338), COAD=(496, 214), GBM=(485, 52), HNSC=(270, 116), KIRC=(373, 75), LUAD=(292, 171), LUSC=(261, 167), OV=(459, 245), UCEC=(376, 102))
nd = {k: a - b for k, (a, b) in called.items()}
print("\nFig. 2b bars and implied event counts (rate x tumours)"); tot = np.zeros(3)
for n in names:
    e = np.array([h[n] * nd[n], h[n] * called[n][0], 0]); tot += e
    print(f"  {n:5s} rate {h[n]:.4f}; x near-diploid {nd[n]:3d} = {e[0]:5.2f}; x all called {called[n][0]:3d} = {e[1]:5.2f}")
fr = lambda i: np.mean([abs(h[n] * (nd[n] if i == 0 else called[n][0]) - round(h[n] * (nd[n] if i == 0 else called[n][0]))) for n in names])
print(f"  total events: near-diploid {tot[0]:.0f}, all called {tot[1]:.0f}; text: 122 tumours, 14 of them with two or three events, so 136 to 150 events")
print(f"  mean distance to a whole number: near-diploid {fr(0):.3f}, all called {fr(1):.3f}")
for n, d in (("near-diploid", 2311), ("all called", 3847), ("QC pass", 4934)): print(f"  122/{d} {n}: {100*122/d:.2f}%   (text: 5% of samples)")
sx = dict(GBM=29.7, BRCA=66.9, LUAD=59.9, UCEC=46.1, HNSC=45.1, KIRC=13.9, OV=99.5, BLCA=73.7, COAD=34.3, LUSC=65.8)   # label positions in Supp. Fig. 2d, figure_values.txt
from scipy import stats
z = stats.pearsonr([sx[n] for n in names], [h[n] for n in names]); print(f"  Fig. 2b rates against the SCNA rates of Supp. Fig. 2d: r = {z.statistic:.2f}, p = {z.pvalue:.2f}; text r = 0.13, p = 0.3")
