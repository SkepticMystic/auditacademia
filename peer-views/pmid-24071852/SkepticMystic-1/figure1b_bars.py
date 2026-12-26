"""Bar heights in Fig. 1b, read from the 1496 x 2100 JPEG embedded in the author manuscript.
usage: python -I figure1b_bars.py FIG1.jpg"""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage as nd
im = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)
near = lambda c, t=60: np.abs(im - np.array(c)).sum(axis=2) < t
# panel: rows, columns, zero line and tick (value, y) read by eye; colours sampled from the legend
P = {"arm amp": (1262, 1575, 155, 650, 1574, (16, 1290)), "arm del": (1262, 1575, 722, 1225, 1574, (16, 1287)),
     "focal amp": (1712, 2021, 155, 652, 2021, (60, 1709)), "focal del": (1722, 2021, 726, 1225, 2021, (60, 1709))}
lin = "KIRC COAD HNSC UCEC GBM LUAD LUSC BRCA BLCA OV".split()
pink, red, cyan, teal = near((231, 106, 168)), near((237, 32, 36)), near((52, 189, 238)), near((0, 110, 128), 80)
out = {}
for n, (y0, y1, x0, x1, zero, (tv, ty)) in P.items():
    early, late = (pink, red) if "amp" in n else (cyan, teal)
    s = early[zero - 8:zero - 4, x0:x1].mean(axis=0) > .5; lab, k = nd.label(s); c = [x0 + np.mean(np.where(lab == i)[0]) for i in range(1, k + 1) if (lab == i).sum() >= 7]
    assert len(c) == 10, (n, c)
    for l, x in zip(lin, c):
        xs = slice(int(x) - 2, int(x) + 3)
        white = im[y0:y1, xs].sum(axis=2).mean(axis=1) > 700; y = zero - 6      # climb the bar from its foot, so legend boxes above it are not read
        while not white[y - y0 - 1] and y > y0 + 1: y -= 1
        e = np.where(early[y:y1, xs].mean(axis=1) > .5)[0] + y; q = np.where(late[y:y1, xs].mean(axis=1) > .5)[0] + y
        f = tv / (zero - ty); q = q[q < e.min()]; cut = (e.min() + q.max()) / 2; end = q.min() - 1; top = y + .5   # segment borders at the middle of the dark outline
        if end - top < 1.6: end = top                                                            # only the outline lies above: nothing undetermined
        out[n, l] = ((zero - cut) * f, (cut - end) * f, (end - top) * f)
for n in P: print(n, {l: tuple(round(float(v), 1) for v in out[n, l]) for l in lin})
def r(parts, amb, use=lin):
    q = {d: [sum(out[f"{p} {d}", l][0] for p in parts) / sum(sum(out[f"{p} {d}", l][:3 if amb else 2]) for p in parts) for l in use] for d in ("amp", "del")}
    return np.corrcoef(q["amp"], q["del"])[0, 1]
print("correlation of the share before doubling, amplifications v deletions (report's values in brackets)")
for nm, p, a, b in (("focal", ["focal"], .407, .577), ("focal plus arm-level", ["focal", "arm"], .574, .653)):
    print(f"  {nm}: before/(before+after) {r(p, False):.3f} [{a}], before/all timings {r(p, True):.3f} [{b}]; the last without KIRC {r(p, True, lin[1:]):.3f}")
rng = np.random.default_rng(1); keep = dict(out); sims = []                    # reading error of about one pixel per border
for _ in range(2000):
    for k, v in keep.items():
        g = 60 / 312 if "focal" in k[0] else 16 / 285; j = rng.normal(0, .7, 3) * g; out[k] = (v[0] + j[0], v[1] - j[0] + j[1], max(0, v[2] - j[1] + j[2]))
    sims.append([r(["focal"], False), r(["focal"], True), r(["focal", "arm"], False), r(["focal", "arm"], True)])
print("  2.5 to 97.5% range if each border is misread by 0.7 px (SD):", np.round(np.percentile(sims, [2.5, 97.5], axis=0).T, 2).tolist()); out = keep
f = 60 / (2021 - 1709); tops = {}
for n, x in (("near-diploid amp", 1304), ("doubled amp", 1342), ("near-diploid del", 1410), ("doubled del", 1446)):
    col = im[1830:2021, x - 3:x + 4].sum(axis=2).mean(axis=1) > 700; y = 2015 - 1830
    while not col[y - 1]: y -= 1
    tops[n] = (2021 - 1830 - y) * f
print("overall focal SCNAs per tumour:", {k: round(float(v), 1) for k, v in tops.items()})
a, b = tops["near-diploid amp"] + tops["near-diploid del"], tops["doubled amp"] + tops["doubled del"]
print(f"  near-diploid {a:.1f}, doubled {b:.1f} (ratio {b/a:.2f}), weighted by 2311 and 1536 tumours {(2311*a + 1536*b)/3847:.1f}")
