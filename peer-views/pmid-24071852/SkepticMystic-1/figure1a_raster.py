"""Rough check of the one / two-or-more doubling split drawn in Fig. 1a.
usage: python -I figure1a_raster.py FIG1.jpg   (1496 x 2100 image embedded in the author manuscript)
The image merges touching dots, so painted area over single-dot area gives a lower bound."""
import sys
import numpy as np
from PIL import Image
from scipy import ndimage as nd
im = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int)[284:893, 180:1142]
R, G, B = im[..., 0], im[..., 1], im[..., 2]
names = "LUAD LUSC HNSC KIRC BRCA BLCA CRC UCEC GBM OV".split(); edges = np.linspace(0, 962, 11)
masks = {"two+": (R > 170) & (G < 130) & (B < 130), "one": (G > 120) & (R < 120) & (B < 170)}
for k, m in masks.items():
    lab, n = nd.label(m); size = nd.sum(m, lab, range(1, n + 1)); c = nd.center_of_mass(m, lab, range(1, n + 1))
    keep = size >= 6; one = np.median(size[(size >= 10) & (size <= 30)])
    est = np.where(size > 1.5 * one, size / one, 1.0) * keep
    per = {nm: round(float(sum(e for e, (y, x) in zip(est, c) if a <= x < b))) for nm, a, b in zip(names, edges, edges[1:])}
    print(f"{k}: {int(keep.sum())} separate marks, single-dot area {one:.0f} px, lower-bound dots {est.sum():.0f}; per lineage {per}")
print("report (vector dots in the publisher PDF): one 1332, two+ 204, sum 1536 = Supplementary Table 1")
print("1332/3643 =", round(1332 / 3643, 5), "; 1536/3847 =", round(1536 / 3847, 5))
