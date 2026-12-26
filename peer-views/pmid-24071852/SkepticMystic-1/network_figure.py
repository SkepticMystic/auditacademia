"""Which listed high-level anticorrelations are drawn in Fig. 4d, and how many rows has the Fig. 3a heatmap?
usage: python -I network_figure.py FIG4.jpg FIG3.jpg TABLE2.xlsx TABLE4.xlsx
Images are the 1728 x 2099 and 1624 x 2099 JPEGs embedded in the author manuscript. Node positions were read by eye
and then snapped to the nearest pink disc."""
import sys, warnings
from collections import Counter, defaultdict
from itertools import combinations
import numpy as np, openpyxl
from PIL import Image
from scipy import ndimage as nd
warnings.filterwarnings("ignore")
im = np.asarray(Image.open(sys.argv[1]).convert("RGB")).astype(int); R, G, B = im[..., 0], im[..., 1], im[..., 2]
N = {"PTPRD": (1362, 758), "MDM4": (1413, 803), "CBX8": (1493, 848), "KDM5A": (1303, 830), "WHSC1L1": (1427, 858), "KAT6A": (1354, 868), "TUBD1": (1343, 920), "17q21.33": (1436, 920),
     "MCL1": (1485, 932), "20q13.33": (1170, 927), "KDM2A": (1243, 930), "ERBB2": (1290, 957), "BPTF": (1377, 961), "KAT6B": (1161, 990), "CCNE1": (1271, 1035), "IGF1R": (1208, 1051),
     "[ZNF703]": (1390, 1038), "NEDD9": (1078, 1064), "INTS4": (1132, 1087), "LINC00536": (1022, 1087), "KRAS": (943, 1089), "17q25.1": (1338, 1093), "RMRP": (1052, 1127), "CCND1": (1180, 1132),
     "1q23.3": (1367, 1161), "SOX2": (1436, 1150), "PDGFRA": (1610, 1156), "8q24.3": (1252, 1166), "BCL2L1": (1073, 1198), "ZNF217": (1187, 1189), "EGFR": (1489, 1195), "MDM2": (1338, 1208),
     "CDKN2A": (1445, 1239), "CDK4": (1514, 1243), "MYC": (1085, 1255), "BRD4": (1230, 1283), "BDH1": (1358, 1285), "TERC": (1456, 1300), "RB1": (1541, 1308), "9p21.2": (993, 1270),
     "BRCA1": (1048, 1297), "RBFOX1": (1114, 1321), "WWOX": (1485, 1373)}
pink = nd.uniform_filter(((R > 215) & (G > 120) & (G < 190) & (B > 120) & (B < 190)).astype(float), 25)
for k, (x, y) in N.items():
    w = pink[y - 14:y + 15, x - 14:x + 15]; j = np.unravel_index(np.argmax(w), w.shape); N[k] = (x - 14 + j[1], y - 14 + j[0])
blue = (B > R + 30) & (B > 110) & (R < 200); dark = nd.maximum_filter(blue | (R + G + B < 300), 9)   # blue line within 4 px, or label text on top of it
def drawn(a, b):
    (x0, y0), (x1, y1) = N[a], N[b]; L = np.hypot(x1 - x0, y1 - y0); t = np.linspace(20 / L, 1 - 20 / L, max(8, int(L)))
    return np.mean([dark[int(round(y0 + (y1 - y0) * s)), int(round(x0 + (x1 - x0) * s))] for s in t])
wb = openpyxl.load_workbook(sys.argv[4], data_only=True)
name = {r[0]: str(r[1]).strip() for r in wb["Peak_IDs"].iter_rows(min_row=2, values_only=True) if isinstance(r[0], (int, float))}
rows = [(float(q), int(a), int(b)) for p, a, b, q, *_ in wb["Anti_correlations_high_level"].iter_rows(min_row=2, values_only=True) if isinstance(a, (int, float))]
sizes = {}
for r in openpyxl.load_workbook(sys.argv[3], data_only=True).worksheets[0].iter_rows(min_row=6, values_only=True):
    if isinstance(r[1], (int, float)): sizes[len(sizes) + 1] = int(r[5])
print("nodes read:", len(N), "; names not in Peak_IDs:", [k for k in N if k not in name.values()])
listed = {frozenset((name[a], name[b])): i for i, (q, a, b) in enumerate(rows)}
sc = {frozenset(p): drawn(*p) for p in combinations(N, 2)}
yes = {k for k, v in sc.items() if v >= .93}
inlist = {k for k in listed if k in sc}
print(f"listed edges {len(rows)}; both ends drawn {len(inlist)}; listed edges seen as lines {len(yes & inlist)}; line-like pairs not listed {len(yes - inlist)}: {sorted(tuple(sorted(k)) for k in yes - inlist)[:12]}")
def comp(ed):
    adj = defaultdict(set); [(adj[a].add(b), adj[b].add(a)) for a, b in map(tuple, ed)]; left = set(adj); out = []
    while left:
        st = [left.pop()]; s = set(st)
        while st:
            for v in adj[st.pop()] - s: s.add(v); st.append(v)
        left -= s; out.append(s)
    return sorted(out, key=len, reverse=True)
top = {k for k, i in listed.items() if i < 63}; big = comp(top)[0]; want = {k for k in top if k <= big}
print(f"first 63 by q: components (nodes) {[len(c) for c in comp(top)]}; largest has {len(want)} edges and {len(big)} nodes; same node set as figure: {big == set(N)}; max q {rows[62][0]}, next {rows[63][0]}")
print("  largest-component edges not seen as lines:", sorted((*sorted(k), round(float(sc.get(k, 0)), 2)) for k in want - yes)); print("  lines seen that are listed but outside it:", [(tuple(k), listed[k] + 1, round(sc[k], 2)) for k in (yes & inlist) - want])
d = Counter(); s = Counter()
for q, a, b in rows: d.update((a, b)); (sizes[a] < 25 and sizes[b] < 25) and s.update((a, b))
print("CDKN2A links: drawn", sum("CDKN2A" in k for k in yes & inlist), "; all listed", d[71], "; both ends <25 genes", s[71], "; text says 14")

h = np.asarray(Image.open(sys.argv[2]).convert("RGB")).astype(float)
print("Fig. 3a image", h.shape)
y0, y1, x0, x1 = 86, 718, 82, 345
g = np.abs(np.diff(h[y0:y1, x0:x1], axis=0)).sum(axis=2).mean(axis=1); g[(g > np.percentile(g, 99))] = np.median(g)
n = np.arange(len(g)); best = sorted(((abs(np.sum((g - g.mean()) * np.exp(-2j * np.pi * n * k / len(g)))), k) for k in np.arange(60, 220, .5)), reverse=True)[:5]
print("  strongest row periodicity over the grid height (rows per grid):", [(round(k, 1), round(v)) for v, k in best], "; strength at 84:", round(abs(np.sum((g - g.mean()) * np.exp(-2j * np.pi * n * 84 / len(g))))))
