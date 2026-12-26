"""Independent rebuild of the counts printed in Zack et al. 2013 from the
Excel supplements (NIHMS517488 supplements 3-6 = Supplementary Tables 1-4).

usage: python -I rebuild_tables.py TABLE1.xlsx TABLE2.xlsx TABLE3.xlsx TABLE4.xlsx
Written before the first review's scripts were read.
"""
import re, statistics as st, sys, warnings
from collections import Counter
from itertools import combinations
import openpyxl
from openpyxl.cell.rich_text import CellRichText, TextBlock
warnings.filterwarnings("ignore")
T1, T2, T3, T4 = sys.argv[1:5]


def say(label, printed, got):
    print(f"{label:<74} printed {str(printed):<14} rebuilt {got}")


print("== Supplementary Table 1 ==")
rows = [list(r) for r in openpyxl.load_workbook(T1, data_only=True).worksheets[0].iter_rows(min_row=5, max_row=16, values_only=True)]
d = {r[0]: r for r in rows}
lin = [r for r in rows if r[0] != "pan-cancer"]
tot = d["pan-cancer"]
n = lambda x: x or 0
s = [sum(n(r[i]) for r in lin) for i in (1, 2, 3, 4, 5, 7, 9)]
print("lineage sums: considered, QC pass, amp peaks, del peaks, ABSOLUTE run, called, doubled =", s)
print("pan-cancer row                                                                       =", [tot[i] for i in (1, 2, 3, 4, 5, 7, 9)])
say("cancers analysed", 4934, s[1])
say("purity/ploidy called", 3847, s[5])
say("whole-genome doubling, called cancers", "37%", f"{s[6]}/{s[5]} = {s[6]/s[5]:.4%}")
say("  same numerator over called + 194 AML that passed QC", "37%", f"{s[6]/(s[5]+194):.4%}")
say("  same numerator over called + 200 AML considered", "37%", f"{s[6]/(s[5]+200):.4%}")
fr = [r[9] / r[7] for r in lin if r[7]]
say("  unweighted mean of the 10 lineage fractions", "37%", f"{st.mean(fr):.4%}")
print("  numerator needed for a rounded 37% of 3847:", [k for k in range(3848) if 36.5 <= 100 * k / 3847 < 37.5][0], "to", [k for k in range(3848) if 36.5 <= 100 * k / 3847 < 37.5][-1])
say("ABSOLUTE applied to N cancers (Methods 1)", 4870, s[4])
say("largest lineage 'samples for breast cancer'", 880, f"considered {d['Breast'][1]}, QC pass {d['Breast'][2]}")

print("\n== Supplementary Table 2 ==")


def rich(v):
    if v is None:
        return "", ""
    if isinstance(v, CellRichText):
        body = sup = ""
        gene_marks = ""
        for b in v:
            if isinstance(b, TextBlock) and b.font.vertAlign == "superscript":
                gene_marks += "^" + b.text
            else:
                gene_marks += b.text if isinstance(b, TextBlock) else b
        return gene_marks, "".join(re.findall(r"\^([A-Z, *]+?)(?=[a-z0-9(]|$|, [A-Z0-9]{2,}|\^)", gene_marks))
    return str(v), ""


ws = openpyxl.load_workbook(T2, rich_text=True).worksheets[0]
peaks, side = [], None
for r in ws.iter_rows(min_row=1, max_col=8):
    a = str(r[0].value or "")
    if a.startswith("A) Amp"): side = "amp"; continue
    if a.startswith("B) Del"): side = "del"; continue
    if not isinstance(r[1].value, (int, float)): continue
    marks = set()
    v = r[6].value
    if isinstance(v, CellRichText):
        for b in v:
            if isinstance(b, TextBlock) and b.font.vertAlign == "superscript":
                marks |= set(b.text) & set("KPELM")
    c, lo, hi = re.match(r"chr(\w+):(\d+)-(\d+)", str(r[3].value)).groups()
    mut = str(r[7].value) if r[7].value is not None else ""
    peaks.append(dict(side=side, rank=int(r[1].value), name=rich(r[0].value)[0], chrom=c, lo=int(lo), hi=int(hi),
                      q=float(r[4].value), genes=int(r[5].value), marks=marks,
                      mut=re.findall(r"([\w.-]+)\s*=\s*([\d.e-]+)", mut), target=rich(v)[0]))
A = [p for p in peaks if p["side"] == "amp"]; D = [p for p in peaks if p["side"] == "del"]
say("amplified / deleted peaks", "70 / 70", f"{len(A)} / {len(D)}")
say("all q < 0.25", "yes", all(p["q"] < .25 for p in peaks))
say("median genes per amplified peak", 3, st.median(p["genes"] for p in A))
say("median genes per deleted peak", 4, st.median(p["genes"] for p in D))
say("amplified / deleted peaks with <25 genes", "60 / 52", f"{sum(p['genes']<25 for p in A)} / {sum(p['genes']<25 for p in D)}")
KA = [p for p in A if "K" in p["marks"]]; KD = [p for p in D if "K" in p["marks"]]
say("amplified peaks marked known (K)", "24 (also 23)", len(KA))
say("deleted peaks marked known (K)", "12 (+2 large)", f"{len(KD)}: " + ", ".join(f"{p['name']}[{p['genes']}]" for p in KD))
say("regions without a known target", 102, f"140-{len(KA)}-{len(KD)} = {140-len(KA)-len(KD)}")
print("  text arithmetic: 140-24-12-2 =", 140 - 24 - 12 - 2, "; 140-23-12-2 =", 140 - 23 - 12 - 2, "; 140-23-12 =", 140 - 23 - 12)
u = [p for p in A if p["genes"] < 25 and "K" not in p["marks"]]
say("amplified, <25 genes, no known target", 37, len(u))
say("  of these with an epigenetic gene (E)", 13, f"{sum('E' in p['marks'] for p in u)}: " + ", ".join(p["name"] for p in u if "E" in p["marks"]))
say("  of these with a mitochondrial gene (M)", 10, sum("M" in p["marks"] for p in u))
print("  all amplified peaks with E:", sum("E" in p["marks"] for p in A), "; all deleted peaks with E:", sum("E" in p["marks"] for p in D))
ud = [p for p in D if p["genes"] < 25 and not (p["marks"] & set("KL"))]
say("deleted, <25 genes, no known TSG, no large gene", 21, len(ud))
say("deleted peaks with one of the 100 largest genes (L)", 22, sum("L" in p["marks"] for p in D))
m = [p for p in peaks if p["mut"]]
say("peaks with a listed mutated gene", 50, len(m))
say("  without known target", 23, sum("K" not in p["marks"] for p in m))
say("  with <25 genes", 32, sum(p["genes"] < 25 for p in m))
g = Counter(x[0] for p in m for x in p["mut"])
say("distinct mutated genes / two-gene peaks", "35 / 3", f"{len(g)} / {sum(len(p['mut'])==2 for p in m)} (peaks with >2: {sum(len(p['mut'])>2 for p in m)})")
print("  mutated genes in <25-gene peaks:", len({x[0] for p in m if p["genes"] < 25 for x in p["mut"]}),
      "; amp/del peaks with a mutated gene:", sum(p["side"] == "amp" for p in m), "/", sum(p["side"] == "del" for p in m))

print("\n== Supplementary Table 3 ==")
wb = openpyxl.load_workbook(T3, data_only=True, read_only=False)
L = []
for w in wb.worksheets:
    mm = re.match(r"(amp|del)_genes\.annotated\.(\w+?)\.", w.title)
    if not mm or mm.group(2) == "pancan12": continue
    R = list(w.iter_rows(min_row=1, max_row=4, values_only=True))
    for cy, q, rq, b in zip(*[r[1:] for r in R]):
        if b is None: continue
        c, lo, hi = re.match(r"chr(\w+):(\d+)-(\d+)", str(b)).groups()
        L.append((mm.group(2), mm.group(1), c, int(lo), int(hi), float(q), str(cy)))
cnt = Counter((a, b) for a, b, *_ in L); byl = Counter(x[0] for x in L)
print("peaks per lineage (amp, del):", {k: (cnt[(k, 'amp')], cnt[(k, 'del')]) for k in sorted(byl)})
say("lineage peaks in total", 770, len(L))
say("median per lineage; min; max", "74; 25; 95", f"{st.median(byl.values())}; {min(byl.items(), key=lambda x:x[1])}; {max(byl.items(), key=lambda x:x[1])}")
say("amplified : deleted", "42 : 58", f"{100*sum(x[1]=='amp' for x in L)/len(L):.1f} : {100*sum(x[1]=='del' for x in L)/len(L):.1f}")
say("median width, lineage vs pan-cancer (Mb)", "1.4 vs 0.7", f"{st.median(x[4]-x[3] for x in L)/1e6:.2f} vs {st.median(p['hi']-p['lo'] for p in peaks)/1e6:.2f}")
hit = lambda a, b: a[1] == b[1] and a[2] == b[2] and a[3] <= b[4] and b[3] <= a[4]
P = [("PAN", p["side"], p["chrom"], p["lo"], p["hi"]) for p in peaks]
ov = [any(hit(x, y) for y in L if y[0] != x[0]) for x in L]
pn = [any(hit(x, y) for y in P) for x in L]
say("lineage peaks meeting a same-direction peak in another lineage", "84%", f"{sum(ov)}/{len(L)} = {sum(ov)/len(L):.1%}")
hit2 = lambda a, b: a[2] == b[2] and a[3] <= b[4] and b[3] <= a[4]
o2 = [any(hit2(x, y) for y in L if y[0] != x[0]) for x in L]
say("  same, ignoring direction", "84%", f"{sum(o2)}/{len(L)} = {sum(o2)/len(L):.1%}")
say("lineage peaks meeting a pan-cancer peak", "65%", f"{sum(pn)}/{len(L)} = {sum(pn)/len(L):.1%}")
say("lineage peaks not in the pan-cancer analysis", 229, f"{len(L)-sum(pn)} peaks (0.35*770 = {.35*770:.1f})")

print("\n== Supplementary Table 4 ==")
wb = openpyxl.load_workbook(T4, data_only=True)


def edges(title):
    out = []
    for r in wb[title].iter_rows(values_only=True):
        if isinstance(r[0], (int, float)) and isinstance(r[1], (int, float)) and isinstance(r[2], (int, float)):
            out.append((float(r[0]), int(r[1]), int(r[2]), float(r[3])))
    return out


names = {w.title.strip().replace("_", " "): w.title for w in wb.worksheets}
print("sheets:", list(names))
sheet = {k: edges(names[k]) for k in names if "orrelations" in k}
for k, want in (("Anti correlations all SCNAs", 396), ("Correlations all SCNAs", 40), ("Anti correlations high level", 108), ("Correlations high level", 3)):
    e = sheet[k]
    say(k + " rows", want, f"{len(e)}; q max {max(x[3] for x in e):.6f}; q>=0.25: {sum(x[3]>=.25 for x in e)}; duplicates {len(e)-len({frozenset(x[1:3]) for x in e})}")
ids = {i + 1: p for i, p in enumerate(A + D)}
small = [i for i in ids if ids[i]["genes"] < 25]
pairs = [(a, b) for a, b in combinations(small, 2) if ids[a]["chrom"] != ids[b]["chrom"]]
print(f"regions with <25 genes: {len(small)}; pairs {len(small)*(len(small)-1)//2}; pairs on different chromosomes {len(pairs)}")
anti = sheet["Anti correlations all SCNAs"]; pos = sheet["Correlations all SCNAs"]; hi = sheet["Anti correlations high level"]
say("anticorrelated share of pairs, all SCNAs", "7%", f"{len(anti)/len(pairs):.2%}")
say("positively correlated share, all SCNAs", "<1%", f"{len(pos)/len(pairs):.2%}")
say("high level: anti / positive share of 1094", "10% / <1%", f"{len(hi)/1094:.1%} / {3/1094:.2%}")
print("  edges touching a region with >=25 genes:", sum(x[1] not in small or x[2] not in small for x in anti), "; same-chromosome edges:", sum(ids[x[1]]["chrom"] == ids[x[2]]["chrom"] for x in anti))
for nm, e in (("all", anti), ("high", hi)):
    deg = Counter(); [deg.update(x[1:3]) for x in e]
    iso = [i for i in small if deg[i] < 3]
    lg = [i for i in iso if "L" in ids[i]["marks"]]; kn = [i for i in iso if "K" in ids[i]["marks"]]
    print(f"  {nm}: regions with <3 partners {len(iso)}; with 0 partners {sum(deg[i]==0 for i in small)}; of <3: large {len(lg)}, known {len(kn)}; "
          f"large among {len(small)}: {sum('L' in ids[i]['marks'] for i in small)}; known: {sum('K' in ids[i]['marks'] for i in small)}; CDKN2A degree {deg[71]}; max {deg.most_common(4)}")
print("  text prints '28 regions', '10 of 28', then 'five of 35 such regions'")
print("  fold overlap 100/43.4 =", round(100 / 43.4, 3))
