"""Targets, tags, mutated genes, dates and gene counts in Supplementary Tables 2-4 and Fig. S2e.
usage: python -I labels_check.py TABLE2.xlsx TABLE3.xlsx TABLE4.xlsx suppfig_page3.txt
suppfig_page3.txt comes from: pdftotext -layout -f 3 -l 3 NIHMS517488-supplement-2.pdf
"""
import datetime, re, sys, warnings
from collections import Counter
import openpyxl
from openpyxl.cell.rich_text import CellRichText, TextBlock
from scipy.stats import hypergeom
warnings.filterwarnings("ignore")
T2, T3, T4, FIG = sys.argv[1:5]
ws = openpyxl.load_workbook(T2, rich_text=True).worksheets[0]
P = []
for r in ws.iter_rows(min_row=6, max_col=8):
    if not isinstance(r[1].value, (int, float)): continue
    v = r[6].value; tags = []          # (gene, [letters]) in printed order
    if isinstance(v, CellRichText):
        for b in v:
            if isinstance(b, TextBlock) and b.font.vertAlign == "superscript":
                L = [c for c in b.text if c in "KPELM"]
                if tags: tags[-1][1].extend(L)
            else:
                for g in re.findall(r"[A-Za-z0-9-]+", b.text if isinstance(b, TextBlock) else b): tags.append((g, []))
    mut = re.findall(r"([\w.-]+)\s*=", str(r[7].value or ""))
    P.append(dict(id=len(P) + 1, row=r[0].row, name=str(r[0].value), genes=int(r[5].value), tags=tags, mut=mut,
                  first=next((x[0] for _, x in tags if x), None), any={c for _, x in tags for c in x}, iv=str(r[3].value)))
S = [p for p in P if p["genes"] < 25]
print("peaks", len(P), "small", len(S))
for how, L, K in (("first tag of first target", [p for p in S if p["first"] == "L"], [p for p in S if p["first"] == "K"]),
                  ("any tag", [p for p in S if "L" in p["any"]], [p for p in S if "K" in p["any"]])):
    wb = openpyxl.load_workbook(T4, data_only=True); deg = Counter()
    for r in wb["Anti_correlations_all_SCNAs"].iter_rows(min_row=2, max_col=4, values_only=True): deg.update(r[1:3])
    iso = {p["id"] for p in S if deg[p["id"]] < 3}
    l = sum(p["id"] in iso for p in L); k = sum(p["id"] in iso for p in K)
    print(f"{how}: large {len(L)}, known {len(K)}; isolated {len(iso)}: {l} large (P>= {hypergeom.sf(l-1, len(S), len(L), len(iso)):.6f}), {k} known (P<= {hypergeom.cdf(k, len(S), len(K), len(iso)):.6f})  paper: 10 of 28, p=0.004; five of 35, p=0.06")
sm = [p for p in S if "K" in p["any"] and p["mut"]]
print("small known-target peaks with a mutation entry:", sum(p["id"] <= 70 for p in sm), "amp,", sum(p["id"] > 70 for p in sm), "del; K-tagged gene itself listed:",
      sum(any("K" in t and g in p["mut"] for g, t in p["tags"]) for p in sm), "; exceptions:", [(p["row"], p["name"], p["mut"]) for p in sm if not any("K" in t and g in p["mut"] for g, t in p["tags"])])

wb = openpyxl.load_workbook(T3); dates, dsheets, bold, counts = [], set(), Counter(), {}
genes = {}
for w in wb.worksheets:
    main = w.title.endswith("All_cancer")
    for c in w.iter_cols(min_row=5, min_col=2):
        col = []
        for x in c:
            if x.value is None: continue
            if isinstance(x.value, (datetime.datetime, datetime.date, int, float)): dates.append((w.title, x.coordinate)); dsheets.add(w.title)
            col.append(str(x.value))
            if main and x.font.b: bold[(w.title, x.column_letter)] += 1
        if main and col: genes[(w.title[:3], c[0].column - 1)] = col
print("numeric/date gene cells:", len(dates), "on", len(dsheets), "sheets; pooled main sheets:", [d for d in dates if d[0].endswith("All_cancer")])
print("bold gene cells on the pooled sheets:", sum(bold.values()), "in columns:", Counter(k[0][:3] for k in bold))
bad = [];
for p in P:
    side, rank = ("amp", p["id"]) if p["id"] <= 70 else ("del", p["id"] - 70)
    g = [x for x in genes.get((side, rank), []) if not x.startswith("[")]
    if len(g) != p["genes"]: bad.append((p["name"], p["genes"], len(g)))
    if len(set(g)) != len(g): print("repeated label in", side, rank, p["name"], [k for k, v in Counter(g).items() if v > 1], "slots", len(g))
print("Table 2 gene counts that differ from Table 3 slots:", bad)
allg = {x for v in genes.values() for x in v}
print("PHF1 in pooled lists:", "PHF1" in allg, "; PHF12:", [k for k, v in genes.items() if "PHF12" in v], "; genes the text names with rearrangements present in amp lists:", {g: any(g in v for k, v in genes.items() if k[0] == "amp") for g in ("BRD4", "KAT6A", "KAT6B", "NSD1", "PHF1")})
txt = open(FIG).read(); fig = re.findall(r"([A-Za-z0-9.]+) ?\((\d+)\)", txt)
print("Fig. S2e labels with counts:", len(fig)); diff = n = 0; out = []
# order in the figure: left column deletions, right column amplifications; test each label against both sides
for lab, c in fig:
    c = int(c); cand = []
    for p in P:
        side = "amp" if p["id"] <= 70 else "del"; rank = p["id"] if p["id"] <= 70 else p["id"] - 70
        cy = str(ws.cell(p["row"], 3).value).strip().rstrip("T").strip()
        if lab in (p["name"], cy) or lab in genes.get((side, rank), []): cand.append((side, p["name"], p["genes"]))
    n += 1; out.append((lab, c, cand))
for lab, c, cand in out:
    if not any(c == x[2] for x in cand): print("   figure", lab, c, "-> table", cand)
