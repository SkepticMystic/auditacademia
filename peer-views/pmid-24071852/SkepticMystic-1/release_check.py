"""Independent test of the two ISAR expressions on the later GDC PanCanAtlas files,
and of the doubling calls for the 2013 lineages in the later ABSOLUTE table.

usage: python -I release_check.py gdc_input.tsv gdc_isar.tsv gdc_absolute.txt cases.tsv
cases.tsv is a GDC API export of TCGA case submitter_id and project_id.
"""
import sys
import numpy as np, pandas as pd
inp, isar, absf, cases = sys.argv[1:5]
ab = pd.read_csv(absf, sep="\t")
ab[["case", "stype"]] = ab["array"].str.extract(r"(TCGA-\w\w-\w{4})-(\d\d)")
cs = pd.read_csv(cases, sep="\t"); cs.columns = [c.split(".")[-1] for c in cs.columns]
proj = dict(zip(cs["submitter_id"], cs["project_id"].str.replace("TCGA-", "")))
ab["proj"] = ab["case"].map(proj)
print("ABSOLUTE rows", len(ab), "with purity and ploidy", int(ab[["purity", "ploidy"]].notna().all(axis=1).sum()), "unmapped project", int(ab.proj.isna().sum()))
m = {"BLCA": "BLCA", "BRCA": "BRCA", "COAD": "CRC", "READ": "CRC", "GBM": "GBM", "HNSC": "HNSC", "KIRC": "KIRC", "LUAD": "LUAD", "LUSC": "LUSC", "OV": "OV", "UCEC": "UCEC"}
t = ab[ab.proj.isin(m) & ab.stype.eq("01") & ab["Genome doublings"].notna()].copy(); t["lin"] = t.proj.map(m)
S1 = dict(BLCA=(90, 56), BRCA=(745, 338), CRC=(496, 214), GBM=(485, 52), HNSC=(270, 116), KIRC=(373, 75), LUAD=(292, 171), LUSC=(261, 167), OV=(459, 245), UCEC=(376, 102))
print("lineage  2013 called/doubled/%   later called, 0, 1, 2+, % doubled, % of doubled that are 2+")
W = []
for k, (n, w) in S1.items():
    g = t[t.lin == k]["Genome doublings"]; z = [(g == 0).sum(), (g == 1).sum(), (g >= 2).sum()]
    f = (z[1] + z[2]) / len(g); W.append((n, f, z[2] / len(g)))
    print(f"  {k:5s} {n:4d} {w:4d} {100*w/n:5.1f}    {len(g):4d} {z[0]:4d} {z[1]:4d} {z[2]:4d}  {100*f:5.1f}  {100*z[2]/(z[1]+z[2]):5.1f}")
g = t["Genome doublings"]
print(f"  later pooled: {int((g>=1).sum())}/{len(g)} = {(g>=1).mean():.4f}; later rates at the 2013 lineage sizes: {sum(n*f for n,f,_ in W)/3847:.4f} doubled, {sum(n*h for n,_,h in W)/3847:.4f} doubled twice or more (2013 figure count in the report: 204/3847 = {204/3847:.4f})")

keys = ["Sample", "Chromosome", "Start", "End", "Num_Probes"]
kw = dict(sep="\t", usecols=keys + ["Segment_Mean"], dtype={"Sample": "category", "Chromosome": "str", "Start": "float64", "End": "float64", "Num_Probes": "float32", "Segment_Mean": "float64"})
o = pd.read_csv(isar, **kw); names = o["Sample"].cat.categories
r = pd.read_csv(inp, **kw); nraw, sraw = len(r), r["Sample"].nunique()
r = r[r["Sample"].isin(names)]
chrom = sorted(set(o["Chromosome"]) | set(r["Chromosome"]))
for d in (o, r):
    d["Sample"] = pd.Categorical(d["Sample"].astype(str), categories=names).codes
    d["Chromosome"] = pd.Categorical(d["Chromosome"], categories=chrom).codes
    assert d["Sample"].min() >= 0 and d["Chromosome"].min() >= 0
o = o.sort_values(keys).reset_index(drop=True); r = r.sort_values(keys).reset_index(drop=True)
print(f"\nraw rows {nraw} in {sraw} samples; released rows {len(o)} in {o['Sample'].nunique()}; raw rows for released samples {len(r)}")
same = len(o) == len(r) and all(np.array_equal(o[k].to_numpy(), r[k].to_numpy()) for k in keys)
print("released rows pair one-to-one with raw rows on sample, chromosome, start, end, probes:", same, "; duplicate keys", int(o.duplicated(keys).sum()))
P = ab.set_index("sample").reindex(names); a = P["purity"].to_numpy()[o["Sample"]]; tau = P["ploidy"].to_numpy()[o["Sample"]]
R = 2 ** r["Segment_Mean"].to_numpy(); y = o["Segment_Mean"].to_numpy(); ok = np.isfinite(a) & np.isfinite(tau)
print("rows without purity/ploidy:", int((~ok).sum()), "of which unchanged:", int((r['Segment_Mean'].to_numpy() == y)[~ok].sum()))
a, tau, R, y = a[ok], tau[ok], R[ok], y[ok]
D = a * tau + 2 * (1 - a); right = (D * R - 2 * (1 - a)) / (a * tau); printed = R / a - 2 * (1 - a) / (a * tau)
fl = 2 ** y.min(); print(f"rows with purity/ploidy {ok.sum()}; released minimum log2 {y.min():.6f} = ratio {fl:.6g}; rows at it {int((y <= y.min()+1e-9).sum())}")
hit = lambda f: np.abs(np.log2(np.maximum(f, 5e-5)) - y) < 1e-7
hr, hp = hit(right), hit(printed); tie = (a == 1) | (tau == 2); lowfl = right <= 5e-5
print("corrected expression matches", int(hr.sum()), "; printed expression matches", int(hp.sum()))
inf = ~tie & ~lowfl
print("rows where the expressions differ, above the floor:", int(inf.sum()), "; corrected matches", int(hr[inf].sum()), "; printed matches", int(hp[inf].sum()))
obs = 2 ** y
for g in (.1, .3): print(f"released < {1-g:.1f} but printed > {1+g:.1f}: {int(((obs < 1-g) & (printed > 1+g)).sum())}; released > {1+g:.1f} but printed < {1-g:.1f}: {int(((obs > 1+g) & (printed < 1-g)).sum())}")
