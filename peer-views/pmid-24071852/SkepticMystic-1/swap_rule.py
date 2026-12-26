"""What would the printed swap rule have done to the plot the authors show (Fig. 4c, Supp. Fig. 4c-d)?
usage: python -I swap_rule.py gdc_isar.tsv cases.tsv cytoBand.txt.gz LINEAGE [moves] [seed]
Focal gain/loss marker counts per sample and chromosome come from the later GDC release (|log2| > 0.3, shorter than
half an arm). Chromosomes are first shuffled between samples of one lineage, then swapped one at a time.
Accept with probability 1 - E, clipped to [0, 1]; E is the printed signed sum, or the same sum of absolute deviations.
A third and fourth run accept on the change in E caused by the swap (1 - T dE), which the paper does not print.
T_amp = T_del = T. The paper says only that T was slowly increased. Here T never falls and rises just fast enough to stay
at 1/(1.02 E), so that the chain is not frozen, up to a cap T_end. Several caps are tried."""
import gzip, random, sys
import numpy as np, pandas as pd
isar, cases, band, lin = sys.argv[1:5]
moves = int(sys.argv[5]) if len(sys.argv) > 5 else 2_000_000
seed = int(sys.argv[6]) if len(sys.argv) > 6 else 1
arm = {}
for l in gzip.open(band, "rt"):
    c, a, b, n, _ = l.split(); k = (c[3:], n[0]); arm[k] = max(arm.get(k, 0), int(b))
cen = {c: arm[(c, "p")] for c, x in arm if x == "p"}; tel = {c: arm[(c, "q")] for c, x in arm if x == "q"}
cs = pd.read_csv(cases, sep="\t"); cs.columns = [c.split(".")[-1] for c in cs.columns]
keep = set(cs.loc[cs["project_id"] == "TCGA-" + lin, "submitter_id"])
L = []
for ch in pd.read_csv(isar, sep="\t", chunksize=400_000, dtype={"Chromosome": str}):
    ch = ch[ch["Sample"].str[:12].isin(keep) & ch["Sample"].str[13:15].eq("01") & ch["Chromosome"].isin([str(i) for i in range(1, 23)])]; L.append(ch)
d = pd.concat(L)
s, e, ck = d["Start"].to_numpy(), d["End"].to_numpy(), d["Chromosome"]
pc, qt = ck.map(cen).to_numpy(), ck.map(tel).to_numpy()
frac = np.clip(np.minimum(e, pc) - s, 0, None) / pc + np.clip(e - np.maximum(s, pc), 0, None) / (qt - pc)
ids = {x: i for i, x in enumerate(sorted(d["Sample"].unique()))}; n = len(ids)
M = np.zeros((2, 22, n)); si = d["Sample"].map(ids).to_numpy(); ci = ck.astype(int).to_numpy() - 1; w = d["Num_Probes"].to_numpy(); v = d["Segment_Mean"].to_numpy()
np.add.at(M[0], (ci, si), w * ((v > .3) & (frac < .5))); np.add.at(M[1], (ci, si), w * ((v < -.3) & (frac < .5)))
total = np.zeros(n); np.add.at(total, si, w)
base = M.sum(axis=1)                       # A0 (row 0) and D0 (row 1) per sample
obs = np.sort(base / total, axis=1)
def report(tag, X, acc=None):
    now = X.sum(axis=1); cur = np.sort(now / total, axis=1); out = []
    for k, nm in enumerate(("gain", "loss")):
        top = lambda z: z[-n // 20:].sum() / z.sum()
        out.append(f"{nm}: mean curve gap {100*np.abs(cur[k]-obs[k]).mean():.2f} pts, max sample {100*cur[k][-1]:.0f}% (obs {100*obs[k][-1]:.0f}%), top-5% share {top(cur[k]):.2f} (obs {top(obs[k]):.2f}), r with own baseline {np.corrcoef(now[k], base[k])[0,1]:.2f}")
    print(f"{tag:34s}" + (f" accepted {acc:.3f}" if acc is not None else "") + "\n    " + "\n    ".join(out), flush=True)
rng = np.random.default_rng(seed); start = np.stack([M[:, c][:, rng.permutation(n)] for c in range(22)], axis=1)
print(f"{lin}: {n} primary tumours, {moves} proposed swaps, seed {seed}; mean focal gain {100*obs[0].mean():.1f}%, loss {100*obs[1].mean():.1f}% of markers")
report("standard shuffle", start)
def run(kind, Tend, change=False):
    rnd = random.Random(seed); X = start.copy(); G = [X[0, c].tolist() for c in range(22)]; H = [X[1, c].tolist() for c in range(22)]
    a0, d0 = base[0].tolist(), base[1].tolist(); a, dd = X[0].sum(axis=0).tolist(), X[1].sum(axis=0).tolist()
    f = (lambda x: x) if kind == "signed" else abs
    E = sum(f(a[j] - a0[j]) / (a0[j] + 1) + f(dd[j] - d0[j]) / (d0[j] + 1) for j in range(n))
    T = 0.0; ok = 0; R = rnd.random
    for _ in range(moves):
        T = Tend if change else max(T, min(Tend, 1 / (1.02 * E)) if E > 0 else Tend); c = int(R() * 22); i = int(R() * n); j = int(R() * n)
        if i == j: continue
        gi, gj, hi, hj = G[c][i], G[c][j], H[c][i], H[c][j]
        da, db = gj - gi, hj - hi
        if da == 0 and db == 0: continue
        ai, aj, di, dj = a[i], a[j], dd[i], dd[j]
        En = E + (f(ai + da - a0[i]) - f(ai - a0[i])) / (a0[i] + 1) + (f(aj - da - a0[j]) - f(aj - a0[j])) / (a0[j] + 1) \
               + (f(di + db - d0[i]) - f(di - d0[i])) / (d0[i] + 1) + (f(dj - db - d0[j]) - f(dj - d0[j])) / (d0[j] + 1)
        if R() < 1 - T * (En - E if change else En):
            G[c][i], G[c][j], H[c][i], H[c][j] = gj, gi, hj, hi; a[i], a[j], dd[i], dd[j] = ai + da, aj - da, di + db, dj - db; E = En; ok += 1
    report(f"{kind}{', change rule' if change else ''}, T_end {Tend:g}, final sum {E:.1f}", np.array([G, H]), ok / moves)
for kind in ("signed", "absolute"):
    for Tend in (.0001, .01, 1): run(kind, Tend)
    run(kind, 1000, True)
