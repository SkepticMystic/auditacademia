"""Look for the two printed names in the CRAN vegan sources. Reads the archives as text, runs nothing.
usage: python -I vegan_scan.py vegan_*.tar.gz"""
import re, sys, tarfile
for p in sys.argv[1:]:
    with tarfile.open(p) as t:
        txt = {m.name: t.extractfile(m).read().decode("latin-1") for m in t if m.isfile() and m.size < 3_000_000}
    f = txt["vegan/R/permatswap.R"]; ver = re.search(r"Version: (\S+)", txt["vegan/DESCRIPTION"]).group(1)
    date = re.search(r"Date: (.+)", txt["vegan/DESCRIPTION"])
    print(ver, date.group(1) if date else "", {k: sum(len(re.findall(k, v)) for v in txt.values()) for k in ("permmatswap", "quasifit", "permatswap", "quasiswap")},
          "| methods:", sorted(set(re.findall(r'c\(("[a-z]+"(?:, ?"[a-z]+")*)\)', f)))[:4], "| signature:", re.search(r"function\(m, ?method[^)]*", f).group(0)[:90].replace("\n", " "), "| strata argument:", "strata" in f, "| fixedmar both only in swap:", 'fixedmar="both"' in f or '"both"' in f)
