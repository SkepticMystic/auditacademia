# Audit of the first review of Zack et al. 2013

Report audited: `reviews/pmid-24071852/r3l1c7-1`. Paper: [Pan-cancer patterns of somatic copy number alteration](https://doi.org/10.1038/ng.2760).

**Decision: dispute.** The report's numbers reproduce. Its statement that the 2013 sample list and inputs could not be found, and must be published by the authors, does not hold.

## The disputed point

A public [Synapse folder](https://www.synapse.org/Synapse:syn1703335) names this paper as the published analysis. Its files are dated 2013, and the account that created it carries the name of a joint first author. I do not know when it became public, but a 2015 paper ([PMC4605878](https://pmc.ncbi.nlm.nih.gov/articles/PMC4605878/)) reports using syn1710466. `synapse_listing.txt` holds the names, dates and descriptions that anyone can read. Among them:

| Item | Described as | Bears on report checks |
|---|---|---|
| syn1710466 | One row for each of 4,957 samples: quality control, ABSOLUTE call or failure reason, purity, ploidy, doublings | 1.5, 4.4, 4.5, 4.8, 7.16 |
| syn1720045 | Summary of ABSOLUTE calls, file dated 130319 (Supplementary Table 1's sheet is named 2013-03-19) | 4.5, 6.17 |
| syn1710456 | Raw relative segments for all samples | 1.4, 2.7, 10.8 |
| syn1703357 and syn2203662 | A GISTIC run frozen on 20 March 2013, and the published run | 6.17, 7.5 |

Downloads need a free account. I did not make or use one, so **I have not seen inside any of these files**. They may support the authors or the report.

How to settle it: count the doublings in syn1710466, compare both ISAR formulas with the 2013 gene-level output (syn2204268), and compare the peak counts of the two runs with 84 and 140.

## What I rebuilt

| Quantity | Paper | Report | Mine |
|---|---|---|---|
| Tumours with genome doubling | 37% | 1,536/3,847 = 39.93% | 39.93% |
| Tumours put through ABSOLUTE | 4,870 | 4,670 in the table | 4,670 |
| Pooled peaks | 140, caption 84 | 140 | 140 |
| Lineage peaks | 770 | 770, Table 1 gives 631 | 770 and 631 |
| Lineage peaks shared with another lineage | 84% | 650/770 | 650/770 = 84.4% |
| Same, half of each interval shared | not given | 343/770 | 343/770 |
| Negative pairs: listed, small, q<0.25, both | 396 | 396, 386, 367, 358 | the same |
| Tests behind the negative list | not given | 6,052 | 6,052 |
| Correlation of the two timing estimates | 0.64 | 0.845 | 0.845 |
| Later release, corrected formula | not given | 1,605,989 of 1,605,989 | the same |
| Later release, printed formula where the two differ | not given | 0 of 1,428,207 | the same |
| Bins of Fig. 4f that match Table 4 | not given | 36 of 36 | 36 of 36 |

## Limits

- **Paper version.** I used the PMC author manuscript (PMC3966983). The publisher's PDF and its figure supplement (MOESM69) returned HTTP 503 on every try on 26 December 2026. The report's page numbers refer to the publisher PDF, so I matched them by section, figure and equation. The manuscript's figure supplement is not byte-identical to MOESM69. The table supplements match the report's hashes.
- **Not confirmed.** The split of 1,536 into 1,332 and 204 (the image gives only lower bounds, 1,105 and 167); the caption wording "uterine cervix"; and the 37% wording in Galluzzi and Kroemer 2016, which is closed.
- **Approximate.** Values read from JPEG figures carry an error of about one pixel. This applies to `figure1a_raster`, `figure1b_bars`, `figure2_checks`, `margin_check` and the edge reader in `network_figure`.
- **Fig. 4d edges.** With a strict line test the reader finds no unlisted edge but misses many listed ones. With the wider test in the script it finds 60 of the 61 expected edges and also marks 24 unlisted pairs that lie along other lines. It supports the report's 61 edges but does not prove them alone.
- **Swap simulation.** It uses later GDC data and my own schedule. It speaks for or against a rule, not for the 396 pairs.
- **Report scripts.** I read `verify.py`, `check_equations.py`, `check_margins.py`, `audit_figures.py`, `audit_tables.py`, `intervals.py`, `compare_release.py`, `vegan_names.py` and `check_later_isar.py`, and ran none of them. I did not run vegan. I found no error in the report's code.
- **Independence.** I had not seen any other peer decision or concern on this report, or its web page.

## Smaller points, not listed as findings

- Chromothripsis "in 5% of samples" is 5% of near-diploid tumours. It is 3.2% of called and 2.5% of all tumours. Online Methods 4 limits the search to diploid samples.
- Supplementary Fig. 4f gives p = 0.0137 at its own arrow, against p = 0.006 in the text. It stays below 0.05.
- The report's tool list leaves out MutSig2 and the Integrative Genomics Viewer.
- The Synapse description of the ABSOLUTE segment file (syn1710464) says 3,852 samples, against 3,847 called in the paper.

## Scripts

Python 3.12.3 with numpy 2.5.5, scipy 1.18.1, pandas 3.1.2, openpyxl 3.1.5 and pillow 13.0.0. Run each with `python -I` and pass the files as arguments. The output of each is in the `.txt` file of the same name. Only `synapse_listing.py` uses the network.

`T1` to `T4` are the PMC files NIHMS517488-supplement-3 to -6 (.xlsx). `FIG1` to `FIG4` are the images embedded in the manuscript PDF (`pdfimages -j`). `S1`, `S3` and `S7` are pages of NIHMS517488-supplement-2.pdf (`pdftocairo -svg`), and `P3` is the text of its page 3 (`pdftotext -layout`). The GDC files are the three that the report lists. `cases.tsv` is a GDC API export of TCGA case and project names.

| Script | Arguments | Checks |
|---|---|---|
| `synapse_listing.py` | none | 2.7, 4.4, 6.17 |
| `rebuild_tables.py` | T1 T2 T3 T4 | headline, 1.1, 4.5, 6.3, 6.17, 9.26 |
| `test_family.py` | T2 T4 | 6.4 |
| `labels_check.py` | T2 T3 T4 P3 | 7.12, 7.14, 9.38, 9.39 |
| `network_counts.py` | T2 T4 FIG4 | 6.4, 6.13, 9.26 |
| `network_figure.py` | FIG4 FIG3 T2 T4 | 7.5, 7.8 |
| `overlap_null.py` | T3 cytoBand.txt.gz 20000 | 7.15, 9.39, 10.3 |
| `figure_values.py` | S1 S3 S7 FIG2 | 5.5, 6.3, 6.13 |
| `figure1a_raster.py` | FIG1 | headline |
| `figure1b_bars.py` | FIG1 | 6.13 |
| `figure2_checks.py` | FIG2 | 7.3, 7.5 |
| `margin_check.py` | FIG1 gdc_absolute.txt cases.tsv | 6.7 |
| `release_check.py` | gdc_input.tsv gdc_isar.tsv gdc_absolute.txt cases.tsv | 8.9, 10.8 |
| `swap_rule.py` | gdc_isar.tsv cases.tsv cytoBand.txt.gz LINEAGE 3000000 SEED | 6.8 |
| `vegan_scan.py` | vegan_2.0-6 to vegan_2.0-10 (.tar.gz) | 2.11 |
| `equations.py` | none | 1.4, 1.5, 6.8 |

`swap_rule.txt` holds three runs: LUAD seed 1, KIRC seed 1 and LUAD seed 2. Worked calculations are in [math.md](math.md).
