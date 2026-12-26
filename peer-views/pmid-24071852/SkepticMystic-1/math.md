# Worked calculations

Every value here comes from a script in this folder. Exact fractions are in `equations.txt`.

## 1. The ISAR correction (checks 1.4, 6.7, 10.8)

Let a be purity, t the tumour's mean copy number, q the copies at one place and R the observed ratio.

- Mixture mean: D = a t + 2(1 - a)
- Observed ratio: R = [a q + 2(1 - a)] / D
- Rearranged: q / t = [D R - 2(1 - a)] / (a t)
- Printed last line: R / a - 2(1 - a) / (a t)
- Printed minus target: R(1 - a)(t - 2) / (a t)

| a | t | q | R | target q/t | printed |
|---|---|---|---|---|---|
| 1/2 | 4 | 3 | 5/6 | 3/4 | 7/6 |
| 1/2 | 4 | 4 | 1 | 1 | 3/2 |
| 1/2 | 3/2 | 2 | 8/7 | 4/3 | 20/21 |
| 1 | 4 | 3 | 3/4 | 3/4 | 3/4 |
| 1/2 | 2 | 1 | 3/4 | 1/2 | 1/2 |

The identity holds in all 990 cases tested. The error vanishes at purity 1 and at ploidy 2.

## 2. Tumours forced above 1.30 (check 6.7)

At R = 1 the printed value exceeds h when t > 2 and a < (t - 2) / (h t - 2). In a lineage of n tumours, if k have ploidy above t and L have purity below that cutoff, at least k + L - n tumours have both.

| Lineage | n | k | L | k + L - n | Report |
|---|---|---|---|---|---|
| LUAD | 292 | about 140 | about 181 | 29 | 27 |
| LUSC | 261 | about 143 | about 148 | 30 | 30 |

k and L are read from the Fig. 1a image, so they carry an error of a few tumours. With purity and ploidy paired in the later GDC table, 723 of 3,847 tumours would exceed 1.30 at the 2013 lineage sizes. The report's figure is a valid but very cautious lower bound.

## 3. The chromosome-swap rule (check 6.8)

For baseline counts b and proposed counts x, E is the sum of (x - b) / (b + 1), and the paper accepts with probability 1 - E.

- (1, 9) to (0, 10): -1/2 + 1/10 = -2/5, so 1 - E = 7/5
- (1, 9) to (4, 6): 3/2 - 3/10 = 6/5, so 1 - E = -1/5
- (10, 10) to (15, 5): 5/11 - 5/11 = 0, so a large change goes unpunished

Simulation (`swap_rule.txt`): 3 million proposed swaps on later GDC data, with a temperature schedule I chose. Each cell is the mean gap from the observed curve in percentage points, gains / losses.

| Deviations | Accepted with | LUAD, seed 1 | LUAD, seed 2 | KIRC, seed 1 |
|---|---|---|---|---|
| none (plain shuffle) | - | 1.56 / 2.00 | 1.66 / 2.09 | 0.29 / 0.40 |
| signed, as printed | 1 - E, as printed | 1.43 to 1.59 / 1.48 to 1.97 | 1.36 to 1.43 / 1.53 to 1.68 | 0.22 to 0.25 / 0.18 to 0.27 |
| absolute | 1 - E, as printed | 1.38 to 1.42 / 1.73 to 1.80 | 1.39 to 1.40 / 1.79 to 1.89 | 0.18 to 0.21 / 0.24 to 0.43 |
| signed, as printed | change in E | 4.76 / 5.92 | 4.78 / 5.91 | 1.27 / 2.18 |
| absolute | change in E | 0.02 / 0.03 | 0.02 / 0.02 | 0.03 / 0.04 |

Ranges cover three temperature caps. Either departure from the printed rule fails alone, and only the two together match. The runs with 1 - E may depend on the schedule: with absolute deviations they stopped at totals of 1,058 to 9,850, against 4 to 11 for the last row. The simulation therefore does not identify the rule used in 2013.

## 4. Doubling rate (checks 1.5, 4.8, 7.3)

- 1,536 / 3,847 = 0.39927
- 1,332 / 3,643 = 0.36563 (the report's candidate for 37%; the 1,332 is not confirmed here)
- 1,536 / 4,934 = 0.31131, and (1,536 + 1,087) / 4,934 = 0.53162
- 1,536 / 4,047 = 0.37954 (called tumours plus 200 leukaemias)
- 1,536 / N rounds to 37% only for N from 4,097 to 4,208

## 5. Size of the test family (check 6.4)

Benjamini and Hochberg: q at rank i is at most m p / i. In the negative list, rank 369 has p = 0.015312 and q = 0.251142 to six places, so

m >= 369 x 0.2511415 / 0.0153125 = 6,051.998, that is, at least 6,052.

Rebuilding every stored q in the list allows m = 6,052 and no other whole number. The 112 regions with fewer than 25 genes give 5,906 pairs on different chromosomes.

## 6. PPP2R1A and genome doubling (check 6.4, finding)

200 genes were tested. PPP2R1A has p = 0.008 and only TP53 ranks above it among positive associations. A q value cannot be lower than

200 x 0.008 / 2 = 0.80.

Counting both directions, it ranks sixth of 400 tests: 400 x 0.008 / 6 = 0.53. With 200 true nulls, 200 x 0.008 = 1.6 genes are expected at or below 0.008. For the PPP2R2A deletion, Bonferroni over 140 regions and two directions gives 280 x 0.00012 = 0.034.

## 7. The scale of Fig. 2a (check 7.5, finding)

Each curve has 32 plotted lengths. Let y be the height read against the printed labels.

| Quantity | Sum of 10^y | Sum of e^y | Expected from the paper |
|---|---|---|---|
| Internal events per tumour | 700.7 | 30.4 | |
| Telomere-bounded events per tumour | 1.14 | 6.53 | |
| Total | 701.8 | 36.9 | 41.2 |
| Telomere-bounded share | 0.2% | 17.7% | 17.9% |

The expected total weights the overall focal bars of Fig. 1b by 2,311 near-diploid and 1,536 doubled tumours: gains (2,311 x 16.9 + 1,536 x 34.0) / 3,847 = 23.7 and losses (2,311 x 11.7 + 1,536 x 26.2) / 3,847 = 17.5. The expected share is (0.12 x 23.7 + 0.26 x 17.5) / 41.2 = 17.9%, using the 12% and 26% in the text. The share does not depend on bin width or any other common scaling.

## 8. Chromothripsis (check 7.3)

122 tumours are 5.28% of 2,311 near-diploid tumours, 3.17% of 3,847 called and 2.47% of 4,934.

## 9. High-level protein overlap (check 6.3)

The bars in Supplementary Fig. 4f add to about 10,015 permutations. About 137 reach 25 overlaps or more, so p = 137 / 10,015 = 0.0137. The printed 0.006 matches 27 or more.
