"""Exact arithmetic for math.md. usage: python -I equations.py"""
from fractions import Fraction as F
from itertools import product
def isar(a, t, q):
    D = a * t + 2 * (1 - a); R = (a * q + 2 * (1 - a)) / D
    return D, R, q / t, (D * R - 2 * (1 - a)) / (a * t), R / a - 2 * (1 - a) / (a * t)
print("purity ploidy copies | D, R | target q/ploidy | rearranged | printed")
for a, t, q in ((F(1, 2), F(4), 3), (F(1, 2), F(4), 4), (F(1, 2), F(3, 2), 2), (F(1), F(4), 3), (F(1, 2), F(2), 1)):
    print("  ", a, t, q, "|", *map(str, isar(a, t, F(q))[:2]), "|", *map(str, isar(a, t, F(q))[2:]))
n = 0
for i, j, q in product(range(1, 11), range(2, 13), range(0, 9)):
    a, t = F(i, 10), F(j, 2); D, R, want, right, printed = isar(a, t, F(q)); n += 1
    assert right == want and printed - want == R * (1 - a) * (t - 2) / (a * t)
print(f"{n} cases: rearranged form always equals q/ploidy; printed minus target always equals R(1-a)(t-2)/(a t)")
E = lambda base, new: sum(F(x - b, b + 1) for b, x in zip(base, new))
print("swap rule, amplified markers, unchanged deletions, factor 1: baseline, proposal, E, 1-E")
for b, x in (((1, 9), (0, 10)), ((1, 9), (4, 6)), ((1, 9), (1, 9)), ((10, 10), (15, 5))): print("  ", b, x, E(b, x), 1 - E(b, x))
print("counts: 1536/3847 =", round(1536 / 3847, 5), " 1332/3643 =", round(1332 / 3643, 5), " 1536/4934 =", round(1536 / 4934, 5), " (1536+1087)/4934 =", round(2623 / 4934, 5), " 1536/(3847+200) =", round(1536 / 4047, 5))
print("smallest whole denominator range that rounds 1536 to 37%:", -(-1536 * 1000 // 375) + (1536 * 1000 % 375 == 0), "to", 1536 * 1000 // 365)
