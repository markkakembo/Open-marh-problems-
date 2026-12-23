"""Check the fourth-cumulant formula of CUMULANTS.md against exact enumeration.

python3 cumcheck.py   (a few seconds; standard library only)
"""
import itertools, sys
from fractions import Fraction as F
from collections import defaultdict
def formula(ix, n):
    """16 * kappa is an integer; see CUMULANTS.md."""
    a, b, c, d = ix
    tot = 0
    for (p, q), (r, s) in (((a, b), (c, d)), ((a, c), (b, d)), ((a, d), (b, c))):
        if p != q:
            if p - q == r - s: tot += max(0, n - abs(p - r))
            if p - q == s - r: tot += max(0, n - abs(p - s))
    if sorted(ix)[0] == sorted(ix)[1] and sorted(ix)[2] == sorted(ix)[3]: tot -= 2 * n
    return F(tot, 16)
def enum(n, k):
    S = defaultdict(int); tot = 0
    idxs = list(itertools.combinations_with_replacement(range(k), 4))
    for A in itertools.product((0, 1), repeat=n):
        for T in itertools.product((0, 1), repeat=n + k - 1):
            X = [2 * sum(a != T[i + j] for i, a in enumerate(A)) - n for j in range(k)]
            for ix in idxs: S[ix] += X[ix[0]] * X[ix[1]] * X[ix[2]] * X[ix[3]]
            tot += 1
    m2 = lambda i, j: F(n, 4) if i == j else F(0)
    return {ix: F(S[ix], 16 * tot) - m2(ix[0], ix[1]) * m2(ix[2], ix[3]) - m2(ix[0], ix[2]) * m2(ix[1], ix[3]) - m2(ix[0], ix[3]) * m2(ix[1], ix[2]) for ix in idxs}
bad = 0
for k, ns in ((4, range(1, 8)), (5, range(1, 7))):
    for n in ns:
        E = enum(n, k)
        for ix, v in E.items():
            if v != formula(ix, n): bad += 1; print("MISMATCH", k, n, ix, v, formula(ix, n))
        print(f"k={k} n={n}: {len(E)} cumulants checked", flush=True)
print("all agree" if bad == 0 else f"{bad} mismatches")
