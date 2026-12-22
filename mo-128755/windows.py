"""Exact mean minimum Hamming distance for independent fair binary words.

Run python windows.py 20 4. For many windows the method can be expensive.
"""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from math import comb


def _check(n, k):
    if type(n) is not int or type(k) is not int or n < 0 or k < 1:
        raise ValueError("Require integer n >= 0 and integer k >= 1")


def three(n):
    """Closed form for three consecutive windows (see Three.lean)."""
    _check(n, 3)
    return Fraction(n, 2) - Fraction(3 * n * comb(2*n, n), 4 ** (n+1))


def independent(n, k):
    """Benchmark with k independent Binomial(n, 1/2) distances."""
    _check(n, k)
    tail = 1 << n
    numerator = 0
    for j in range(n):
        tail -= comb(n, j)
        numerator += tail ** k
    return Fraction(numerator, 1 << (n*k))


def _edges(k, context):
    # Oldest transition is most significant. Prefix parity compares
    # B[i+j] with B[i], so only deviations from D_0 need to be stored.
    for fresh in (0, 1):
        bits = 2 * context + fresh
        nxt = bits & ((1 << (k-2)) - 1)
        parity = 0
        offsets = []
        for shift in reversed(range(k-1)):
            parity ^= (bits >> shift) & 1
            offsets.append(parity)
        for sign in (-1, 1):
            yield nxt, tuple(sign * t for t in offsets)


def scan_mean(n, k):
    """Column recurrence. Polynomial in n at fixed k, exponential in k."""
    _check(n, k)
    if n == 0 or k == 1:
        return Fraction(n, 2)
    edges = [tuple(_edges(k, s)) for s in range(1 << (k-2))]
    counts = {(s, (0,) * (k-1)): 1 for s in range(len(edges))}
    for _ in range(n):
        new = defaultdict(int)
        for (s, delta), weight in counts.items():
            for t, change in edges[s]:
                dest = tuple(a + b for a, b in zip(delta, change))
                new[t, dest] += weight
        counts = new
    denominator = 1 << (2*n + k-2)
    if sum(counts.values()) != denominator:
        raise ArithmeticError("Lost path multiplicity")
    correction = sum(min(0, *d) * w for (_, d), w in counts.items())
    return Fraction(n, 2) + Fraction(correction, denominator)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("n", type=int, help="pattern length")
    cli.add_argument("k", type=int, help="number of consecutive windows")
    args = cli.parse_args()
    n, k = args.n, args.k
    _check(n, k)
    result = three(n) if k == 3 else scan_mean(n, k)
    print("overlapping mean", result)
    print("independent mean", independent(n, k))
    print("difference      ", result - independent(n, k))
