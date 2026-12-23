"""Four overlapping windows: exact values, cumulants and the 1/sqrt(n) correction.

python3 four.py            # quick checks (about 20 s)
python3 four.py --long     # exact values to n = 60 (a few minutes)
Standard library only. Uses windows.py from ../mo-128755.
"""
import itertools, math, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "mo-128755"))  # windows.py lives there
from collections import defaultdict
from fractions import Fraction as F
from windows import _edges, scan_mean, independent

def gaps(N):
    """G[n] for n <= N, where E X_4 = n/2 - G[n] / 4^(n+1). One pass over n."""
    edges = [tuple(_edges(4, s)) for s in range(4)]
    counts = {(s, (0, 0, 0)): 1 for s in range(4)}
    G = [0]
    for _ in range(N):
        new = defaultdict(int)
        for (s, d), w in counts.items():
            for t, ch in edges[s]:
                new[t, (d[0]+ch[0], d[1]+ch[1], d[2]+ch[2])] += w
        counts = new
        G.append(-sum(min(0, *d) * w for (_, d), w in counts.items()))
    return G

def cumulants(n):
    """Exact joint fourth cumulants of Delta_j = D_j - n/2, by enumerating all inputs."""
    pats = list(itertools.product((0, 1), repeat=n))
    texts = list(itertools.product((0, 1), repeat=n + 3))
    S = defaultdict(int); total = 0
    idxs = list(itertools.combinations_with_replacement(range(4), 4))
    for A in pats:
        for T in texts:
            X = [2 * sum(a != T[i + j] for i, a in enumerate(A)) - n for j in range(4)]
            for ix in idxs:
                S[ix] += X[ix[0]] * X[ix[1]] * X[ix[2]] * X[ix[3]]
            total += 1
    m2 = lambda i, j: F(n, 4) if i == j else F(0)
    out = {}
    for ix in idxs:
        a, b, c, d = ix
        out[ix] = F(S[ix], 16 * total) - m2(a, b)*m2(c, d) - m2(a, c)*m2(b, d) - m2(a, d)*m2(b, c)
    return out

def expected_cumulant(ix, n):
    if len(set(ix)) == 1: return F(-n, 8)
    if ix in ((0, 1, 1, 2), (1, 2, 2, 3)): return F(n - 1, 8)
    if ix == (0, 1, 2, 3): return F(2*n - 3, 16)
    return F(0)

C = 1 / (6 * math.sqrt(2 * math.pi**3))   # predicted constant, 0.021164545...

if __name__ == "__main__":
    N = 60 if "--long" in sys.argv else 30
    G = gaps(N)
    assert all(scan_mean(n, 4) == F(n, 2) - F(G[n], 4**(n+1)) for n in range(13)), "one-pass values disagree"
    print("1. one-pass values agree with scan_mean for n <= 12")
    for n in range(3, 8):
        got = cumulants(n)
        assert all(got[ix] == expected_cumulant(ix, n) for ix in got), n
    print("2. fourth cumulants match the stated pattern for 3 <= n <= 7")
    print("3. sqrt(n) * (E X_4 - independent mean), against the predicted constant", round(C, 9))
    for n in [5, 10, 20, 30, 40, 50, 60]:
        if n <= N:
            d = (F(n, 2) - F(G[n], 4**(n+1))) - independent(n, 4)
            print(f"   n={n:3d}   {float(d) * math.sqrt(n):.7f}")
