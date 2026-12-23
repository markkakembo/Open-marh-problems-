# Four overlapping windows

This extends the [three-window result](../mo-128755/README.md). Same model: a random binary pattern of length n, an independent random binary text, all bits fair. D_j counts mismatches at start j, and X_4 = min(D_0, D_1, D_2, D_3).

For three windows the expected minimum equals the independent benchmark exactly. For four windows it does not. Here is what is now known.

## Results

**1. Exact values for n ≤ 60.** `four.py` computes E X_4 = n/2 − G(n)/4^(n+1) for every n up to 60 in one pass. The first values of G(n) are 0, 7, 44, 216, 1008, 4552, 20054, 86996, 373238. They agree with the column recurrence `scan_mean` in `windows.py` for every n ≤ 12.

**2. Probably no simple closed form.** Using `k4.cpp`, G(n) was computed modulo two large primes for n ≤ 160. No linear recurrence with polynomial coefficients of order ≤ 9 and degree ≤ 13 fits. Most closed forms built from binomials, like the three-window formula, would satisfy such a recurrence. This is evidence, not a proof.

**3. The fourth-order cumulants have a simple exact pattern.** Write Δ_j = D_j − n/2. Exact enumeration for 3 ≤ n ≤ 9 gives the following (`four.py` re-checks 3 ≤ n ≤ 7 to stay fast):

| Cumulant of (Δ_a, Δ_b, Δ_c, Δ_d) | Value |
|---|---|
| a = b = c = d | −n/8 (same as independent windows) |
| (0,1,1,2) and (1,2,2,3) | (n − 1)/8 |
| (0,1,2,3) | (2n − 3)/16 |
| every other choice | 0 |

All third-order joint moments vanish, because complementing the pattern sends every Δ_j to −Δ_j.

**4. Conjecture: a 1/√n correction with an explicit constant.**

$$
\mathbb{E}X_4 = \mathbb{E}X_4^{\text{indep}} + \frac{1}{6\sqrt{2\pi^3 n}} + O(1/n),
\qquad \frac{1}{6\sqrt{2\pi^3}} = 0.0211645\ldots
$$

Here the independent benchmark uses four independent Binomial(n, 1/2) distances. Fitting √n·(E X_4 − E X_4^indep) over 30 ≤ n ≤ 60 with terms in 1/n and 1/n² gives a limit of 0.0211663, which matches 0.0211645 to four significant figures.

| n | √n·(E X_4 − independent) |
|---:|---:|
| 10 | 0.020821 |
| 20 | 0.020924 |
| 40 | 0.021046 |
| 60 | 0.021086 |

## Where the constant comes from

The pairwise result means the four distances are uncorrelated, so after scaling they behave like four independent standard normals. That fixes the leading √n term, which is the same as in the independent case.

The first difference comes from the mixed fourth cumulants in item 3. An Edgeworth expansion turns them into Gaussian integrals:

- T₄ = E[min(G)·G₀G₁G₂G₃] = 1/(4√2·π^{3/2}),
- T₃ = E[min(G)·(G₁² − 1)·G₀G₂] = −T₄/3,

where G is a vector of four independent standard normals. The cumulant values and the number of index orderings combine to give a correction of (T₃ + T₄)/√n = 1/(6√(2π³n)).

**Consistency check.** The same calculation for three windows gives a correction integral of exactly zero, as the three-window theorem requires.

## What is and is not proved

- Items 1 and 2 are exact computations.
- Item 3 is exact for 3 ≤ n ≤ 9. For general n it should follow from locality: a joint cumulant of the mismatch bits vanishes unless they share underlying bits, so each cumulant is affine in n once n exceeds the span of the windows. That argument has not been written out.
- Item 4 is a conjecture. The Edgeworth step is not rigorous here, because the distances are lattice-valued and the minimum is not smooth. The numerical agreement is strong.

## Reproduce

```sh
python3 four.py           # quick checks, about 20 s
python3 four.py --long    # exact values to n = 60, a few minutes
g++ -O3 -o k4 k4.cpp && ./k4 160 1000000007
```

Prepared with Claude Code (Anthropic). Not peer reviewed.
