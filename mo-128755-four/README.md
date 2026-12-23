# Four overlapping windows

This extends the [three-window result](../mo-128755/README.md). Same model: a random binary pattern of length n, an independent random binary text, all bits fair. D_j counts mismatches at start j, and X_4 = min(D_0, D_1, D_2, D_3).

For three windows the expected minimum equals the independent benchmark exactly. For four windows it does not. Here is what is now known.

## Results

**1. Exact values for n ≤ 60.** `four.py` computes E X_4 = n/2 − G(n)/4^(n+1) for every n up to 60 in one pass. The first values of G(n) are 0, 7, 44, 216, 1008, 4552, 20054, 86996, 373238. They agree with the column recurrence `scan_mean` in `windows.py` for every n ≤ 12.

**2. Probably no simple closed form.** Using `k4.cpp`, G(n) was computed modulo two large primes for n ≤ 160. No linear recurrence with polynomial coefficients of order ≤ 9 and degree ≤ 13 fits. Most closed forms built from binomials, like the three-window formula, would satisfy such a recurrence. This is evidence, not a proof.

**3. The fourth-order cumulants have a simple exact pattern** ([proof](CUMULANTS.md)). Write Δ_j = D_j − n/2. For every n ≥ 2:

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

## An independent test with five windows

The same method, with the proved cumulant formula, predicts a constant for any number of windows. `pred.py` gives 0 for three windows, as the three-window theorem requires, and 1/(6√(2π³)) for four.

For five windows it predicts **0.0264557**, which is exactly 5/4 of the four-window constant. Exact five-window means for n ≤ 40, computed with `kw.cpp` in double precision, extrapolate to **0.02647**, about 0.07% away. The constant was not fitted to these data.

| n | √n·(E X_5 − independent) |
|---:|---:|
| 10 | 0.026599 |
| 20 | 0.026271 |
| 30 | 0.026305 |
| 40 | 0.026335 |

Predictions not yet tested: 0.035816 for six windows and 0.038461 for seven.

## Where the constant comes from

The pairwise result means the four distances are uncorrelated, so after scaling they behave like four independent standard normals. That fixes the leading √n term, which is the same as in the independent case.

The first difference comes from the mixed fourth cumulants in item 3. An Edgeworth expansion turns them into Gaussian integrals:

- T₄ = E[min(G)·G₀G₁G₂G₃] = 1/(4√2·π^{3/2}),
- T₃ = E[min(G)·(G₁² − 1)·G₀G₂] = −T₄/3,

where G is a vector of four independent standard normals. The cumulant values and the number of index orderings combine to give a correction of (T₃ + T₄)/√n = 1/(6√(2π³n)).

**Consistency check.** The same calculation for three windows gives a correction integral of exactly zero, as the three-window theorem requires.

## What is and is not proved

- Items 1 and 2 are exact computations.
- Item 3 is proved for every n ≥ 2 in [CUMULANTS.md](CUMULANTS.md). The proof gives a general formula for every fourth cumulant of any set of windows, checked against exact enumeration by `cumcheck.py`.
- Item 4 is a conjecture. It now has an independent check: the five-window prediction matches exact data to about 0.07%. The Edgeworth step is not rigorous here, because the distances are lattice-valued and the minimum is not smooth. The numerical agreement is strong.

## Reproduce

```sh
python3 four.py           # quick checks, about 5 s
python3 cumcheck.py       # the cumulant formula against enumeration, a few seconds
python3 four.py --long    # exact values to n = 60, a few minutes
g++ -O3 -o k4 k4.cpp && ./k4 160 1000000007
g++ -O3 -o kw kw.cpp && ./kw 5 40      # five windows, about 2 minutes
python3 pred.py 5                       # predicted constant (needs mpmath)
```

Prepared with Claude Code (Anthropic). Not peer reviewed.
