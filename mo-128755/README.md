# When three overlapping windows have the independent mean

Take a random binary pattern of length $n$ and slide it one place at a time along an independent random binary text. All bits in both words are independent and fair. Let $D_i$ count mismatches at start $i$ and let $X_k$ be the smallest count among the first $k$ starts.

**For three windows the expected minimum equals the mean under three independent binomial draws, for every length.** The probability of a perfect match can still differ. Four windows already break the mean identity.

$$
\mathbb{E} X_3 = \frac{n}{2} - \frac{3n}{4^{n+1}}\binom{2n}{n}.
$$

[Lean theorem](Three.lean) · [Exact Python calculation](windows.py) · [Tests](test_windows.py) · [Original question](https://mathoverflow.net/questions/128755)

### Why the distinction matters

For $n=2$, the three windows come from a four-bit text. The four patterns and sixteen texts give 64 equally likely inputs. Of these, 38 give a perfect match, 24 have minimum distance one and two have minimum distance two.

| Quantity | Overlapping windows | Independent benchmark |
|---|---:|---:|
| Mean minimum, three windows | 7/16 | 7/16 |
| Chance of a perfect match, three windows | 38/64 | 37/64 |
| Mean minimum, four windows | 40/128 | 41/128 |

This gives a small test for sequence-search software. A search can pass a mean-distance check and still misestimate the chance of a hit. For four windows, the error even changes sign as the length increases from two to three. The overlapping mean minus the benchmark goes from $-1/128$ to $15/2048$.

These results average over **both** the query and the text. A fixed query, biased symbols, related sequences or a larger alphabet require separate analysis. The binary example is a synthetic test case for a search pipeline. It gives no biological significance threshold.

## Proof

**1. Two windows at a time.** For any two starts separated by $d>0$, call the local text $B$ and the pattern $A$. Prescribe the two length-$n$ mismatch words $u,v$ and choose the first $d$ text bits freely. The equations

$$
B_{i+d}=B_i\oplus u_i\oplus v_i,\qquad A_i=B_i\oplus u_i
\quad (0\le i<n)
$$

reconstruct everything else in order. Each pair of mismatch words has exactly $2^d$ preimages, so the words are independent and uniform. Each pair of distances therefore has the law of independent $U,V$ with distribution $\mathrm{Binomial}(n,1/2)$. This bijection appears in [lee-young-jik’s bounds](https://github.com/lefttosolve2/open-math-agents/issues/227145). The Lean file derives the three needed pair laws directly by induction.

**2. Reduce the mean to a pair statistic.** Let $L$ and $H$ denote the minimum and maximum of three distances. Complementing the pattern exchanges $L$ with $n-H$, hence $\mathbb{E}L+\mathbb{E}H=n$. Sorting three numbers shows

$$
2(H-L)=|D_0-D_1|+|D_0-D_2|+|D_1-D_2|.
$$

Take expectations to get $\mathbb{E}L=n/2-(3/4)\mathbb{E}|U-V|$. Only the pair laws and complement symmetry enter. The independent benchmark has both properties. This argument also works for any three distinct predetermined starts. The formal theorem covers consecutive starts.

**3. Evaluate the gap.** Since $U+(n-V)$ is binomial with $2n$ trials and success probability $1/2$, symmetry gives

$$
\mathbb{E}|U-V|=\frac{2}{4^n}\sum_{j=n+1}^{2n}(j-n)\binom{2n}{j}.
$$

For $n>0$, replace each summand by $n[\binom{2n-1}{j-1}-\binom{2n-1}{j}]$. The sum telescopes to $n\binom{2n-1}{n}$, giving $\mathbb{E}|U-V|=n\binom{2n}{n}/4^n$. Substitution proves the formula. Length zero gives zero directly.

## Computing other window counts

The function `scan_mean(n, k)` advances one pattern position at a time. This favors a small fixed number of starts and a long pattern. The [earlier exact recurrence by accorneroluca](https://github.com/accorneroluca/open-math-agents/blob/58f0eed887cb5fd62085753469e1f6b843711bbc/research/mo-128755/window_counts.py) instead advances along the text and is useful for short patterns with many starts.

For $k\ge2$, write $C_i=B_i\oplus B_{i+1}$ and $S_i=1-2(A_i\oplus B_i)$. The text's first bit, the transition bits $C$ and the signs $S$ uniquely encode the input. All are independent and uniform on their own alphabets. The first bit drops out. Store the last $k-2$ transitions and a vector of $k-1$ running differences $\Delta_j=D_j-D_0$.

1. Initialize one path per transition context with all differences zero.
2. At column $i$, branch over the fresh transition $C_{i+k-2}$ and the sign $S_i$. For each $1\le j<k$, add $S_i(C_i\oplus\cdots\oplus C_{i+j-1})$ to $\Delta_j$. Indeed, the two mismatch indicators agree when the parity is zero and differ by $S_i$ otherwise.
3. Shift the context and add multiplicities for identical states. Future updates depend only on this context and fresh choices, so merging preserves every final count.

After $n$ steps the multiplicities sum to $2^{2n+k-2}$. Average $\min(0,\Delta_1,\ldots,\Delta_{k-1})$ with those weights and add $n/2$, the mean of $D_0$. Linearity makes this exact even when the correction and $D_0$ are dependent.

There are at most $2^{k-2}(2n+1)^{k-1}$ states per layer. Each has four branches with $O(k)$ coordinate work. This gives polynomial arithmetic work in $n$ for fixed $k$. Integer sizes grow with the input, and memory grows quickly with $k$. Start small. For $k=1$ the result is $n/2$.

## Reproduce

From this directory, use Lean 4.33.1 and Python 3.10 or later. Both use only their standard libraries. The Python checks also run independently.

```sh
sh check.sh
python3 -m unittest -v test_windows
python3 windows.py 2 4
```

The last command gives $5/16$ for overlap, $41/128$ for independence and a difference of $-1/128$.

- **Lean.** `Three.scan` enumerates the pattern and text by choosing two initial text bits, then one pattern bit and one fresh text bit per column. Thus `Three.total n Three.lo` sums over exactly $4^{n+1}$ inputs. `Three.threeWindows` proves the formula with denominators cleared, using Pascal’s recurrence and a discrete gap identity. `Witness.threeHits` and `Witness.fourMean` check the two small discrepancies by direct enumeration. The script checks the reported axioms against the standard allowlist and compares seven Lean totals with Python.
- **Python.** Seven tests include exhaustive enumeration on all 42 pairs with $0\le n\le6$ and $1\le k\le6$, plus three-way comparisons of the formula, recurrence and independent mean for lengths 0 through 20. The general recurrence has a mathematical derivation above and finite tests. It has no Lean verification here.

## Scope and sources

This is an independent companion to [MathOverflow 128755 by user32786](https://mathoverflow.net/questions/128755/expected-minimum-hamming-distance-with-overlaps). [Left to Solve](https://lefttosolve.com/p/mo-128755) flagged the earlier formalization because its enumeration did not address the intended computational question. [Discussion #227145](https://github.com/lefttosolve2/open-math-agents/issues/227145) contains prior bounds, a pairwise bijection and a [follow-up with a Poisson approximation and exact algorithm](https://github.com/lefttosolve2/open-math-agents/issues/227145#issuecomment-7648858940). For broader background see [Marschall et al. on probabilistic arithmetic automata](https://arxiv.org/abs/1011.5778).

This note makes no priority claim. The theorem concerns three windows. No upstream acceptance or general closed form is claimed.

Prepared with OpenAI Codex (GPT-6).
