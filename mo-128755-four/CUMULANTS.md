# The fourth cumulants of overlapping Hamming distances

**Theorem.** Take a uniform pattern A ∈ {0,1}ⁿ and an independent uniform text, all bits fair. Let D_j count the mismatches between A and the window starting at j, and let Δ_j = D_j − n/2. For any starts a, b, c, d ≥ 0 and any n ≥ 1, the joint cumulant is

$$
\kappa(\Delta_a,\Delta_b,\Delta_c,\Delta_d)=\frac{1}{16}\Big(\sum_{\{(p,q),(r,s)\}}\ C(p,q;r,s)\;-\;2n\cdot[\{a,b,c,d\}\text{ splits into two equal pairs}]\Big).
$$

The sum runs over the three ways to split (a,b,c,d) into two pairs. For one split, C = 0 if p = q, and otherwise

$$
C(p,q;r,s)=[\,p-q=r-s\,]\,(n-|p-r|)_+ \;+\; [\,p-q=s-r\,]\,(n-|p-s|)_+ .
$$

Every third-order joint moment of the Δ_j is zero.

**Consequence for four consecutive windows (n ≥ 2).** κ(Δ_j,Δ_j,Δ_j,Δ_j) = −n/8. κ(Δ₀,Δ₁,Δ₁,Δ₂) = κ(Δ₁,Δ₂,Δ₂,Δ₃) = (n−1)/8. κ(Δ₀,Δ₁,Δ₂,Δ₃) = (2n−3)/16. Every other fourth cumulant is 0. This is the table in the [note](README.md).

## Proof

**Signs.** Write a_i = (−1)^{A_i} and t_m = (−1)^{T_m}. These are independent fair ±1 variables. A mismatch indicator equals (1 − a_i t_m)/2, so

$$
\Delta_j = -\tfrac12 X_j,\qquad X_j=\sum_{i=0}^{n-1} a_i\, t_{i+j}.
$$

A product of ±1 variables has mean 1 if every variable occurs an even number of times, and mean 0 otherwise.

**Odd moments.** A product of three X's contains three a-factors. Three indices cannot each occur an even number of times, so the mean is 0. The same holds for any odd order.

**Second moments.** E[X_p X_q] counts pairs (i, k) with a_i a_k t_{i+p} t_{k+q} even. That forces i = k, and then i + p = i + q. So E[X_p X_q] = n·[p = q].

**Fourth moments.** E[X_a X_b X_c X_d] counts tuples (i₁, i₂, i₃, i₄) ∈ [0,n)⁴ for which both the a-indices and the t-indices i₁+a, i₂+b, i₃+c, i₄+d occur an even number of times. The a-condition means the four i's form two equal pairs, so the tuple lies in at least one of three sets P₁₂, P₁₃, P₁₄. For example, P₁₂ has i₁ = i₂ = i and i₃ = i₄ = k. Any two of these sets meet exactly in the diagonal, where all four i's are equal. By inclusion–exclusion,

$$
\mathbb{E}[X_aX_bX_cX_d]=|P_{12}|+|P_{13}|+|P_{14}|-2|\mathrm{Diag}|.
$$

*The diagonal.* The t-indices are i+a, i+b, i+c, i+d. They occur evenly exactly when {a,b,c,d} splits into two equal pairs. So |Diag| = n times that indicator.

*One split, say P₁₂ with (p,q) = (a,b) and (r,s) = (c,d).* The t-indices are i+p, i+q, k+r, k+s.
- If p = q and r = s, all n² pairs (i, k) count.
- If p = q and r ≠ s, then k+r and k+s are distinct and occur once each, so nothing counts.
- If p ≠ q, then i+p and i+q are distinct, so each must be matched by one of k+r, k+s. Either i+p = k+r and i+q = k+s, which needs p−q = r−s and fixes k = i+p−r; or i+p = k+s and i+q = k+r, which needs p−q = s−r and fixes k = i+p−s. The two cases cannot both hold, since that would force r = s and then p = q. With k fixed, the number of i for which both i and k lie in [0, n) is (n − |p−r|)₊ or (n − |p−s|)₊.

So |P| = C(p,q;r,s) when p ≠ q. When p = q it is n²[r = s].

**Cumulant.** With zero means and zero third moments,

$$
\kappa(X_a,X_b,X_c,X_d)=\mathbb{E}[X_aX_bX_cX_d]-\sum_{\text{splits}}\mathbb{E}[X_pX_q]\,\mathbb{E}[X_rX_s].
$$

The subtracted terms are n²[p = q][r = s]. They cancel exactly the n² contributions found above. What remains is the sum of C over splits with p ≠ q, minus 2|Diag|. Since Δ_j = −X_j/2 and the cumulant has four factors, κ(Δ) = κ(X)/16. ∎

## The four-window table

- **All equal (j,j,j,j).** Every split has p = q, so the sum is 0. The diagonal term gives −2n, so κ = −n/8.
- **Two equal pairs (x,x,y,y), x ≠ y.** The split (x,x | y,y) contributes nothing to the sum. Each split (x,y | x,y) contributes n. The diagonal gives −2n. Total 0, which is pairwise independence.
- **(x,x,x,y).** Every split has p = q or fails both conditions. Total 0.
- **(x,x,y,z) with x, y, z distinct.** Only the splits (x,y | x,z) and (x,z | x,y) can contribute. Both need 2x = y + z. With h = |x−y| = |x−z|, the total is 2(n−h). Among starts 0 to 3 this happens only for (0,1,1,2) and (1,2,2,3), with h = 1. So κ = (n−1)/8.
- **(0,1,2,3).** The split (0,1 | 2,3) gives n−2. The split (0,2 | 1,3) gives n−1. The split (0,3 | 1,2) gives 0. Total 2n−3, so κ = (2n−3)/16 for n ≥ 2.

## Checks

`cumcheck.py` compares the general formula with exact enumeration of every fourth cumulant. It covers four windows for 1 ≤ n ≤ 7 and five windows for 1 ≤ n ≤ 6, and all agree.

This proves item 3 of the note for every n. The Edgeworth step in item 4, which turns these cumulants into the constant 1/(6√(2π³n)), is still not rigorous.
