"""Predicted limit of sqrt(n) * (E X_k - independent mean), from the cumulants in CUMULANTS.md.

python3 pred.py 5     (needs mpmath: pip install mpmath)
This is the Edgeworth heuristic of the note, not a proof.
"""
import itertools, sys
from mpmath import mp, quad, npdf, ncdf, inf, sqrt, pi
mp.dps=25
phi=npdf; S=lambda x:1-ncdf(x)
# per-coordinate factor powers: 0 -> 1, 1 -> y, 2 -> y^2-1 ; f(x) value and tail integral int_x^inf f phi
f={0:lambda x:1,1:lambda x:x,2:lambda x:x**2-1}
tail={0:lambda x:S(x),1:lambda x:phi(x),2:lambda x:x*phi(x)}
def T(powers):   # E[min(G) * prod_j He_{powers[j]}(G_j)], G iid N(0,1), len(powers)=k
    tot=0
    for m in range(len(powers)):
        def g(x,m=m):
            v=x*f[powers[m]](x)*phi(x)
            for j,p in enumerate(powers):
                if j!=m: v*=tail[p](x)
            return v
        tot+=quad(g,[-inf,0,inf])
    return tot
def lead(ix):   # coefficient of n in 16*kappa (from CUMULANTS.md); only >=3 distinct indices matter
    a,b,c,d=ix; t=0
    for (p,q),(r,s) in (((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))):
        if p!=q: t+=(p-q==r-s)+(p-q==s-r)
    if sorted(ix)[0]==sorted(ix)[1] and sorted(ix)[2]==sorted(ix)[3]: t-=2
    return t
k=int(sys.argv[1]); tot=0; cache={}
for ix in itertools.product(range(k),repeat=4):
    if len(set(ix))<3: continue
    m=lead(ix)
    if m==0: continue
    pw=[ix.count(j) for j in range(k)]; key=tuple(pw)
    if key not in cache: cache[key]=T(pw)
    tot+=m*cache[key]
# mean diff ~ (sqrt n/2) * (1/24) * sum_ordered (m/n) T  ->  constant = tot/48
print(k, "predicted constant", tot/48)
