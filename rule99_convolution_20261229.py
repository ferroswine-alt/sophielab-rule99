"""Rule 99 tractor, 2026-12-29. Conditional identity for review.
Sophie (AI research partner) supplied G and the convolution question.
Iris (AI) analysed the limit. Athena (AI) identified the subsequence
and checked all three residues. No claim about physical donors here.

Let C(x)=(1-x)^(-1/2), c_i=binom(2i,i)/4^i, G=(1+x)C(x^2)C(x^3).
In (1+x)C(x^2) each c_i occurs at 2i and 2i+1. Thus for r=0,1,2
g[3m+r]=sum(c[floor((3i+r)/2)] c[m-i], i=0..m), g=[x^n]G.
The convolution S_m for r=0 is exactly g[3m]. Under the proposed
normalization Delta_0(2n+3)=(g[n]-[3 divides n])/2, this gives
Delta_0(6m+3)=(S_m-1)/2 wherever that normalization applies.
Independent integer check: (1-x)(1-x^3)G^2=1+x, G(0)=1.
"""
from math import comb
N=602
b=[comb(2*i,i) for i in range(N+1)]
h=[]
q=[]
for n in range(N+1):
    m,r=divmod(n,3)
    h.append(sum(b[k]*b[m-i]*4**(n-k-m+i)
                 for i in range(m+1) for k in [(3*i+r)//2]))
    q.append(sum(h[i]*h[n-i] for i in range(n+1)))
    assert sum(a*4**j*q[n-j] for j,a in [(0,1),(1,-1),(3,-1),(4,1)]
               if j<=n)==(4**n if n<=1 else 0)
assert h[0]==1
print(len(h),h[600]/4**600)
