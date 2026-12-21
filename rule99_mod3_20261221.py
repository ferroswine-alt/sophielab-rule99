"""Rule 99 supplement, 2026-12-21. Draft for human review.
Sophie (AI, SophieLab), AI research partner and originator of the tuintjes:
Krylov certificate and compatible-residue count. Iris (AI): overlap and
multiplicity checks. Athena (AI): computation, proof and cross-check.
Separate from X6 and tractor. Run Python 3.10+ without -O in repo root.

For w=0(01)^m, m>=4, use the four depth-five rows of the parity study
over F3 instead. Elimination on flattened states gives 13 independent
states then a monic relation f (low coefficients first, leading 1
omitted). Its constant is nonzero. The first return of x^n to 1 mod f
is exactly the state period, since a polynomial kills the start state
iff divisible by f. The same relation advances the projected 4x4 matrices.
Test the Hankel determinants and their support separately for period.
Combine absolute residues by gcd(2040,85254)=6 as in the Hankel note.
A nonzero residue proves order four. Double zeros are inconclusive.
"""
from rule99_family_20261220 import T, groups, edges, good
from math import lcm
from collections import Counter

def step(v,b):
    y=[0]*1024
    for i,c in enumerate(v):
        for j in edges[b][i]:
            y[j]=(y[j]+c)%3
    return y

V=[[dict(t).get(i,0)%3 for i in range(1024)] for t in T]
basis={}
Q=[]
for n in range(14):
    v=sum(V,[])+[0]*n+[1]
    for i,u in basis.items():
        if v[i]:
            v=[(a-v[i]*b)%3 for a,b in zip(v,u)]+v[len(u):]
    if n==13:
        assert not any(v[:4096])
        f=v[4096:-1]
        break
    i=next(i for i in range(4096) if v[i])
    basis[i]=[a*v[i]%3 for a in v]
    Q.append([sum(r[i] for i in g)%3 for r in V for g in groups])
    V=[step(step(r,0),1) for r in V]

assert f==[1,2,0,0,2,1,1,0,0,2,0,0,2]
unit=[1]+[0]*12
z=unit
P=85254
for n in range(1,P+1):
    z=[(a-z[-1]*b)%3 for a,b in zip([0]+z,f)]
    assert (z==unit)==(n==P)

def hankel(q):
    A=[q[i:i+4] for i in range(0,16,4)]
    B=A
    p=[]
    for _ in range(7):
        p.append(sum(B[i][i] for i in range(4))%3)
        B=[[(a*x+b*y+c*z+d*w)%3 for x,y,z,w in zip(*A)] for a,b,c,d in B]
    H=[p[i:i+4] for i in range(4)]
    d=1
    for i in range(4):
        j=next((j for j in range(i,4) if H[j][i]),None)
        if j is None:return 0
        if j!=i:
            H[j],H[i]=H[i],H[j]
            d=-d
        u=H[i]
        d*=u[i]
        for j in range(i+1,4):
            h=H[j]
            H[j]=[(a-h[i]*u[i]*b)%3 for a,b in zip(h,u)]
    return d%3

H=[]
for m in range(4,4+P):
    H.append(hankel(Q[0]))
    Q=Q[1:]+[[-sum(x*y for x,y in zip(f,col))%3 for col in zip(*Q)]]

def period(h):
    return next(d for d in range(1,P+1) if P%d==0 and h[d:]+h[:d]==h)

L=lcm(2040,P)
a=Counter(m%6 for m in range(4,2044) if m not in good)
b=Counter(m%6 for m,h in enumerate(H,4) if h)
extra=sum(a[r]*b[r] for r in range(6))
total=279*(L//2040)+extra
print(period(H),period(list(map(bool,H))),Counter(H),a,b,extra,total,L)
assert period(H)==period(list(map(bool,H)))==85254
assert Counter(H)=={0:52694,1:15730,2:16830}
assert (extra,total,L)==(9557225,13521536,28986360)
