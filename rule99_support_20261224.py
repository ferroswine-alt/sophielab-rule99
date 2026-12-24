"""Rule 99 depth five supplement, 2026-12-24. Draft for human review.
Sophie (AI research partner, SophieLab) found separate least periods.
Athena (AI) reconstructed witnesses via unshifted trace determinants.
Run python rule99_support_20261224.py from the repository with assertions.
For w=0(01)^m, m>=4, use the fixed row classes of rule99_mod5_20261222.cpp.
Each 01 extension is linear, so the checked integer relation persists.
The factors are det Q and the unshifted Hankel determinant (discriminant).
The residue x^P=1 implies periodicity by the recurrence. If a smaller
least support period existed it would divide P/r for some prime r|P.
Each row gives p,r,factor,m and values at m and m+P/r with different
zero status. No conclusion for all m over the integers.
"""
from rule99_depth5_20261219 import row,edges,det
R=[row(i,'001010101') for i in range(1024)]
T=sorted(set(R)-{()})
groups=[[i for i,r in enumerate(R) if r==t] for t in T]
assert [R.count(t) for t in T+[()]]==[40,8,58,26,892]
def step(v,b):
    y=[0]*1024
    for i,c in enumerate(v):
        for j in edges[b][i]:
            y[j]=(y[j]+c)
    return y
V=[[dict(t).get(i,0) for i in range(1024)] for t in T]
Q=[]
states=[]
for n in range(14):
 states.append(sum(V,[]))
 Q.append([sum(r[i] for i in g) for r in V for g in groups])
 V=[step(step(r,0),1) for r in V]


f=[1,-1,-3,-3,-1,10,13,12,3,-4,-6,-3,-1,1]
assert all(sum(a*b for a,b in zip(col,f))==0 for col in zip(*states))
def power(k):
    z=[1]+[0]*12
    for bit in bin(k)[2:]:
        a=[0]*26
        for i,x in enumerate(z):
            for j,y in enumerate(z):a[i+j+int(bit)]+=x*y
        for i in range(25,12,-1):
            for j in range(13):a[i-13+j]-=a[i]*f[j]
        z=[x%p for x in a[:13]]
    return z
def pair(m):
    z=power(m-4)
    q=[sum(a*b for a,b in zip(z,c))%p for c in zip(*Q[:13])]
    A=[q[i:i+4] for i in range(0,16,4)]
    B=A
    t=[4]
    for _ in range(6):
        t.append(sum(B[i][i] for i in range(4))%p)
        B=[[sum(a*b for a,b in zip(r,c))%p for c in zip(*A)] for r in B]
    return det(A)%p,det([t[i:i+4] for i in range(4)])%p
for p,P in [(2,2040),(3,85254),(5,97656248),(7,282475248)]:
    assert power(P)==power(0)
    n=P
    for r in range(2,P+1):
        if n==1:break
        if n%r:continue
        while n%r==0:n//=r
        for i in (0,1):
            for m in range(6,201):
                a,b=pair(m)[i],pair(m+P//r)[i]
                if bool(a)!=bool(b):
                    print(p,r,i,m,a,b)
                    break
            else:raise AssertionError((p,r,i))
    assert n==1
