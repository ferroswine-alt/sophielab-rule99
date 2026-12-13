"""Rule 99 supplement: independent finite checks and exact renewal expression.
Python 3 standard library only. Run: python rule99_supplement_verify_20261213.py
"""
from fractions import Fraction as Q
from math import gcd

def f(a,b,c): return (99 >> (4*a+2*b+c)) & 1
def evolve(x,n):
    m=(1<<n)-1
    a=((x<<1)|(x>>(n-1)))&m
    c=(x>>1)|((x&1)<<(n-1))
    return ((~a&~x)|(a&(x^c)))&m
def trace_values(n):
    a=[3,0,2]
    for k in range(3,n+1): a.append(a[k-2]+a[k-3])
    return a
def census(n):
    size=1<<n
    done=bytearray(size); cycles=states=0
    for x in range(size):
        if done[x]: continue
        path={}; y=x
        while not done[y] and y not in path:
            path[y]=len(path); y=evolve(y,n)
        if y in path:
            cycles+=1; states+=len(path)-path[y]
        for z in path: done[z]=1
    return states,cycles
def reward(t,l):
    return Q(l,2)-sum((-1)**s*max(l-s-2,0) for s in range(t))
def moments(t):
    m=t+3
    a=reward(t,m); b=reward(t,m+1)-a
    e=sum((reward(t,l)*Q(1,2**l) for l in range(1,m)),Q(0))
    e2=sum((reward(t,l)**2*Q(1,2**l) for l in range(1,m)),Q(0))
    e+=Q(1,2**m)*(2*a+2*b)
    e2+=Q(1,2**m)*(2*a*a+4*a*b+6*b*b)
    return (e2-e*e)/2
def local_table(t):
    # Bits ordered left-to-right from least to most significant.
    k=2*t+1
    out=[]
    for x in range(1<<k):
        y=x
        for j in range(t):
            width=k-2*j-2
            y=((~y&~(y>>1))|(y&((y>>1)^(y>>2))))&((1<<width)-1)
        out.append(y)
    return out
def direct_variance(t):
    k=2*t+1; out=local_table(t); p=Q(sum(out),1<<k)
    ans=p*(1-p)
    for d in range(1,k):
        overlap=k-d; m=(1<<overlap)-1
        left=[0]*(1<<overlap); right=left.copy()
        for x,y in enumerate(out):
            left[x>>d]+=y; right[x&m]+=y
        ans+=2*(Q(sum(a*b for a,b in zip(left,right)),1<<(k+d))-p*p)
    return ans
if __name__=="__main__":
    for n in range(3,17):
        a=trace_values(n); b=sum(a[gcd(n,k)] for k in range(n))//n
        expected=(2+2*a[n]-2*(n%2==0),1+2*b-(n%2==0))
        assert census(n)==expected,(n,expected,census(n))
        print("ring",n,*expected)
    for t in range(9):
        a=moments(t); b=direct_variance(t)
        assert a==b,(t,a,b)
        print("independent variance check",t,a)
    for t in range(9,13): print("renewal expression",t,moments(t))
    assert moments(12)==Q(934343,33554432)
    print("All checks passed; limiting value conditional on renewal argument:",Q(1,36))
