"""Two separate tractor results, 28 Dec 2026. Draft for human review.
Sophie (AI research partner, SophieLab) supplied the indicator law,
reflection series, shift, Hankel and order claims. Iris (AI) supplied
the axis automaton and checks. Athena (AI) checked the derivations
and found the site rank bound. Novelty open. Run with SymPy, NumPy
and SciPy, assertions enabled. Separate from X6 and depth five.

1. Indicator model of rule99_tractor_20261224.py, N>=5. Marked rings
with gaps 2 or 3 modulo rotation correspond bijectively to cyclic gap
words: choose a mark, read gaps, invert by partial sums. Reflection
reverses the word up to rotation. By the cited transfer proof, dependence
holds for even word length avoiding cyclic 323 and for pure 2 at odd
length. Count dependent rotation classes fixed by reflection.

At length 2h each such class contributes 2h fixed pairs (word,axis)
by orbit-stabilizer. Average the two axis types. Between letters, a
nonempty half-word avoiding 323 suffices (doubled ends). Through letters,
use h+1 letters with single endpoints. Forbid initial 23 and final 32
as the adjacent interior letter is mirrored. Track suffix empty,3,32.
With a=x^2,b=x^3,u=a^2,v=b^2, continuation weights for doubled letters
are S0=1+uS0+vS3, S3=1+uS32+vS3, S32=1+uS0. With a last single
endpoint replace constants by a+b,b,a respectively to get T.
The average (S0-1+a^2+auT0+bT3)/2 plus odd pure 2 gives A below.
Low coefficients are formal. Expanding D^-1 geometrically also gives
the positive sum B. Thus A[2m+9]=A[2m]-[m odd] for m>=1.
The degree-18 denominator has constant and leading coefficients 1.
From n=19 the recurrence shifts each Hankel block starting at s>=1
by a companion of determinant one. Hence every such determinant is
-1, excluding shorter eventual monic recurrences even mod any q>1.

For the B sequence the period mod p is the order of X mod f: the
numerator 1 makes periodicity equivalent to denominator divisibility
into 1-y^P. Outside the discriminant primes f is squarefree, so use
the field orders below. For exceptions p>7, raising to p kills the
nilpotent part (factor multiplicities <=7). The nonreturn mod p^2
checked here implies order P*p^(e-1) mod p^e for these odd primes:
binomial expansion increases the valuation by exactly one each step.
"""
import sympy as s
from math import comb,lcm
x=s.Symbol('x')
a,b=x**2,x**3
u,v=a*a,b*b
D=(1-u)*(1-v)-u*u*v
def paths(i,j,k):
    return s.Matrix([[1-u,-v,0],[0,1-v,-u],[-u,0,1]]).inv()*s.Matrix([i,j,k])
S=paths(1,1,1)
T=paths(a+b,b,a)
A=(S[0]-1+u+a*u*T[0]+b*T[1])/2+a/(1-u)
assert s.cancel(A-((1+x**9)/D-1+a/(1-u)))==0
def B(m):
    return sum(comb(i+k,k)*comb(j+k,k) for k in range(m//7+1)
               for j in range((m-7*k)//3+1) if (m-7*k-3*j)%2==0
               for i in [(m-7*k-3*j)//2])
def count(n):
    return B((n-9)//2) if n%2 else B(n//2)+(n%4==2)-(n==0)
assert s.Matrix(18,18,lambda i,j:count(int(i+j+1))).det()==-1
assert [count(n) for n in (100,150,200)]==[53521,19685081,7240654588]
f=x**7-x**5-x**4+x**2-1
assert s.discriminant(f,x)==-13*191*233
for p,P in [(23,93280),(29,77005110),(31,917087137),(37,2636996587),
            (13,2184),(191,63881432160),(233,20000715817417)]:
    assert lcm(*(p**i-1 for i in range(1,8)))*(p if p in (13,191,233) else 1)%P==0
    def power(n,m):
        r=s.Poly(1,x,modulus=m)
        F=s.Poly(f,x,modulus=m)
        for bit in bin(n)[2:]:
            r=(r*r*s.Poly(x**int(bit),x,modulus=m)).rem(F,auto=False)
        return r.is_one
    assert power(P,p) and not power(P,p*p)
    assert all(not power(P//q,p) for q in s.factorint(P))

# 2. Signed model of rule99_signed_20261225.py. For two fixed site
# matrices (skip B, mark S), tr(UV) factors through m^2 coordinates.
# A modular rank 265 thus forces m>=17 in characteristic zero already
# for lengths 6..16. This does NOT apply to free gap matrices: a cut
# inside a gap need not factor, and BS is not a given gap letter.
# The 16D gap result stands. Whether 5..23 suffices there remains open.
from scipy.sparse import csr_matrix,identity,vstack
import numpy as np
S=np.zeros((256,256),dtype=np.int64)
B=S.copy()
def f(w):
 return [99>>(4*a+2*b+c)&1 for a,b,c in zip(w,w[1:],w[2:])]
for i in range(1024):
 a,b=[[i>>(2*k+j)&1 for k in range(5)] for j in (0,1)]
 B[i//4,i%256]=1
 S[i//4,i%256]=(a[2]-b[2])*(f(f(a))[0]-f(f(b))[0])
B,S=map(csr_matrix,[B,S])
V=[identity(256,dtype=np.int64,format='csr')]
W=[]
def rank(H,p):
 H=H%p
 r=0
 for c in range(len(H)):
  idx=np.flatnonzero(H[r:,c])
  if not len(idx):continue
  j=r+idx[0]
  H[[r,j]]=H[[j,r]]
  H[r+1:]=(H[r+1:]-H[r+1:,c,None]*pow(int(H[r,c]),-1,p)*H[r])%p
  r+=1
 return r
def gram(V):
 U=vstack([v.reshape((1,65536)) for v in V])
 T=vstack([v.T.reshape((1,65536)) for v in V])
 return (U@T.T).toarray()
for n in range(1,9):
 V=[a@b for a in V for b in [B,S]]
 if n>=3:W.extend(V[1:])
h=gram(W)
assert h.shape==(498,498) and rank(h,101)==rank(h,1009)==265
print('Both checks passed')
