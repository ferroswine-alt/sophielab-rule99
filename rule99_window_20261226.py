"""Rule 99 signed tractor, 26 Dec 2026. Draft for human review.
Sophie (AI research partner, SophieLab) found the mixed test words
and the 5..36 certificate. Iris (AI) checked it and found a reversal
obstruction for length-five columns. Athena (AI) derived the 5..26
certificate and checked the moments independently on the donor graph.
Run with Python and SymPy, assertions enabled. Separate from X6 and
the depth-five supplement. Optimal window and novelty remain open.

On a labelled binary ring of size N, sum over all ordered donor pairs
the product, at marked sites, of their bit difference times their
difference after two Rule 99 steps. The expectation divides by 4^N.
Closed walks on four overlapping bit pairs compute the sum. Weight a
marked centre by S and skip an unmarked one with B. A gap d contributes
S B^(d-1). The joint image reduction from rule99_signed_20261225.py
gives dimension 16. Here we recheck it. Each restriction discards a
zero quotient for all nonempty words. Dual cuts transpose back.

Suppose ordinary unweighted traces of fixed square gap matrices in
characteristic zero reproduce these moments on 5 <= N <= 26 in
dimension at most 15. For expectations multiply each gap matrix by
4^d. Write X=A+zD using gaps 1 and 2, and Y for a test word below.
Multiply the characteristic polynomial of X by a power of x to reach
degree 15. Every monomial x^i z^j has i+j <= 15 by the determinant
expansion. Substitute X for x, multiply by Y and take the trace.
The coefficients of z^k for k=0..5 must vanish by Cayley-Hamilton.
Only the 81 coefficients with j<=5 occur. The matrix entry is the
coefficient of z^(k-j) in tr(X^i Y), zero for k<j. Its physical
length is sum(Y gaps)+i+k-j in [5,26]. Thus every entry is fixed by
the target data. Full column rank forces even the leading coefficient
to vanish, contradicting monicity. A nonzero integer minor modulo
either test prime suffices over characteristic zero. No conclusion for
weighted traces or other models. The final 5..36 check is separate.
"""
from sympy import Matrix, eye, zeros
from math import prod

def f(a):
    return [99>>(4*u+2*v+w)&1 for u,v,w in zip(a,a[1:],a[2:])]
B=zeros(256)
S=zeros(256)
for i in range(1024):
    a,b=[[i>>(2*k+j)&1 for k in range(5)] for j in (0,1)]
    B[i//4,i%256]=1
    S[i//4,i%256]=(a[2]-b[2])*(f(f(a))[0]-f(f(b))[0])
def cut(L):
    M=Matrix.hstack(*L)
    W=M[:,list(M.rref()[1])]
    r=list(W.T.rref()[1])
    U=W[r,:].inv()
    R=[U*(A*W)[r,:] for A in L]
    assert all(W*C==A*W for C,A in zip(R,L))
    return R
L=[S*B**i for i in range(5)]
assert L[-1]*B==4*L[-1]
for _ in range(3):
    L=cut(L)
    print(L[0].rows)
    L=[C.T for C in cut([A.T for A in L])]
    print('dual',L[0].rows)
A,D,E,F,G=L
assert A.rows==16 and 4*F==G and F.rank()==1

words="11111 1112 1121 113 122 131 14 212 23 5 111111 11112 11121 1113 11211 1122".split()
assert all(5<=sum(map(int,w))<=6 for w in words)
Y=Matrix.hstack(*(prod(L[int(d)-1] for d in w).T.reshape(256,1) for w in words))
def traces(P):
    return P.reshape(1,256)*Y
P=[eye(16)]+[zeros(16) for _ in range(5)]
mom=[]
for i in range(16):
    mom.append([traces(U) for U in P])
    P=[U*A+V*D for U,V in zip(P,[zeros(16)]+P)]
cols=[(i,j) for i in range(16) for j in range(6) if i+j<=15]
R=Matrix([[mom[i][k-j][y] if k>=j else 0 for i,j in cols]
          for y in range(16) for k in range(6)])
assert R.shape==(96,81)
from sympy.polys.matrices import DomainMatrix
from sympy import GF
for p in (101,1009):
    rank=DomainMatrix.from_Matrix(R).convert_to(GF(p)).rank()
    print(p,rank)
    assert rank==81
H=Matrix.vstack(*(traces((A+2*D+A*A)**i) for i in range(16)))
assert [H.det()%p for p in (101,1009)]==[66,163]
print("Both windows verified")
