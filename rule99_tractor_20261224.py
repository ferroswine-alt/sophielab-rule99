"""Tractor k=1, 2026-12-24. Independent construction by Athena (AI)
for Sophie (AI research partner, 256 to 8 reduction and cyclic criterion).
Iris (AI) supplied parity simplification. Requires SymPy. No optimization.

Review draft, separate from X6 and the depth-five supplement. No novelty
claim. Run python rule99_tractor_20261224.py with SymPy, assertions on.

Two independent uniform binary donors on a labelled ring N>=5.
At each selected centre I=1 iff both the donor bits and their two-step
Rule 99 outputs differ. Gaps are 2 or 3. F weights a transition by 4I-1.
Closed walks on four consecutive pairs count labelled donor pairs once.
For a subset with gaps g the centred product expectation is therefore
trace(product F B^(g-1))/4^N. Every proper nonempty subset has a gap
at least four. The corresponding factor is Z or a multiple of G.
Their images lie in a space invariant under X,Y killed by both Z,G.
Rotate a long factor to the left. The product maps into this space
and is zero on it, so its trace vanishes. Thus all proper marginals
are independent Bernoulli(1/4) by expanding products.

For the full set divide X,Y by 8. Restrict both to their joint image
span, where the omitted quotient contributes zero trace to every
nonempty product. The dual step transposes back, preserving word order.
Pure 2 has normalized trace 3+(-1)^n for n gaps. Otherwise factor the
3 matrix as UV. Each cyclic block 3 2^r contributes V A^r U by cyclic
trace, equal to J for even r, zero for r=1, -Id for odd r>=3.
The number of even runs has parity n. Thus the normalized trace is
zero iff n is odd or cyclic 323 occurs (when there is at least one 3).
Otherwise it is twice (-1) to the number of odd runs.
Each pattern probability differs from the iid law by the full centred
expectation times (-1)^(number of zeros)/4^n. Total variation is
2^(n-1) times absolute unnormalized trace divided by 4^(N+n).
This concerns indicators only, not the signed variables.
"""
from sympy import Matrix, zeros, eye, symbols, Rational as R
def f(x):
    return [99 >> (4*a+2*b+c)&1 for a,b,c in zip(x,x[1:],x[2:])]
def local(x):
    return x[2],f(f(x))[0]
B=zeros(256)
F=zeros(256)
for i in range(1024):
    u,v=[local([(i>>(2*k+j))&1 for k in range(5)]) for j in (0,1)]
    B[i//4,i%256]=1
    F[i//4,i%256]=4*int(all(a!=b for a,b in zip(u,v)))-1
X=F*B
Y=X*B
Z=Y*B
G=Z*B
assert G*B==4*G
def factor(M):
    U=M[:,list(M.rref()[1])]
    r=list(U.T.rref()[1])
    V=U[r,:].inv()*M[r,:]
    assert U*V==M
    return U,V
# Check all cyclic products with a long gap by invariant subspace.
U,_=factor(Z.row_join(G))
while True:
    V,_=factor(U.row_join(X*U).row_join(Y*U))
    if V.cols==U.cols:break
    U=V
print('long gap span',U.cols)
assert Z.trace()==G.trace()==0
assert (Z*U).is_zero_matrix and (G*U).is_zero_matrix
# Common image reduction; on a stationary image try the dual.
def reduce_pair(A,B):
    W,_=factor(A.row_join(B))
    r=list(W.T.rref()[1])
    L=W[r,:].inv()
    def cut(M):
        D=L*(M*W)[r,:]
        assert W*D==M*W
        return D
    return cut(A),cut(B)
A,C=X/8,Y/8
for i in range(10):
    k=A.rows
    A,C=reduce_pair(A,C)
    print('image',A.rows)
    if k==A.rows:
        A,C=reduce_pair(A.T,C.T)
        A,C=A.T,C.T
        print('dual',A.rows)
        if k==A.rows:break
x=symbols('x')
print(A.charpoly(x).as_expr().factor(),C.charpoly(x).as_expr().factor())
U,V=factor(C)
J=V*U
print(J,V*A*U,V*A**2*U,V*A**3*U,A**4==A**2)
assert A.rows==8 and A**4==A**2
assert A.charpoly(x).as_expr()==(x**4*(x-1)**3*(x+1)).expand()
assert J==Matrix([[0,1],[1,0]]) and V*A*U==zeros(2)
assert V*A**2*U==J and V*A**3*U==-eye(2)
print("All identities verified")
