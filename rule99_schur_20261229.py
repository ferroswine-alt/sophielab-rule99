"""Rule 99 signed tractor. 2026-12-29. Draft for human review.
Sophie (AI research partner, SophieLab) proposed the two Schur
reductions, identified the zero-shape correction and requested a
direct determinant test. Iris (AI) checked degree seven and reduced
degree eight to one contraction. Athena (AI) computed the full
degree-eight polynomial and checked samples by direct Berkowitz.
Novelty open. Separate from X6 and the depth-five supplement.
Run with SymPy beside rule99_window_20261226.py, assertions on.

Write W(w) for the product of gap matrices indexed by digits of w.
Take X=A+sum h[w] z^(weight(w)-1) W(w), weight = digit sum, 2..5.
Normalize h[2]=1. For h[2]=a nonzero replace z by az and divide each
h[w] by a^(weight(w)-1), then multiply the result by a^8. This
polynomial identity extends to a=0 after cancellation. For example
adding z^4 DAD to A+zD changes coefficient eight from 0 to -4.
Physical weight is 16+8=24. No conclusion for the open window 5..23.

At each step transform the constant matrix U by stacking pivot row
selectors above its left kernel J, and pivot columns beside its
right kernel K. The constant pivot block is invertible, other blocks
zero. For perturbation Z the Schur complement is J(Z-ZHZ+...)K
where H embeds the pivot inverse. Divide it by z, extracting z^nullity.
The unit factor at zero is det(pivot) divided by both basis determinants.
Two steps extract z^6. The last 2 by 2 matrix has constant and linear
terms proportional of rank one. Thus only the constant unit and its
quadratic Schur term enter degree eight. Higher terms cannot enter.
"""
from rule99_window_20261226 import A,L
from sympy import Matrix,eye,zeros,expand,Symbol
from math import prod
def parts(n):
    if not n:yield ()
    for i in range(1,n+1):
        for w in parts(n-i):yield (i,)+w
def h(w):
    return 1 if w=="2" else Symbol("h"+w)
def term(n):
    return sum((h("".join(map(str,w)))*prod(L[i-1] for i in w)
                for w in parts(n)),zeros(16))
def step(X):
    U=X[0]
    I=eye(U.rows)
    P=I[:,list(U.rref()[1])]
    B=I[list((U*P).T.rref()[1]),:]
    K=Matrix.hstack(*U.nullspace())
    J=Matrix.hstack(*U.T.nullspace()).T
    V=B*U*P
    H=P*V.inv()*B
    c=V.det()/(B.col_join(J).det()*P.row_join(K).det())
    assert U*H*U==U and J*U==zeros(J.rows,U.cols) and U*K==zeros(U.rows,K.cols)
    T=[]
    for n in range(1,len(X)):
        Y=sum(((-1)**(len(w)-1)*J*prod(X[i]*H for i in w[:-1])*X[w[-1]]*K
               for w in parts(n)),zeros(K.cols))
        T.append(Y.applyfunc(expand))
    return c,T
assert A.rank()==12
c,Y=step([A]+[term(n) for n in range(2,6)])
assert Y[0].rank()==2
d,(T,U,V)=step(Y)
assert c*d==-2 and T==Matrix([[0,-2],[0,1]]) and 2*U==3*T
g=expand(c*d*(U.det()+(T.adjugate()*V).trace()))
assert g==expand(4*((h("11")-h("12"))*(h("11")-h("21"))
                   -h("111")+h("112")+h("211")-h("212")))
print(g)
