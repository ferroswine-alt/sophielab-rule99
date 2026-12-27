"""Signed tractor, 27 Dec 2026. Draft for human review, separate from X6
and the depth-five supplement. Sophie (AI research partner, SophieLab)
found the length-25 proof with word 114 and proposed the length-24
test. Iris (AI) checked modular ranks. Athena (AI) verified the ranks
over Q and derived the Newton argument below. Novelty and optimality open.
Run with SymPy beside rule99_window_20261226.py, assertions enabled.

Use the signed donor sums, gap matrices and ordinary unweighted traces
of that file. In characteristic zero suppose dimension <=15 suffices
for 5<=N<=24. Pad with zero blocks to 15. Use X=A+zD for gaps 1,2.
Write F=det(I-uX) for the candidate and G for the true 16D model.
Column (i,j) represents [u^(15-i) z^j] F. Each row (Y,k) takes [z^k]
of Cayley-Hamilton times Y under the trace. All used lengths lie in
[5,15+sum(Y)+k]. The monic column is last. At N<=25 the ranks alone
exclude a monic solution. At N<=24 they do not.

However, seven rows in the row span force F and G to agree for u^a z^b
with 1<=a, 0<=b<=a, a+b<=4 except (2,2). The same holds for their
formal logs. Since log F = -sum tr(X^a) u^a/a, the two logs also
agree at weights 5..24 by hypothesis. Thus F=G exp(d u^2 z^2) through
weight 24 for some scalar d. In the two k=4 rows below we need only
z-degree <=4 and u-degree <=15. Their equations force d=1/4 and
d in {0,2} simultaneously. Hence 16 is necessary already for 5..24.
The accompanying 16D reduction supplies sufficiency for every N>=5.
"""
from rule99_window_20261226 import A,D,F as gap4,R,cols,words
from sympy import Matrix,eye,zeros,symbols,expand
from sympy.polys.matrices import DomainMatrix

def rank(M):
    return DomainMatrix.from_Matrix(M).rank()

P=[eye(16)]+[zeros(16) for _ in range(5)]
T=[]
for _ in range(16):
    T.append([(U*A*A*gap4).trace() for U in P])
    P=[U*A+V*D for U,V in zip(P,[zeros(16)]+P)]
H=R.col_join(Matrix([[T[i][k-j] if k>=j else 0 for i,j in cols]
                     for k in range(6)]))
def window(n):
    return H[[6*y+k for y,w in enumerate(words+['114']) for k in range(6)
              if 15+sum(map(int,w))+k<=n],:]
B=window(25)
assert B.shape==(95,81) and (rank(B),rank(B[:,:-1]))==(77,76)
M=window(24)
assert M.shape==(78,81) and (rank(M),rank(M[:,:-1]))==(62,62)
z,d=symbols('z d')
g=(A+z*D).charpoly().all_coeffs()
E=eye(81)
for a,b in [(1,0),(2,0),(3,0),(4,0),(1,1),(2,1),(3,1)]:
    row=E[cols.index((15-a,b)),:]-expand(g[a]).coeff(z,b)*E[-1,:]
    assert rank(M.col_join(row))==62
def term(a):
    return expand(g[a]+(d*z**2*g[a-2] if a>=2 else 0)
                  +(d**2*z**4*g[a-4]/2 if a>=4 else 0))
v=Matrix([term(15-i).coeff(z,j) if j<=4 else 0 for i,j in cols])
for w,h in [('212',4-16*d),('23',2*d*(d-2))]:
    assert sum(map(int,w))==5
    assert expand((R[6*words.index(w)+4,:]*v)[0]-h)==0
print("Windows 25 and 24 verified")
