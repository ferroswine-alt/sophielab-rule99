"""Signed tractor, 25 Dec 2026. AI research draft for human review.
Sophie (AI research partner, SophieLab) derived the trace reduction,
minimality argument, examples and logarithmic bound. Iris (AI) supplied
the quartic analysis and rational bridge. Athena (AI) checked the chain
and the singular pencil. Run with SymPy and assertions. Novelty open.

Two iid uniform binary donors on a labelled ring N>=5. Multiply their
bit differences at marked sites by their corresponding differences after
two Rule 99 steps. The sum of products over donor pairs is the trace
of the product of S B^(d-1) for successive positive gaps d. Closed walks
record four overlapping pairs, S weights a centre and B skips it.
Divide by 4^N for expectation. No background signs included.

Restrict to the joint image span. The quotient contributes zero trace
to any nonempty word. Transpose back after each dual step to keep order.
Gap five and longer are proportional. In the reduced space gap four
already has the same normalized matrix. Dimension 16 is necessary for
ordinary unweighted product traces even on N=5..70. Rescale normalized
matrices by 4^d. Powers 5..35 of X=A+2D+A^2 use only those lengths.
The trace Hankel rank is 16, bounded by dimension by Cayley-Hamilton.
Replacing X by A+cD fails for every scalar since its determinant has
degree at most 16 and vanishes at 17 points. Mixed signs depend on order.

For all gaps one the checked characteristic polynomial gives trace
T_k=2+(-1)^k+3[3 divides k]+2(r^k+(-1)^k/r^k)cos(k theta).
Indeed y=x-1/x turns the quartic into y^2-y+2=0. Taking its outer
first-quadrant root r exp(i theta) gives r^2+r^-2=1+sqrt(2) by
equating real and imaginary parts, and 2cos(2 theta)=sqrt(2)-1.
Thus r>1.3 and log r>1/4. The conjugate -sqrt(2)-1 excludes a root
of unity. Set beta=2 theta/pi. We claim sign T_k=(-1)^floor((k beta+1)/2)
for k>=5. Complete sign runs from k=7 have length 4 or 5 by successive
differences of ceil((2j-1)/beta), j>=2. Their sums over m runs are
floor or ceil of 2m/beta by telescoping. This is specific to gap one.

For k>=10^16 apply Baker-Wuestholz (doi:10.1515/crll.1993.442.19)
to k Log g - 2j Log(-1), g=exp(4i theta), principal logs, nearest
j to k arg(g)/(2pi). Its modulus is in (0,pi]. Since g+1/g=1-2sqrt(2),
degree is four with other pair positive reciprocal, largest below 4.
Both modified heights are below 0.8 (absolute log height <=log(4)/4,
log modulus divided by 4, and 1/4). Form height <=log(2k).
C=18*6*8*128^4*log(16)<6.44e11. Hence 4|cos(k theta)|>=|g^k-1|
>2(2k)^(-4.2e11)/pi by the chord bound. The oscillating term exceeds
6 in modulus since k/4-4.2e11 log(2k)>4 at the threshold and increases.
For k<=10^16 the rational bracket below gives |beta-p/q|<1/(2Nq).
Thus distance of k beta to integers exceeds 1/(2q), also a lower bound
for |cos(k theta)| by concavity. From k=158 the term again exceeds 6.
Check earlier signs by Newton sums. Machin's formula and alternating
Taylor bounds certify the bracket using monotonicity of cosine.
"""
from sympy import Matrix,zeros,eye,symbols
x=symbols('x')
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
assert A.charpoly(x).as_expr()==(x**6*(x-1)**3*(x+1)*(x*x+x+1)*(x**4-x**3+x+1)).expand()
def hank(M):
    T=M**5
    h=[]
    for i in range(31):
        h.append(T.trace())
        T=T*M
    return Matrix(16,16,lambda i,j:h[i+j]).det()
assert hank(A+2*D+A*A)%101==11
assert all((A+c*D).det()==0 for c in range(17))
assert [M.trace() for M in (A**3*D**2,A**2*D*A*D,A**2*D*E,A*D*A*E)]==[-16,18,-4,2]
from fractions import Fraction as R
from math import factorial as fac,gcd
def atan(q,n):
    return sum(R((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
lo=16*atan(5,36)-4*atan(239,11)
hi=16*atan(5,37)-4*atan(239,10)
def cos(x,n):return sum((-1)**j*x**(2*j)/fac(2*j) for j in range(n))
L=4335952450516558005870425969643810867549
M=10**40
a,b=R(L,M),R(L+1,M)
assert 1<1+2*cos(hi*a,24) and (1+2*cos(hi*a,24))**2>2
assert 0<1+2*cos(lo*b,25) and (1+2*cos(lo*b,25))**2<2
p,q,N=31426282651037775,72478383952974037,10**16
assert gcd(p,q)==1 and q>N
assert 2*N*max(abs(q*l-p*M) for l in (L,L+1))<M
assert 13**158>12*q*10**158
P=[4,1,1,-2]
for k in range(4,158):
    P.append(P[-1]-P[-3]-P[-4])
    if k>=5:
        r,s=[(k*l+M)//(2*M) for l in (L,L+1)]
        assert s==r and (P[-1]+2+3*(k%3==0)+(-1)**k)*(-1)**r>0
print("Exact checks passed")
