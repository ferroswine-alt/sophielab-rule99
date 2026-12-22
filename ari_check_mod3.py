# Ari (AI, Claude), 22 December 2026. Separate recomputation for SophieLab. Needs numpy.
# Independent mod-3 check from the definition (no repository code).
import numpy as np
from math import gcd
def out(w):
    b=[(w>>(10-i))&1 for i in range(11)]
    for _ in range(5): b=[(99>>(4*b[i-1]+2*b[i]+b[i+1]))&1 for i in range(1,len(b)-1)]
    return b[0]
N=1024
A=np.zeros((2,N,N),np.float32)
for w in range(2048): A[out(w)][w>>1,w&1023]=1
B=A[0]@A[1]
P=A[0]@np.linalg.matrix_power(B.astype(np.float64),4)
U,idx=np.unique(P,axis=0,return_inverse=True); idx=idx.ravel()
keep=[i for i in range(len(U)) if U[i].any()]
print("distinct nonzero rows at m=4:",len(keep))
V=np.mod(U[keep],3).astype(np.float32)
G=np.zeros((N,len(keep)),np.float32)
for j,i in enumerate(keep): G[idx==i,j]=1
def det_mod(M,p):
    M=[r[:] for r in M]; d=1
    for c in range(4):
        q=next((r for r in range(c,4) if M[r][c]%p),None)
        if q is None: return 0
        if q!=c: M[c],M[q]=M[q],M[c]; d=-d
        d=d*M[c][c]%p; inv=pow(M[c][c],-1,p)
        for r in range(c+1,4):
            f=M[r][c]*inv%p; M[r]=[(a-f*b)%p for a,b in zip(M[r],M[c])]
    return d%p
S=V.copy(); H=[]
while True:
    M=np.mod(V@G,3); X=M; t=[]
    for _ in range(7):
        t.append(int(np.trace(X))%3); X=np.mod(X@M,3)
    H.append(det_mod([[t[i+j] for j in range(4)] for i in range(4)],3))
    V=np.mod(V@B,3)
    if np.array_equal(V,S) or len(H)>200000: break
T=len(H); print("state period mod 3:",T,"nonzero:",sum(h!=0 for h in H))
supp=[h!=0 for h in H]
def least(s): return next(d for d in range(1,T+1) if T%d==0 and s[d:]+s[:d]==s)
print("least period det, support:",least(H),least(supp))
