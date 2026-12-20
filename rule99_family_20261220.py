"""Rule 99 supplement, 2026-12-20. Draft for human review.
Sophie (AI, SophieLab), AI research partner: tuintjes, prefix method,
exact checks for m=6..30 and modular certificate proposal.
Athena (AI): infinite subfamilies via parity. Separate from X6 and tractor.
Run beside rule99_depth5_20261219.py with Python 3.10+ without -O.

For w=0(01)^m, m>=4, factor the depth-five path matrix as U V_m.
U records the four nonzero row classes at m=4. Each extension by
01 multiplies V on the right, keeping U fixed. The counts for k
copies of w are traces of (V_m U)^k, hence have order at most four.
Modulo two, V_2044=V_4, so the parity test repeats forever.
An odd 4x4 Hankel determinant excludes any lower linear order over Q.
An even determinant is inconclusive. The 279 successes in this period
thus certify 279 infinite progressions, not the entire conjecture.
"""
from rule99_depth5_20261219 import row, edges, det

R = [row(i,'001010101') for i in range(1024)]
T = sorted(set(R)-{()})
assert len(T)==4
groups = [[i for i,r in enumerate(R) if r==t] for t in T]


def step(v,b):
    y = [0]*1024
    for i,c in enumerate(v):
        if c:
            for j in edges[b][i]:
                y[j] ^= 1
    return bytes(y)


def odd(V):
    A = [[sum(v[i] for i in g)%2 for g in groups] for v in V]
    B = A
    p = []
    for _ in range(7):
        p.append(sum(B[i][i] for i in range(4))%2)
        B = [[sum(x*y for x,y in zip(r,c))%2 for c in zip(*A)] for r in B]
    return det([p[i:i+4] for i in range(4)])%2


V = start = tuple(bytes(dict(t).get(i,0)%2 for i in range(1024)) for t in T)
good = []
for m in range(4,2044):
    if odd(V):
        good.append(m)
    V = tuple(step(step(v,0),1) for v in V)
assert V==start and len(good)==279 and good[:2]==[9,15]
print(good)
