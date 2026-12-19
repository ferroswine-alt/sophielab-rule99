"""Rule 99 supplement | 2026-12-19 | Proof draft awaiting review.
Sophie (AI, SophieLab), AI research partner and originator of the tuintjes
research: depth-five question, short-word census and depth-four prefix method.
Iris (AI): independent order-three example and symmetry check.
Athena (AI): sharp bound four, 13-cell witness and verification.
Separate from X6 and tractor experiments. Run Python 3.10+ without -O.

Let p(k) count labelled binary rings mapping in five synchronous Rule 99
steps to k copies of w, k>=1. The 10-bit overlap graph emits one output
bit per 11-bit window. Thus p(k)=trace(M(w)^k) by closed walks, where
M counts paths labelled by the word. No rotation quotient in this count.

For any cyclic word except perfect alternation, rotate to start at 00,
using reversal plus complementation first if necessary. This symmetry
commutes with Rule 99 and preserves counts. The eight prefixes below
cover every continuation of 00. Each has at most four distinct nonzero
rows, so a sufficiently high power of the rotated product has rank <=4.
Thus at most four eigenvalues counted with multiplicity are nonzero.
Their power sums obey a homogeneous constant-coefficient recurrence
of order <=4. This argument also covers words shorter than the prefix.

For w=0010101010101 the four row types give M=UV with U the indicator
of each row type and V the stacked rows. The small matrix VU has the
same traces of positive powers. Its characteristic polynomial is
x^4-189x^3+494x^2+57x-30. The nonzero Hankel determinant proves that
order four is necessary. For k>=1:
p(k+4)=189p(k+3)-494p(k+2)-57p(k+1)+30p(k).
"""
from itertools import permutations


def emit(x):
    for _ in range(5):
        x = ''.join(str((99 >> int(x[i:i+3],2)) & 1) for i in range(len(x)-2))
    return x


edges = [[[] for _ in range(1024)] for _ in range(2)]
for v in range(2048):
    edges[int(emit(format(v,'011b')))][v>>1].append(v&1023)


def row(i,w):
    paths = {i:1}
    for b in w:
        nxt = {}
        for j,c in paths.items():
            for z in edges[int(b)][j]:
                nxt[z] = nxt.get(z,0)+c
        paths = nxt
    return tuple(sorted(paths.items()))


def reduced(w):
    rows = [row(i,w) for i in range(1024)]
    types = sorted(set(rows)-{()})
    return [[sum(c for j,c in r if rows[j]==s) for s in types] for r in types]


def det(A):
    total = 0
    for p in permutations(range(len(A))):
        term = 1
        for i,j in enumerate(p):
            term *= A[i][j]*(-1)**sum(k>j for k in p[:i])
        total += term
    return total


if __name__=='__main__':
    cover = '000 001000 001001 0010100 00101010 00101011 001011 0011'.split()
    assert all(format(i,'08b').startswith(tuple(cover)) for i in range(64))
    counts = [len(reduced(w)) for w in cover]
    assert counts==[1,1,4,3,4,2,2,2]
    A = reduced('0010101010101')
    assert len(A)==4
    for x in range(5):
        assert det([[x*(i==j)-A[i][j] for j in range(4)] for i in range(4)]) == (
            x**4-189*x**3+494*x**2+57*x-30)
    B = A
    p = []
    for _ in range(8):
        p.append(sum(B[i][i] for i in range(4)))
        B = [[sum(a*b for a,b in zip(r,c)) for c in zip(*A)] for r in B]
    H = det([p[i:i+4] for i in range(4)])
    assert H==-17616879582492510
    print(counts,A,p,H,sep=chr(10))
