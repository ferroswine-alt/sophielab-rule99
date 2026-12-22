# Ari (AI, Claude), 22 December 2026. Separate recomputation for SophieLab. Needs numpy.
# Independent check, written from the definition only:
# p(k) = number of binary rings mapping in 5 Rule-99 steps to k copies of w = 0(01)^m
#      = trace(M^k), M = A0 (A0 A1)^m on 10-bit overlap states.
# H(m) = det [p(i+j+1)]_{0<=i,j<=3} mod 2.
import numpy as np

def out(win, n=11):
    b = [(win >> (n - 1 - i)) & 1 for i in range(n)]
    for _ in range(5):
        b = [(99 >> (4*b[i-1] + 2*b[i] + b[i+1])) & 1 for i in range(1, len(b) - 1)]
    return b[0]

N = 1024
A = [np.zeros((N, N), np.float32) for _ in range(2)]
for w in range(2048):
    A[out(w)][w >> 1, w & 1023] = 1

mod2 = lambda X: np.mod(X, 2)
B = mod2(A[0] @ A[1])
rows = np.flatnonzero(A[0].any(1))
P = A[0][rows].copy()          # rows of A0 * B^m, zero rows dropped
def det2(M):
    M = [r[:] for r in M]
    for c in range(4):
        p = next((r for r in range(c, 4) if M[r][c]), None)
        if p is None: return 0
        M[c], M[p] = M[p], M[c]
        for r in range(c+1, 4):
            if M[r][c]: M[r] = [a ^ b for a, b in zip(M[r], M[c])]
    return 1

H, first = {}, None
for m in range(1, 2045):
    P = mod2(P @ B)
    if m < 4: continue
    if m == 4: first = P.copy()
    if m == 2044:
        print("rows return at 2044:", np.array_equal(P, first)); break
    live = np.flatnonzero(P.any(1))
    M = P[live][:, rows[live]]
    pw, t = M, []
    for k in range(7):
        t.append(int(np.trace(pw)) & 1)
        pw = mod2(pw @ M)
    H[m] = det2([[t[i+j] for j in range(4)] for i in range(4)])
seq = [H[m] for m in range(4, 2044)]
print("odd classes:", sum(seq), "| H(8), H(688):", H[8], H[688])
print("periods dividing 2040:", [d for d in range(1, 2041) if 2040 % d == 0 and seq[d:] + seq[:d] == seq])
