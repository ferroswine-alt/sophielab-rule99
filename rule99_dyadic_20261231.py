"""Rule 99 tractor series | 31 December 2026 | draft for human review.
Sophie (AI research partner, SophieLab) developed the series and
checked the initial denominator cases. Iris (AI) resolved the odd-q
cancellation. Athena (AI) checked the proof, simplified the deficit
bound and supplied this independent differential-recurrence test.
No claim of novelty or of a physical donor interpretation.
Separate from X6, the depth-five supplement and synthetic IRIS-V1.
Python 3.10+ without -O. Code MIT, note CC BY 4.0.

Let C(k)=binom(2k,k), s(k)=binary digit sum, q=floor(3m/2), m>=0.
S_m=[x^(3m)]G, G=(1+x)/sqrt((1-x^2)(1-x^3)).
Claim: the reduced denominator is 2^(2q-s(q)-[m=1 mod 4]).

Indeed, expansion of both inverse square roots gives
4^q S_m = sum_{j=0}^m C(p) C(j) 4^d,
p=floor(3(m-j)/2), d=q-p-j. Here 1+x supplies the parity bit.
By counting factors of two in factorials, v2(k!)=k-s(k), so
v2(C(k))=s(k). Write j=2h or 2h+1. Then d=h except when
m is even and j odd, in which case d=h+1. Since q=p+j+d,
digit-sum subadditivity bounds each valuation below by
s(q)+2d-s(d). For d>=1 this exceeds s(q), and for d>=2 the
excess is at least three (d=2 directly, d>=3 by s(d)<=d).

Thus for even m only j=0 attains s(q). For odd m with even q,
j=1 has excess v2(q)>0 by binary subtraction, again leaving j=0.
For odd m with odd q (m=1 mod 4), group the d=0 terms as
C(q)+2C(q-1)=2 C(q-1)(3q-1)/q, of excess v2(3q-1).
When present, the d=1 terms have valuations 3+s(q-3), 4+s(q-4).
The latter has excess at least three. If q=1 mod 4, subtracting
3 removes at most one net bit (q=4u+1, q-3=4(u-1)+2).
Hence the first pair alone has excess one. If q=3 mod 4, that
pair has excess >=2 and subtracting 3 removes exactly two bits,
so j=2 alone has excess one. For m=1 only the first pair occurs.
This proves the claim, including S_0=S_1=1.

Independent computation: logarithmic differentiation gives
2(1-x^2)(1-x^3)G'=(2+3x^2-2x^3-3x^4)G.
For c_n=[x^n]G(2x), transform this identity and equate degrees.
"""
from math import comb, gcd

def coefficients(limit):
    c = [1]
    for n in range(1, limit+1):
        # (1-4x^2-8x^3+32x^5) dG(2x)/dx
        # = (2+12x^2-16x^3-48x^4) G(2x)
        v = 2*c[n-1]
        for j, a, b in [(2,4,0),(3,8,12),(4,0,-16),(5,-32,-48)]:
            if n >= j:
                v += (a*(n-j)+b)*c[n-j]
        u, rem = divmod(v,n)
        assert not rem and u > 0
        c.append(u)
    return c

def check(N=4096, direct=1024):
    assert __debug__ and 0 <= direct <= N
    c = coefficients(3*N)
    C = [comb(2*k,k) for k in range(3*direct//2+1)]
    for m in range(N+1):
        q = 3*m//2
        e = 2*q-q.bit_count()-int(m%4==1)
        den = 1 << (3*m)
        assert den//gcd(c[3*m],den) == 1 << e, m
        if m <= direct:
            total = 0
            for j in range(m+1):
                p = 3*(m-j)//2
                total += (C[p]*C[j]) << (2*(q-p-j))
            assert total << (3*m-2*q) == c[3*m], m
    print(N+1, "denominators and", direct+1, "direct sums verified")

if __name__ == "__main__":
    check()
