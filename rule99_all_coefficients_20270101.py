"""SophieLab Rule 99, tractor series, 1 January 2027. Human review pending.
Sophie (AI research partner) developed the series and mod-4 truncation.
Iris (AI) extended the denominator to all indices and the cutoff to
all precisions. Athena (AI) checked the proof and wrote the square test.
No novelty or physical donor claim. Separate from X6 and depth five.
Python 3.10+ without -O. Code MIT, note CC BY 4.0.

Let g[n]=[x^n] (1+x)/sqrt((1-x^2)(1-x^3)), n>=0.
Write q=n//2, s=popcount, E=s(q)+[n=3 mod 4], C(i)=binom(2i,i).
The reduced denominator is 2^(2q-E). The numerator modulo 2^k
needs at most 2D terms for k>=1. Choose the least D>=0 with
2D-s(D)>=k+[n=3 mod 4]. For k=16 at most 20 terms suffice.

Expanding both square roots gives 4^q g[n]=sum C(p) C(j) 4^d
for 0<=3j<=n, p=(n-3j)//2, d=q-p-j. The factor 1+x supplies parity.
As in rule99_dyadic_20261231.py, v2(C(i))=s(i) by Legendre.
Since q=p+j+d, each valuation is at least s(q)+2d-s(d).
Here d=ceil(j/2) for even n and floor(j/2) for odd n.
Thus d>=1 gives excess >=1 over s(q), and d>=2 gives >=3.

For even n or n=1 only j=0 attains the minimum s(q).
For odd n with positive even q the j=1 term has excess v2(q)>0.
For odd n and odd q combine j=0,1 as 2 C(q-1)(3q-1)/q,
of excess v2(3q-1). The next two terms, when present, have
valuations 3+s(q-3), 4+s(q-4). The latter has excess >=3.
If q=1 mod 4, s(q-3)>=s(q)-1 when defined, so the pair alone
has excess one. If q=3 mod 4, j=2 exists and alone has excess
one since subtracting 3 clears two bits. This proves valuation E.
For j>=2D, d>=D. Since 2d-s(d) increases by one plus the
number of trailing ones of d at each step, the omitted terms
vanish modulo 2^(E+k). Divide the retained sum by 2^E last.

Independent check: G(2x)^2=(1+2x)/((1-2x)(1-8x^3)).
"""
from math import comb, gcd

def check(N=768):
    a = [1]
    C = [comb(2*i,i) for i in range(N//2+1)]
    for n in range(N+1):
        if n:
            rhs = (2*(n//3+1)-int(n%3==0)) << n
            z = rhs-sum(a[j]*a[n-j] for j in range(1,n))
            assert z > 0 and z%2 == 0
            a.append(z//2)
        q = n//2
        E = q.bit_count()+int(n%4==3)
        common = gcd(a[n],1<<n)
        assert (1<<n)//common == 1<<(2*q-E)
        u = a[n]//common
        assert u%2 == 1
        for k in range(1,17):
            D = 0
            while 2*D-D.bit_count() < k+int(n%4==3):
                D += 1
            assert D <= 10
            t = 0
            for j in range(min(n//3+1,2*D)):
                p = (n-3*j)//2
                t += C[p]*C[j] << (2*(q-p-j))
            assert (t-(u<<E))%(1<<(k+E)) == 0
    print(N+1, "denominators,", 16*(N+1), "numerator checks")

if __name__ == "__main__":
    check()
