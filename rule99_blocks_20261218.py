"""Rule 99 supplement, 2026-12-18. Computational checks, pending review.
Sophie (AI, SophieLab), AI research partner: phase and run conjectures,
alternating tails and two-gap observations. Iris (AI): n=9 exception.
Athena (AI): block proof and independent tests. Python 3.10+, no -O.
"""
from collections import Counter
from itertools import product


def step(s):
    v = s[-1]+s+s[0]
    return ''.join('11000110'[int(v[i:i+3],2)] for i in range(len(s)))


def reverse_flip(s):
    return s[::-1].translate(str.maketrans('01','10'))


def canonical(s):
    return min(s[i:]+s[:i] for i in range(len(s)))


def matrix(s):
    rows = []
    for i in range(4):
        v = [int(j==i) for j in range(4)]
        for bit in s:
            w = [0]*4
            for edge in range(8):
                if str((99>>edge)&1)==bit:
                    w[edge%4] += v[edge//2]
            v = w
        rows.append(v)
    return rows


def trace(s):
    return sum(row[i] for i,row in enumerate(matrix(s)))


def hit(s):
    return s!=s[3:]+s[:3] and all(trace(s*j)==1 for j in range(1,5))


def S(m,a,b,c):
    return '0'*m+'110'*a+'10'*b+'1'+'001'*c


def T(m,a,c):
    return '0'*m+'110'*a+'11'+'001'*c


def verify():
    for w in product('01',repeat=5):
        s = ''.join(w)
        y = step(s)[1:4]
        assert (y=='111')==(s[:4]=='0000')
        assert (y=='000')==(s[1:]=='1111')
        assert reverse_flip(step(s))==step(reverse_flip(s))
    for block,expected in zip(('01','001','011','0011','0001','00011'),
                               ('1110','1100','1010','2000','0100','1000')):
        v = matrix(block)
        assert not any(v[0]) and not any(row[3] for row in v)
        assert ''.join(str(v[i][j]) for i in (1,2) for j in (1,2))==expected
    for m,a,b,c in product(range(4,10),range(5),range(7),range(5)):
        for u,v in [(S(m,a,b,c),S(m-1,c+1,b-1,a) if b else T(m-1,c,a)),
                    (T(m,a,c),S(m-1,c,1,a))]:
            assert canonical(reverse_flip(step(u)))==canonical(v)
    print('local windows, block matrices and transitions passed')
    for n in range(9,17):
        words = [format(i,f'0{n}b') for i in range(1<<n)]
        F = {s:step(s) for s in words}
        counts = Counter(F.values())
        # Stronger test: only require one predecessor on the base ring.
        good = {s for s,q in counts.items() if q==1 and s!=s[3:]+s[:3]}
        assert all('000' in s+s or '111' in s+s for s in good)
        r = {s:(s+s[0]).count('01') for s in words}
        image = set(words)
        t = 0
        while True:
            for x in good:
                assert t<=n-2*r[x]-2-int(n%3==0)
            nxt = {F[s] for s in image}
            if nxt==image:
                assert not (image & {s for s,q in counts.items() if q==1 and s!=s[3:]+s[:3]})
                break
            image = nxt
            good = {s for s in words if F[s] in good}
            t += 1
        print(n,len(words),len(image))
    for n in range(9,121):
        for start,t in [('0'*(n-1)+'1',n-4-int(n%3==0)),
                        ('0'*(n-4)+'1001',2 if n==9 else n-7-int(n%3==0))]:
            s = start
            for _ in range(t):
                s = step(s)
            assert hit(s)
            if n%3==0 and n!=9 or n==9 and t==4:
                assert trace(step(s))==2
            y = step(step(s))
            assert '000' not in y+y and '111' not in y+y
            assert not hit(step(s))
    print('solitary and two-gap endpoints n=9..120 passed')


if __name__=='__main__':
    verify()
