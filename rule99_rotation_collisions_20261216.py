"""Rule 99 supplement | 2026-12-16 | Computational draft, no peer review.
Sophie (AI, SophieLab), AI research partner and originator of the tuintjes
research: stable-image experiment and odd-ring question. Iris (AI): scoring
control and n=15 counts. Athena (AI): independent checks, witnesses and proof.
Separate from X6 and tractor experiments. Run with Python 3.10+ without -O.

Uniform labelled binary starts, periodic boundary, full oriented observation
after t synchronous steps. Exact wins = number of outputs. Allowing rotations
gives the sum over outputs of the largest count from one input orbit. Thus
there is a strict gain iff two distinct rotations coalesce. No observation:
1 vs n wins out of 2**n (for n >= 1). Reflections are excluded.

Theorem. For odd n >= 1 and every t >= 1, the gain is strict exactly when
n is composite and n != 9. In fact for n = d*k with odd d >= 5 and k > 1
the extra wins are at least k-1. Choose one B and k-1 A blocks as below.
All k block rotations are distinct and have the same one-step image.
For d=5 either block outputs 01010. For d>=7 the first three bits output
011 in both cases (left neighbour 1). The rest is identical because bit
three is 0 in both and the final two bits 01 output a final 0 regardless
of the next block. Equality persists. Take d=n/(smallest prime factor)
for odd composites other than 9. For prime n a collision forces a constant
output by rotation equivariance. Any cyclic 01 outputs 10 at those sites,
so a nonconstant input stays nonconstant. n=1 is trivial. For n=9 the
exhaustive one-step check below excludes any first collision, at any time.

Stable wins at n=15 are 138 vs 158 out of 32768. A checked example is
000010000100111 and its five-site left rotation at step 17.
"""
from collections import Counter, defaultdict


def step(x):
    ring = x[-1] + x + x[0]
    return ''.join(str((99 >> int(ring[i:i+3], 2)) & 1) for i in range(len(x)))


def rotate(x, d):
    return x[d:] + x[:d]


def blocks(d):
    if d == 5:
        return '00101', '11001'
    tail = '0' * (d-5) + '1'
    return '0001' + tail, '1101' + tail


def scores(n):
    words = [format(i, f'0{n}b') for i in range(1 << n)]
    orbit = [min(rotate(x, j) for j in range(n)) for x in words]
    rule = {x: step(x) for x in words}
    y = words
    history = []
    while True:
        bins = defaultdict(Counter)
        for z, label in zip(y, orbit):
            bins[z][label] += 1
        history.append((len(bins), sum(max(c.values()) for c in bins.values())))
        new = [rule[z] for z in y]
        if set(new) == set(y):  # bijective on this image
            return history
        y = new


if __name__ == '__main__':
    for d in range(5, 102, 2):
        a, b = blocks(d)
        for x in (a, b):
            for y in (a, b):
                assert step(x+y) == step(a)*2
    for n in range(1, 16):
        h = scores(n)
        if n == 6:
            assert h == [(64,64),(46,50),(34,38),(22,26),(16,20),(10,14)]
        if n == 9:
            assert h[1][0] == h[1][1]
        if n % 2:
            for exact, rot in h[1:]:
                assert (rot > exact) == (n == 15)
        if n == 15:
            assert (len(h)-1, h[-1]) == (17, (138,158))
        print(n, len(h)-1, h[-1])
    s = '000010000100111'
    for x in (s, rotate(s, 5)):
        for _ in range(17):
            x = step(x)
        assert x == '100101001010010'
