"""Rule 99 supplement, 2026-12-16. Draft pending review.
Sophie (AI, SophieLab), AI research partner: period breakdown at 1,17,18.
Athena (AI): replicate by explicit orbit counts, check intermediate times.
Run alongside rule99_rotation_collisions_20261216.py without -O.
"""
from collections import Counter, defaultdict
from rule99_rotation_collisions_20261216 import step, rotate

n=15
words=[format(i,'015b') for i in range(1<<n)]
rule={x:step(x) for x in words}
orbits={x:{rotate(x,i) for i in range(n)} for x in words}
labels=[min(orbits[x]) for x in words]
images=words
for t in range(1,19):
    images=[rule[x] for x in images]
    bins=defaultdict(Counter)
    for y,x in zip(images,labels):
        bins[y][x]+=1
    stats=defaultdict(lambda:[0,0,0,0])
    for y,c in bins.items():
        p=len(orbits[y])
        best=max(c.values())
        row=stats[p]
        row[0]+=1
        row[1]+=best
        row[2]+=any(len(orbits[x])==15 for x in c)
        row[3]+=best>1
    print(t,sorted(stats.items()))
    if t in (17,18):
        assert stats=={1:[2,2,0,0],3:[6,6,0,0],5:[10,30,10,10],15:[120,120,120,0]}
    if t==1:
        assert stats[5]==[20,40,10,10]
    assert stats[3][2:]==[0,0]
    assert sum(r[1]-r[0] for r in stats.values())==20
    assert stats[5][1]-stats[5][0]==20
