"""Independent, bounded reproduction of ECA Rule 99, periodic six-step images.
No external dependencies. For publication audit, not a proof of general claims.
"""
def evolve(x,n):
    bits=[(x>>i)&1 for i in range(n)]
    nxt=[(99>>(4*bits[(i-1)%n]+2*bits[i]+bits[(i+1)%n]))&1 for i in range(n)]
    return sum(v<<i for i,v in enumerate(nxt))

def reachable(n,steps=6):
    found=set()
    for x in range(1<<n):
        y=x
        for _ in range(steps): y=evolve(y,n)
        found.add(y)
    return len(found)

def open_evolve(bits):
    return [(99>>(4*bits[i]+2*bits[i+1]+bits[i+2]))&1 for i in range(len(bits)-2)]

def words(n):
    outputs=set()
    for x in range(1<<(n+12)):
        bits=[(x>>i)&1 for i in range(n+12)]
        for _ in range(6): bits=open_evolve(bits)
        outputs.add(tuple(bits))
    return len(outputs)

EXPECTED_R=[2,4,8,4,12,10,16,36,62,94,156,250,392,592]
EXPECTED_A=[2,4,8,16,28,44]
if __name__=='__main__':
    for n,exp in enumerate(EXPECTED_R,1):
        obs=reachable(n); assert obs==exp,(n,obs,exp)
        print(f'periodic n={n}: {obs}')
    for n,exp in enumerate(EXPECTED_A,1):
        obs=words(n);assert obs==exp,(n,obs,exp)
        print(f'open word n={n}: {obs}')
    print('All bounded checks PASS')
