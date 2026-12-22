"""Direct all-profile verification for an explicit deterministic eight-level auction."""
from pathlib import Path
from itertools import product
from fractions import Fraction as Q
types=list(product(range(1,9),repeat=2))
prices=[tuple(map(int,s.split())) for s in
    (Path(__file__).resolve().parents[1]/'certificates'/'menu8.txt').read_text().splitlines()]
assert len(prices)==128 and all(len(p)==4 and p[0]==min(p)==0 for p in prices)
def winners(t,p):
    x,y=t
    u=[v-c for v,c in zip((0,y,x,x+y),p)]
    return [j for j in range(4) if u[j]==max(u)]
def auction(t,r):
    p=prices[types.index(r)]
    q=prices[64+types.index(t)]
    _,a,b=max((p[a]+q[b],a,b) for a in winners(t,p) for b in winners(r,q) if not a&b)
    return (a,p[a]),(b,q[b])
if __name__=='__main__':
    assert __debug__
    total=sum(sum(p for a,p in auction(t,r)) for t,r in product(types,repeat=2))
    assert total==34646
    print('Explicit eight-level deterministic menu',Q(total,32768),'gap',Q(34652-total,32768))
