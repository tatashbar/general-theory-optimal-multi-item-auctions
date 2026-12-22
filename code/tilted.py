"""Strict two-good menus on the tilted grid. Standard library, exact arithmetic.
Bundles 0,1,2,3 = empty, X, Y, XY. Internally use units of h=1/b.
A price (q,s) represents q+s*epsilon for infinitesimal epsilon>0.
"""
from itertools import product
from functools import lru_cache
from fractions import Fraction as F

def value(t, bundle):
    return (t[0] if bundle & 1 else 0) + (t[1] if bundle & 2 else 0)

def grid(b):
    assert b >= 2
    return tuple(product(range(1,b+1), range(2,b+1)))

@lru_cache(maxsize=None)
def strict_prices(b, assigned):
    """Return limiting original and lifted prices, or None if not strict."""
    nodes = sorted(set(assigned) | {0})
    edges = [(s,0,0,0) for s in nodes if s != 0]
    for r,t in zip(grid(b),assigned,strict=True):
        for s in nodes:
            if t!=s:
                edges.append((s,t,value(r,t)-value(r,s),-1))
    dist = {0:(0,0)}
    for k in range(len(nodes)):
        nxt = dist.copy()
        for s,t,q,u in edges:
            if s not in dist: continue
            a,c = dist[s]
            w=(a+q,c+u)
            if t not in nxt or nxt[t]>w: nxt[t]=w
        if dist==nxt: break
        dist=nxt
    else:
        return None   # negative lexicographic cycle
    old = [dist.get(i,(3*b,0)) for i in range(4)]
    for r,t in zip(grid(b),assigned,strict=True):
        scores=[(value(r,i)-p,-s) for i,(p,s) in enumerate(old)]
        assert all(scores[t]>scores[i] for i in range(4) if i!=t)
    toll = int(old[1][1] >= old[2][1])
    return tuple(p for p,_ in old), tuple(p+toll*(i&1) for i,(p,s) in enumerate(old))

def solve(n,b):
    """Compute T_b and an attaining assignment for its weak-price limit.
    Enumeration grows as (n+1)^(2*(b*(b-1))^n), for tiny tests only.
    """
    types = grid(b)
    vs=list(product(types,repeat=n))
    index={v:j for j,v in enumerate(vs)}
    groups={(i,z): [index[z[:i]+(t,)+z[i:]] for t in types]
            for i in range(n) for z in product(types,repeat=n-1)}
    outcomes=[tuple(int(x==i)+2*int(y==i) for i in range(n))
              for x,y in product(range(n+1), repeat=2)]
    best=-1
    for rule in product(outcomes,repeat=len(vs)):
        total=0
        menus={}
        for (i,z),g in groups.items():
            chosen=tuple(rule[k][i] for k in g)
            prices=strict_prices(b,chosen)
            if prices is None: break
            total+=sum(prices[0][s] for s in chosen)
            menus[i,z]=(prices[1],chosen)
        else:
            if total>best: best, result=total,menus
    T=F(best,b*len(vs))
    mass=F(b-1,b)**n
    return T, (mass*T-F(9*n,2*b)*F(b-1,b)**(n-1), mass*T+2*(1-mass)), result

def representative(b,t):
    x,y=t
    assert 0<=x<=b and 0<=y<=b
    if x%1==0 or (x-y)%1==0: return None
    i=int(x)+1
    j=i-((x-y)//1)
    return (i,j) if 2<=j<=b else None

def evaluate(b,menus,profile):
    """Actual continuous reports use fractions or strings in [0,1]."""
    ts=tuple(tuple(b*F(s) for s in v) for v in profile)
    reps=tuple(representative(b,t) for t in ts)
    out=[]
    for i,(t,r) in enumerate(zip(ts,reps)):
        z=reps[:i]+reps[i+1:]
        if None in z:
            out.append((0,F(0)))
            continue
        price,assignment=menus[i,z]
        scores=[value(t,s)-price[s] for s in range(4)]
        choices=[s for s in range(4) if scores[s]==max(scores)]
        # Select a supported subset of the grid award on any tie.
        if r is not None:
            award=assignment[grid(b).index(r)]
            choices=[s for s in choices if (s|award)==award]
        assert choices
        s=choices[0]
        out.append((s,F(price[s],b)))
    for j in [1,2]: assert sum(bool(s&j) for s,p in out)<=1
    return tuple(out)

def audit(b,menus,profiles):
    for profile in profiles:
        out=evaluate(b,menus,profile)
        for i,(s,p) in enumerate(out):
            assert 0<=p<=value(profile[i],s)
            z=tuple(representative(b,tuple(b*a for a in t))
                    for k,t in enumerate(profile) if i!=k)
            if None in z: assert s==p==0
            else:
                price,_=menus[i,z]
                u=value(profile[i],s)-p
                assert all(u>=value(profile[i],k)-F(price[k],b) for k in range(4))

if __name__=='__main__':
    assert __debug__
    sample=list(product((F(i,6) for i in range(7)),repeat=2))
    for n,b in ((1,2),(2,2),(1,3)):
        v,I,M=solve(n,b)
        audit(b,M,product(sample,repeat=n))
        print('Tilted grid',n,b,'T =',v,'upper =',I[1])
    # Exact stress test of singleton switching in every strict three-level menu.
    checked=premium=0
    b=3
    for a in product(range(4),repeat=len(grid(b))):
        p=strict_prices(b,a)
        if p is None: continue
        checked+=1
        premium+=p[0][3]>p[0][1]+p[0][2] and 1 in a and 2 in a
        audit(b,{(0,()):(p[1],a)},product(sample,repeat=1))
    print('Strict menu assignments checked',checked,'including premiums',premium)
    assert premium
