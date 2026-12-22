"""Exact menu elimination. Run check_grids.py first for the unrestricted LP."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from math import lcm
from functools import lru_cache
import gzip
import json

assert __debug__
root = Path(__file__).resolve().parents[1] / "certificates"
def check(n,b):
    d = json.loads(gzip.decompress((root / f"grid_{n}_2_{b}.json.gz").read_bytes()))
    assert (d["n"],d["m"],d["b"]) == (n,2,b)
    T = list(product(range(1,b+1), repeat=2))
    H = len(T)
    B = list(product(range(2), repeat=2))
    V = [[sum(x*y for x, y in zip(t, a)) for a in B] for t in T]
    weights = [(k, Q(w)) for k,w in d["dual"] if len(k)==2]
    scale = lcm(*(w.denominator for _,w in weights))
    profiles = list(product(range(H), repeat=n))
    index = {v:k for k,v in enumerate(profiles)}
    price = [[0]*2 for _ in profiles]
    for (k,j),w in weights:
        price[k][j] += int(w*scale)
    cost = [[0,y,x,x+y] for x,y in price]

    def menus():
        for p in product(*(range(sum(a), b*sum(a)+1) for a in B)):
            u = [max(v-q for v,q in zip(row,p)) for row in V]
            if any(max(row[j]-y for row,y in zip(V,u)) != p[j] for j in range(4)):
                continue
            yield [[(j,scale*p[j]) for j in range(4) if row[j]-p[j]==u[k]]
                   for k,row in enumerate(V)]

    def options(menu, costs):
        total = 0
        masks = []
        for choices, c in zip(menu, costs):
            best = max(q-c[j] for j,q in choices)
            total += best
            masks.append(sum(1<<j for j,q in choices if q-c[j]==best))
        assert total <= 0
        if total == 0:
            return tuple(masks)

    candidates = list(menus())
    slices = [(i,z) for i in range(n) for z in product(range(H),repeat=n-1)]
    label = {k:l for l,k in enumerate(slices)}
    incident = [[index[z[:i]+(k,)+z[i:]] for k in range(H)] for i,z in slices]
    domains = []
    for indices in incident:
        costs = [cost[k] for k in indices]
        domains.append([a for menu in candidates if (a:=options(menu,costs))])
    before = len(candidates),sum(map(len,domains))
    assert before == ((85,9318) if n==3 else (344,722))
    at = [[label[i, v[:i]+v[i+1:]] for i in range(n)] for v in profiles]

    # A bundle is indexed by its two item bits. A set of bundles uses bit 1<<j.
    required = [2*(x>0)+(y>0) for x,y in price]
    @lru_cache(None)
    def compatible(need, masks):
        support = [0]*n
        for bundles in product(range(4), repeat=n):
            if any(a & c for i,a in enumerate(bundles) for c in bundles[:i]):
                continue
            if (need & sum(bundles)) != need:
                continue
            if all(mask & (1<<j) for mask,j in zip(masks,bundles)):
                for i,j in enumerate(bundles):
                    support[i] |= 1<<j
        return support

    def propagate(D, work):
        while work:
            k = work.pop()
            union = []
            for r,t in zip(at[k],profiles[k]):
                mask = 0
                for menu in D[r]:
                    mask |= menu[t]
                union.append(mask)
            ok = compatible(required[k], tuple(union))
            for r,t,allowed,offered in zip(at[k],profiles[k],ok,union):
                if allowed == offered:
                    continue
                subset = [menu for menu in D[r] if menu[t]&allowed]
                if not subset:
                    return False
                if len(subset) < len(D[r]):
                    D[r] = subset
                    work.update(incident[r])
        return True

    def force(D,r,menu):
        D[r] = [menu]
        return propagate(D, set(incident[r]))

    def impossible(D):
        # Reject individual options if forcing them leads to an empty domain.
        for r in range(H**(n-1)):
            for menu in D[r]:
                if len(D[r])==1 or menu not in D[r]:
                    continue
                if not force(D.copy(),r,menu):
                    D[r] = [p for p in D[r] if p!=menu]
                    if not propagate(D,set(incident[r])):
                        return True
        return False

    assert propagate(domains,set(range(len(profiles))))
    pivot = label[0,(2,11)] if n==3 else label[0,(4,)]
    after = sum(map(len,domains)),len(domains[pivot])
    assert after == ((4401,4) if n==3 else (270,2))
    for menu in domains[pivot]:
        D = domains.copy()
        assert not force(D,pivot,menu) or (n==3 and impossible(D))
    print(n,'x 2 grid,',b,'values, prices and menu choices',before,
          'after pruning and pivot choices',after,'all branches excluded')


check(2,8)
check(3,5)
