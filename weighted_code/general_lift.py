"""Continuous truthful lifting and finite weighted revenue certificates.

The polytope integration functions are adapted from Tohid Atashbar's
code/lift.py, version 1.2. See LICENSE.
"""
from functools import lru_cache
from itertools import combinations, product
from math import factorial
from general_scores import F, dot, rational, sub, vec


def diff(a,b):return tuple(x-y for x,y in zip(a,b))
def mean(ps):return tuple(sum(v)/F(len(ps)) for v in zip(*ps))
def reduce_matrix(a,k):
    a=[list(map(F,row)) for row in a]
    r=0;det=F(1)
    for j in range(k):
        i=next((i for i in range(r,len(a)) if a[i][j]),None)
        if i is None:continue
        if r!=i:
            a[r],a[i]=a[i],a[r];det=-det
        p=a[r][j];det*=p
        a[r]=[v/p for v in a[r]]
        for i in range(len(a)):
            if i!=r and a[i][j]:a[i]=[u-a[i][j]*v for u,v in zip(a[i],a[r])]
        r+=1
    return a,r,det if r==k else F(0)
def pieces(cons,m,vertices=False):
    # Inequalities a.x <= b
    V=set()
    for I in combinations(cons,m):
        a,r,_=reduce_matrix([x+(b,) for x,b in I],m)
        if r==m:
            v=tuple(row[-1] for row in a)
            if all(dot(x,v)<=b for x,b in cons):V.add(v)
    @lru_cache(None)
    def dim(W):
        if not W:return -1
        c=next(iter(W))
        return reduce_matrix([diff(v,c) for v in W],m)[1]
    def triang(W,k):
        if len(W)==k+1:
            yield tuple(sorted(W));return
        c=mean(W)
        faces={frozenset(v for v in W if dot(v,x)==b) for x,b in cons}
        for face in faces:
            if dim(face)==k-1:
                for T in triang(face,k-1):yield (c,)+T
    W=frozenset(V)
    if dim(W)<m:return
    for T in triang(W,m):
        vol=abs(reduce_matrix([diff(v,T[0]) for v in T[1:]],m)[2])/factorial(m)
        yield vol,T if vertices else mean(T)
def integrate(rows,low,L):
    m=len(low);C=[]
    for j in range(m):
        e=tuple(F(i==j) for i in range(m))
        C.extend([(e,low[j]+L),(tuple(-x for x in e),-low[j])])
    mass=val=F(0);x=[F(0)]*m
    for a,p in rows:
        con=C+[(diff(b,a),q-p) for b,q in rows if (b,q)!=(a,p)]
        for w,t in pieces(con,m):
            mass+=w;val+=w*(dot(a,t)-p)
            for j in range(m):x[j]+=w*a[j]
    assert mass==L**m
    return [v/mass for v in x],val/mass


def constants(grid, L):
    L = rational(L)
    assert 0 < L < 1
    e = grid.m*grid.wmax/(grid.wmin*grid.b*L)
    return e, 1+grid.refden*e


def evaluate(result, profile, L):
    """Expected allocations and payments at exact physical reports."""
    G = result['grid']
    v = tuple(map(vec, profile))
    assert len(v) == G.n and all(len(t) == G.m for t in v)
    ys = [tuple((x-a)/w for x, a, w in zip(t, G.lo[i], G.width[i]))
          for i, t in enumerate(v)]
    assert all(0 <= y <= 1 for t in ys for y in t)
    L = rational(L)
    a = 1-L
    _, c = constants(G, L)
    zero = (F(0),)*G.m
    out = []
    for i in range(G.n):
        X = list(zero)
        U = F(0)
        for w in product(range(G.N), repeat=G.n-1):
            prob = F(1)
            for k, t in zip(w, ys[:i]+ys[i+1:]):
                for hi, y in zip(G.labels[k], t):
                    prob *= max(0, min(hi, a*y+L)-max(hi-F(1, G.b), a*y))/L
            if not prob:
                continue
            rows = {(zero, F(0))}
            for r in range(G.N):
                key = (w[:i]+(r,)+w[i:], i)
                row = tuple(x*d for x, d in zip(result['Y'][key], G.width[i]))
                intercept = dot(G.labels[r], row)-result['U'][key]
                assert intercept >= 0
                rows.add((row, intercept))
            grad, val = integrate(rows, tuple(a*y for y in ys[i]), L)
            base = integrate(rows, zero, L)[1]
            U += prob*(val-base)/(a*c)
            for j in range(G.m):
                X[j] += prob*grad[j]/(G.width[i][j]*c)
        p = dot(v[i], X)-U
        assert 0 <= U <= dot(sub(v[i], G.lo[i]), X)
        assert min(X) >= 0 and (not G.matching or sum(X) <= 1)
        out.append((tuple(X), p))
    assert all(sum(x[j] for x, _ in out) <= 1 for j in range(G.m))
    return tuple(out)


def histogram_check(grid, J):
    """Grid probabilities must refine equal-width J^d histogram boxes uniformly."""
    if not isinstance(J, int) or J <= 0 or grid.b % J:
        raise ValueError("The histogram size J must divide the grid size.")
    by_box = {}
    for v, p in grid.pi.items():
        key = tuple(ceil_index(t, J) for s in v for t in grid.labels[s])
        if by_box.setdefault(key, p) != p:
            raise ValueError("The assigned grid masses are not a J-histogram.")


def ceil_index(t, J):
    return -(-t*J//1)-1


def certificate(result, J, L, tv):
    """Uncentered revenue interval for a law within tv of the grid histogram.

    tv is a required input bound for the law, not inferred from finite masses.
    The returned 'raw_lower' applies to evaluate() itself. The interval also
    uses the always feasible empty auction and the physical value bound.
    """
    G = result['grid']
    if any(any(x) for x in G.center.values()):
        raise ValueError("This certificate uses the zero center.")
    histogram_check(G, J)
    tv, L = rational(tv), rational(L)
    assert 0 <= tv <= 1
    e, c = constants(G, L)
    m, d, K, W = G.m, G.n*G.m, G.K, G.wmax
    T = min(F(1), d*J*L)
    loss = (2*m*K+m)*T+m*((2*K+W)*L+W/G.b)+(d*(K+1)+m*K*G.refden)*e
    raw_lower = result['D']-result['g']-loss-2*m*K*tv
    lower = max(F(0), raw_lower)
    upper = min(m*K, result['D']+G.tau*m/2+2*m*K*tv)
    assert lower <= upper
    return dict(lower=lower, upper=upper, raw_lower=raw_lower, loss=loss, T=T, e=e, c=c)


def linear_tv(slopes, J):
    """Product of normalized densities 1+c(2y-1) versus its J-histogram."""
    assert isinstance(J, int) and J >= 1
    coeff = [abs(rational(c)) for row in slopes for c in row]
    assert all(c < 1 for c in coeff)
    # Half the integral of |2c(y-midpoint)|, summed over J intervals.
    return min(F(1), sum(coeff, F(0))/(4*J))


def realize(profile, outcome, matching):
    """Explicit finite lottery and truthful charges for the reported physical types.

    Each row is (probability, awarded bidder-item pairs, realized charges).
    Additive marginals use independent item draws. Unit-demand marginals use
    exact decomposition of a square padding into permutations.
    """
    from itertools import permutations
    from math import prod
    q = [vec(row) for row, _ in outcome]
    n, m = len(q), len(q[0])
    v = [vec(t) for t in profile]
    payments = [rational(p) for _, p in outcome]
    u = [dot(q[i], v[i])-payments[i] for i in range(n)]
    assert all(min(row) >= 0 for row in q) and min(u) >= 0
    row_sums = [sum(row) for row in q]
    col_sums = [sum(col) for col in zip(*q)]
    assert max(col_sums) <= 1
    if matching:
        assert max(row_sums) <= 1 and min(min(t) for t in v) >= 0
        # [q, diag(1-row sums); diag(1-col sums), q^T] is doubly stochastic.
        pad = [list(row)+[1-row_sums[i] if k == i else F(0) for k in range(n)]
               for i, row in enumerate(q)]
        pad += [[1-col_sums[j] if k == j else F(0) for k in range(m)]+list(col)
                for j, col in enumerate(zip(*q))]
        draws = []
        while sum(pad[0]) > 0:
            pi = next(p for p in permutations(range(n+m))
                      if all(pad[i][j] > 0 for i, j in enumerate(p)))
            prob = min(pad[i][j] for i, j in enumerate(pi))
            for i, j in enumerate(pi):
                pad[i][j] -= prob
            draws.append((prob, tuple((i, j) for i, j in enumerate(pi[:n]) if j < m)))
    else:
        per_item = [[(F(1)-col_sums[j], None)]+[(q[i][j], i) for i in range(n)]
                    for j in range(m)]
        draws = [(prod(prob for prob, _ in row),
                  tuple((i, j) for j, (_, i) in enumerate(row) if i is not None))
                 for row in product(*per_item) if all(prob for prob, _ in row)]
    out = []
    for prob, pairs in draws:
        assert len({j for i, j in pairs}) == len(pairs)
        assert not matching or len({i for i, j in pairs}) == len(pairs)
        value = [sum((v[i][j] for k, j in pairs if k == i), F(0)) for i in range(n)]
        charges = []
        for i in range(n):
            expected = dot(q[i], v[i])
            if min(v[i]) >= 0 and payments[i] >= 0:
                charge = value[i]*payments[i]/expected if expected else F(0)
            else:
                charge = value[i]-u[i]
            assert charge <= value[i]
            charges.append(charge)
        out.append((prob, pairs, tuple(charges)))
    assert sum(prob for prob, _, _ in out) == 1
    for i in range(n):
        assert sum(prob*p[i] for prob, _, p in out) == payments[i]
        for j in range(m):
            assert sum(prob for prob, pairs, _ in out if (i, j) in pairs) == q[i][j]
    return tuple(out)
