"""Integrate the lifted auction exactly under independent linear densities.

The own variables are the normalized reports y and the independent shifts S.
On each active menu plane at Z=(1-L)y+S the allocation is constant and the
charge before adding the baseline M(S) is affine. Simplex moments integrate
the affine charge against the product density. Rival-grid masses factorize.
This computation is intended for small instances only.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import prod, factorial
from general_scores import dot, sub, vec
from general_lift import integrate, constants, pieces


def moments(simplex, m, slopes):
    """Means of density and density times each simplex coordinate."""
    from itertools import product
    r = len(simplex)
    assert r == 2*m + 1
    W = [F(0)]*r
    # Each factor is the barycentric interpolation of its vertex values.
    vals = [[1+s*(2*v[j]-1) for v in simplex] for j, s in enumerate(slopes)]
    for ix in product(range(r), repeat=m):
        counts = [ix.count(i) for i in range(r)]
        total = prod(vals[j][i] for j, i in enumerate(ix))
        total *= F(factorial(r-1)*prod(factorial(n) for n in counts), factorial(r-1+m))
        for i, z in enumerate(counts):
            W[i] += total*(z+1)/(r+m)
    return sum(W), [dot(W, coord) for coord in zip(*simplex)]


def rival_masses(s, b, L):
    # P((1-L)Y+S <= t) = integral of a clipped line against 1+s(2y-1).
    a = 1-L
    def cdf(t):
        u = max(F(0), min(F(1), t/a))
        l = max(F(0), min(F(1), (t-L)/a))
        def mass(y):
            return y+s*(y*y-y)
        def mean(y):
            return (1-s)*y*y/2 + 2*s*y**3/3
        return mass(l)+(t*(mass(u)-mass(l))-a*(mean(u)-mean(l)))/L
    vals = [cdf(F(j, b)) for j in range(b+1)]
    assert vals[0] == 0 and vals[-1] == 1
    return [y-x for x, y in zip(vals, vals[1:])]


@lru_cache(None)
def menu_value(rows, lo, widths, L, slopes):
    m = len(lo)
    zero = (F(0),)*m
    a = 1-L
    base = integrate(rows, zero, L)[1]
    cons = []
    for j in range(2*m):
        d = tuple(F(k == j) for k in range(2*m))
        cons.extend([(d, F(1) if j < m else L), (tuple(-v for v in d), F(0))])
    mass = value = F(0)
    for x, p in rows:
        extra = []
        for z, q in rows:
            if z == x and q == p:
                continue
            v = sub(z, x)
            extra.append((tuple(a*t for t in v)+v, q-p))
        for vol, simplex in pieces(cons+extra, 2*m, vertices=True):
            den, mom = moments(simplex, m, slopes)
            # a*v(y).Y - M(Z) = a*lo.Y + p - S.x
            alloc = tuple(z/w for z, w in zip(x, widths))
            value += vol*((a*dot(lo, alloc)+p)*den-dot(x, mom[m:]))
            mass += vol*den
    assert mass == L**m
    return (value/mass+base)/a


def revenue(result, slopes, L):
    G = result['grid']
    slopes = tuple(map(vec, slopes))
    assert len(slopes) == G.n and all(len(row) == G.m and max(map(abs,row)) < 1 for row in slopes)
    c = constants(G, L)[1]
    masses = []
    for row in slopes:
        columns = [rival_masses(s, G.b, L) for s in row]
        masses.append([prod(v) for v in product(*columns)])
    ans = F(0)
    for i in range(G.n):
        other = masses[:i]+masses[i+1:]
        for w in product(range(G.N), repeat=G.n-1):
            prob = prod(col[t] for col, t in zip(other, w))
            rows = {((F(0),)*G.m, F(0))}
            for r in range(G.N):
                key = (w[:i]+(r,)+w[i:], i)
                x = tuple(t*z for t, z in zip(result['Y'][key], G.width[i]))
                rows.add((x, dot(G.labels[r], x)-result['U'][key]))
            ans += prob * menu_value(tuple(sorted(rows)), G.lo[i], G.width[i], L, slopes[i])/c
    return ans


if __name__ == '__main__':
    from general_scores import Grid, linear_masses
    from unpenalized import solve, interval, linear_tv
    slopes = (('1/4','-1/8'),('-1/5','1/6'))
    L = F(1, 3)
    for matching in (False, True):
        grid = Grid([[1, 0], [0, 1]], [[2, 1], [1, 3]], 2,
                    linear_masses(2, slopes), 1, matching=matching)
        sol = solve(grid)
        lo, hi = interval(sol, 2, L, linear_tv(slopes, 2))
        R = revenue(sol, slopes, L)
        assert lo <= R <= hi and R > 0
        print("matching", matching, "exact continuous revenue", R, "upper", hi)
    for slope in ('-1/4', '0', '1/3'):
        arr = [[slope]]
        g = Grid([[2]], [[3]], 1, linear_masses(1, arr), 1)
        # The one grid price is the upper endpoint, reached on a null set.
        assert revenue(solve(g), arr, L) == 0
        g = Grid([[2]], [[3]], 2, linear_masses(2, arr), 1)
        # At L=1/3 the threshold T=(1/2-S)/(1-L) is uniform on [1/4,3/4].
        # Integrate (2+T)(1-T)(1+sT) divided by the scale factor.
        s=F(slope)
        ev = lambda k: 2*(F(3,4)**(k+1)-F(1,4)**(k+1))/(k+1)
        ref = (2+(2*s-1)*ev(1)-(1+s)*ev(2)-s*ev(3))/constants(g,L)[1]
        assert revenue(solve(g), arr, L) == ref
    print("Independent threshold integration passed.")
