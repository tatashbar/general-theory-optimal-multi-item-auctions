"""Exact two-auction diameter bound B_{k,b}. General method for tiny grids.
The one-buyer one-good specialization runs in a fixed number of rational
operations, allowing high-precision tests without constructing the grid.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial
from scores import Engine, dot
from lift import reduce_matrix


def vertices(engine, symmetric=False):
    """Yield normalized grid vertices as flattened allocations and revenue."""
    E = engine
    m = E.m
    d = (m + 1) * E.P * E.n
    starts = {key: (m + 1) * i for i, key in enumerate(E.V)}
    rows = []

    def add(terms, upper=0):
        row = [0] * d
        for j, c in terms:
            row[j] += c
        rows.append(row + [upper])

    for j in range(d):
        add([(j, -1)])
    for v in E.vs:
        for j in range(m):
            add([(starts[v, i] + j, 1) for i in range(E.n)], 1)
    for group in E.groups:
        for a in group:
            u = starts[a]
            add([(u + m, 1)] + [(u + j, -x) for j, x in enumerate(E.V[a])])
            for t in group:
                if a == t:
                    continue
                terms = [(u + m, 1), (starts[t] + m, -1)]
                for j in range(m):
                    terms.append((u + j, E.V[t][j] - E.V[a][j]))
                add(terms, F(2 * m, E.b) if symmetric else 0)
    # Enforce group equivariance by identifying entries under the generators.
    parent = list(range(d))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    if symmetric:
        types = {t: i for i, t in enumerate(E.ts)}
        for agents, count in ((True, E.n), (False, m)):
            for r in range(count - 1):
                move = list(range(count + 1))
                move[r], move[r + 1] = move[r + 1], move[r]
                for (v, i), start in starts.items():
                    if agents:
                        w, h = tuple(v[move[j]] for j in range(count)), move[i]
                    else:
                        w = tuple(types[tuple(E.ts[t][j] for j in move[:m])] for t in v)
                        h = i
                    for j in range(m + 1):
                        dest = starts[w, h] + (j if agents else move[j])
                        parent[root(dest)] = root(start + j)
    roots = sorted(set(root(j) for j in range(d)))
    idx = [roots.index(root(j)) for j in range(d)]
    d = len(roots)
    reduced = set()
    for row in rows:
        z = [0] * d
        for j, i in enumerate(idx):
            z[i] += row[j]
        if any(z):
            reduced.add(tuple(z) + (row[-1],))
        else:
            assert row[-1] >= 0
    rows = sorted(reduced)
    seen = set()
    for subset in combinations(rows, d):
        matrix, rank, _ = reduce_matrix(subset, d)
        if rank != d:
            continue
        w = tuple(row[-1] for row in matrix)
        if w in seen or any(dot(row, w) > row[-1] for row in rows):
            continue
        seen.add(w)
        w = tuple(w[i] for i in idx)
        revenue = sum(dot(E.V[a], w[h:h+m]) - w[h+m] for a, h in starts.items())
        yield tuple(w[h + j] for h in starts.values() for j in range(m)), revenue / E.P


def bound(n, m, k, b, lower, symmetric=False):
    """Supply any exact lower bound for the continuous optimal revenue."""
    assert k >= 1
    E = Engine(n, m, b, 1)
    V = list(vertices(E, symmetric))
    p = n * F(comb(m, 2), b) + comb(n, 2) * F(factorial(m), b ** m)
    correction = 2 * m * (1 + k) * p if symmetric else 0
    return correction + max(sum((p - q) ** 2 for p, q in zip(x, y)) / E.P
               + k * (r + s - 2 * F(lower)) for x, r in V for y, s in V)


def lattice_squared(E, X, g=None):
    """Compute the pointwise squared lattice distance averaged over the grid.
    Rounding down all g*q_i respects supply. Among the remaining units, each
    can only improve a floor coordinate once. Take the largest gains first.
    """
    g = factorial(E.n) * factorial(E.m) if g is None else g
    assert isinstance(g, int) and g >= 1
    total = F(0)
    for v in E.vs:
        for j in range(E.m):
            q = [g * F(X[v, i][j]) for i in range(E.n)]
            assert min(q) >= 0 and sum(q) <= g
            free = g - sum(int(x) for x in q)
            parts = sorted((x - int(x) for x in q), reverse=True)
            total += sum(x*x for x in parts) - sum(max(2*x-1, 0) for x in parts[:free])
    return total / (g * g * E.P)


def threshold_bound(k, b, lower=F(1, 4)):
    """For n=m=1 the grid allocation is an increasing [0,1]-valued vector.
    Its best revenue uses the minimal rents, linear in the vector. Therefore
    the convex objective is maximized by two step functions. A step with j
    initial zeros earns (j+1)(b-j)/b^2. Ordering the steps optimally turns
    the squared distance into the sum of two signed linear terms.
    """
    assert k >= 1 and b >= 1

    def best(sign):
        center = F(b - 1, 2) + sign * F(b, 2 * k)
        i = center.numerator // center.denominator
        return max(sign * F(j, b) + k * F((j + 1) * (b - j), b * b)
                   for j in (0, b, i, i + 1) if 0 <= j <= b)

    return best(1) + best(-1) - 2 * k * F(lower)


if __name__ == '__main__':
    assert __debug__
    for k in (1, 2, 7):
        for b in (1, 2):
            assert bound(1, 1, k, b, F(1, 4)) == threshold_bound(k, b)
    assert bound(2, 1, 2, 1, F(5, 12)) == F(13, 3)
    for k in list(range(1, 100)) + [10**9]:
        assert threshold_bound(k, k ** 2) == F(3, 2 * k)
    assert bound(2, 1, 2, 1, F(5, 12), symmetric=True) == F(25, 3)
    assert bound(1, 2, 1, 1, 0, symmetric=True) == 12
    E = Engine(2, 1, 1, 1)
    X = {key: (F(1, 4),) for key in E.V}
    assert lattice_squared(E, X) == F(1, 8)
    X = {key: (F(7, 20),) for key in E.V}
    assert lattice_squared(E, X) == F(9, 200)
    print('Paired diameter checks passed, including b=10^18 for one buyer and one good.')
