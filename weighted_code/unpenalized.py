"""Exact finite primal and dual for Corollary 11, using its compact DSIC formulation.

All coefficients are Fractions. Zero is primal feasible. Each capacity has
right hand side one, and every incentive constraint has right hand side zero.
The simplex dictionary uses Bland's rule. Independent checks of feasibility,
dual domination and identical objective values suffice for certification.
"""
from fractions import Fraction as F
from general_scores import Grid, sub, linear_masses
from general_lift import constants, evaluate, realize, linear_tv
from itertools import product
from math import prod


def simplex(rows, rhs, obj):
    m, n = len(rhs), len(obj)
    assert all(t >= 0 for t in rhs)
    A = [dict(row) for row in rows]
    b = list(rhs)
    c = dict(enumerate(obj))
    basic = list(range(n, n+m))
    value = F(0)
    steps = 0

    def eliminate(row, amount, pc, enter):
        if amount:
            del row[enter]
            for j, v in pc.items():
                y = row.get(j, 0)-amount*v
                if y:
                    row[j] = y
                else:
                    row.pop(j, None)

    while True:
        e = min((j for j in c if c[j] > 0), default=None)
        if e is None:
            break
        _, old, r = min((b[i]/A[i][e], basic[i], i)
                        for i in range(m) if A[i].get(e, 0) > 0)
        pivot = A[r].pop(e)
        basic[r] = e
        A[r][old] = F(1)
        A[r] = {j: v/pivot for j, v in A[r].items()}
        b[r] /= pivot
        for i in range(m):
            if i != r:
                coef = A[i].get(e, 0)
                b[i] -= coef*b[r]
                eliminate(A[i], coef, A[r], e)
        value += c[e]*b[r]
        eliminate(c, c[e], A[r], e)
        steps += 1
    B = dict(zip(basic, b))
    x = [B.get(j, F(0)) for j in range(n)]
    y = [-c.get(n+i, F(0)) for i in range(m)]
    assert min(x+y) >= 0
    check = [F(0)]*n
    for i, row in enumerate(rows):
        assert sum(x[j]*v for j, v in row.items()) <= rhs[i]
        for j, v in row.items():
            check[j] += y[i]*v
    assert all(t >= s for t, s in zip(check, obj))
    assert sum(q*t for q, t in zip(x, obj)) == value == sum(q*t for q, t in zip(y, rhs))
    return value, x, y, steps


def solve(G):
    keys = list(G.V)
    ii = {k: (G.m+1)*i for i, k in enumerate(keys)}
    obj = [G.pi[k[0]]*v for k in keys for v in G.V[k]+(F(-1),)]
    rows, rhs = [], []

    def add(a, b):
        rows.append({j: F(z) for j, z in a.items() if z})
        rhs.append(F(b))

    for v in G.profiles:
        for j in range(G.m):
            add({ii[v, i]+j: 1 for i in range(G.n)}, 1)
        if G.matching:
            for i in range(G.n):
                add({ii[v, i]+j: 1 for j in range(G.m)}, 1)
    for group in G.groups:
        for r in group:
            for t in group:
                if r == t:
                    continue
                a = {ii[r]+j: z for j, z in enumerate(sub(G.V[t], G.V[r]))}
                a[ii[r]+G.m] = 1
                a[ii[t]+G.m] = -1
                add(a, 0)
    value, x, dual, steps = simplex(rows, rhs, obj)
    X = {k: tuple(x[j:j+G.m]) for k, j in ii.items()}
    U = {k: x[j+G.m] for k, j in ii.items()}
    G.verify(X, U)
    assert G.revenue(X, U) == value
    return dict(grid=G, Y=X, U=U, D=value, dual=dual, steps=steps)


def interval(result, J, L, tv):
    """Exact rational supports. Sharpened unpenalized allowance on each side."""
    from general_lift import histogram_check
    G = result['grid']
    histogram_check(G, J)
    assert 0 <= tv <= 1
    m, K, W = G.m, G.K, G.wmax
    d = G.n*m
    T = min(1, d*J*L)
    e, scale = constants(G, L)
    E = 2*m*K*T+m*((2*K+W)*L+W/G.b)+(d*K+m*K*G.refden)*e
    return result['D']-E-2*m*K*tv, result['D']+2*m*K*tv


if __name__ == '__main__':
    slopes = (('1/4','-1/8'),('-1/5','1/6'))
    for unit in (False, True):
        grid = Grid([[1, 0], [0, 1]], [[2, 1], [1, 3]], 2,
                    linear_masses(2, slopes), 1, matching=unit)
        sol = solve(grid)
        width = F(1, 3)
        low, high = interval(sol, 2, width, linear_tv(slopes, 2))
        print("matching", unit, "pivots", sol['steps'], "grid optimum", sol['D'])
        print("raw lower", low, "upper", high)
        reports = (('5/4', '1/2'), ('1/3', '9/4'))
        test = evaluate(sol, reports, width)
        realize(reports, test, unit)
        print("lifted example", test)
