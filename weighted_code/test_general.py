"""Reproducible rational checks for weighted stages and continuous evaluation."""
from itertools import product
from general_scores import Grid, F, dot, histogram_masses, linear_masses, sub, vec
from general_lift import certificate, evaluate, linear_tv, realize


def compare_deviations(result, L):
    G = result['grid']
    for i in range(G.n):
        v = [tuple(a+F(2, 5)*w for a, w in zip(lo, width))
             for lo, width in zip(G.lo, G.width)]
        options = []
        for p in list(product((0, 1), repeat=G.m))+[(F(1, 3),)*G.m, (F(4, 5),)*G.m]:
            v[i] = tuple(a+y*w for a, y, w in zip(G.lo[i], p, G.width[i]))
            out = evaluate(result, v, L)
            realize(v, out, G.matching)
            options.append((v[i], *out[i]))
        for t, x, charge in options:
            assert all(dot(t, x)-charge >= dot(t, y)-pay for _, y, pay in options)


def graph_check(G, X):
    """Brute-force all paths and cycles for small graphs, using physical values."""
    Z, eta, U = G.oracle(X)
    max_mean = F(0)
    for group in G.groups:
        def weight(path):
            return sum((dot(sub(G.V[t], G.V[r]), X[r]) for r, t in zip(path, path[1:])), F(0))
        for end in group:
            assert U[end] == max(weight(path+(end,)) for k in range(G.N)
                                 for path in product(group, repeat=k))
        for k in range(1, G.N+1):
            for path in product(group, repeat=k):
                max_mean = max(max_mean, weight(path+path[:1])/k)
    assert eta == max_mean
    assert G.inner(Z, X) == G.revenue(X, U)-G.B*eta
    return eta


def uniform(legacy=None):
    """The oracle reduces exactly to unweighted walk counts at uniform masses."""
    for n, m in [(1, 1), (2, 1), (1, 2), (2, 2)]:
        G = Grid([[0]*m]*n, [[1]*m]*n, 2, linear_masses(2, [[0]*m]*n), F(1, 2))
        assert len(set(G.pi.values())) == 1
        if legacy:
            old = legacy.Engine(n, m, 2, F(1, 2))
        S = G.V
        for _ in range(3):
            result = G.step(S)
            assert result['eta'] == 0
            assert graph_check(G, result['X']) == 0
            if legacy:
                ref = old.step(S)
                for key in ('S1', 'D', 'Y', 'X', 'eta', 'rev', 'g', 'U'):
                    assert ref[key] == result[key], (n, m, key)
            S = result['S1']
    print("Uniform grids, finite graph enumeration and zero-cycle rounds passed.")


def check():
    uniform()
    masses = linear_masses(2, [['1/2']])
    assert masses == {(0,): F(3, 8), (1,): F(5, 8)}
    G = Grid([[0]], [[1]], 2, masses, '1/2')
    r = G.solve('1/100')
    assert (r['rounds'], r['D'], r['g'], r['rev']) == (3, F(3843, 8192), F(35, 4096), F(79, 128))
    x, p = evaluate(r, [['4/5']], '1/3')[0]
    assert (x, p) == ((F(1, 40),), F(1, 80))
    loss = linear_tv([['1/2']], 2)
    bounds = certificate(r, 2, '1/3', loss)
    assert bounds['upper'] == F(6915, 8192)
    compare_deviations(r, '1/3')
    print("Linear density", r['rounds'], "calls, D", r['D'], "gap", r['g'],
          "grid revenue", r['rev'], "lift at 4/5", x[0], p, "upper", bounds['upper'])

    C = [['1/2'], ['-1/3']]
    G = Grid([[1], [0]], [[2], [1]], 2, linear_masses(2, C), '1/2')
    assert list(G.pi.values()) == list(vec(['7/32', '5/32', '35/96', '25/96']))
    r = G.solve('1/50')
    assert r['rounds'] == 8 and r['g'] == F(373840447, 21474836480)
    graph_check(G, r['X'])
    compare_deviations(r, '1/3')
    print("Heterogeneous bidders", r['rounds'], "calls, D", r['D'],
          "gap", r['g'], "grid revenue", r['rev'])

    C = [['1/2', '-1/3']]
    for matching in (False, True):
        G = Grid([['1/4', 0]], [[1, '3/2']], 2, linear_masses(2, C), '1/2', matching)
        r = G.solve('1/8')
        assert r['rounds'] == (5 if matching else 9)
        compare_deviations(r, '1/3')
        print("Heterogeneous items", "unit demand" if matching else "additive",
              r['rounds'], "calls, gap", r['g'])

    # An inverted center makes a positive cycle at the very first step.
    C = [['1/4']]
    target = {((0,), 0): (1,), ((1,), 0): (0,)}
    G = Grid([[0]], [['1/2']], 2, linear_masses(2, C), 1, center=target)
    r = G.step(G.V)
    assert graph_check(G, r['X']) == r['eta'] == F(1, 16)
    assert r['Y'] != r['X']
    compare_deviations(r, '1/3')
    print("Nonmonotone center, positive cycle and repair, eta", r['eta'])

    # This positive joint histogram is deliberately nonproduct.
    boxes = {k: F(1+sum(k), 48) for k in product(range(2), repeat=4)}
    G = Grid([[0, '1/3'], ['1/5', 0]], [[1, '3/2'], [2, 1]], 2,
             histogram_masses(2, 2, 2, 2, boxes), '1/2', matching=True)
    r = G.step(G.V)
    compare_deviations(r, '1/3')
    graph_check(G, r['X'])
    print("Weighted two-by-two matching, realization and deviations passed.")

    G = Grid([[-2]], [[1]], 4, histogram_masses(4, 1, 1, 2, {(0,): '2/5', (1,): '3/5'}), '1/2')
    r = G.step(G.V)
    bounds = certificate(r, 2, '1/5', 0)
    assert bounds['T'] == F(2, 5) and bounds['c'] == F(9, 4)
    compare_deviations(r, '1/5')
    signed = realize([[-1]], (((F(1, 3),), F(-1, 2)),), False)
    assert len(signed) == 2
    print("Signed values, subsidies and refined histogram passed.")


if __name__ == '__main__':
    check()
