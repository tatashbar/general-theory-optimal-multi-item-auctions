"""Exact weighted virtual scores for small grids, Python 3.11+.

Adapted from Tohid Atashbar's code/scores.py, version 1.2. See LICENSE.
Input numbers are integers, Fraction objects or rational strings.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, prod

if not __debug__:
    raise RuntimeError("Enable Python assertions for the proof checks.")


def rational(x):
    if isinstance(x, float):
        raise TypeError("Supply exact rational numbers.")
    return F(x)


def vec(x):
    return tuple(map(rational, x))


def dot(u, v):
    return sum((a*b for a, b in zip(u, v, strict=True)), F(0))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y, strict=True))


def linear_masses(b, slopes):
    """Product law on upper-corner cells for normalized densities 1+c(2y-1)."""
    n, m = len(slopes), len(slopes[0])
    C = tuple(vec(row) for row in slopes)
    assert all(len(row) == m and all(abs(c) < 1 for c in row) for row in C)
    corners = tuple(product(range(1, b+1), repeat=m))
    # CDF at y is y+c(y^2-y).
    probs = [[prod((1+c*F(2*j-1-b, b))/b for c, j in zip(row, t))
              for t in corners] for row in C]
    return {v: prod(probs[i][r] for i, r in enumerate(v))
            for v in product(range(len(corners)), repeat=n)}


def threshold(scores, tau):
    z = sorted(scores, reverse=True)
    return max([F(0)] + [(sum(z[:j])-tau)/j for j in range(1, len(z)+1)])


def solve_square(matrix, rhs):
    """Return None for dependent rows. Otherwise solve by rational elimination."""
    n = len(rhs)
    A = [[F(x) for x in row]+[F(v)] for row, v in zip(matrix, rhs)]
    for j in range(n):
        k = next((i for i in range(j, n) if A[i][j]), None)
        if k is None:
            return None
        A[j], A[k] = A[k], A[j]
        A[j] = [x/A[j][j] for x in A[j]]
        for i in range(n):
            if i != j and A[i][j]:
                A[i] = [x-A[i][j]*z for x, z in zip(A[i], A[j])]
    return tuple(row[-1] for row in A)


def matching_projection(rows, tau):
    """Project rows/tau onto the bipartite substochastic polytope.

    Try independent active normals. At the projection a conic combination
    of at most n*m independent tight normals gives the residual.
    """
    n, m = len(rows), len(rows[0])
    d = n*m
    target = tuple(a/tau for row in rows for a in row)
    constraints = [(tuple(-int(k == j) for k in range(d)), 0) for j in range(d)]
    constraints += [(tuple(int(k//m == i) for k in range(d)), 1) for i in range(n)]
    constraints += [(tuple(int(k % m == j) for k in range(d)), 1) for j in range(m)]
    for size in range(d+1):
        for basis in combinations(constraints, size):
            gram = [[dot(a, b) for b, _ in basis] for a, _ in basis]
            lam = solve_square(gram, [dot(a, target)-b for a, b in basis])
            if lam is None or any(x < 0 for x in lam):
                continue
            q = tuple(target[k]-sum(z*a[k] for z, (a, _) in zip(lam, basis))
                      for k in range(d))
            if all(dot(a, q) <= b for a, b in constraints):
                assert all(dot(a, q) == b for a, b in basis)
                return tuple(q[i*m:(i+1)*m] for i in range(n))
    raise AssertionError("No projection certificate.")


class Grid:
    """All arrays use keys (joint profile, bidder), with bidder-specific values."""

    def __init__(self, lo, hi, b, mass, tau, matching=False, center=None):
        self.n = n = len(lo)
        self.m = m = len(lo[0])
        self.b = b
        self.tau = rational(tau)
        assert isinstance(b, int) and b >= 1 and n and m and 0 < self.tau <= 1
        self.matching = matching
        self.lo = tuple(map(vec, lo))
        self.hi = tuple(map(vec, hi))
        assert len(hi) == n and all(len(row) == m for row in self.lo+self.hi)
        self.width = tuple(sub(a, c) for a, c in zip(self.hi, self.lo))
        self.wmin = min(map(min, self.width))
        self.wmax = max(map(max, self.width))
        assert self.wmin > 0
        self.K = max(F(1), max(abs(x) for row in self.lo+self.hi for x in row))
        self.labels = tuple(product([F(j, b) for j in range(1, b+1)], repeat=m))
        self.N = len(self.labels)
        self.profiles = tuple(product(range(self.N), repeat=n))
        assert set(mass) == set(self.profiles)
        self.pi = {v: rational(mass[v]) for v in self.profiles}
        assert min(self.pi.values()) > 0 and sum(self.pi.values()) == 1
        self.V = {(v, i): tuple(a+h*y for a, h, y in
                                 zip(self.lo[i], self.width[i], self.labels[v[i]]))
                  for v in self.profiles for i in range(n)}
        self.groups = [tuple((w[:i]+(r,)+w[i:], i) for r in range(self.N))
                       for i in range(n) for w in product(range(self.N), repeat=n-1)]
        self.refden = max(n, m) if matching else n
        self.kappa = self.wmin/(2*self.refden*b*b)
        self.B = (2*m*self.K+m)/self.kappa
        self.ref = {(v, i): tuple(x/self.refden for x in self.labels[v[i]])
                    for v, i in self.V}
        self.center = ({key: vec(center[key]) for key in self.V} if center is not None
                       else {key: (F(0),)*m for key in self.V})
        self.capacity(self.center)
        self.capacity(self.ref)

    def capacity(self, X):
        for v in self.profiles:
            for i in range(self.n):
                t = X[v, i]
                assert len(t) == self.m and min(t) >= 0
                if self.matching:
                    assert sum(t) <= 1
            for j in range(self.m):
                assert sum(X[v, i][j] for i in range(self.n)) <= 1

    def verify(self, Y, U):
        """Verify capacity and every report comparison on the finite grid."""
        self.capacity(Y)
        for group in self.groups:
            assert U[group[0]] == 0
            for r in group:
                assert 0 <= U[r] <= dot(Y[r], sub(self.V[r], self.V[group[0]]))
                for t in group:
                    assert U[t] >= U[r]+dot(sub(self.V[t], self.V[r]), Y[r])

    def inner(self, X, Y):
        return sum(self.pi[v]*dot(X[v, i], Y[v, i]) for v, i in self.V)

    def penalty(self, X):
        Xc = {k: sub(X[k], self.center[k]) for k in self.V}
        return self.tau*self.inner(Xc, Xc)/2

    def revenue(self, X, U):
        return self.inner(self.V, X)-sum(self.pi[v]*U[v, i] for v, i in self.V)

    def allocation(self, S):
        X = {}
        for v in self.profiles:
            z = [tuple(a+self.tau*c for a, c in zip(S[v, i], self.center[v, i]))
                 for i in range(self.n)]
            if self.matching:
                solution = matching_projection(z, self.tau)
            else:
                prices = [threshold(col, self.tau) for col in zip(*z)]
                solution = [tuple(max(F(0), a-p)/self.tau for a, p in zip(row, prices))
                            for row in z]
            for i in range(self.n):
                X[v, i] = solution[i]
        self.capacity(X)
        return X

    def oracle(self, X, cycles=True):
        """Charge probability mass at the endpoint, normalizing by each edge origin."""
        Z = {k: list(x) for k, x in self.V.items()}
        U = {}
        eta = F(0)
        winner = None
        N = self.N

        def route(group, path, amount):
            for r, t in zip(path, path[1:]):
                key = group[r]
                move = sub(self.V[key], self.V[group[t]])
                coeff = amount/self.pi[key[0]]
                for j, a in enumerate(move):
                    Z[key][j] += coeff*a

        for group in self.groups:
            w = [[dot(X[r], sub(self.V[t], self.V[r])) for t in group] for r in group]

            def advance(old):
                return [max((val+w[r][t], path+(t,)) for r, (val, path) in enumerate(old)
                            if val is not None) for t in range(N)]

            R = [(F(0), (t,)) for t in range(N)]
            for _ in range(N-1):
                R = advance(R)
            for t, (val, path) in enumerate(R):
                U[group[t]] = val
                route(group, path, self.pi[group[t][0]])
            if cycles and any(R[r][0]+w[r][t] > R[t][0] for r in range(N) for t in range(N)):
                for r in range(N):
                    closed = [(F(0) if s == r else None, (s,)) for s in range(N)]
                    for length in range(1, N+1):
                        closed = advance(closed)
                        val, path = closed[r]
                        if val/length > eta:
                            eta, winner = val/length, (group, path, self.B/length)
        if winner:
            route(*winner)
        Z = {k: tuple(row) for k, row in Z.items()}
        if cycles:
            assert self.inner(Z, X) == self.revenue(X, U)-self.B*eta
        return Z, eta, U

    def step(self, S):
        X = self.allocation(S)
        Z, eta, _ = self.oracle(X)
        direction = {k: sub(S[k], Z[k]) for k in S}
        g = self.inner(direction, X)
        D = self.inner(S, X)-self.penalty(X)
        beta = eta/(self.kappa+eta)
        Y = {k: tuple((1-beta)*a+beta*b for a, b in zip(X[k], self.ref[k])) for k in X}
        _, _, U = self.oracle(Y, False)
        self.verify(Y, U)
        rev = self.revenue(Y, U)
        value = rev-self.penalty(Y)
        assert 0 <= g and D-g <= value <= D
        dist = {k: sub(X[k], Y[k]) for k in X}
        assert self.tau*self.inner(dist, dist)/2 <= D-value
        gamma = F(1) if g else F(0)
        if g:
            squared = self.inner(direction, direction)
            while gamma*squared > self.tau*g:
                gamma /= 2
        S1 = {k: tuple(a-gamma*z for a, z in zip(S[k], direction[k])) for k in S}
        return dict(grid=self, S=S, S1=S1, X=X, Y=Y, U=U, g=g, D=D, eta=eta, rev=rev,
                    gamma=gamma, value=value)

    def bound(self, delta):
        """Conservative round bound from the diameter and objective range."""
        R = self.K + self.wmax*(self.N+self.B)/min(self.pi.values())
        C = 4*self.n*self.m*R**2/self.tau
        return 1+ceil(4*(self.m*self.K+self.m)*C/rational(delta)**2)

    def solve(self, delta):
        delta = rational(delta)
        assert delta > 0
        S = self.V
        last = self.m*self.K
        for rounds in range(1, self.bound(delta)+1):
            result = self.step(S)
            assert result['D'] <= last
            if result['g'] <= delta:
                result['rounds'] = rounds
                return result
            last = result['D']-result['gamma']*result['g']/2
            S = result['S1']
        raise AssertionError("Round bound exceeded.")


def histogram_masses(b, n, m, J, boxes):
    """Refine positive probability masses indexed by flat coordinates in range(J)."""
    assert isinstance(J, int) and J >= 1 and b % J == 0
    assert set(boxes) == set(product(range(J), repeat=n*m))
    masses = {box: rational(x) for box, x in boxes.items()}
    assert min(masses.values()) > 0 and sum(masses.values()) == 1
    side = b//J
    labels = tuple(product(range(b), repeat=m))
    return {v: masses[tuple(t//side for s in v for t in labels[s])]/side**(n*m)
            for v in product(range(len(labels)), repeat=n)}
