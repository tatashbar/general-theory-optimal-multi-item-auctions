"""Exact polynomial identities and independent moment checks for two examples."""
from fractions import Fraction as F
from math import comb

# Polynomials have ascending powers and exact rational coefficients.
def plus(*polys):
    coeff = [F(0)] * max(map(len, polys))
    for p in polys:
        for i, v in enumerate(p):
            coeff[i] += v
    while coeff and not coeff[-1]:
        coeff.pop()
    return tuple(coeff)


def prod(*polys):
    acc = (F(1),)
    for p in polys:
        acc = plus(*(tuple([F(0)]*i + [a*b for b in p])
                     for i, a in enumerate(acc))) if acc else ()
    return acc


def scale(c, p):
    return prod((F(c),), p)


def power(p, k):
    return prod(*([p]*k))


def derivative(p):
    return tuple(i*a for i, a in enumerate(p) if i)


def at(p, x):
    return sum(a*F(x)**i for i, a in enumerate(p))


def integral(p, left=0, right=1):
    return sum(a*(F(right)**(i+1)-F(left)**(i+1))/F(i+1) for i, a in enumerate(p))


X = (0, 1)


def ironing():
    a, b = F(1, 4), F(3, 4)
    Q = (6, -11, 16, -8)
    R = prod(X, Q)
    L = (F(9, 32), 3)
    gap = scale(8, prod(power((-a, 1), 2), power((-b, 1), 2)))
    assert (at(Q, 0), at(Q, 1)) == (6, 3)
    assert derivative(Q) == plus((-F(1, 3),), scale(-24, power((-F(2, 3), 1), 2)))
    assert R == plus(L, scale(-1, gap))
    phi = derivative(R)
    assert derivative(phi) == plus((2,), scale(-96, power((-F(1, 2), 1), 2)))
    assert at(phi, a) == at(phi, b) == 3 and at(phi, 1) == 0
    assert at(derivative(phi), a) == at(derivative(phi), b) < 0

    # Two bidders. Compare actual interim envelope revenue and the ironed bound.
    win = (1, -1)
    efficient = 2*integral(prod(win, phi))
    outer = 2*(integral(prod(win, phi), 0, a) + integral(prod(win, phi), b, 1))
    ironed = outer + integral(phi, a, b)
    bound = outer + 2*integral(scale(3, win), a, b)
    assert efficient == 2*integral(R) == F(52, 15)
    assert ironed == bound == 2*(integral(R)+integral(gap, a, b)) == F(209, 60)
    assert ironed-efficient == F(1, 60)
    print(f"One good, two bidders: efficient {efficient}, optimal {ironed}, gain {ironed-efficient}")


def lottery():
    # Unnormalized uniform area measure. Z = no sale, Y = lottery, W = bundle.
    ell = (8, -F(1, 2))
    constant = lambda y: (F(y),)
    regions = {
        "Z": (4, 8, constant(4), ell),
        "Y": (4, 8, ell, constant(7)),
        "W": (8, 16, constant(4), constant(7)),
        "all": (4, 16, constant(4), constant(7)),
    }

    def area(name, i, j):
        lo, hi, bottom, top = regions[name]
        dy = plus(power(top, j+1), scale(-1, power(bottom, j+1)))
        return integral(prod(power(X, i), dy), lo, hi) / (j+1)

    # Direct menu regions use the sign of x/2 + y - 8 and x/2 - 4.
    assert at(ell, 4) == 6 and at(ell, 8) == 4
    z, y, w = (area(r, 0, 0) for r in "ZYW")
    mass = area("all", 0, 0)
    assert (z, y, w, mass) == (4, 8, 24, 36)
    revenue = (8*y+12*w)/mass
    bundle_score = 2*area("W", 1, 0)-16*w+area("W", 0, 1)
    lottery_score = 3*(area("Y", 0, 1)-8*y+area("Y", 1, 0)/2)
    edge_score = integral((-24, 4), 6, 7)
    assert (bundle_score, lottery_score, edge_score) == (324, 26, 2)
    assert revenue == (bundle_score+lottery_score+edge_score)/mass == F(88, 9)

    # Top edge curvature density and endpoint identities for integration by parts.
    P = scale(F(1, 4), prod((-4, 1), power((8, -1), 2)))
    assert at(P, 4) == at(P, 8) == at(derivative(P), 8) == 0
    assert at(derivative(P), 4) == 4
    assert derivative(derivative(P)) == (-10, F(3, 2))

    def balance(i, j):
        # Evaluate both sides independently for h = x^i y^j.
        full = area("all", i, j)
        assert full == sum(area(r, i, j) for r in "ZYW")
        alpha = (3*area("Z", i, j) + 4**(i+1)*integral(power(X, j), 4, 6)
                 + 4**(j+1)*integral(power(X, i), 4, 8))
        curvature = 0
        if i >= 2:
            curvature = i*(i-1)*7**j*integral(prod(P, power(X, i-2)), 4, 8)
        rhs = (i+j-1)*full + alpha + curvature
        lhs = (2*i+j)*area("W", i, j) + 3*j*area("Y", i, j)
        if i:
            lhs -= 16*i*area("W", i-1, j)
        if j:
            lhs -= 3*j*(8*area("Y", i, j-1)-area("Y", i+1, j-1)/2)
            lhs += j*4**i*integral(prod((-24, 4), power(X, j-1)), 6, 7)
        assert lhs == rhs, (i, j, lhs, rhs)

    degree = 10
    for i in range(degree+1):
        for j in range(degree+1-i):
            balance(i, j)
    print(f"Two goods, one buyer: revenue and score bound {revenue}")
    print(f"Balance verified on all {comb(degree+2, 2)} monomials of total degree <= {degree}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are checked.")
    ironing()
    lottery()
