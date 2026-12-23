"""Symbolic checks. No floating-point test is used as a certificate."""
import sympy as sp
from uniform_region import Q, a, b, c, e, sign, score, evaluate, EMPTY, MENU


def eq(x, y):
    if sp.simplify(x-y) != 0:
        raise AssertionError((x, y))


def require(test, label):
    if not test:
        raise AssertionError(label)


def polynomial_example():
    p = sp.symbols('p')
    h = 4*(2*p-1)**3*(4*p*(1-p))**6
    for sigma in (-1, 1):
        surv = 1-p+sigma*h
        f = -sp.diff(surv, p)
        R = p*surv
        eq(surv.subs(p, 0), 1)
        eq(surv.subs(p, 1), 0)
        eq(sp.integrate(p*f, (p, 0, 1)), Q(1, 2))
        for t in (0, Q(1, 2), 1):
            for j in range(3):
                eq(sp.diff(h, p, j).subs(p, t), 0)
        # Exact Sturm counts. f-1/5 is positive at 0 and has no root in [0,1].
        eq(f.subs(p, 0), 1)
        eq(sp.Poly(f-Q(1, 5), p).count_roots(0, 1), 0)
        witness = Q(4+sigma, 8)
        val = sp.factor(R.subs(p, witness))
        require(val > Q(1, 4), 'wrong side of quarter')
        # On the unfavored half sigma*h <= 0, so R <= 1/4 there.
        # On the favored half, there are two simple interior stationary points.
        # The midpoint is a strict local max, so exactly one is a local max.
        eq(sp.diff(R, p).subs(p, Q(1, 2)), 0)
        eq(sp.diff(R, p, 2).subs(p, Q(1, 2)), -2)
        q = sp.Poly(sp.cancel(sp.diff(R, p)/(2*p-1)), p)
        eq(q.count_roots(0, 1), 2)
        eq(sp.gcd(q, q.diff()).degree(), 0)
        lo, hi = (0, Q(1, 2)) if sigma < 0 else (Q(1, 2), 1)
        eq(q.count_roots(lo, hi), 2)
        print(f"PASS  sign {sigma:+d}, f > 1/5, mean 1/2, R({witness}) = {val}, "
              f"unique optimal price in ({lo}, {hi}), sale at 1/2 = {int(sigma < 0)}")


def certificate():
    x, y = sp.symbols("x y", real=True)
    # Each entry contains row interval, x interval, S, and D = dS/dx.
    pieces = [
        (0, c, a, 1, 3*(x-a), 3),
        (c, a, b-y, a, Q(3, 2)*(x-b+y), Q(3, 2)),
        (c, a, a, 1, Q(3, 2)*(y-c)+(3-Q(9, 2)*(y-c))*(x-a), 3-Q(9, 2)*(y-c)),
        (a, 1, c, a, Q(9, 4)*(x-c)**2, Q(9, 2)*(x-c)),
        (a, 1, a, 1, Q(9, 4)*(a-c)**2+Q(3, 2)*(x-a), Q(3, 2)),
    ]
    integral = 0
    for yl, yu, xl, xu, S, D in pieces:
        eq(sp.diff(S, x), D)
        integral += sp.integrate(sp.integrate(S, (x, xl, xu)), (y, yl, yu))
        # Compare a point in each region to the report evaluator as a code check.
        ym = (yl+yu)/2
        xm = sp.sympify((sp.sympify(xl)+xu)/2).subs(y, ym)
        eq(S.subs({x:xm, y:ym}), score(xm, ym))
    for index in (0, 2, 4):
        eq(pieces[index][4].subs(x, 1), 1)
    for index in (0, 1, 3):
        eq(pieces[index][4].subs(x, pieces[index][2]), 0)
    for index in (1, 3):
        eq((pieces[index][4]-pieces[index+1][4]).subs(x, a), 0)
    for j in (1, 4):
        eq(2*pieces[j][5], 3)
    eq(pieces[2][5]+pieces[3][5].subs(x, y), 3)
    require(sign(3-Q(9, 2)*(a-c)) > 0, "nonnegative derivatives")
    W = (1-c)**2-(a-c)**2/2
    singleton = (1-a)*c
    eq(1-W-2*singleton, Q(1, 3))
    rev = 2*a*singleton + b*W
    eq(rev, 2*integral)
    eq(rev, Q(4, 9)+2*sp.sqrt(2)/27)
    eq(1-(1-e**2)**2, Q(17, 81))
    eq(2*e**2*rev, Q(8, 81)+4*sp.sqrt(2)/243)
    print("PASS  flux, seams, dual integral, primal revenue and region probability")
    print("      conditional revenue =", sp.simplify(rev))
    print("      unconditional contribution =", sp.simplify(2*e**2*rev))


def lots():
    z = (Q(1, 5), Q(1, 4))
    cases = [
        ((Q(9, 10), Q(1, 10)), (Q(7, 10), 0), (1, 0), a),
        ((Q(4, 5), Q(4, 5)), (Q(7, 10), Q(7, 10)), (1, 1), b),
        ((Q(9, 10), c), (Q(7, 10), 0), (1, Q(1, 2)), (a+b)/2),
        ((a, c), (0, 0), (Q(2, 3), Q(1, 3)), (a+b)/3),
        ((b/2, b/2), (0, 0), (Q(1, 2), Q(1, 2)), b/2),
        ((e, e), (0, 0), (0, 0), 0),
    ]
    for t, scores, q, charge in cases:
        row, rival = evaluate(t, z)
        require(rival == EMPTY, 'inactive')
        require(evaluate(z, t) == (rival, row), 'bidder permutation')
        eq(row.expected_payment, charge)
        eq(sum(w for w, _, _ in row.lottery), 1)
        eq(sum(w*p for w, _, p in row.lottery), charge)
        for j in range(2):
            eq(row.scores[j], scores[j])
            eq(row.probabilities[j], q[j])
            eq(sum(w*pair[j] for w, pair, _ in row.lottery), q[j])
        for w, (i, j), p in row.lottery:
            require(w > 0, 'lottery weight')
            eq(i*t[0]+j*t[1]-p, row.utility)
            eq(i*scores[0]+j*scores[1], sum(scores))
        for (i, j), price in MENU:
            require(sign(row.utility-i*t[0]-j*t[1]+price) >= 0, 'menu maximum')
        print("PASS ", t, "q =", q, "payment =", sp.simplify(charge))
    try:
        evaluate((1, 1), (1, 1))
    except NotImplementedError:
        print("PASS  unsupported region explicitly rejected")
    else:
        raise AssertionError('domain')


def separated_checks():
    from separated import separated
    t = (Q(7, 10), Q(3, 5))
    r = (Q(4, 5), Q(9, 2))
    _, alloc, price = separated(t, r, 'additive')
    require(alloc == ((0, 0), (1, 1)) and price == (0, Q(47, 10)), "additive")
    _, alloc, price = separated(t, r, 'unit')
    require(alloc == ((1, 0), (0, 1)) and price == (Q(1, 2), 4), "unit")
    # Check the two sections of the divergence identity and the lower face.
    z,h,D,H,L = sp.symbols("z h D H L", real=True)
    for s1, s2, adj in [(sp.S.Zero, h-2*(H+L-h), 2*L), (2*z-D, h, 0)]:
        eq(sp.diff(s1,z)+sp.diff(s2,h), 3)
        eq(s1.subs(z,D/2), 0)
        eq(s2.subs(h,H+L), H+L)
        eq(s2.subs(h,H), H-adj)
    x = sp.symbols("x")
    eq(2*sp.integrate((2*x-1)*x,(x,Q(1,2),1)), Q(5,12))
    eq(sp.integrate(2*x-1,(x,Q(1,2),1)), Q(1,4))
    # Numerical values are exact fractions. This is a finite regression test.
    from itertools import product
    actions = tuple(product((0, 1, 2), repeat=2))  # seller, bidder 1 or 2
    values = [Q(i,4) for i in range(5)]
    profiles = list(product(values, [0,1], values, [4,Q(9,2),5]))
    for model in ('additive', 'unit'):
        for x,y,z,h in profiles:
            scores, q, p = separated((x,y),(z,h),model)
            earned = sum(scores[i][j]*q[i][j] for i in range(2) for j in range(2))
            for act in actions:
                if model=='unit' and act[0] == act[1] != 0:
                    continue
                alt = sum(scores[a-1][j] for j,a in enumerate(act) if a)
                require(earned >= alt, (model,x,y,z,h,q,scores,act,earned,alt))
            for i, typ in enumerate(((x,y),(z,h))):
                u = sum(typ[j]*q[i][j] for j in range(2))-p[i]
                require(u>=0, "participation")
                for bid in values:
                    old = [(x,y),(z,h)]
                    old[i] = (bid, typ[1])
                    _, qm, pm = separated(*old,model)
                    require(u>=sum(typ[j]*qm[i][j] for j in range(2))-pm[i], "deviation")
    print(f"PASS  separated supports, derivatives, revenues and {2*len(profiles)} profiles")


if __name__ == '__main__':
    polynomial_example()
    certificate()
    lots()
    separated_checks()
