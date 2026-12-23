"""Exact rule on the region of Theorem G.11 (Appendix G).

Run python uniform_region.py 9/10 c 1/5 1/4
Use four rational numbers, or a, b, c for the menu constants.
No attempt is made to approximate the unknown two-active-bidder rule.
"""
from dataclasses import dataclass
import sys
import sympy as sp

Q = sp.Rational
a = Q(2, 3)
c = (2-sp.sqrt(2))/3
b = a+c
e = Q(1, 3)
ZERO = sp.S.Zero
ONE = sp.S.One
MENU = (((0, 0), ZERO), ((1, 0), a), ((0, 1), a), ((1, 1), b))


def sign(x):
    """Use exact comparisons. Give up explicitly for unsupported symbolic inputs."""
    x = sp.simplify(x)
    if x.is_zero:
        return 0
    if x.is_positive:
        return 1
    if x.is_negative:
        return -1
    raise ValueError("Need a decidable exact comparison, got " + str(x))


def positive(x):
    return x if sign(x) > 0 else ZERO


def score(x, y):
    if sign(y-c) <= 0:
        return sp.simplify(3*positive(x-a))
    m = x if sign(x-a) <= 0 else a
    if sign(y-a) < 0:
        answer = Q(3, 2)*positive(m-b+y) + (3-Q(9, 2)*(y-c))*positive(x-a)
    else:
        answer = Q(9, 4)*positive(m-c)**2 + Q(3, 2)*positive(x-a)
    return sp.simplify(answer)


@dataclass(frozen=True)
class Row:
    scores: tuple
    probabilities: tuple
    expected_payment: object
    utility: object
    # Triples (probability, realized allocation vector, realized payment).
    lottery: tuple


EMPTY = Row((ZERO, ZERO), (ZERO, ZERO), ZERO, ZERO, ((ONE, (0, 0), ZERO),))


def menu(t):
    x, y = t
    best = ZERO
    choices = []
    for (i, j), price in MENU:
        u = sp.simplify(i*x+j*y-price)
        direction = sign(u-best)
        if direction > 0:
            best = u
            choices = []
        if direction >= 0:
            choices.append(((i, j), price))
    w = Q(1, len(choices))
    q = tuple(sum(w*pair[j] for pair, _ in choices) for j in range(2))
    return Row((score(x, y), score(y, x)), q,
               sp.simplify(sum(w*p for _, p in choices)), best,
               tuple((w, pair, p) for pair, p in choices))


def inactive(t):
    return all(sign(x-e) <= 0 for x in t)


def evaluate(t, z):
    """Return two rows, in bidder order. The inactive row is always empty."""
    if len(t) != 2 or len(z) != 2:
        raise ValueError("Need two reports of two values each.")
    for x in (*t, *z):
        if isinstance(x, (float, sp.Float)) or sp.sympify(x).has(sp.Float):
            raise ValueError("Use exact inputs to preserve ties.")
        if sign(x) < 0 or sign(x-1) > 0:
            raise ValueError("Reports must lie in the unit square.")
    if inactive(t):
        return EMPTY, menu(z)
    if inactive(z):
        return menu(t), EMPTY
    raise NotImplementedError("Both reports are outside E. No closed formula is supplied.")


def parse(s):
    if s in {"a", "b", "c"}:
        return {"a": a, "b": b, "c": c}[s]
    # Parse integers directly. Do not interpret arbitrary text as a formula.
    parts = s.split("/")
    if len(parts) not in (1, 2):
        raise ValueError("Use integers, fractions or a, b, c.")
    return Q(*(int(p) for p in parts))


if __name__ == "__main__":
    if len(sys.argv) != 5:
        raise SystemExit("Usage: python uniform_region.py x1 y1 x2 y2")
    bids = tuple(map(parse, sys.argv[1:]))
    try:
        result = evaluate(bids[:2], bids[2:])
    except NotImplementedError as exc:
        raise SystemExit(str(exc))
    for i, row in enumerate(result, 1):
        print(f"Bidder {i}  {row}")
