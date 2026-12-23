"""Theorem G.16 with n=m=2, first values uniform [0,1], H=4, L=D=delta=1.
Example of Corollary G.19. This is a different law from the all-unit uniform benchmark.
"""
import sys
from sympy import Rational as Q
from uniform_region import sign, positive, parse


def separated(t, v, model):
    """Return adjusted scores, integral assignment by row and total charges by bidder."""
    if model not in ("additive", "unit"):
        raise ValueError("model must be additive or unit")
    x, y = t
    z, h = v
    if any(sign(a)<0 or sign(a-1)>0 for a in (x,y,z)) or sign(h-4)<0 or sign(h-5)>0:
        raise ValueError("Expected x, y, z in [0,1], h in [4,5]")
    if model == "unit":
        scores = ((2*x-1, y), (z, 2*h-5))
        if sign(x-Q(1,2))>0:
            return scores, ((1,0), (0,1)), (Q(1,2),4)
        return scores, ((0,0), (0,1)), (0,4)
    scores = ((2*x-1, y), (positive(2*z-1), h-2*(5-h) if sign(z-Q(1,2))<0 else h))
    if sign(x-Q(1,2))>0 and sign(x-z)>=0:
        return scores, ((1,0), (0,1)), (Q(1,2)+positive(z-Q(1,2)),4)
    if sign(z-Q(1,2))>0:
        return scores, ((0,0), (1,1)), (0,4+Q(1,2)+positive(x-Q(1,2)))
    return scores, ((0,0), (0,1)), (0,4)


if __name__ == "__main__":
    if len(sys.argv) != 6:
        raise SystemExit("Usage: python separated.py additive|unit x y z h")
    x,y,z,h = map(parse, sys.argv[2:])
    for name, result in zip(("scores","assignments","charges"),
                            separated((x,y),(z,h),sys.argv[1])):
        print(name, result)
