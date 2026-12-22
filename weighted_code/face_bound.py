"""Outward rational bounds for the two heterogeneous small examples.

The winner on each item is chosen by comparing one own-coordinate virtual
value with the other bidder's physical value. This gives a bound even when
the winners alone are not jointly implementable. Feasible prices give a floor.
"""
from fractions import Fraction as F
from math import floor


def distribution(s,t):
    return t+s*(t*t-t)


def upper_item(w, s, r, b):
    # Strong type 1+w*y, weak type z, each normalized to [0,1].
    # For s>0, the virtual value is strictly increasing.
    assert 0 < s < 1 and -1 < r < 1
    ans = F(0)
    for j in range(1,b+1):
        y = F(j,b)
        p = distribution(s,y)-distribution(s,F(j-1,b))
        phi = 1+w*y-w*(1-distribution(s,y))/(1+s*(2*y-1))
        a = min(F(1),max(F(0),phi))
        mean_tail = (1-r)*(1-a*a)/2+2*r*(1-a**3)/3
        ans += p*(phi*distribution(r,a)+mean_tail)
    return ans


def posted(w,s,r,b,matching):
    rev, z = max((F(k,b)*(1-distribution(r,F(k,b))), F(k,b)) for k in range(b+1))
    if matching:
        rev = 0
        z = None
    # A designated strong buyer receives the first offer on each good.
    def take(y):
        p = 1+w*y
        fail = distribution(s,y)
        return p*(1-fail)+fail*rev, p
    val, p = max(take(F(j,b)) for j in range(b+1))
    return val, p, z


if __name__ == '__main__':
    items = [(1, F(1,4), -F(1,5)), (2, F(1,6), -F(1,8))]
    b = 1024
    upper = sum(upper_item(*a,b) for a in items)
    for matching in (False,True):
        ans = [posted(*a,b,matching) for a in items]
        lower = sum(t[0] for t in ans)
        print('unit demand',matching, 'price grid',b, 'posted menus',ans)
        print("certified millionths", floor(lower*10**6), -floor(-upper*10**6))
        assert 2 < lower < upper < 4
