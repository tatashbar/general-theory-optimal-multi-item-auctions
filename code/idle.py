"""Rule out every integral optimum for the 3-bidder 3-item 3-point grid.
Run check_grids.py and parity.py for the two inputs to this corollary.
Only deterministic menus and capacity multipliers are used here.
"""
from fractions import Fraction as Q
from itertools import product
from math import lcm
from pathlib import Path
import gzip
import json

assert __debug__
root = Path(__file__).resolve().parents[1] / "certificates"
d = json.loads(gzip.decompress((root / "grid_3_3_3.json.gz").read_bytes()))
assert (d["n"], d["m"], d["b"]) == (3, 3, 3)
T = list(product(range(1, 4), repeat=3))
B = list(product(range(2), repeat=3))
V = [[sum(x*y for x, y in zip(t, a)) for a in B] for t in T]
L = len(T)**2
weights = [(k, Q(w)) for k, w in d["dual"] if len(k) == 2]
scale = lcm(*(q.denominator for _, q in weights))
price = [[0]*3 for _ in range(L * len(T))]
for (k, j), q in weights:
    price[k][j] += int(scale*q)
assert sum(map(sum, price[:L])) == 4470 * scale

def menus():
    # The price of every bundle a is max_t(v(t,a)-U(t)), hence
    # lies between its cardinality and three times its cardinality.
    for p in product(*(range(sum(a), 3*sum(a)+1) for a in B)):
        if all(p[j] > V[0][j] for j in range(1,8)):
            continue
        u = [max(v-q for v, q in zip(row, p)) for row in V]
        if any(max(row[j]-y for row,y in zip(V,u)) != p[j] for j in range(8)):
            continue
        # Require that the lowest type receives a nonempty bundle.
        yield [[(j, scale*p[j]) for j in range(int(k == 0), 8)
                if row[j] - p[j] == u[k]] for k, row in enumerate(V)]

candidates = list(menus())
assert len(candidates) == 267
profile = list(product(range(len(T)), repeat=3))
index = {v: k for k, v in enumerate(profile)}
worst = None
for i in range(3):
    assert sum(sum(price[k]) for k, v in enumerate(profile)
               if v[i] == 0 and v.count(0) == 1) == 4240 * scale
    for z in product(range(len(T)), repeat=2):
        cost = [[sum(x*y for x, y in zip(price[index[z[:i]+(k,)+z[i:]]], a))
                 for a in B] for k in range(len(T))]
        best = max(sum(max(q-row[j] for j, q in options)
                       for row, options in zip(cost, menu))
                   for menu in candidates)
        assert best <= -9*scale, (i, z, best)
        worst = best if worst is None else max(worst, best)
# One-buyer padding auction, taking the highest price among utility ties.
p = [0, 3, 4, 5]
assert sum(max((v-p[sum(a)], p[sum(a)]) for a,v in zip(B,row))[1]
           for row in V) == 115
print('3 x 3 grid, lowest type active:', len(candidates), 'menus,', 3*L,
      'slices, maximum net', Q(worst, scale), 'two-active prices 4240')
