"""Exact deterministic optimum on the two-bidder eight-point grid.
Run check_grids.py first. No floating arithmetic or solver is used.
"""
from fractions import Fraction as Q
from itertools import product
from math import lcm
from pathlib import Path
import json
import gzip

assert __debug__
root = Path(__file__).resolve().parents[1] / "certificates"
d = json.loads(gzip.decompress((root / "grid_2_2_8.json.gz").read_bytes()))
assert (d["n"], d["m"], d["b"]) == (2, 2, 8)
weights = [(k,Q(w)) for k,w in d["dual"] if len(k)==2]
scale = lcm(*(w.denominator for _,w in weights))
price = [[0]*2 for _ in range(4096)]
for (k,j),w in weights:
    price[k][j] += int(w*scale)
assert sum(map(sum,price)) == 34652*scale
budget = 6*scale
cost = [[0,y,x,x+y] for x,y in price]
V = [[0,b,a,a+b] for a,b in product(range(1,9),repeat=2)]

# Each menu stores the (bundle, price) options tying for utility at each type.
menus = []
for p in product([0],range(1,9),range(1,9),range(2,17)):
    u = [max(v-q for v,q in zip(row,p)) for row in V]
    if any(max(row[j]-y for row,y in zip(V,u))!=p[j] for j in range(4)):
        continue
    menus.append([[(j,scale*p[j]) for j in range(4) if row[j]-p[j]==y]
                  for row,y in zip(V,u)])
assert len(menus)==344

# Sites 0,...,63 are bidder one's slices, 64,...,127 bidder two's.
U,M,N = [],[],[]
for i in range(128):
    c = cost[i::64] if i<64 else cost[64*(i-64):64*(i-63)]
    u,m,n = [],[],[]
    for menu in menus:
        net = [max(q-row[j] for j,q in choices) for row,choices in zip(c,menu)]
        deficit = -sum(net)
        assert deficit>=0
        if deficit<=budget:
            u.append(deficit)
            m.append(menu)
            n.append(net)
    U.append(u)
    M.append(m)
    N.append(n)

def joint(i,j,x,y):
    # Bidder one's rival is i, bidder two's rival is j-64.
    return max(((p+q,h,k) for h,p in M[i][x][j-64] for k,q in M[j][y][i]
                if h&k==0),default=None)

def loss(i,j,x,y):
    pair = joint(i,j,x,y)
    if pair is None:
        return budget+1
    value = cost[(j-64)*64+i][-1] + N[i][x][j-64] + N[j][y][i] - pair[0]
    assert value>=0
    return min(value,budget+1)

# Removing a weakly dominated option preserves the minimum of the
# capped problem. Update the lists immediately, never removing mutual
# substitutes simultaneously.
def dominate(D,neighbors):
    changed = False
    for i,opts in enumerate(D):
        if len(opts)<2:
            continue
        for x in opts:
            for y in D[i]:
                if x==y:
                    continue
                difference = U[i][y]-U[i][x]
                for j,A in neighbors[i].items():
                    difference += max(A[y][z]-A[x][z] for z in D[j])
                if difference<=0:
                    D[i] = tuple(k for k in D[i] if k!=x)
                    changed = True
                    break
    return changed

D = [tuple(range(len(u))) for u in U]
# First remove choices that cannot be used even at a single profile.
for i,j in product(range(64),range(64,128)):
    a = [x for x in D[i] if any(U[i][x]+U[j][y]+loss(i,j,x,y)<=budget for y in D[j])]
    b = [y for y in D[j] if any(U[i][x]+U[j][y]+loss(i,j,x,y)<=budget for x in a)]
    D[i],D[j] = tuple(a),tuple(b)

edges = []
neighbors = [{} for _ in D]
for i,j in product(range(64),range(64,128)):
    A = {x:{y:loss(i,j,x,y) for y in D[j]} for x in D[i]}
    if any(any(row.values()) for row in A.values()):
        edges.append((i,j,A))
        neighbors[i][j] = A
        neighbors[j][i] = {y:{x:A[x][y] for x in D[i]} for y in D[j]}

def reduce(D,limit):
    while True:
        # Project row minima, then column minima of the remainders,
        # from each pair cost to its two unary costs.
        unary = [{x:U[i][x] for x in opts} for i,opts in enumerate(D)]
        residual = []
        for i,j,A in edges:
            col = dict.fromkeys(D[j],budget+1)
            row = {}
            for x in D[i]:
                line = A[x]
                r = row[x] = min(line[y] for y in D[j])
                unary[i][x] += r
                for y in D[j]:
                    col[y] = min(col[y],line[y]-r)
            for y in D[j]:
                unary[j][y] += col[y]
            residual.append((i,j,A,row,col))
        base = 0
        for u in unary:
            a = min(u.values())
            base += a
            for x in u:
                u[x] -= a
        if base>limit:
            return None
        # Lower bound conditional on a single site choice. Each neighbor
        # occurs only once in this bound.
        penalty = [u.copy() for u in unary]
        degree = [0]*len(D)
        for i,j,A,row,col in residual:
            right = dict.fromkeys(D[j],None)
            active = False
            for x in D[i]:
                best = None
                for y in D[j]:
                    c = A[x][y]-row[x]-col[y]
                    if c:
                        active = True
                    v,w = c+unary[j][y],c+unary[i][x]
                    if best is None or v<best:
                        best = v
                    if right[y] is None or w<right[y]:
                        right[y] = w
                penalty[i][x] += best
            for y in D[j]:
                penalty[j][y] += right[y]
            if active:
                degree[i] += 1
                degree[j] += 1
        changed = False
        for i,opts in enumerate(D):
            keep = tuple(x for x in opts if base+penalty[i][x]<=limit)
            if not keep:
                return None
            if keep!=opts:
                D[i] = keep
                changed = True
        if not changed and not dominate(D,neighbors):
            return degree,penalty

def search(D,limit):
    global visits
    visits += 1
    result = reduce(D,limit)
    if result is None:
        return None
    degree,penalty = result
    free = [i for i,d in enumerate(D) if len(d)>1]
    if not free:
        return [d[0] for d in D]
    i = max(free,key=lambda i:Q(degree[i],len(D[i])))
    for x in sorted(D[i],key=penalty[i].get):
        child = D.copy()
        child[i] = (x,)
        solution = search(child,limit)
        if solution is not None:
            return solution
    return None

assert reduce(D,budget) is not None
edges = [(i,j,A) for i,j,A in edges if any(A[x][y] for x in D[i] for y in D[j])]
visits = 0
assert search(D.copy(),5*scale) is None
print('eight-point deterministic loss exceeds 5, search nodes',visits)
visits = 0
choice = search(D.copy(),budget)
assert choice is not None
revenue = 0
for i,j in product(range(64),range(64,128)):
    pair = joint(i,j,choice[i],choice[j])
    assert pair is not None
    revenue += pair[0]
assert revenue==34646*scale
print('eight-point deterministic revenue',Q(revenue,scale*32768),
      'gap',Q(6,32768),'witness search nodes',visits)
