"""Exact enumeration for A_b or W_b(lambda). Exponential even for small inputs.
No solver required. Use determinant vertex enumeration for penalized grid values.
"""
from itertools import product,combinations
from fractions import Fraction as F
from scores import Engine,dot
from lift import reduce_matrix
def det_bound(n,m,b):
    E=Engine(n,m,b,1)
    best=F(0)
    for schedule in product(range(n+1),repeat=m*E.P):
        X={(v,i):tuple(F(schedule[k*m+j]==i) for j in range(m)) for k,v in enumerate(E.vs) for i in range(n)}
        _,eta,U=E.oracle(X)
        if not eta:best=max(best,E.inner(E.V,X)-sum(U.values())/E.P)
    return best
def penalized(n,m,b,lam):
    # Enumerate vertices of the original grid feasible region.
    # Integral profiles of any point lie on faces fixed at 0 or 1.
    # Some vertex of the resulting face has at least its revenue and no greater cost.
    E=Engine(n,m,b,1)
    dim=(m+1)*E.P*n
    ids={key:(m+1)*k for k,key in enumerate(E.V)}
    rows=[]
    def add(terms,cap=0):
        row=[0]*dim
        for idx,val in terms:row[idx]+=val
        rows.append(row+[cap])
    for k in range(dim):add([(k,-1)])
    for v in E.vs:
        for j in range(m):add([(ids[v,i]+j,1) for i in range(n)],1)
    for g in E.groups:
        for a,key in enumerate(g):
            r=ids[key]
            add([(r+m,1)]+[(r+j,-x) for j,x in enumerate(E.ts[a])])
            for z,other in enumerate(g):
                if z==a: continue
                add([(r+m,1),(ids[other]+m,-1)]+[(r+j,x) for j,x in enumerate(E.diff[a][z])])
    best=F(0)
    for sub in combinations(rows,dim):
        M,r,_=reduce_matrix(sub,dim)
        if r<dim:continue
        w=[row[-1] for row in M]
        if any(dot(row,w)>row[-1] for row in rows):continue
        rev=sum(dot(E.V[k],w[h:h+m])-w[h+m] for k,h in ids.items())
        frac=sum(any(0<w[ids[v,i]+j]<1 for i in range(n) for j in range(m)) for v in E.vs)
        best=max(best,(rev-F(lam)*frac)/E.P)
    return best
if __name__=='__main__':
    assert __debug__
    assert det_bound(1,1,2)==penalized(1,1,2,2)==F(1,2)
    assert det_bound(2,1,2)==F(3,4)
    assert det_bound(1,2,2)==F(9,8)
    print('Deterministic walk enumeration and penalized vertex test passed.')
