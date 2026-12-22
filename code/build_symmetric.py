"""Search for an exact certificate by orbit reduction. The output expands all rows."""
from itertools import permutations,product
from fractions import Fraction as Q
from collections import defaultdict
import gzip,json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
import sys
n,m,b=map(int,sys.argv[1:4])
ts=list(product(range(1,b+1),repeat=m))
vs=list(product(ts,repeat=n)); index={v:j for j,v in enumerate(vs)}
group=list(product(permutations(range(n)),permutations(range(m))))
def transform(v,i,p):return tuple(tuple(v[k][j] for j in p) for k in i)
def classes():
    seen=set()
    for v in vs:
        if v in seen:continue
        orbit=set(transform(v,i,p) for i,p in group)
        seen.update(orbit)
        yield v
rep=list(classes())
pos={}
C=[]
for v in rep:
    for i,j in product(range(n),range(m+1)):
        if (v,i,j) in pos: continue
        k=len(C)
        equiv={(transform(v,s,t),s.index(i),t.index(j) if j!=m else m) for s,t in group}
        for h in equiv:pos[h]=k
        C.append(len(equiv)*(-v[i][j] if j<m else 1))
keys=[];rows=[];cols=[];data=[];rhs=[]
def add(key,co,lim):
    for i,t in co:
        if t:rows.append(len(keys));cols.append(i);data.append(t)
    keys.append(key);rhs.append(lim)
for v in rep:
    for j in range(m):add((v,j),[(pos[v,i,j],1) for i in range(n)],1)
    for i,t in enumerate(v):
        for r in ts:
            if r==t:continue
            w=v[:i]+(r,)+v[i+1:]
            add((v,i,r),[(pos[w,i,m],1),(pos[v,i,m],-1)]+[(pos[w,i,j],t[j]-r[j]) for j in range(m)],0)
A=coo_matrix((data,(rows,cols)),shape=(len(keys),len(C))).tocsr()
print('search',A.shape,flush=True)
res=linprog(C,A_ub=A,b_ub=rhs,method='highs-ipm' if b>=7 else 'highs-ds')
assert res.success
def rat(a):return Q(float(a)).limit_denominator(1000000)
print(-res.fun,rat(-res.fun),rat(-res.fun)/(len(vs)*b),flush=True)
primal=[str(rat(t)) for t in res.x]
out=[primal[pos[v,i,j]] for v in vs for i in range(n) for j in range(m+1)]
dual=defaultdict(Q)
prices=-res.ineqlin.marginals
if b>=8:
    # Search for an alternative dual supporting exactly the same upper bound.
    from scipy.sparse import vstack
    w=np.array([0 if len(k)==2 else 1+sum(abs(a-b) for a,b in zip(k[0][k[1]],k[2])) for k in keys])
    sol=linprog(w,A_ub=vstack([-A.T,coo_matrix(np.array([rhs]))]),b_ub=C+[round(-res.fun,7)],method='highs-ds')
    assert sol.success
    prices=sol.x
for row,y in zip(keys,-prices):
    if y>=-1.e-9:continue
    a=rat(-y)/len(group)
    v,i=row[:2]
    for s,p in group:
        k=index[transform(v,s,p)]
        if len(row)==2:key=k,p.index(i)
        else:key=k,s.index(i),ts.index(tuple(row[2][j] for j in p))
        dual[key]+=a
cert=dict(n=n,m=m,b=b,primal=out,dual=[[k,str(a)] for k,a in dual.items()])
path=Path(__file__).resolve().parents[1]/'certificates'/f'grid_{n}_{m}_{b}.json.gz'
path.write_bytes(gzip.compress(json.dumps(cert,separators=(',',':')).encode(),mtime=0))
from check_grids import check
check(path)
