"""Optional floating point search. Accept results only after check_grids.py."""
from itertools import product
from fractions import Fraction
import numpy as np
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
from pathlib import Path
import json, sys, gzip
root=Path(__file__).resolve().parents[1]/'certificates'
def calc(n,m,b):
    ts=list(product(range(1,b+1),repeat=m))
    vs=list(product(ts,repeat=n))
    index={v:k for k,v in enumerate(vs)}
    def pos(v,i,j):return (index[v]*n+i)*(m+1)+j
    c=np.zeros(len(vs)*n*(m+1))
    rows=[]; cols=[]; data=[]; rhs=[]; keys=[]
    def add(key,row,lim):
        for j,t in row:
            if t:
                rows.append(len(rhs));cols.append(j);data.append(t)
        rhs.append(lim);keys.append(key)
    for k,v in enumerate(vs):
        for j in range(m):add([k,j],[(pos(v,i,j),1) for i in range(n)],1)
        for i,t in enumerate(v):
            for j in range(m): c[pos(v,i,j)]=-t[j]
            c[pos(v,i,m)]=1 # utilities in units 1/b
            for l,r in enumerate(ts):
                if r==t:continue
                w=v[:i]+(r,)+v[i+1:]
                add([k,i,l],[(pos(w,i,m),1),(pos(v,i,m),-1)]+[(pos(w,i,j),t[j]-r[j]) for j in range(m)],0)
    A=coo_matrix((data,(rows,cols)),shape=(len(rhs),len(c))).tocsr()
    z=linprog(c,A_ub=A,b_ub=rhs,method='highs-ds',options={'presolve':True})
    assert z.success
    def rat(a):return str(Fraction(float(a)).limit_denominator(100000))
    cert=dict(n=n,m=m,b=b,primal=[rat(t) for t in z.x],dual=[[keys[k],rat(-y)] for k,y in enumerate(z.ineqlin.marginals) if -y>1e-9])
    path=root/f'grid_{n}_{m}_{b}.json.gz'
    path.write_bytes(gzip.compress(json.dumps(cert,separators=(',',':')).encode(),mtime=0))
    print(n,m,b,-z.fun/len(vs)/b, max(abs(z.x[::m+1]-np.round(z.x[::m+1]))),flush=True)
if __name__=='__main__': calc(*map(int,sys.argv[1:]))
