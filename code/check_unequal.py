"""Rational primal and dual verification. Standard library, no solver."""
from fractions import Fraction as Q
import json, gzip
from itertools import product
from pathlib import Path
def check(path, integral):
    d=json.loads(gzip.decompress(path.read_bytes()))
    n,m,b=[d[k] for k in ('n','m','b')]
    assert (n,m,b)==(2,2,5)
    ts=list(product([1,4,5],repeat=m));vs=list(product(ts,repeat=n))
    it=iter(map(Q,d['integral' if integral else 'primal']))
    X={(v,i):[next(it) for _ in range(m+1)] for v in vs for i in range(n)}
    assert next(it,None) is None
    Y={(v,i):[-a for a in v[i]]+[1] for v in vs for i in range(n)}
    obj=upper=frac=0
    for v in vs:
        for j in range(m): assert sum(X[v,i][j] for i in range(n))<=1
        frac+=any(x.denominator>1 for i in range(n) for x in X[v,i][:-1])
        for i,t in enumerate(v):
            x=X[v,i]; assert min(x)>=0
            p=sum(a*c for a,c in zip(t,x))-x[m];assert p>=0
            obj+=p
            for r in ts:
                y=X[v[:i]+(r,)+v[i+1:],i]
                assert x[m]>=y[m]+sum((a-c)*e for a,c,e in zip(t,r,y))
    if integral:
        assert frac == 0 and obj == 613
        print('unequally spaced two-by-two deterministic revenue',Q(obj,b*len(vs)))
        return
    assert frac==2
    # Every row with positive weight binds at every optimum. Use sparse
    # rational elimination, storing the right-hand side with key -1.
    idx={v:k for k,v in enumerate(vs)}
    def var(v,i,j):
        return 6*idx[v]+3*i+j
    basis={}
    def reduce_row(r):
        while r and max(r) in basis:
            k=max(r)
            a=r[k]
            for j,t in basis[k].items():
                q=r.get(j,0)-a*t
                if q:
                    r[j]=q
                else:
                    r.pop(j,None)
        return r
    def equality(row):
        r=reduce_row({k:Q(q) for k,q in row.items() if q})
        if r:
            k=max(r)
            assert k>=0
            basis[k]={j:v/r[k] for j,v in r.items()}
    for key,value in d['dual']:
        a=Q(value);assert a>0
        assert 0<=key[0]<len(vs)
        v=vs[key[0]]
        if len(key)==2:
            j=key[1];assert 0<=j<m
            upper+=a
            equality({var(v,0,j):1,var(v,1,j):1,-1:1})
            for i in range(n):Y[v,i][j]+=a
        else:
            _,i,k=key;assert 0<=i<n and 0<=k<len(ts)
            r=ts[k];w=v[:i]+(r,)+v[i+1:]
            assert r!=v[i]
            row={var(v,i,m):-1,var(w,i,m):1}
            row.update({var(w,i,j):v[i][j]-r[j] for j in range(m)})
            equality(row)
            Y[v,i][m]-=a;Y[w,i][m]+=a
            for j in range(m):Y[w,i][j]+=a*(v[i][j]-r[j])
    assert min(min(y) for y in Y.values())>=0 and obj==upper==Q(1841,3)
    for (v,i),slacks in Y.items():
        for j,w in enumerate(slacks):
            if w>0:
                equality({var(v,i,j):1})
    low,high=(4,1),(5,1)
    target={var((low,high),1,1):1,var((high,low),0,1):1}
    assert reduce_row(target)=={-1:-Q(1,3)}
    print('unequally spaced two-by-two unrestricted revenue',Q(obj,b*len(vs)),
          'minimum fractional profiles',frac,'/',len(vs))
if __name__=='__main__':
    assert __debug__
    path=Path(__file__).resolve().parents[1]/'certificates'/'unequal_2_2.json.gz'
    check(path,False)
    check(path,True)
