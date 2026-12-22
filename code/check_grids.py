"""Rational primal and dual verification. Standard library, no solver."""
from fractions import Fraction as Q
import json, gzip
from itertools import product
from pathlib import Path
def check(path):
    d=json.loads(gzip.decompress(path.read_bytes()))
    n,m,b=[d[k] for k in ('n','m','b')]
    ts=list(product(range(1,b+1),repeat=m));vs=list(product(ts,repeat=n))
    it=iter(map(Q,d['primal']))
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
    for key,value in d['dual']:
        a=Q(value);assert a>=0
        assert 0<=key[0]<len(vs)
        v=vs[key[0]]
        if len(key)==2:
            j=key[1];assert 0<=j<m
            upper+=a
            for i in range(n):Y[v,i][j]+=a
        else:
            _,i,k=key;assert 0<=i<n and 0<=k<len(ts)
            r=ts[k];w=v[:i]+(r,)+v[i+1:]
            Y[v,i][m]-=a;Y[w,i][m]+=a
            for j in range(m):Y[w,i][j]+=a*(v[i][j]-r[j])
    assert min(min(y) for y in Y.values())>=0 and obj==upper
    print('finite grid',n,m,b,'value',Q(obj,b*len(vs)),'fractional profiles in witness',frac,'/',len(vs))
if __name__=='__main__':
    assert __debug__
    for f in sorted((Path(__file__).resolve().parents[1]/'certificates').glob('grid*.gz')):check(f)
