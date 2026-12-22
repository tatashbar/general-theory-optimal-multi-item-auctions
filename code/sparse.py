"""Additional mod 2 checks on a single expanded grid dual. Use after check_grids."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import gzip,json,sys
assert __debug__
def inspect(path):
    d=json.loads(gzip.decompress(path.read_bytes()))
    n,m,b=(d[z] for z in ('n','m','b'))
    ts=list(product(range(1,b+1),repeat=m)); vs=list(product(ts,repeat=n))
    V={v:idx for idx,v in enumerate(vs)}
    Y={(v,i):[-a for a in v[i]]+[1] for v in vs for i in range(n)}
    def var(v,i,j):return (V[v]*n+i)*(m+1)+j+1
    for key,a in d['dual']:
        v=vs[key[0]];a=Q(a);assert a>0
        if len(key)==2:
            for i in range(n):Y[v,i][key[1]]+=a
        else:
            _,i,k=key;r=ts[k];w=v[:i]+(r,)+v[i+1:]
            Y[v,i][m]-=a;Y[w,i][m]+=a
            for j in range(m):Y[w,i][j]+=a*(v[i][j]-r[j])
    basis={}
    def rows():
        for (v,i),y in Y.items():
            for j,t in enumerate(y):
                if t>0:yield {var(v,i,j)}
        for key,a in d['dual']:
            v=vs[key[0]]
            if len(key)==2:
                yield {0}|{var(v,i,key[1]) for i in range(n)}
            else:
                _,i,k=key;r=ts[k];w=v[:i]+(r,)+v[i+1:]
                yield {var(v,i,m)}^{var(w,i,m)}^{var(w,i,j) for j in range(m) if (v[i][j]-r[j])%2}
    for u in rows():
        while u:
            k=max(u)
            if k==0:return 'contradiction at rank '+str(len(basis))
            if k not in basis:
                basis[k]=u;break
            u^=basis[k]
    return 'inconclusive'
for f in sys.argv[1:]:
    print(Path(f).name,inspect(Path(f)),flush=True)
