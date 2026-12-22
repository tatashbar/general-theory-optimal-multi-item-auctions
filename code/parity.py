from pathlib import Path
assert __debug__
from itertools import permutations,product
import gzip,json
from fractions import Fraction as Q
n=2;m=3;b=3
d=json.loads(gzip.decompress((Path(__file__).resolve().parents[1]/'certificates/grid_2_3_3.json.gz').read_bytes()))
ts=list(product(range(1,b+1),repeat=m));vs=list(product(ts,repeat=n))
Y={(v,i):[-a for a in v[i]]+[1] for v in vs for i in range(n)}
def var(v,i,j):return (index[v]*2+i)*4+j
index={v:k for k,v in enumerate(vs)}
eqs=[]
for key,value in d['dual']:
    a=Q(value);assert a>0
    v=vs[key[0]]
    if len(key)==2:
        j=key[1]
        for i in range(n):Y[v,i][j]+=a
        eqs.append(([(v,i,j,1) for i in range(n)],1))
    else:
        _,i,k=key
        r=ts[k];w=v[:i]+(r,)+v[i+1:]
        Y[v,i][m]-=a;Y[w,i][m]+=a
        for j in range(m):Y[w,i][j]+=a*(v[i][j]-r[j])
        eqs.append(([(v,i,m,-1),(w,i,m,1)]+[(w,i,j,v[i][j]-r[j]) for j in range(m)],0))
for (v,i),y in Y.items():
    for j,t in enumerate(y):
        if t>0:eqs.append(([(v,i,j,1)],0))
basis={};nvar=8*729
for f in range(2):
 for perm in permutations(range(m)):
    V={v:tuple(tuple(v[i^f][j] for j in perm) for i in range(n)) for v in vs}
    for eq,c in eqs:
        u=c
        for v,i,j,a in eq:
            if a%2:u^=1<<(var(V[v],i^f,perm.index(j) if j<m else m)+1)
        while u>1:
            k=u.bit_length()
            if k not in basis:basis[k]=u;break
            u^=basis[k]
        if u==1: print('Parity contradiction found. Relabelling',f,perm,'rank',len(basis));raise SystemExit(0)
raise ValueError('Missing contradiction')
