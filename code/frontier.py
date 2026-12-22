"""One-lottery frontier on iid labels 1,4,5. Standard library only."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import gzip,json
assert __debug__
T=list(product([1,4,5],repeat=2))
V=list(product(T,repeat=2))
idx={v:k for k,v in enumerate(V)}
def var(v,i,j):return 6*idx[v]+3*i+j
C=[0]*486
def build():
    for v in V:
        for j in range(2):
            yield {var(v,i,j):1 for i in range(2)},1
        for i,t in enumerate(v):
            for j in range(2):
                C[var(v,i,j)]=t[j]
            C[var(v,i,2)]=-1
            for r in T:
                if r==t:continue
                w=v[:i]+(r,)+v[i+1:]
                row={var(v,i,2):-1,var(w,i,2):1}
                row.update({var(w,i,j):t[j]-r[j] for j in range(2)})
                yield row,0
base=list(build())
low,high=(4,1),(5,1)
def check(path):
    d=json.loads(gzip.decompress(path.read_bytes()))
    x=list(map(Q,d['primal']))
    assert len(x)==486 and min(x)>=0
    for row,b in base:
        assert sum(x[k]*a for k,a in row.items())<=b
    frac=0
    for v in V:
        frac+=any(x[var(v,i,j)].denominator>1 for i,j in product(range(2),repeat=2))
        for i,t in enumerate(v):
            assert sum(t[j]*x[var(v,i,j)] for j in range(2))>=x[var(v,i,2)]
    assert frac==1 and sum(a*z for a,z in zip(C,x))==Q(1840,3)
    for sign,bound in [(1,1840),(-1,1822)]:
        extra={var((low,high),1,1):sign,var((high,low),0,1):sign}
        rows=base+[(extra,min(0,sign))]
        slack=[-a for a in C]
        upper=0
        for k,y in d[str(sign)]:
            w=Q(y)
            assert w>=0 and 0<=k<len(rows)
            row,b=rows[k]
            upper+=w*b
            for i,a in row.items():slack[i]+=w*a
        assert min(slack)>=0 and upper==Q(bound,3)
    print('unequally spaced two-by-two one-lottery optimum 1840/1215')
if __name__=='__main__':
    check(Path(__file__).resolve().parents[1]/'certificates'/'frontier.json.gz')
