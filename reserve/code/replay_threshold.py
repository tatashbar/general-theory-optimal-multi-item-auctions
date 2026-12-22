"""Independent ordered cells and Simpson polynomial integration."""
import struct,zlib,itertools,sys
from fractions import Fraction as F
from pathlib import Path
N,scale,s=36,10**8,10**10
path=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'certificates')
def vector(name,n):
    return struct.unpack('<'+'i'*n,zlib.decompress((path/name).read_bytes()))
size=N*(N-1)
rows=vector('newfield.z',size*(size-1)//2)
q=vector('prices.z',N**4)
def h(i,j,k,l):
    if min(i,j)==0 or max(i,j)==N:return 0
    v=(i-1)*N+k; w=(j-1)*N+l
    if v==w: return 0
    u,z=min(v,w),max(v,w)
    val=rows[u*(2*size-u-1)//2+z-u-1]
    return val if v<w else -val
from math import ceil
base=[[0]*N]+[[ceil(scale*(F(3*i,2*N) - F(N,2)*(F(1,i) if j<i else F(i,j*(j+1))))) for j in range(N)] for i in range(1,N+1)]
def price(i,j,k,l):
    return q[i*N**3+j*N**2+k*N+l]
def scores(i,j,k,l):
    d=price(i,j,k,l)
    if i+j>=28 and d+price(j,i,l,k)<0: raise AssertionError
    if d<0:
        assert (max(k,l)<23 and k+l<=27 and (i<24 or j>7)) or (i<23 and (l<=22 or k>7 and k+l>31))
    a=base[i][j]+h(i,j+1,k,l)-h(i,j,k,l)+d
    b=base[i+1][j]+h(i+1,j+1,k,l)-h(i+1,j,k,l)+d
    return (a+b,a+b) if a>b else (2*a,2*b)
def integral(a,b,c,d):
    lo=max(0,a,c); hi=max(0,b,d)
    if lo==hi: return hi*s
    left=b-a or 1; right=d-c or 1
    def f(t):
        return (min(b,t)-a if t<b else left)*(min(d,t)-c if t<d else right)
    def mid(t):
        return (t-2*a if t<2*b else 2*left)*(t-2*c if t<2*d else 2*right)
    cut=max(min(b,d),lo)
    value=(cut-lo)*(f(lo)+mid(lo+cut)+f(cut))+(hi-cut)*(f(cut)+mid(cut+hi)+f(hi))
    return s*hi-s*value//(6*left*right)
total=0
for i,j,k,l in itertools.product(range(N),repeat=4):
    total+=integral(*scores(i,j,k,l),*scores(k,l,i,j))
print(total,N**4*scale*s)
assert total==1471794429624923374898178
