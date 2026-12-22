"""Exact verification of the threshold exclusion. CPython standard library."""
from pathlib import Path
from itertools import product
from array import array
import zlib, sys
base=Path(__file__).resolve().parents[1]/'certificates'
sys.path.insert(0,str(base.parent/'previous'/'code'))
import check_upper as u
n,D,S=u.N,u.D,u.S
if (n,D,S)!=(36,10**8,10**10):
    raise ArithmeticError("wrong scale")

def numbers(file,m):
    a=array('i')
    a.frombytes(zlib.decompress((base/file).read_bytes()))
    if sys.byteorder!='little': a.byteswap()
    if a.itemsize!=4 or len(a)!=m: raise ValueError("bad data")
    return a
def field():
    W=n*(n-1)
    it=iter(numbers('newfield.z',W*(W-1)//2))
    h=[array('q',[0])*(W+2*n) for i in range(W+2*n)]
    for i in range(n,W+n):
        for j in range(i+1,W+n):
            h[i][j]=next(it)
            h[j][i]=-h[i][j]
    return u.raw(h)
H=field()
prices=numbers('prices.z',n**4)
def index(i,j,k,l):
    return ((i*n+j)*n+k)*n+l
def banned(i,j,k,l):
    if i<23 and (l<23 or (k>=8 and k+l>=32)): return True
    return k<23 and l<23 and k+l<=27 and (i<24 or j>=8)
def score(i,j,k,l):
    a,b=H(i,j,k,l)
    q=prices[index(i,j,k,l)]
    if q<0 and not banned(i,j,k,l): raise ValueError("negative singleton")
    if i+j>=28 and q+prices[index(j,i,l,k)]<0: raise ValueError("negative bundle")
    return a+2*q,b+2*q
total=0
for i,j,k,l in product(range(n),repeat=4):
    if (i,j)>(k,l): continue
    total+=(1 if (i,j)==(k,l) else 2)*u.cost(*score(i,j,k,l),*score(k,l,i,j))
den=n**4*D*S
print("Conditional certificate",total,"/",den)
if total*1000000>=876908*den:
    raise ArithmeticError("failed threshold exclusion")
