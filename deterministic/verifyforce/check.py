"""Integer certificate for a single ordered bidder and good. No optimizer needed."""
from array import array
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import ctypes as ct
import sys,zlib

here=Path(__file__).resolve().parent
N=36
D=10**8
K=8
if len(sys.argv)!=2 or sys.argv[1] not in ['path','path-audit']:
    raise SystemExit("run python3 check.py path    or    python3 check.py path-audit")
lib=ct.CDLL(str(here/(sys.argv[1]+'.so')))
lib.path.argtypes=[ct.c_int]*4+[ct.c_void_p]
lib.path.restype=ct.c_int64
def read(name,count):
    a=array('i')
    a.frombytes(zlib.decompress((here/name).read_bytes()))
    if a.itemsize!=4 or len(a)!=count: raise ValueError("length")
    if sys.byteorder!='little': a.byteswap()
    return a

def base(i,j):
    if i==0:return 0
    z=F(1,i) if j<i else F(i,j*(j+1))
    raw=D*(F(3*i,2*N)-N*z/2)
    return -((-raw.numerator)//raw.denominator)
B=[[base(i,j) for j in range(N)] for i in range(N+1)]
T=[read('field%d.z'%u,(N-1)**2*N**2) for u in (0,1)]
L=read('charges.z',N**4)
def index(i,j,k,l):
    return ((i*N+j)*N+k)*N+l
def price(u,g):
    data=T[u]
    def h(i,j,k,l):
        if min(i,j)==0 or max(i,j)==N:return 0
        return data[(((i-1)*(N-1)+j-1)*N+k)*N+l]
    def pair(i,j,k,l):
        if g==0:
            x=B[i][j]+h(i,j+1,k,l)-h(i,j,k,l)
            y=B[i+1][j]+h(i+1,j+1,k,l)-h(i+1,j,k,l)
            d=-L[index(i,j,k,l)] if u==0 else 0
        else:
            x=B[j][i]-h(i+1,j,k,l)+h(i,j,k,l)
            y=B[j+1][i]-h(i+1,j+1,k,l)+h(i,j+1,k,l)
            d=L[index(i,j,k,l)] if u==0 else 0
        if y<x:return x+y+d,x+y+d
        return 2*x+d,2*y+d
    return pair

def verify():
    edge=[0,0,0]
    low=0
    for i,j,k,l in product(range(N),repeat=4):
        c=L[index(i,j,k,l)]
        if c<0 or (c and (k<24 or k+l<48)):raise ValueError('invalid charge')
        if l<16:low+=c
        if i==35:edge[0]+=c
        if k==24:edge[1]+=c
        if k+l==48:edge[2]+=c
    print("Maximum charge numerator",max(L),"edge sums",edge,"low sum",low,flush=True)
    total=0
    for g in range(2):
        f,p=price(0,g),price(1,g)
        for j,l in product(range(N),repeat=2):
            row=array('q')
            for i,k in product(range(N),repeat=2):
                if g==0:
                    row.extend(f(i,j,k,l))
                    row.extend(p(k,l,i,j))
                else:
                    row.extend(f(j,i,l,k))
                    row.extend(p(l,k,j,i))
            if row.itemsize!=8 or 8*max(max(row),-min(row))*K*(N*K)**2>=2**63:
                raise ArithmeticError('overflow risk')
            total+=sum(lib.path(N,K,a,b,row.buffer_info()[0]) for a,b in product(range(2),repeat=2))
        print('Cumulative numerator after item',g+1,total,flush=True)
    den=8*D*N**4*K**3
    print('Corrected upper bound',total,'/',den)
    r=F(total,den)
    for eps,required in [(F(0),F(20,10**6)),(F(1,2000),F(1,10**7))]:
        margin=F(87697798291547,10**14)-r-eps*F(sum(edge),2*D*N**3)
        if margin<=required*F(max(L),2*D):raise ValueError('insufficient margin')
        print('PASS at',eps,'mass >',required)
    margin=F(87697798291547,10**14)-r-F(sum(edge),4000*2*D*N**3)-F(low,2*D*N**4)
    if margin<=F(1,10**6)*F(max(L),2*D):raise ValueError('low slice margin')
    print('PASS at 1/4000 above 4/9 mass > 1/1000000')
if __name__=='__main__':verify()
