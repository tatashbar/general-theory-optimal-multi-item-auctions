"""Standard-library proof checker, Python 3.12. No solver and no floats."""
from array import array
import sys,zlib
from pathlib import Path
from math import prod
from itertools import product

N=36
D=10**8
S=10**10

def unpack():
    W=N*(N-1)
    v=array('i')
    v.frombytes(zlib.decompress((Path(__file__).resolve().parents[1]/'certificates'/'stream.z').read_bytes()))
    if sys.byteorder!='little': v.byteswap()
    if v.itemsize!=4 or len(v)!=W*(W-1)//2:
        raise ValueError('wrong size')
    # Row (i,k), column (j,l), for stream H at own vertex i,j
    # and rival cell k,l. Boundary rows and columns are zero.
    H=[array('q',[0])*(W+2*N) for _ in range(W+2*N)]
    it=iter(v)
    for a in range(N,W+N):
        for b in range(a+1,W+N):
            t=next(it)
            H[a][b]=t
            H[b][a]=-t
    return H

def base(i,j):  # ceil(D times radial face mean)
    if not i: return 0
    u,v=(1,i) if j<i else (i,j*(j+1))
    return -((N*N*u-3*i*v)*D//(2*N*v))

def raw(H):
    B=[[base(i,j) for j in range(N)] for i in range(N+1)]
    def endpoints(i,j,k,l):
        a=i*N+k; b=j*N+l
        x=B[i][j]+H[a][b+N]-H[a][b]
        y=B[i+1][j]+H[a+N][b+N]-H[a+N][b]
        return (x+y,x+y) if y<x else (2*x,2*y)
    return endpoints

def cost(a,b,c,d):
    # Ceiling on the S lattice of E max(0,U[a,b],U[c,d]).
    # Subtract the CDF product integral from the upper endpoint.
    if b<d: a,b,c,d=c,d,a,b
    if b<=0: return 0
    L=max(0,a,c)
    if L>=b: return S*b
    t=max(L,d)
    # integral on [t,b], where the second CDF is one
    num=(b-t)*(b+t-2*a)
    den=2*(b-a)
    if d>L: # on [L,d] both are linear
        w=d-L
        num=num*3*(d-c)+w*(6*(L-a)*(L-c)+3*w*(2*L-a-c)+2*w*w)
        den*=3*(d-c)
    return S*b-(S*num//den)

def verify():
    F=raw(unpack())
    total=0
    for i,j,k,l in product(range(N),repeat=4):
        if (i,j)>(k,l): continue
        total+=(1 if (i,j)==(k,l) else 2)*cost(*F(i,j,k,l),*F(k,l,i,j))
    # two identical item contributions, endpoint unit 1/(2D)
    denom=D*S*N**4
    print('Upper =',total,'/',denom)
    print('Ceiling in units of 10^-14 =', -(-total*10**14//denom))
    if total*1000000>=878000*denom: raise ValueError('bound too large')
    return total,denom
if __name__=='__main__':verify()
