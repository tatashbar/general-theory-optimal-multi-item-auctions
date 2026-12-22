"""Two universal score checks. All arithmetic on the verified path is integral or rational."""
from pathlib import Path
from array import array
from fractions import Fraction as Q
from itertools import product
import sys,zlib
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'previous'/'code'))
from check_upper import D,N,S,base,cost
assert __debug__ and (N,D,S)==(36,10**8,10**10)
L=10**6
A=Q(2,3)
Z=[(k,l) for k in range(N) for l in range(N) if k>=24 and l<k-6]
B=[[base(i,j) for j in range(N)] for i in range(N+1)]
def read(tag):
    a=array('i')
    a.frombytes(zlib.decompress((ROOT/'certificates'/(tag+'.z')).read_bytes()))
    if sys.byteorder!='little': a.byteswap()
    assert a.itemsize==4
    return a
def faces(i,j,H):
    return B[i][j]+H(i,j+1)-H(i,j),B[i+1][j]+H(i+1,j+1)-H(i+1,j)
def iron(a,b):
    return (a+b,a+b) if b<a else (2*a,2*b)
def up(q):return -(-q.numerator*10**12//q.denominator)
def check(q):
    print('Total ceiling',up(q),flush=True)
    assert q<Q(8769778,10000000)
def symmetric(tag='sym22',cut=22):
    a=read(tag)
    W=N*(N-1); M=len(Z)
    assert len(a)==M+W*(W-1)//2 and 0<=min(a[:M])<=max(a[:M])<=L
    h={key:t for key,t in zip(Z,a[:M])}
    def field(i,j,k,l):
        def H(i,j):
            if i in (0,N) or j in (0,N):return 0
            x=(i-1)*N+k;y=(j-1)*N+l
            if x==y:return 0
            r,s=sorted((x,y))
            v=a[M+r*(2*W-r-1)//2+s-r-1]
            return v if x<y else -v
        if (k,l) in h and i<cut and i+j+2<=42:return 0,0
        m=L-h.get((k,l),0)-h.get((l,k),0)
        x,y=iron(*faces(i,j,H))
        return m*x,m*y
    total=0
    for i,j,k,l in product(range(N),repeat=4):
        if (i,j)>(k,l):continue
        total+=(1 if i==k and j==l else 2)*cost(*field(i,j,k,l),*field(k,l,i,j))
    mass=Q(sum(h.values()),L*N**2)
    val=Q(total,D*L*S*N**4)
    print(tag,'field ceiling',up(val),'one mass',mass,flush=True)
    check(val+4*mass*Q(4977,10000))
def small():
    a=read('small')
    off=2*N*N
    assert len(a)==off+2*(N-1)**2*N*N and 0<=min(a[:off])<=max(a[:off])<=L
    # (original cell, lower offset, upper offset, length), in 50ths of one cell
    p=[(i,0,50,50) for i in range(N)]
    p[24:25]=[(24,0,3,3),(24,3,50,47)]
    def zone(z,w):return (z[0]>24 or z[0]==24 and z[1]==3) and w[0]<z[0]-7
    def factor(u,z,w):
        return a[(u*N+z[0])*N+w[0]] if zone(z,w) or zone(w,z) else 0
    mass=[0,0]
    for u,z,w in product(range(2),p,p):
        mass[int(u!=0 or not zone(z,w))]+=factor(u,z,w)*z[3]*w[3]
    m,b=[Q(v,L*(N*50)**2) for v in mass]
    def field(u,g,x,y,z,w):
        # The arguments always stay in physical order, including for the Y field.
        if u==0 and g==0 and zone(z,w) and x[0]<23 and x[0]+y[0]+2<=45:return 0,0
        M=L-factor(u,z,w)
        if g: x,y=y,x
        i,r,s,_=x; j=y[0]; k=z[0]; l=w[0]
        def H(i,j):
            if i in (0,N) or j in (0,N):return 0
            if g:i,j=j,i
            h=a[off+(((u*(N-1)+i-1)*(N-1)+j-1)*N+k)*N+l]
            return -h if g else h
        lo,hi=iron(*faces(i,j,H))
        return M*((50-r)*lo+r*hi),M*((50-s)*lo+s*hi)
    total=0
    for x,y,z,w in product(p,repeat=4):
        v=0
        for g in (0,1):
            v+=cost(*field(0,g,x,y,z,w),*field(1,g,z,w,x,y))
        total+=x[3]*y[3]*z[3]*w[3]*v
    val=Q(total,S*2*D*L*50*(N*50)**4)
    print('Small field ceiling',up(val),'masses',m,b,flush=True)
    for s in (Q(0),Q(17,200)):
        check(val+m*(Q(17,36)-s/3)+b*(Q(4977,10000)+s*Q(17,100)))
if __name__=='__main__':
    symmetric()
    small()
