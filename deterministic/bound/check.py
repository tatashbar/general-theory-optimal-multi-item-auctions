"""Integer certificate for a single ordered bidder and both goods. No optimizer needed."""
from array import array
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import sys,zlib

here=Path(__file__).resolve().parent
N=36
D=10**8
sys.path.insert(0,str(here.parent/'corner'))
from check_upper import cost, S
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
            d=0
        else:
            x=B[j][i]-h(i+1,j,k,l)+h(i,j,k,l)
            y=B[j+1][i]-h(i+1,j+1,k,l)+h(i,j+1,k,l)
            d=0
        if y<x:return x+y+d,x+y+d
        return 2*x+d,2*y+d
    return pair

def verify():
    total=0
    edge=[[0]*(2*N) for _ in range(4)]
    fx,fy,gx,gy=(price(u,v) for u,v in ((0,0),(0,1),(1,0),(1,1)))
    for i,j,k,l in product(range(N),repeat=4):
        a,b=fx(i,j,k,l)
        c,d=gx(k,l,i,j)
        e,f=fy(i,j,k,l)
        g,h=gy(k,l,i,j)
        lam=L[index(i,j,k,l)]
        if lam<0 or (lam and (k<24 or l<21 or i+j<=52)):
            raise ArithmeticError('invalid charge')
        z=0
        if k>=24 and l>=21 and i+j<=52:
            z=min(7*D//5,max(0,b-max(0,c)))
        w=lam+z
        total+=cost(a-w,b-w,c,d)+cost(e+lam,f+lam,g,h)
        edge[0][k]+=w
        edge[1][l]+=w
        edge[2][i]+=w
        edge[3][i+j]+=z
    den=2*D*S*N**4
    print('Upper bound on corrected scores',total,'/',den)
    print('Ceiling times 10^14',-(-total*10**14//den))
    W=2*D*N**3
    print('Axis maxima and last diagonal weight',*[max(row) for row in edge[:3]],edge[3][52],'/',W)
    print('Diagonal maximum',max(edge[3]),'/',W)
    print('Edge slices',*[row[idx] for row,idx in zip(edge,(24,21,35,52))])
    print('Revenue gap times 10^8 rounded down',int((F(87697798291547,10**14)-F(total,den))*10**8))
    if total!=2944913898824546794060581 or den!=3359232000000000000000000:
        raise ArithmeticError('unexpected certificate')
    rates=[F(max(row),W) for row in edge[:3]]
    c=F(edge[3][52]*N,2*W)
    gap=F(87697798291547,10**14)-F(total,den)
    if gap<=F(315,10**6) or rates[0]>=F(2267,10**5) or rates[1]>=F(213,10**4) or rates[2]>=F(3138,10**5) or c>=F(211,1000):
        raise ArithmeticError('rounded coefficients')
    a,b,e=F(2267,10**5),F(213,10**4),F(3138,10**5)
    for z,u,w in [(F(1,250),F(1,200),F(1,300)),(F(0),F(79,10000),F(79,10000)-F(1,600)),(F(0),F(69,5000),F(0)),(F(9,1000),F(0),F(0))]:
        loss=a*u+b*w+e*z+F(211,1000)*z*z
        print('boundary check',z,u,w,'loss <=',loss)
        if loss>=F(315,10**6):raise ValueError('numerical implication')
    return total,den,edge,W
if __name__=='__main__':verify()
