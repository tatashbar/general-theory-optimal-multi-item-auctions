"""Independent exact replay of the two reserve field certificate.
Python standard library. Run python3 -B code/replay_reserve.py from the package root.
No code or formulas for evaluating the score maximum are imported.
"""
from array import array
from fractions import Fraction as R
from itertools import product
from pathlib import Path
import sys
import zlib

if not __debug__:
    raise RuntimeError("Enable assertions for the certificate checks.")
root = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]
n = 36
mesh = 1800
D = 100000000
scale = 1000000
rounding = 10000000000
width = mesh//n
def load(path):
    a=array('i')
    a.frombytes(zlib.decompress(path.read_bytes()))
    if sys.byteorder=='big': a.byteswap()
    assert a.itemsize==4
    return a
def radial(i,j):
    if i==0: return 0
    y=R(3*i,2*n)-R(n,2)*(R(1,i) if i>j else R(i,j*(j+1)))
    return -((-D*y)//1)
base=[[radial(i,j) for j in range(n)] for i in range(n+1)]
def price(A,B):
    # First clamp B at zero, then integrate the surplus of A over max(0,B).
    a,b=A
    c,d=B
    if a==b:
        a,b,c,d=c,d,a,b
    if c==d:
        m=max(c,0)
        if b<=m: return rounding*m
        if a>=m: return rounding*(a+b)//2
        return rounding*m-(-rounding*(b-m)**2//(2*(b-a)))
    if max(b,d)<=0: return 0
    if c>=max(0,b): return rounding*(c+d)//2
    if a>=max(0,d): return rounding*(a+b)//2
    # 3(d-c) times E[(z-max(B,0))_+^2].
    C=max(c,0)
    Dd=max(d,0)
    m=d-c-(Dd-C)
    def area(z):
        if z<=0: return 0
        return 3*m*z**2+max(z-C,0)**3-max(z-Dd,0)**3
    num=3*(b-a)*(Dd**2-C**2)+area(b)-area(a)
    den=6*(b-a)*(d-c)
    return -(-rounding*num//den)

def component(A,B):
    # Each column in A varies the rival, each row in B varies its owner.
    score=sum(w*sum(v*price(a,b) for v,a,b in zip(volume,col,row))
              for w,col,row in zip(volume,zip(*A),B))
    return R(score,mesh**4*rounding*2*D*scale*width)
def display(name,bound,check=False):
    top=-(-bound*10**12//1)
    print(name,top,'trillionths',flush=True)
    if check: assert bound<R(87697786,10**8)

def split(t):
    global volume,reports
    cut=int(mesh*t)
    assert cut==mesh*t
    edges=sorted(set(range(0,mesh+1,width)) | {cut})
    segments=[(a//width,a%width,b-a,a) for a,b in zip(edges,edges[1:])]
    reports=list(product(segments,repeat=2))
    volume=[x[2]*y[2] for x,y in reports]
    assert sum(volume)==mesh**2

universe=n*(n-1)
cells=n*n
A=R(2,3)
small_a=A+R(1,600)
zones=[(k,l) for k,l in product(range(n),repeat=2) if k>=24 and l<k-6]
sym=load(root/'certificates'/'sym22.z')
assert len(sym)==len(zones)+universe*(universe-1)//2
syweights=dict(zip(zones,sym[:len(zones)]))
def legacy(i,j,k,l):
    r=(i-1)*n+k
    c=(j-1)*n+l
    if r==c: return 0
    if r>c: return -legacy(j,i,l,k)
    return sym[len(zones)+r*(2*universe-r-1)//2+(c-r-1)]
small=load(root/'certificates'/'small.z')
assert len(small)==2*cells+2*universe**2

def wedge(v,w,is_sym):
    t=A if is_sym else small_a
    k,l=v[0],w[0]
    active=(v[3]>=t*mesh and k>=24 and l<k-(6 if is_sym else 7))
    if active: assert R(w[3]+w[2]-v[3],mesh)<=1/(3*t)-t
    return active

def field(p,q,is_sym):
    # p is the bidder index, q the physical item index. In component()
    # the coordinate along the current item comes first for both bidders.
    table=[]
    masses=[0,0]
    for (v,w),area in zip(reports,volume):
        if q: v,w=w,v
        k,l=v[0],w[0]
        X=wedge(v,w,is_sym)
        Y=wedge(w,v,is_sym)
        assert not (X and Y)
        if is_sym:
            alpha=syweights.get((k,l),0)+syweights.get((l,k),0)
        else:
            alpha=small[p*cells+k*n+l] if X or Y else 0
        assert 0<=alpha<=scale
        weight=scale-alpha
        if X: masses[0]+=area*alpha
        if Y: masses[1]+=area*alpha
        cut,total=0,0
        if is_sym:
            if (X,Y)[q]: cut,total=22,42
        elif p==q==0 and X:
            cut,total=23,45
        H=[[0]*(1+n) for _ in range(1+n)]
        if is_sym:
            for i in range(1,n):
                for j in range(1,n):
                    H[i][j]=legacy(i,j,k,l)
        else:
            it=iter(small[2*cells+p*universe**2+k*n+l:2*cells+(p+1)*universe**2:cells])
            for i in range(1,n):
                for j in range(1,n):
                    H[i][j]=next(it)
        if q: H=[[-h for h in row] for row in zip(*H)]
        f=[[u+b-a for u,a,b in zip(row,r,r[1:])] for row,r in zip(base,H)]
        intervals=[]
        for x,y in reports:
            i,a,d,_=x
            j=y[0]
            if i<cut and i+j+2<=total:
                intervals.append((0,0))
            else:
                lo,hi=f[i][j],f[i+1][j]
                if lo>hi: intervals.append((weight*width*(lo+hi),)*2)
                else:
                    intervals.append(tuple(2*weight*(lo*width+t*(hi-lo)) for t in (a,a+d)))
        table.append(intervals)
    return table,[R(z,mesh**2*scale) for z in masses]

split(A)
T,mass=field(0,0,True)
assert mass[0]==mass[1]
print('Symmetric mass per orientation',mass[0],flush=True)
sym_value=2*component(T,T)
del T
display('Symmetric field',sym_value)
display('Symmetric bound',sym_value+4*mass[0]*R(4977,10000),True)

split(small_a)
value=R(0)
for q in range(2):
    T1,m1=field(0,q,False)
    T2,m2=field(1,q,False)
    if q==0:
        masses=m1+m2
        print('Small masses',*(str(z) for z in masses),flush=True)
    else: assert masses==m1+m2
    part=component(T1,T2)
    del T1,T2
    display('Small component '+str(q),part)
    value+=part
display('Small field',value)
for s in [R(0),R(17,200)]:
    limit=value+masses[0]*(R(17,36)-s/3)+sum(masses[1:])*(R(4977,10000)+R(17,100)*s)
    display('Small bound at '+str(s),limit,True)
