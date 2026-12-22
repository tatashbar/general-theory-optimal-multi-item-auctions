"""Independent exact replay of the large premium certificate.
Python standard library. Run python3 -B code/replay_large.py from the package root.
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
mesh = 3600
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

# A complete price integral for each original rival cell is computed first.
# When a correction starts inside a rival cell, directly integrate both pieces,
# charging the original field below the cut and the changed field above it.
U=n*(n-1)
s=load(root/'previous'/'certificates'/'stream.z')
assert len(s)==U*(U-1)//2
H=[[0]*U for _ in range(U)]
it=iter(s)
for i in range(U):
    for j in range(i+1,U):
        H[i][j]=next(it)
        H[j][i]=-H[i][j]
grid=list(product(range(n),repeat=2))
zone=[(k,l) for k,l in grid if k>=24 and k-l>=8]
new=load(root/'certificates'/'large431.z')
assert len(new)==len(zone)*(1+(n-1)**2)
assert all(0<=t<=scale for t in new[:len(zone)])
def interval_matrix(k,l,number=None,other=False):
    h=[[0]*(n+1) for _ in range(n+1)]
    if number is None:
        for i in range(1,n):
            row=H[(i-1)*n+k]
            h[i][1:n]=row[l::n]
        m=scale
    else:
        m=scale-new[number]
        pos=len(zone)+number*(n-1)**2
        for i in range(1,n):
            h[i][1:n]=new[pos:pos+n-1]
            pos+=n-1
    if other: h=[[-v for v in row] for row in zip(*h)]
    f=[[u+b-a for u,a,b in zip(row,r,r[1:])] for row,r in zip(base,h)]
    intervals=[]
    for i,j in grid:
        if other: i,j=j,i
        lo,hi=f[i][j],f[i+1][j]
        if number is not None and not other and i<23 and i+j+2<=45:
            intervals.append((0,0))
        elif lo>hi: intervals.append((m*width*(lo+hi),)*2)
        else: intervals.append((2*m*width*lo,2*m*width*hi))
    return intervals
def show(q):
    return -(-q*10**12//1)
den=n**4*2*D*rounding*scale*width**2
X=[interval_matrix(k,l) for k,l in grid]
swap=[l*n+k for k,l in grid]
baseline_x=[sum(price(a,b) for a,b in zip(col,row)) for col,row in zip(zip(*X),X)]
baseline=[width*(baseline_x[t]+baseline_x[swap[t]]) for t in range(n*n)]
old=R(sum(baseline),den)
print('Direct integral before changes, trillionths',show(old),flush=True)
assert old<R(877964,10**6)
def make_cases():
    # Last interval ends at 9/25, the strict bound on the premium.
    r=R(1498,10000)
    for j in range(17,72):
        low=R(j,200)
        high=low+R(1,200)
        u=R(2,3)+min(R(61,1000),high**3/(6*r*(R(1,2)+high-r)))
        edge=-(-mesh*u//1)
        v=R(edge,mesh)
        cap=R(17,36)-low/(3 if high<=R(27,200) else 4)
        cuts={}
        for t,(k,l) in enumerate(grid):
            if (k+1)*width>edge and R(l+1-k,n)<=1/(3*v)-v:
                assert (k,l) in zone
                cuts[t]=max(0,edge-k*width)
        yield j,cuts,cap
cases=list(make_cases())
def changed(number,k,l):
    t=k*n+l
    starts={cuts[t] for j,cuts,cap in cases if t in cuts}
    if not starts: return
    ag=interval_matrix(k,l,number)
    bg=interval_matrix(k,l,number,True)
    y_revised=sum(price(p,X[swap[q]][swap[t]]) for q,p in enumerate(bg))
    y_old=baseline_x[swap[t]]
    rivals=[row[t] for row in X]
    for a in starts:
        upper=y_revised
        lower=y_old if a else 0
        for q,(c,d) in enumerate(rivals):
            mid=c+(d-c)*a//width
            upper+=price(ag[q],(mid,d))
            if a: lower+=price(X[t][q],(c,mid))
        yield (t,a),(a*lower+(width-a)*upper,(width-a)*new[number])
parts={key:result for i,(k,l) in enumerate(zone) for key,result in changed(i,k,l)}
largest=0
for j,cuts,cap in cases:
    raw=mass=0
    for t,amount in enumerate(baseline):
        if t in cuts:
            amount,weight=parts[t,cuts[t]]
            mass+=weight
        raw+=amount
    total=R(raw,den)+cap*R(mass,n*n*width*scale)
    print(j,show(total))
    largest=max(largest,total)
print('Maximum in trillionths',show(largest))
assert largest<R(8769778,10**7)
