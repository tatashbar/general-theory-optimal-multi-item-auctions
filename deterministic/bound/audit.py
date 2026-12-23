"""Independent recomputation by exact Simpson quadrature. No imports from checker."""
import itertools, zlib, struct
from pathlib import Path
N=36
D=100000000
S=10**10
def data(name,n):
    return struct.unpack('<'+str(n)+'i',zlib.decompress(Path(__file__).with_name(name+'.z').read_bytes()))
def faces(r):
    h=data('field'+str(r),(N-1)**2*N**2)
    def H(i,j,v):
        return 0 if i in (0,N) or j in (0,N) else h[((i-1)*(N-1)+(j-1))*N*N+v]
    def base(i,j):
        if not i: return 0
        a,b=(1,i) if i>j else (i,j*(j+1))
        return ((3*i*b-N*N*a)*D+2*N*b-1)//(2*N*b)
    B=[[base(i,j) for j in range(N)] for i in range(N+1)]
    def row(i,j,v):
        ll,lu,rl,ru=H(i,j,v),H(i,j+1,v),H(i+1,j,v),H(i+1,j+1,v)
        a,b=B[i][j]+lu-ll,B[i+1][j]+ru-rl
        c,d=B[j][i]+ll-rl,B[j+1][i]+lu-ru
        return min(2*a,a+b),max(2*b,a+b),min(2*c,c+d),max(2*d,c+d)
    return row
def value(a,b,c,d):
    # On every piece the product of CDFs is at most quadratic.
    # Use its interior endpoint values for atomic distributions.
    hi=max(0,b,d)
    lo=max(0,a,c)
    if lo>=hi: return S*hi
    width=max(1,b-a)*max(1,d-c)
    def times2(t,l,r):
        return 2 if l==r else min(2*(r-l),t-2*l)
    def p(t):
        return times2(t,a,b)*times2(t,c,d)
    v=max(lo,min(b,d))
    area24=(v-lo)*(p(2*lo)+4*p(lo+v)+p(2*v))
    area24+=(hi-v)*(p(2*v)+4*p(v+hi)+p(2*hi))
    return hi*S-S*area24//(24*width)
def check():
    get0,get1=faces(0),faces(1)
    charges=data('charges',N**4)
    x,y,own,dg=[ [0]*(2*N) for _ in range(4)]
    total=0
    for idx,(i,j,k,l) in enumerate(itertools.product(range(N),repeat=4)):
        a,b,e,f=get0(i,j,k*N+l)
        c,d,g,h=get1(k,l,i*N+j)
        r=charges[idx]
        if r<0 or r and (k*3<2*N or l*12<7*N or i+j+2<=N*3//2):
            raise ValueError('bad surcharge')
        z=sorted((0,b-max(c,0),140000000))[1] if k>=24 and l>=21 and i+j<=52 else 0
        w=z+r
        total+=value(a-w,b-w,c,d)+value(e+r,f+r,g,h)
        x[k]+=w; y[l]+=w; own[i]+=w; dg[i+j]+=z
    results=(total,max(x),max(y),max(own),dg[52])
    if results!=(2944913898824546794060581,211462779684,198695791275,292811813684,108903919508):
        raise ValueError(results)
    print('Independent integral and boundary sums verified',*results)
if __name__=='__main__': check()
