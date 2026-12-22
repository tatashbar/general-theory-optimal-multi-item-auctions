"""Exact integration of the combined menu in the paper. No solver.
Based on Atashbar v1.3 Annexes B, E.6 (see audit/Atashbar_LICENSE.txt).
All arithmetic below uses fractions. Supports evaluation at rational reports.
"""
from fractions import Fraction as F
from functools import lru_cache
from bisect import bisect_left
from decimal import Decimal,getcontext
from itertools import product
assert __debug__
def G(x):return F(5,6)+3*x*x/4
A=F(2,3)
k,q,b0=map(F,['.440107','.189654','.861983'])
d=G(k)-k
c,T,U,L=d-q,k+q,1-q,b0-A
b=A+c
D=3*q*q/4-d+F(1,2)
E,H=F('.012'),F('.05823')
assert 0<c<k<d<T<A<U<b0<1<b<2*d
assert G(c)<2*d and G(A-q)<b and G(U)<1+c and G(c)>b0
assert d+q<1 and A-q<d and 2*d<2*A and G(k)==T+c and c< A-q
assert 0<-D<E<min(q,c-L,A-T) and A+c-E>b0 and A+H+q<1
assert A-H/2>d and 3*H/2<q and d-E>F(1,2) and b0-T<F(1,2)
assert G(A-q)-(A-q)>F(1,2) and 3*(A-q)/2<1
def coeff(x):
    return -2*D*L-(3*q*x-9*x*x/8)*(c-L),L-3*q*x/2+9*x*x/8
def e_knot(x):
    a,w=coeff(x)
    assert w>0
    l=0;r=12000000000
    while r-l>1:
        h=(l+r)//2;y=F(h,10**12)
        if a-2*w*y-3*x*y*y/2>=0:l=h
        else:r=h
    return F(l,10**12)
xs=[H*j/64 for j in range(65)]
es=list(map(e_knot,xs))
assert es[0]<E and es[-1]==0 and min(es[:-1])>0
assert all(x>=y for x,y in zip(es,es[1:]))
zs=[A+x+c-e for x,e in zip(xs,es)]
def interpolate(x,X,Y):
    j=bisect_left(X,x)
    if not j:return Y[0]
    return Y[j-1]+(x-X[j-1])*(Y[j]-Y[j-1])/(X[j]-X[j-1])
def reduction(x):return F(0) if x>=H else interpolate(x,xs,es)
def inv(z):return z-c if z>=zs[-1] else A+interpolate(z,zs,xs)
def menu(w,lottery=True):
    t,r=max(w),min(w);z=t+r
    prices=[max(A,a,min(a+q,inv(z))) for a in w]
    if t<=d:C=max(b0,z)
    else:
        C=max(z,t+c,G(t-q))
        if t>A and r<L:C=t+c-reduction(t-A)
        if T<t<A and z<b0:C=G(t-q)
        prices[int(w[0]>w[1])]=C-t+q
    out=[(0,0,0),(1,0,prices[0]),(0,1,prices[1]),(1,1,C)]
    if lottery and A<t<A+H:
        e=reduction(t-A);s=3*(t-A)/2
        if L<=r<=c-e:
            y=s/(s+e)
            out.append((1,y,t+y*(c-e)) if w[0]>w[1] else (y,1,t+y*(c-e)))
    return out
def util(v,row):return v[0]*row[0]+v[1]*row[1]-row[2]
def choices(v,w,lottery):
    rows=menu(w,lottery)
    u=max(util(v,a) for a in rows)
    if u==0:return rows[:1]
    return [a for a in rows if util(v,a)==u]
def auction(v,w,lottery=True):
    v,w=tuple(map(F,v)),tuple(map(F,w))
    assert len(v)==len(w)==2 and all(0<=x<=1 for x in v+w)
    for a,b_ in product(choices(v,w,lottery),choices(w,v,lottery)):
        if a[0]+b_[0]<=1 and a[1]+b_[1]<=1:return a,b_
    raise AssertionError((v,w))
@lru_cache(None)
def rule(n):
    # Compute weights from moments by Gaussian elimination, with interior nodes.
    xs=[F(2*j+1,2*n) for j in range(n)]
    M=[[x**i for x in xs]+[F(1,i+1)] for i in range(n)]
    for i in range(n):
        M[i]=[x/M[i][i] for x in M[i]]
        for j in range(n):
            if j!=i:M[j]=[x-M[j][i]*y for x,y in zip(M[j],M[i])]
    weights=[r[-1] for r in M]
    assert all(sum(w*x**i for x,w in zip(xs,weights))==F(1,i+1) for i in range(n))
    return list(zip(xs,weights))
def J(a,b_,func,n=4):
    assert a<=b_
    return (b_-a)*sum(w*func(a+x*(b_-a)) for x,w in rule(n))
def R(P,B,C):
    assert 0<=min(P,B)<=max(P,B)<=min(1,C) and C<=P+B
    return P*(1-P)*(C-P)+B*(1-B)*(C-B)+C*((1-C+P)*(1-C+B)-(P+B-C)**2/2)
def base(n):
    def small(z):
        p=max(A,z-c)
        return min(z,2*d-z)*R(p,p,max(z,b0))/2
    def other(t):
        # Subdivide the vertical line at every switch of a max, min or clipping.
        pts=sorted({0,t,*[h for h in (c,d,U,1+c-t,G(t-q)-t,b-t) if 0<h<t]})
        def val(r):
            C=max(t+r,t+c,G(t-q))
            return R(min(1,max(A,t+min(q,max(0,r-c)))),min(1,C-t+q),C)
        return sum(J(x,y,val) for x,y in zip(pts,pts[1:]))
    # For d<t<A, redundant splits may move but adjacent polynomial pieces agree.
    l=[0,d,b0,b,2*d];r=[d,T,A,U,1]
    return 4*(sum(J(x,y,small,n) for x,y in zip(l,l[1:]))+
              sum(J(x,y,other,n) for x,y in zip(r,r[1:])))
def calc():
    B=base(9)
    assert B==base(11)
    cut=4*J(T,A,lambda t:(b0-t)*(t+c-G(t-q))**2,6)
    assert cut==4*J(T,A,lambda t:(b0-t)*(R(A,G(t-q)-t+q,G(t-q))-R(A,d,t+c)),8)
    def det(x):
        e=reduction(x);t=A+x
        return L*(R(t,d-e,t+c-e)-R(t,d,t+c))-3*x*(q*c*e-q*e*e/2+e**3/6)
    def lot(x):
        e=reduction(x);s=3*x/2;v=s/(s+e);t=A+x
        return (c-L-e)*J(-e,s,lambda z:(1-t+v*(z+e))*(t+v*(c-e)),2)-(c-L-e)*(e*(1-t)*t+J(0,s,lambda z:(1-t+z)*(t+c),2))
    def combined(x):
        a,w=coeff(x);y=reduction(x)
        return a*y-w*y*y-x*y**3/2
    def integr(f,n):return 4*sum(J(l,r,f,n) for l,r in zip(xs,xs[1:]))
    price=integr(det,5);gain=integr(lot,6)
    assert price+gain==integr(combined,5) and gain>0
    return B,cut,price,gain
if __name__=='__main__':
    getcontext().prec=40
    B,cut,price,gain=calc()
    total=B+cut+price
    for name,value in zip(('base','eligible','reciprocal','lottery','deterministic','combined'),(B,cut,price,gain,total,total+gain)):
        print(name,value,Decimal(value.numerator)/value.denominator)
    assert total+gain>F('.8769779829')
    vset=list(product([F(i,6) for i in range(7)],repeat=2))+[(A+x,r) for x in xs[1::8] for r in (L,c,c-reduction(x),F(0))]+[(T,d),(d,d),(A,L),(T+F('.01'),L)]
    for w in vset:
        for v in vset:
            a,b_=auction(v,w)
            for t,z,row in ((v,w,a),(w,v,b_)):
                assert util(t,row)==max(util(t,p) for p in menu(z))>=0 and row[2]>=0
    print('all rows checked on',len(vset)**2,'test profiles')
