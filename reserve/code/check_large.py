"""Exact integer table for all premiums of size >=17/200.
The base and modified scores are integrated separately. Changes are local to bidder one."""
from check_reserve import *
from check_upper import unpack,raw
from math import ceil,floor
F=raw(unpack())
M=100
zone=[(k,l) for k in range(N) for l in range(N) if k>=24 and l<k-7]
def cases():
    r=Q(1498,10000)
    for j in range(17,72):
        u=Q(j+1,200)
        v=A+min(Q(61,1000),u**3/(6*r*(Q(1,2)+u-r)))
        a=ceil(v*M*N)
        t=Q(a,M*N)
        d=floor(N*(1/(3*t)-t))
        price=Q(17,36)-Q(j,200)*(Q(1,3) if j<27 else Q(1,4))
        yield j,a,d,price
def test(tag):
    a=read(tag)
    T=len(zone)
    assert len(a)==T*(1+35**2) and 0<=min(a[:T])<=max(a[:T])<=L
    # Only k=24,25,26 may need a truncated vertical slice.
    needed=set()
    for j,pos,d,price in cases():
        for k,l in zone:
            if l<k+d and (k+1)*M>pos:needed.add((k,l,max(0,pos-k*M)))
    fees={}; net={}
    for idx,(k,l) in enumerate(zone):
        starts=sorted(v for i,j,v in needed if i==k and j==l)
        if not starts:continue
        def H(i,j):
            if i in (0,N) or j in (0,N):return 0
            return a[T+idx*35*35+(i-1)*35+j-1]
        def Y(i,j):return -H(j,i)
        m=L-a[idx]; gain=[0]*len(starts); gy=0
        for i,j in product(range(N),repeat=2):
            o,p=F(i,j,k,l)
            u,v=F(k,l,i,j)
            if i<23 and i+j+2<=45: e=f=0
            else:e,f=iron(*faces(i,j,H))
            for n,t in enumerate(starts):
                c,d=L*((M-t)*u+t*v),L*M*v
                gain[n]+=cost(L*M*o,L*M*p,c,d)-1-cost(m*M*e,m*M*f,c,d)
            o,p=F(j,i,l,k)
            u,v=F(l,k,j,i)
            e,f=iron(*faces(j,i,Y))
            gy+=cost(L*M*o,L*M*p,L*M*u,L*M*v)-1-cost(m*M*e,m*M*f,L*M*u,L*M*v)
        for t,g in zip(starts,gain):
            net[k,l,t]=Q((M-t)*(g+gy),M**2*2*D*L*S*N**4)
            fees[k,l,t]=Q((M-t)*a[idx],M*N**2*L)
    # Full base bound was checked by previous/code/check_upper.py.
    worst=0
    for j,pos,d,price in cases():
        keys=[(k,l,max(0,pos-k*M)) for k,l in zone if l<k+d and (k+1)*M>pos]
        val=Q(877964,10**6)-sum(net[k]-price*fees[k] for k in keys)
        worst=max(worst,val)
        print(j,pos,d,up(val))
    print('Largest ceiling',up(worst))
    assert worst<Q(8769778,10**7)
if __name__=='__main__':test('large431')
