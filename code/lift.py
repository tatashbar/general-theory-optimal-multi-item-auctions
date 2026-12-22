"""All-report evaluation of a finite truthful stage on rational profiles.
Exact rational polytope integration by recursive coning over supporting faces.
The complexity is large. This verifier is intended for tiny instances.
"""
from scores import solve,dot,F,product
from itertools import combinations
from math import factorial
from functools import lru_cache
def diff(a,b):return tuple(x-y for x,y in zip(a,b))
def mean(ps):return tuple(sum(v)/F(len(ps)) for v in zip(*ps))
def reduce_matrix(a,k):
    a=[list(map(F,row)) for row in a]
    r=0;det=F(1)
    for j in range(k):
        i=next((i for i in range(r,len(a)) if a[i][j]),None)
        if i is None:continue
        if r!=i:
            a[r],a[i]=a[i],a[r];det=-det
        p=a[r][j];det*=p
        a[r]=[v/p for v in a[r]]
        for i in range(len(a)):
            if i!=r and a[i][j]:a[i]=[u-a[i][j]*v for u,v in zip(a[i],a[r])]
        r+=1
    return a,r,det if r==k else F(0)
def pieces(cons,m):
    # Inequalities a.x <= b
    V=set()
    for I in combinations(cons,m):
        a,r,_=reduce_matrix([x+(b,) for x,b in I],m)
        if r==m:
            v=tuple(row[-1] for row in a)
            if all(dot(x,v)<=b for x,b in cons):V.add(v)
    @lru_cache(None)
    def dim(W):
        if not W:return -1
        c=next(iter(W))
        return reduce_matrix([diff(v,c) for v in W],m)[1]
    def triang(W,k):
        if len(W)==k+1:
            yield tuple(sorted(W));return
        c=mean(W)
        faces={frozenset(v for v in W if dot(v,x)==b) for x,b in cons}
        for face in faces:
            if dim(face)==k-1:
                for T in triang(face,k-1):yield (c,)+T
    W=frozenset(V)
    if dim(W)<m:return
    for T in triang(W,m):
        vol=abs(reduce_matrix([diff(v,T[0]) for v in T[1:]],m)[2])/factorial(m)
        yield vol,mean(T)
def integrate(rows,low,L):
    m=len(low);C=[]
    for j in range(m):
        e=tuple(F(i==j) for i in range(m))
        C.extend([(e,low[j]+L),(tuple(-x for x in e),-low[j])])
    mass=val=F(0);x=[F(0)]*m
    for a,p in rows:
        con=C+[(diff(b,a),q-p) for b,q in rows if (b,q)!=(a,p)]
        for w,t in pieces(con,m):
            mass+=w;val+=w*(dot(a,t)-p)
            for j in range(m):x[j]+=w*a[j]
    assert mass==L**m
    return [v/mass for v in x],val/mass
def evaluate(res,profile,L):
    E=res['engine'];b,m,n=E.b,E.m,E.n
    v=[tuple(map(F,row)) for row in profile];L=F(L);a=1-L
    assert 0<L<1 and len(v)==n and all(len(t)==m and 0<=min(t)<=max(t)<=1 for t in v)
    zero=(F(0),)*m;scale=1+F(n*(m-1),b)/L
    out=[]
    for i in range(n):
        X=list(zero);u=F(0)
        for w in product(range(E.N),repeat=n-1):
            prob=F(1)
            for k,t in zip(w,v[:i]+v[i+1:]):
                for hi,y in zip(E.ts[k],t):
                    prob*=max(0,min(hi,a*y+L)-max(hi-F(1,b),a*y))/L
            if not prob: continue
            rows={(zero,F(0))}
            for r in range(E.N):
                key=(w[:i]+(r,)+w[i:],i)
                x=res['Y'][key]
                rows.add((x,dot(E.ts[r],x)-res['U'][key]))
            x,h=integrate(rows,tuple(a*y for y in v[i]),L)
            base=integrate(rows,zero,L)[1]
            u+=prob*(h-base)/(a*scale)
            for j in range(m):X[j]+=prob*x[j]/scale
        p=dot(v[i],X)-u
        assert min(X)>=0 and 0<=p<=dot(v[i],X)
        out.append((tuple(X),p))
    assert all(sum(x[j] for x,p in out)<=1 for j in range(m))
    return out
if __name__=='__main__':
    from scores import Engine
    for n,m in [(1,1),(1,2),(2,2),(1,3)]:
        e=Engine(n,m,2,F(1,2));res=e.step(e.V)
        for _ in range(2):res=e.step(res['S1'])
        reports=list(product([0,1],repeat=m))+[(F(2,3),)*m]
        other=[(F(1,3),)*m]*(n-1)
        opts=[evaluate(res,[v]+other,F(1,3))[0] for v in reports]
        for t,(x,p) in zip(reports,opts):
            assert all(dot(t,x)-p>=dot(t,y)-q for y,q in opts)
        print('Exact lifting and deviations',n,m,'PASS')
