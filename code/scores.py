"""Exact finite stages of the virtual score construction.
Call solve(n,m,b,tau,delta) with rational tau,delta. Intended for small b.
Reports on the grid use the scaled integer labels 1,...,b, indexed in ts.
No optimization library. Exact rationals throughout.
"""
from fractions import Fraction as F
from itertools import product
assert __debug__
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def project(z,tau):
    z=sorted(z,reverse=True)
    return max([F(0)]+[(sum(z[:j])-tau)/j for j in range(1,len(z)+1)])
class Engine:
    def __init__(self,n,m,b,tau,center=None):
        self.n=n;self.m=m;self.b=b;self.tau=F(tau)
        assert n>=1 and m>=1 and b>=1 and 0<self.tau<=1
        self.ts=list(product([F(i,b) for i in range(1,b+1)],repeat=m))
        self.N=len(self.ts);self.P=self.N**n
        self.vs=list(product(range(self.N),repeat=n))
        self.groups=[[(w[:i]+(r,)+w[i:],i) for r in range(self.N)]
                     for i in range(n) for w in product(range(self.N),repeat=n-1)]
        self.V={(v,i):self.ts[v[i]] for v in self.vs for i in range(n)}
        # center(v,i) takes the joint rational upper corner v and zero-based bidder i.
        self.center={key:tuple(map(F,center(tuple(self.ts[r] for r in key[0]),key[1]))) if center else (F(0),)*m for key in self.V}
        assert all(len(r)==m and min(r)>=0 for r in self.center.values())
        assert all(sum(self.center[v,i][j] for i in range(n))<=1 for v in self.vs for j in range(m))
        self.B=4*n*m*b*b
        self.diff=[[tuple(a-b for a,b in zip(t,r)) for t in self.ts] for r in self.ts]
    def inner(self,x,y):
        return sum(dot(x[k],y[k]) for k in x)/self.P
    def penalty(self,X):
        return self.tau*sum((a-b)**2 for k in X for a,b in zip(X[k],self.center[k]))/(2*self.P)
    def allocation(self,S):
        S={k:tuple(a+self.tau*b for a,b in zip(S[k],self.center[k])) for k in S}
        X={}
        for v in self.vs:
            p=[project([S[v,i][j] for i in range(self.n)],self.tau) for j in range(self.m)]
            for i in range(self.n):X[v,i]=tuple(max(F(0),a-b)/self.tau for a,b in zip(S[v,i],p))
        return X
    def oracle(self,X,cycles=True):
        N=self.N
        best=F(0);winning=None
        Z={k:list(row) for k,row in self.V.items()};U={}
        def route(group,walk,amount):
            for r,t in zip(walk,walk[1:]):
                for j,dx in enumerate(self.diff[r][t]):Z[group[r]][j]-=amount*dx
        for group in self.groups:
            w=[[dot(X[group[r]],d) for d in self.diff[r]] for r in range(N)]
            def advance(old):
                return [max((val+w[r][t],path+(t,)) for r,(val,path) in enumerate(old) if val is not None) for t in range(N)]
            R=[(F(0),(t,)) for t in range(N)]
            for _ in range(N-1):R=advance(R)
            for t,(val,seq) in enumerate(R):
                U[group[t]]=val
                route(group,seq,1)
            if cycles and any(R[s][0]+w[s][t]>R[t][0] for s in range(N) for t in range(N)):
                for r in range(N):
                    prev=[(F(0) if i==r else None,(i,)) for i in range(N)]
                    for ell in range(1,N+1):
                        prev=advance(prev)
                        val,seq=prev[r]
                        if val/ell>best:
                            best=val/ell;winning=(group,seq,F(self.P*self.B,ell))
        if winning:route(*winning)
        return Z,best,U
    def step(self,S):
        X=self.allocation(S)
        Z,eta,_=self.oracle(X)
        W={k:tuple(a-b for a,b in zip(S[k],Z[k])) for k in S}
        g=self.inner(W,X)
        D=self.inner(S,X)-self.penalty(X)
        assert g>=0 and D>=-self.m
        beta=2*self.n*eta/(F(1,self.b**2)+2*self.n*eta)
        Y={k:tuple((1-beta)*a+beta*b/self.n for a,b in zip(X[k],self.V[k])) for k in X}
        _,_,U=self.oracle(Y,False)
        for group in self.groups:
            for r,key in enumerate(group):
                assert 0<=U[key]<=dot(Y[key],self.V[key])
                for t,other in enumerate(group):assert U[other]>=U[key]+dot(Y[key],self.diff[r][t])
        rev=self.inner(self.V,Y)-sum(U.values())/self.P
        val=rev-self.penalty(Y)
        assert D-g<=val<=D
        assert self.tau*self.inner({k:[a-b for a,b in zip(X[k],Y[k])] for k in X},
                                   {k:[a-b for a,b in zip(X[k],Y[k])] for k in X})/2<=D-val
        a=F(1) if g else F(0)
        if g:
            sq=self.inner(W,W)
            while a*sq>self.tau*g:a/=2
        S1={k:tuple(s-a*d for s,d in zip(S[k],W[k])) for k in S}
        return dict(D=D,g=g,Y=Y,X=X,U=U,S=S,S1=S1,rev=rev,eta=eta,engine=self)
def solve(n,m,b,tau,delta,center=None):
    assert F(delta)>0
    eng=Engine(n,m,b,tau,center)
    S=eng.V;j=0
    while True:
        r=eng.step(S)
        if r['g']<=F(delta):
            r['iterations']=j
            return r
        S=r['S1'];j+=1
def stage(n,m,k,center=None):
    assert k>=1
    return solve(n,m,2**(4*k),F(1,2**k),F(1,4**k),center)
def box(result,lo,side):
    """Average the repaired stage over one aligned cell of side 'side'."""
    eng=result['engine'];m=eng.m;n=eng.n
    assert len(lo)==m*n and F(side)*eng.b%1==0 and all(F(a)*eng.b%1==0 for a in lo)
    vs=[v for v in eng.vs if all(a<t<=a+side for a,t in zip(lo,sum((eng.ts[i] for i in v),())))]
    assert len(vs)==(side*eng.b)**(m*n)
    return [[sum((*result['Y'][v,i],result['U'][v,i])[j] for v in vs)/len(vs)
            for j in range(m+1)] for i in range(n)]
if __name__=='__main__':
    for n,m,b in [(1,1,2),(2,1,2),(1,2,2),(2,2,2),(2,3,2),(3,2,2),(3,3,2)]:
        e=Engine(n,m,b,F(1,2));S=e.V
        prev=F(m+1)
        for j in range(3):
            r=e.step(S);assert r['D']<=prev
            prev=r['D'];S=r['S1']
        print('3 oracle calls',n,m,b,'D',r['D'],'g',r['g'])
    r=solve(1,1,3,F(1,2),F(1,1000))
    print('stopped',r['iterations'],'D',r['D'],'g',r['g'],'whole box',box(r,[0],1))
