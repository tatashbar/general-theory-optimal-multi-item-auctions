"""Optional root search. Install gmpy2 and run in an empty directory to regenerate sja_roots.txt."""
import gmpy2 as g
from math import comb
import sys
g.get_context().precision=1280
F=g.mpfr
N=82
S=10**315
C=[[comb(j,k) for k in range(j+1)] for j in range(N+1)]
Q=[[0]*(N+1) for i in range(N+1)]
A=[F(0)]*(N+1)
V=[F(1)]*(N+1)
W=[F(1)]*(N+1)
def push(j,x):
    A[j]=A[j-1]+x
    Q[j-1][j]=F(1)
    for i in range(j-2,-1,-1):
        n=j-i
        h=A[j]-A[i]
        Q[i][j]=sum(C[n][k-i]*((k-i)*h-n*(A[k]-A[i]))*Q[i][k]*Q[k][j] for k in range(i+1,j))/(n*(n-1))
    V[j]=sum(C[j][k]*(A[j]-A[k])*Q[k][j]*V[k] for k in range(j))/j
    if j>1:W[j]=sum(C[j-1][k-1]*(A[j]-A[k])*Q[k][j]*W[k] for k in range(1,j))/(j-1)
    return V[j]-j*W[j]
def val(i,n,x):
    res=push(i,x)
    for j in range(i+1,n+1):res=push(j,F(n+1))
    return res
def root(i,n,x):
    for step in range(18):
        y=x-val(i,n,x)/Q[0][n]
        if abs(x-y)<F(10)**-327:return y
        x=y
    raise ValueError((i,n,x,y))
a=[F(0),F(1)]
push(1,a[1])
out=open('sja_roots.txt','x')
print('a',1,S,file=out)
for n in range(2,N+1):
    v=root(n,n,a[-1]+F('1.2'))
    assert v>a[-1]
    a.append(v)
    print('a',n,int(S*v),file=out,flush=True)
    print(n,float(v),file=sys.stderr,flush=True)
for n in range(1,N+1):
    if a[n]<=n+1: continue
    M=F(n+1)
    i=n-1
    while a[i]>M:i-=1
    for j in range(1,i):push(j,a[j])
    while val(i,n,M)<0:i-=1
    assert val(i,n,a[i])<0
    v=root(i,n,M)
    assert a[i]<v<M
    print('s',n,i,int(S*v),file=out,flush=True)
    print('s',n,i,float(v),file=sys.stderr,flush=True)
