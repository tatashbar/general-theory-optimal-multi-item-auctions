"""Outward integer verification of the straight-jacket price geometry through 82 goods.

Python standard library. The integer intervals below have common denominator S.
Upper endpoints use negated floor division. All terms in the recurrences
are nonnegative. The root finder is separate and need never be trusted.
"""
from math import comb
from pathlib import Path

if not __debug__:
    raise RuntimeError('Run Python without -O. The checker requires assertions.')
N=82
S=10**315
C=[[comb(n,k) for k in range(n+1)] for n in range(N+1)]
unit=(S,S)
def state():
    return [[(0,0)]*(N+1) for _ in range(N+1)], [(0,0)]*(N+1), [unit]*(N+1), [unit]*(N+1)
def append(data,j,x):
    Q,T,V,W=data
    T[j]=T[j-1][0]+x[0],T[j-1][1]+x[1]
    Q[j-1][j]=unit
    for i in range(j-2,-1,-1):
        n=j-i
        low=high=0
        for k in range(i+1,j):
            l=(k-i)*(T[j][0]-T[k][0])-(j-k)*(T[k][1]-T[i][1])
            h=(k-i)*(T[j][1]-T[k][1])-(j-k)*(T[k][0]-T[i][0])
            assert h>=0
            if h:
                low+=C[n][k-i]*max(0,l)*Q[i][k][0]*Q[k][j][0]
                high+=C[n][k-i]*h*Q[i][k][1]*Q[k][j][1]
        den=n*(n-1)*S*S
        Q[i][j]=low//den,-(-high//den)
    for i,U in ((0,V),(1,W)):
        if i==j:continue
        low=high=0
        for k in range(i,j):
            l=T[j][0]-T[k][0]
            h=T[j][1]-T[k][1]
            low+=C[j-i][k-i]*l*Q[k][j][0]*U[k][0]
            high+=C[j-i][k-i]*h*Q[k][j][1]*U[k][1]
        den=(j-i)*S*S
        U[j]=low//den,-(-high//den)
    return V[j][0]-j*W[j][1], V[j][1]-j*W[j][0]

def verify(path):
    values=iter(path.read_text().splitlines())
    a=[(0,0)]
    d=state()
    for j in range(1,N+1):
        kind,num,v=next(values).split()
        assert kind=='a' and int(num)==j
        v=int(v)
        if j==1:
            assert v==S
            a.append(unit)
            assert append(d,j,unit)==(0,0)
            continue
        rad=(rad*j*j*2 if j>2 else 10000)
        lo,hi=v-rad,v+rad
        assert lo>a[-1][1]
        assert append(d,j,(lo,lo))[1]<0, ('alpha low',j)
        assert append(d,j,(hi,hi))[0]>0, ('alpha high',j)
        a.append((lo,hi))
        append(d,j,a[-1])
    print('All 82 ascending calibration intervals pass.',flush=True)
    count=0
    for m in range(1,N+1):
        M=(m+1)*S
        if a[m][1]<M:continue
        assert a[m][0]>M
        kind,num,idx,v=next(values).split()
        assert kind=='s' and int(num)==m
        i=int(idx)
        v=int(v)
        assert 1<=i<m
        rad=10**285
        lo,hi=v-rad,v+rad
        assert a[i][1]<lo<hi<M
        trial=([[*row] for row in d[0]],d[1][:],d[2][:],d[3][:])
        def test(interval,check):
            for j in range(i,m+1):
                D=append(trial,j,interval if j==i else (M,M))
                if check and j<m:assert D[0]>0, ('inactive prefix',m,j)
            return D
        assert test((lo,lo),False)[1]<0, ('cap low',m)
        assert test((hi,hi),False)[0]>0, ('cap high',m)
        test((lo,hi),True)
        count+=1
        print('m =',m,'last positive marginal price index =',i,flush=True)
    assert next(values,None) is None
    print('Verified',N,'dimensions, including',count,'capped lists.')
if __name__=='__main__':
    verify(Path(__file__).with_name('sja_roots.txt'))
