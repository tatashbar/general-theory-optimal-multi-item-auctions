"""Conditional revenue cap and first-good exclusion, using check_upper.py."""
import sys
from pathlib import Path
from check_upper import N, D, S, raw, unpack, cost
assert (N, D, S) == (36, 10**8, 10**10)
F=raw(unpack())
L=10
weights=(0,1,3,5,7,9)
den=2*D*L*S*N**4
cases=((455,False),(473,True),(502,False),(467,True),(505,False),(461,True),(508,False),(473,False),(498,False))
savings=[]
cells=[]
for k in range(22,N):
    for l in range(19):
        cell=[[0]*len(weights) for _ in range(2)]
        for i in range(N):
            for j in range(N):
                for I,J,K,T in ((i,j,k,l),(j,i,l,k)):
                    a,b=F(I,J,K,T)
                    c,d=(u*L for u in F(K,T,I,J))
                    base=cost(L*a,L*b,c,d)-1
                    if base<=0 or b<=0:
                        continue
                    omitted=K==k and i<23 and i+j+2<=45
                    deleted=max(0,base-cost(0,0,c,d))
                    for z,w in enumerate(weights):
                        saved=max(0,base-cost((L-w)*a,(L-w)*b,c,d))
                        cell[0][z]+=saved
                        cell[1][z]+=deleted if omitted else saved
        cells.append(cell)
for cap,omit in cases:
    savings.append(sum(max(v-w*cap*(2*D//1000)*S*N**2 for w,v in zip(weights,cell[omit])) for cell in cells))
totals=[savings[0]]+[savings[i]+3*savings[i+1] for i in (1,3,5,7)]
print('Denominator',den)
print('Per orientation',savings)
print('Combined savings',totals)
assert min(totals)*10**6>1056*den
