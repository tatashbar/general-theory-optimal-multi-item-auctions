"""Optional numerical generation for the one-fractional-profile witness."""
from pathlib import Path
import sys
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
from itertools import product
from fractions import Fraction as Q
import numpy as np
import json,gzip
T=list(product([1,4,5],repeat=2));V=list(product(T,repeat=2));idx={v:k for k,v in enumerate(V)}
def var(v,i,j):return 6*idx[v]+3*i+j
C=np.zeros(486)
def build():
 for k,v in enumerate(V):
    for j in range(2):yield (k,j),{var(v,i,j):1 for i in range(2)},1
    for i,t in enumerate(v):
        for j in range(2):C[var(v,i,j)]=t[j]
        C[var(v,i,2)]=-1
        for l,r in enumerate(T):
            if r==t:continue
            w=v[:i]+(r,)+v[i+1:]
            row={var(v,i,2):-1,var(w,i,2):1}
            row.update({var(w,i,j):t[j]-r[j] for j in range(2)})
            yield (k,i,l),row,0
A=[];b=[];keys=[]
for key,row,rhs in build():
 v=np.zeros(486)
 for i,q in row.items():v[i]=q
 A.append(v);b.append(rhs);keys.append(key)
low=(4,1);high=(5,1)
S=np.zeros(486)
S[var((low,high),1,1)]=S[var((high,low),0,1)]=1
out={}
for sign in [-1,1]:
    q=linprog(-C,A_ub=A+[sign*S],b_ub=b+[min(sign,0)],method='highs-ds')
    assert q.success
    out[str(sign)]=[[k,str(Q(-y).limit_denominator())] for k,y in enumerate(q.ineqlin.marginals) if y < -1e-9]
flags=np.ones((81,2,3))
flags[:,:,2]=0
flags[9*1+2,:,:]=0
r=linprog(-C,A_ub=A,b_ub=b,integrality=flags.ravel(),method='highs',options={'mip_rel_gap':0})
assert r.success
out['primal']=[str(Q(x).limit_denominator()) for x in r.x]
path=Path('candidate_frontier.json.gz')
path.write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from frontier import check
check(path)
