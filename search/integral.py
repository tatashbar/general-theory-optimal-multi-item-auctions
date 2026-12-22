"""Optional numerical reconstruction of integral optimum witnesses.
Use only on the grids listed below. Run from the replication root.
"""
import gzip,json,sys
import numpy as np
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
assert __debug__
n,m,b=map(int,sys.argv[1:4])
assert m==2 and ((n==2 and 4<=b<=7) or (n==3 and b==4))
root=Path(__file__).resolve().parents[1]
D=json.loads(gzip.decompress((root/f'certificates/grid_{n}_{m}_{b}.json.gz').read_bytes()))
ts=list(product(range(1,b+1),repeat=m));T=np.array(ts);V=list(product(range(len(ts)),repeat=n))
cap=np.zeros((len(V),2))
for key,z in D['dual']:
 if len(key)==2:cap[key[0],key[1]]+=float(Q(z))
cap=cap.reshape((len(ts),)*n+(m,))
B=np.array(list(product([0,1],repeat=2)))
candidates=[]
for a,c,d in product(range(b+1),range(b+1),range(2*b+1)):
    if max(a,c)<=d<=min(a+b,c+b):
        p=np.array([0,c,a,d])
        uu=(T@B.T-p).max(axis=1)
        if np.all((T@B.T-uu[:,None]).max(axis=0)==p):
            candidates.append(p)
P=np.array(candidates)
score=T@B.T-P[:,None,:]
ties=score==score.max(axis=2)[:,:,None]
menus={}
for i in range(n):
    for w in product(range(len(ts)),repeat=n-1):
        cc=cap[w[:i]+(slice(None),)+w[i:]]
        net=np.where(ties,P[:,None,:]-cc@B.T,-np.inf)
        hi=net.max(axis=2)
        v=hi.sum(axis=1)
        assert abs(v.max())<1e-8
        M=np.where(v>=-1e-8)[0]
        masks=((net[M]>=hi[M][:,:,None]-1e-8)@np.array([1,2,4,8])).astype('uint8')
        menus[i,w]={a:mm for a,mm in zip(M,masks)}
print('menus',len(P),sum(len(x) for x in menus.values()))

# Compatibility of sets of allowed bundle choices at a profile.
def tst(pre):
    combos=np.array(list(product(range(4),repeat=n)))
    total=B[combos].sum(axis=1)
    relevant=combos[(np.all(total<=1,axis=1))&(np.all(total>=pre,axis=1))]
    rt=np.zeros((16,)*n,dtype='bool')
    for ops in relevant:
        rt[np.ix_(*[np.where(np.arange(16)&(1<<a))[0] for a in ops])]=True
    return rt
test={r:tst(r) for r in product(range(2),repeat=2)}
def prune(menus):
    while True:
        gone=0
        for v in V:
            ids=[(i,v[:i]+v[i+1:]) for i in range(n)]
            code=np.array([np.bitwise_or.reduce([mask[t] for mask in menus[k].values()]) for k,t in zip(ids,v)])
            sat=test[tuple((cap[v]>1e-8).astype(int))]
            if not sat[tuple(code)]:print('UNSAT',ids,v);return False
            for i,k in enumerate(ids):
                setsat=sat[tuple(code[:i])+(slice(None),)+tuple(code[i+1:])]
                for r in list(menus[k]):
                    if not setsat[menus[k][r][v[i]]]:
                        del menus[k][r];gone+=1
        if not gone:break
        print('gone',gone)
    return True
from collections import Counter
assert prune(menus)
print('remaining',Counter(len(x) for x in menus.values()))

# Exactly one menu per slice, forbidding each incompatible combination.
def solve(d):
    from scipy.sparse import coo_matrix
    from scipy.optimize import milp,LinearConstraint
    ix={key:k for k,key in enumerate((w,c) for w in d for c in d[w])}
    rows=[];cols=[];lo=[];hi=[];seen=set()
    def add(col,a,h):
        if (col,a,h) in seen:return
        seen.add((col,a,h));rows.extend([len(lo)]*len(col));cols.extend(list(col));lo.append(a);hi.append(h)
    for key in d:add(tuple(ix[key,c] for c in d[key]),1,1)
    from collections import defaultdict
    for v in V:
        ids=[(i,v[:i]+v[i+1:]) for i in range(n)]
        codes=[defaultdict(list) for i in range(n)]
        for i,k in enumerate(ids):
            for c,masks in menus[k].items():codes[i][masks[v[i]]].append(ix[k,c])
        sat=test[tuple((cap[v]>1e-8).astype(int))]
        active=[i for i in range(n) if len(codes[i])>1]
        for masks in product(*codes):
            if not sat[masks]:
                col=tuple(k for i in active for k in codes[i][masks[i]])
                assert col
                add(col,0,len(active)-1)
    print('variables',len(ix),'constraints',len(lo))
    A=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(lo),len(ix)))
    res=milp(np.zeros(len(ix)),constraints=LinearConstraint(A,lo,hi),integrality=1,options={'time_limit':60})
    print(res.message)
    assert res.success
    winner={key:c for (key,c),k in ix.items() if res.x[k]>.5}
    out=[]
    combos=np.array(list(product(range(4),repeat=n)))
    total=B[combos].sum(axis=1)
    lookup={}
    for pre in test:
        for acts in combos[np.all(total<=1,axis=1)&np.all(total>=pre,axis=1)]:
            for allowed in product(*[np.where(np.arange(16)&(1<<a))[0] for a in acts]):
                lookup[pre,allowed]=acts
    for v in V:
        ids=[(i,v[:i]+v[i+1:]) for i in range(n)]
        allowed=tuple(d[k][winner[k]][t] for k,t in zip(ids,v))
        acts=lookup[tuple((cap[v]>1e-8).astype(int)),allowed]
        for t,k,a in zip(v,ids,acts):
            out+=list(map(str,B[a]))+[str(T[t]@B[a]-P[winner[k],a])]
    D['primal']=out
    path=Path(f'candidate_{n}_{m}_{b}.json.gz')
    path.write_bytes(gzip.compress(json.dumps(D,separators=(',',':')).encode(),mtime=0))
    sys.path.insert(0,str(root/'code'))
    from check_grids import check
    check(path)
solve(menus)
