import numpy as np,ctypes as ct,sys,time
from scipy.optimize import minimize
from scipy.fft import dstn
from pathlib import Path
import zlib
sys.path.insert(0,'../corner')
import check_upper as cu
n=36
fun=ct.CDLL(str(Path('fit.so').resolve())).score
fun.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_void_p,ct.c_void_p,ct.c_void_p]; fun.restype=ct.c_double
H0=np.array(cu.unpack())[36:36*36,36:36*36].reshape(35,36,35,36).transpose(0,2,1,3).astype(float)/1e8
i,j,k,l=np.ogrid[:n,:n,:n,:n]
p=2*np.sin(np.arange(1,n)*np.pi/(2*n))
pre=1/np.sqrt((p**2)[:,None]+(p**2)[None,:])[:,:,None,None]
def dst(H):return dstn(H,type=1,axes=(0,1),norm='ortho',workers=2)
b0=np.zeros((n+1,n,1,1))
for ii in range(1,n+1):
 for jj in range(n): b0[ii,jj]=1.5*ii/n - (n/(2*ii) if jj<ii else n*ii/(2*jj*(jj+1)))
H=np.zeros((n+1,n+1,n,n));H[1:n,1:n]=H0
F=b0+np.diff(H,axis=1)
m=(F[:-1]+F[1:])/2
adv=m-np.maximum(m.transpose(2,3,0,1),0)
ax=adv;ay=ax.transpose(1,0,3,2)
a,b,c,d=24,21,36,18
tag='candidate_'
cap=0.7
mx=(k>=a)&(l>=b)&(i<c)
out=np.broadcast_to(mx&(i+j+2<=c+d),m.shape)
mask=np.broadcast_to(mx&~out,m.shape)
Q=np.zeros((2,2,n,n,n,n))
Q[0,0][out]=-cap
L=np.zeros_like(m)
L[mask]=np.maximum(np.minimum(ax,-ay),0)[mask]
nn=H0.size
def evalfg(x,eps):
 L[mask]=x[2*nn:]**2
 Q[0,0][mask]=-L[mask]
 Q[0,1]=L.transpose(1,0,3,2)
 F=np.empty((2,2,n+1,n,n,n))
 for u in range(2):
  H[1:n,1:n]=dst(x[nn*u:nn*(1+u)].reshape(H0.shape)*pre)
  F[u,0]=b0+np.diff(H,axis=1)
  F[u,1]=b0-np.diff(H.transpose(1,0,2,3),axis=1)
 F[:,1]=F[:,1].swapaxes(-1,-2).copy()
 D=np.zeros_like(F)
 P=np.empty_like(Q)
 r=sum(fun(n,F[u,v].ctypes.data,F[1-u,v].ctypes.data,D[u,v].ctypes.data,eps,Q[u,v].ctypes.data,Q[1-u,v].ctypes.data,P[u,v].ctypes.data) for u in range(2) for v in range(2))
 D[:,1]=D[:,1].swapaxes(-1,-2).copy()
 dl=(P[0,1].transpose(1,0,3,2)-P[0,0])[mask]
 dl*=2*x[2*nn:]
 gs=[]
 for u in range(2):
  dg=np.diff(D[u,1,1:n],axis=1).transpose(1,0,2,3)-np.diff(D[u,0,1:n],axis=1)
  gs.append((pre*dst(dg)).ravel())
 return r,np.concatenate([*gs,dl])
x=np.concatenate([(dst(H0)/pre).ravel()]*2+[np.sqrt(L[mask]+1e-5)])
schedule=[(.001,20),(.0003,50),(.0001,90),(.00003,140),(.000008,180)]

t0=time.time()
print('start',evalfg(x,1.e-8)[0]/n**4,flush=True)
for step,(eps,its) in enumerate(schedule):
 res=minimize(evalfg,x,args=(eps,),method='L-BFGS-B',jac=True,options=dict(maxiter=its,ftol=1e-15,gtol=1e-10,maxcor=6))
 x=res.x
 print(n,eps,res.nit,res.nfev,evalfg(x,1e-8)[0]/n**4,time.time()-t0,'edge',(L[-1].sum()+L[:,:,24,:].sum())/n**3,flush=True)
 np.save(tag+'.npy',x)
 for u in range(2):
  T=dst(x[nn*u:nn*(1+u)].reshape(H0.shape)*pre)
  Path(tag+'field%d.z'%u).write_bytes(zlib.compress(np.rint(T*1e8).astype('<i4').tobytes()))
 Path(tag+'charges.z').write_bytes(zlib.compress(np.rint(L*2e8).astype('<i4').tobytes()))
