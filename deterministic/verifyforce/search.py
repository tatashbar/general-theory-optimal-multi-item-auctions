"""Optional search only. Run in this directory as explained in the README."""
import sys,ctypes as ct,time
import numpy as np
from scipy.optimize import minimize
from scipy.fft import dstn
from pathlib import Path
n=36
fun=ct.CDLL(str(Path('fit.so').resolve())).score
fun.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_void_p,ct.c_void_p,ct.c_void_p]; fun.restype=ct.c_double
import zlib
sys.path.insert(0,'../corner')
import check_upper as cu
H0=np.array(cu.unpack())[36:36*36,36:36*36].reshape(35,36,35,36).transpose(0,2,1,3).astype(float)/1e8
i,j,k,l=np.ogrid[:n,:n,:n,:n]
p=2*np.sin(np.arange(1,n)*np.pi/(2*n))
pre=1/np.sqrt((p**2)[:,None]+(p**2)[None,:])[:,:,None,None]
def dst(H):return dstn(H,type=1,axes=(0,1),norm='ortho',workers=3)
b0=np.zeros((n+1,n,1,1))
for ii in range(1,n+1):
    for jj in range(n): b0[ii,jj]=1.5*ii/n - (n/(2*ii) if jj<ii else n*ii/(2*jj*(jj+1)))
H=np.zeros((n+1,n+1,n,n))
nn=H0.size
tag='candidate'
mask=np.broadcast_to((k>=24)&(k+l>=48),(n,n,n,n))
Q=np.zeros((2,2,n,n,n,n))
H[1:n,1:n]=H0
F=b0+np.diff(H,axis=1)
m=(F[:-1]+F[1:])/2
mid=m-np.maximum(m.transpose(2,3,0,1),0)
L=np.maximum(np.minimum(mid,-mid.transpose(1,0,3,2)),0)*mask
def evalfg(x,eps):
 L[mask]=x[2*nn:]**2 if squared else np.maximum(x[2*nn:],0)
 Q[0,0]=-L
 Q[0,1]=L.transpose(1,0,3,2)
 F=np.empty((2,2,n+1,n,n,n))
 for u in range(2):
  H[1:n,1:n]=dst(x[nn*u:nn*(1+u)].reshape(H0.shape)*pre)
  F[u,0]=b0+np.diff(H,axis=1)
  F[u,1]=b0-np.diff(H.transpose(1,0,2,3),axis=1)
 G=F
 D=np.zeros_like(G)
 P=np.empty_like(Q)
 G[:,1]=G[:,1].swapaxes(-1,-2).copy()
 r=sum(fun(n,G[u,v].ctypes.data,G[1-u,v].ctypes.data,D[u,v].ctypes.data,eps,Q[u,v].ctypes.data,Q[1-u,v].ctypes.data,P[u,v].ctypes.data) for u in range(2) for v in range(2))
 D[:,1]=D[:,1].swapaxes(-1,-2).copy()
 dl=(P[0,1].transpose(1,0,3,2)-P[0,0])[mask]
 dl*=2*x[2*nn:] if squared else ((x[2*nn:]>0)|(dl<0))
 gs=[]
 for u in range(2):
  dg=(np.diff(D[u,1,1:n],axis=1).transpose(1,0,2,3)-np.diff(D[u,0,1:n],axis=1))
  gs.append((pre*dst(dg)).ravel())
 return r,np.concatenate([*gs,dl])
x=np.concatenate([(dst(H0)/pre).ravel()]*2+[L[mask]])
schedule=[(.00025,10),(.00016,25),(.00004,70),(.000015,90),(.000005,110),(.000002,180),
          (.00015,80),(.00004,140),(.00001,225),(.00075,85)]
t0=time.time()
for step,(eps,its) in enumerate(schedule):
 squared=(step==len(schedule)-1)
 if squared:
  x[2*nn:]=np.sqrt(np.maximum(x[2*nn:],0)+1e-9)
 res=minimize(evalfg,x,args=(eps,),method='L-BFGS-B',jac=True,options=dict(maxiter=its,ftol=1e-15,gtol=1e-10,maxcor=6))
 x=res.x
 print(n,eps,res.nit,res.nfev,evalfg(x,1e-8)[0]/n**4,time.time()-t0,flush=True)

 if not squared: continue
 for u in range(2):
  T=dst(x[nn*u:nn*(1+u)].reshape(H0.shape)*pre)
  Path('candidate_field%d.z'%u).write_bytes(zlib.compress(np.rint(T*1e8).astype('<i4').tobytes()))
 Path('candidate_charges.z').write_bytes(zlib.compress(np.rint(L*2e8).astype('<i4').tobytes()))
