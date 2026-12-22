import sys,ctypes as ct,time
import numpy as np
from scipy.optimize import minimize
from scipy.fft import dstn
from pathlib import Path
n=36
fun=ct.CDLL(str(Path('asym.so').resolve())).score
fun.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_void_p,ct.c_void_p]; fun.restype=ct.c_double
H0=np.load('seed.npy')
i,j,k,l=np.ogrid[:n,:n,:n,:n]
w=(k>=24)&(l<k-6)
wh=np.where(w.reshape(n,n))
p=2*np.sin(np.arange(1,n)*np.pi/(2*n))
pre=1/np.sqrt((p**2)[:,None]+(p**2)[None,:])[:,:,None,None]
def dst(H):return dstn(H,type=1,axes=(0,1),norm='ortho',workers=3)
def sym(H):return .5*(H-H.transpose(1,0,3,2))
b0=np.zeros((n+1,n,1,1))
for ii in range(1,n+1):
    for jj in range(n): b0[ii,jj]=1.5*ii/n - (n/(2*ii) if jj<ii else n*ii/(2*jj*(jj+1)))
H=np.zeros((n+1,n+1,n,n))
nn=H0.size
small=float(sys.argv[1]);tag=sys.argv[2]
cap=np.zeros((2,n,n))
cap[0][wh]=17/36-small*.25
cap[0][wh[::-1]]=cap[1][wh]=cap[1][wh[::-1]]=.4977+.17*small
Q=np.zeros((2,2,n,n,n,n))
Q[0,0][w&(i<23)&(i+j+2<=45)]=-50
x0=[];hs=[]
for u in range(2):
 tt=H0.copy(); blank=np.zeros((n,n))
 for v in range(2):
  init=np.load('fld45_23_.47223.npz' if u+v==0 else 'fld0_0_.4977.npz')
  ins=init['H'].transpose(1,2,0)
  tt[:,:,wh[0],wh[1]] = ins if v==0 else tt[:,:,wh[0],wh[1]]
  if v==1: tt[:,:,wh[1],wh[0]] = -ins.transpose(1,0,2)
  blank[wh[::1 if v==0 else -1]]=init['h']*n
 x0.append((dst(tt)/pre).ravel());hs.append(blank.ravel())
def evalfg(x,eps):
 hat=x[2*nn:].reshape((2,n,n)); h=np.clip(hat/n,0,1)*(cap>0)
 F=np.empty((2,2,n+1,n,n,n))
 for u in range(2):
  H[1:n,1:n]=dst(x[nn*u:nn*(1+u)].reshape(H0.shape)*pre)
  F[u,0]=b0+np.diff(H,axis=1)
  F[u,1]=b0-np.diff(H.transpose(1,0,2,3),axis=1)
 G=F*(1-h[:,None,None,None]); D=np.zeros_like(G)
 G[:,1]=G[:,1].swapaxes(-1,-2).copy()
 r=sum(fun(n,G[u,v].ctypes.data,G[1-u,v].ctypes.data,D[u,v].ctypes.data,eps,Q[u,v].ctypes.data,Q[1-u,v].ctypes.data) for u in range(2) for v in range(2))
 D[:,1]=D[:,1].swapaxes(-1,-2).copy()
 r+=(cap*h).sum()*n*n
 gh=(cap*n*n-(F*D).sum((1,2,3)))/n
 gh*=((hat>0)|(gh<0))&((hat<n)|(gh>0))&(cap>0)
 gs=[]
 for u in range(2):
  dg=(np.diff(D[u,1,1:n],axis=1).transpose(1,0,2,3)-np.diff(D[u,0,1:n],axis=1))*(1-h[u])
  gs.append((pre*dst(dg)).ravel())
 return r,np.concatenate([*gs,gh.ravel()])
x=np.concatenate(x0+hs)
if Path(tag+'.npy').exists(): x=np.load(tag+'.npy')
t0=time.time(); print('initial',evalfg(x,1e-7)[0]/n**4,flush=True)
for eps,its in [(.0003,45),(.00012,70),(.00004,110),(.000015,130)]:
 res=minimize(evalfg,x,args=(eps,),method='L-BFGS-B',jac=True,options=dict(maxiter=its,ftol=1e-15,gtol=1e-10,maxcor=6))
 x=res.x; np.save(tag+'.npy',x)
 print(n,eps,res.nit,res.nfev,evalfg(x,1e-8)[0]/n**4,time.time()-t0,flush=True)
