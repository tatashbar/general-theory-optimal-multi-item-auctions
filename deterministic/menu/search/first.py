from pathlib import Path
import numpy as np,sys
t=Path('../../bound/search.py').read_text().replace('../corner','../../corner')
exec(t[:t.index('a,b,c,d=')])
Xr=(k>=24)&(i<24)
Yr=(l>=24)&(j<24)
X0=Xr&(i+j<=40)
Y0=Yr&(i+j<=29)
X=np.broadcast_to(X0,m.shape)
Y=np.broadcast_to(Y0,m.shape)
T=(1,0,3,2)
I=(2,3,0,1)
def new(M):
 return np.broadcast_to(M,m.shape)
Q=np.zeros((2,n,n,n,n))
Q[0][X]=-3
Q[1][Y.transpose(T)]=-3
FX=new((i<12)|Xr)&~X
FY=new((j<12)|Yr|((k<24)&(j<18)))&~Y
mask=FX|FY
L=np.zeros_like(m)
L[FX]=np.maximum(np.minimum(ax,-ay),0)[FX]
L[FY]=-np.maximum(np.minimum(ay,-ax),0)[FY]
nn=H0.size
sgn=np.where(FX,1.,-1.)[mask]
def evalfg(x,eps):
 L[mask]=sgn*x[nn:]**2
 Q[0][mask]=-L[mask]
 Q[1][mask.transpose(T)]=L.transpose(T)[mask.transpose(T)]
 F=np.empty((2,n+1,n,n,n))
 H[1:n,1:n]=dst(x[:nn].reshape(H0.shape)*pre)
 F[0]=b0+np.diff(H,axis=1)
 F[1]=(b0-np.diff(H.transpose(1,0,2,3),axis=1)).swapaxes(-1,-2)
 D=np.zeros_like(F)
 P=np.empty_like(Q)
 r=sum(fun(n,F[u].ctypes.data,F[u].ctypes.data,D[u].ctypes.data,eps,Q[u].ctypes.data,Q[u].ctypes.data,P[u].ctypes.data) for u in range(2))
 dl=(P[1].transpose(T)-P[0])[mask]
 dl*=2*x[nn:]*sgn
 dg=np.diff(D[1,1:n],axis=1).transpose(T)-np.diff(D[0,1:n],axis=1)
 return 2*r,2*np.concatenate([(pre*dst(dg)).ravel(),dl])
x=np.concatenate([(dst(H0)/pre).ravel(),np.sqrt(np.abs(L[mask])+1e-5)])
schedule=[(.002,15),(.0005,28),(.0001,55),(.00003,95),(.000005,140)]
tag='first'
t0=time.time()
print('start',evalfg(x,1.e-8)[0]/n**4,flush=True)
for step,(eps,its) in enumerate(schedule):
 res=minimize(evalfg,x,args=(eps,),method='L-BFGS-B',jac=True,options=dict(maxiter=its,ftol=1e-15,gtol=1e-10,maxcor=6))
 x=res.x
 print(n,eps,res.nit,res.nfev,evalfg(x,1e-8)[0]/n**4,time.time()-t0,flush=True)
 np.save(tag+'seed.npy',x)
 np.save(tag+'field.npy',H[1:n,1:n])
 np.save(tag+'L.npy',L)
