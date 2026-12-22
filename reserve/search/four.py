import sys,ctypes as ct,time
import numpy as np
from scipy.optimize import minimize
from scipy.fft import dstn
from pathlib import Path
n=36
fun=ct.CDLL(str(Path('shift.so').resolve())).score
fun.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_double,ct.c_void_p,ct.c_void_p]
fun.restype=ct.c_double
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
start=np.load('fld42_22_.4977.npz')
init=start['H'].transpose(1,2,0)
H0[:,:,wh[0],wh[1]]=init
H0[:,:,wh[1],wh[0]]=-init.transpose(1,0,2)
def stream(x):return sym(dst(x.reshape(n-1,n-1,n,n)*pre))
nn=H0.size
h0=start['h']*n
mask=w&(i+1<=22)&(i+j+2<=42)
Q=np.zeros((n,n,n,n));Q[mask]=-50
dQ=np.zeros_like(Q)
cap=.4977
def evalfg(x,eps):
 H[1:n,1:n]=stream(x[:nn])
 h=np.zeros((n,n))
 h[wh]=np.clip(x[nn:]/n,0,1)
 h=h+h.T
 F=b0+np.diff(H,axis=1)
 G=F*(1-h);D=np.zeros_like(F)
 r=4*fun(n,G.ctypes.data,D.ctypes.data,eps,Q.ctypes.data,dQ.ctypes.data)
 r+=2*h.sum()*n**2*cap
 gh=4*(cap*n**2-((F*D).sum((0,1))+(F*D).sum((0,1)).T)[wh])/n
 gh*=((x[nn:]>0)|(gh<0))&((x[nn:]<n)|(gh>0))
 dg=-4*sym(np.diff(D[1:n],axis=1))*(1-h)
 return r,np.r_[(pre*dst(dg)).ravel(),gh]
x=np.r_[(dst(H0)/pre).ravel(),h0]
t0=time.time()
print(evalfg(x,1e-7)[0]/n**4,flush=True)
for eps,its in [(.0005,35),(.00016,45),(.00005,90),(.00002,120)]:
 res=minimize(evalfg,x,args=(eps,),method='L-BFGS-B',jac=True,options=dict(maxiter=its,ftol=1e-15,gtol=1e-10,maxcor=6))
 x=res.x
 print(n,eps,res.nit,res.nfev,evalfg(x,1e-8)[0]/n**4,time.time()-t0,flush=True)
 np.savez('sym22.npz',H=stream(x[:nn]),h=np.clip(x[nn:]/n,0,1))
