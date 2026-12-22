import sys,ctypes as ct,time
import numpy as np
from scipy.optimize import minimize
from scipy.fft import dstn
from pathlib import Path
lib=ct.CDLL(str(Path('opt.so').resolve()))
fun=lib.score
fun.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_double]
fun.restype=ct.c_double
A=2/3
n=36
ds=np.load('ab.npz')
a,b=ds['a'],ds['b']
i,j=np.indices((n,n))
zone=sys.argv[1:2]==["large"]
if zone: del sys.argv[1]
k,l=np.where((i>=24)&(j<i-(7 if zone else 6)))
H0=np.load('seed.npy')
start=H0[:,:,k,l].transpose(2,0,1)
b0=np.zeros((n+1,n))
for ii in range(1,n+1):
    for jj in range(n): b0[ii,jj]=1.5*ii/n - (n/(2*ii) if jj<ii else n*ii/(2*jj*(jj+1)))
p=2*np.sin(np.arange(1,n)*np.pi/(2*n))
pre=1/np.sqrt((p**2)[:,None]+(p**2)[None,:])
def dst(H):return dstn(H,type=1,axes=(1,2),norm='ortho',workers=3)
C=np.ascontiguousarray(np.stack([np.stack((z[k,l],z[l,k].transpose(0,2,1))) for z in (a,b)],axis=-1))
H=np.zeros((len(k),n+1,n+1))
def stream(x): return dst(x.reshape(start.shape)*pre)
zmax,xmax,cap=map(float,sys.argv[1:])
mask=(i+1<=xmax)&(i+j+2<=zmax)
print(mask.sum(),len(k))
def evalfg(x,eps,alter=True):
    xx,hat=x[:-len(k)],x[-len(k):]
    h=np.clip(hat/n,0,1)
    H[:,1:n,1:n]=stream(xx)
    f=b0+np.diff(H,axis=2)
    g=b0.T-np.diff(H,axis=1)
    s=np.stack([np.stack((f[:,:-1],g[:,:,:-1])),np.stack((f[:,1:],g[:,:,1:]))],axis=-1)
    F=np.ascontiguousarray(s*(1-h)[None,:,None,None,None])
    if alter: F[0,:,mask]=-2
    G=np.empty_like(F)
    r=fun(F.size//2,F.ctypes.data,C.ctypes.data,G.ctypes.data,eps)
    r+=h.sum()*n*n*cap
    gh=(n*n*cap-(s*G).sum((0,2,3,4)))/n
    gh*=((hat>0)|(gh<0))&((hat<n)|(gh>0))
    df=G[0,:,1:,:,0]+G[0,:,:-1,:,1]
    dg=G[1,:,:,1:,0]+G[1,:,:,:-1,1]
    dh=(np.diff(dg,axis=1)-np.diff(df,axis=2))*(1-h)[:,None,None]
    return r,np.r_[(pre*dst(dh)).ravel(),gh]
x=np.r_[(dst(start)/pre).ravel(),np.zeros(len(k))]
t0=time.time()
base=evalfg(x,1e-9,False)[0]
print('base',base, (base-evalfg(x,1e-9)[0])/n**4,flush=True)
for eps,its in [(.0006,40),(.0002,50),(.00005,95),(.00002,130)]:
    res=minimize(evalfg,x,args=(eps,),method='L-BFGS-B',jac=True,options=dict(maxiter=its,ftol=1e-15,gtol=1e-10,maxcor=6))
    x=res.x
    tag=('z' if zone else '')+'_'.join(sys.argv[1:])
    np.savez('fld'+tag+'.npz',H=stream(x[:-len(k)]),h=np.clip(x[-len(k):]/n,0,1))
    print(n,eps,res.nit,res.nfev,(base-res.fun)/n**4,(base-evalfg(x,1e-9)[0])/n**4,'seconds',time.time()-t0,flush=True)
