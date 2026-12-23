import sys,ctypes as ct,time
import numpy as np
from scipy.optimize import minimize
from scipy.fft import dstn
from scipy.ndimage import map_coordinates
from pathlib import Path
n=int(sys.argv[1]);tag=sys.argv[2];start=sys.argv[3]
f=ct.CDLL(str(Path('fast.so').resolve())).value
f.argtypes=[ct.c_int]+[ct.c_void_p]*6+[ct.c_double]; f.restype=ct.c_double
if start=='valid':
 H0=np.load('validfield.npy').transpose(2,3,0,1)
 L0=np.load('validL.npy').transpose(2,3,0,1)
else:
 H0=np.load(start+'H.npy')
 L0=np.load(start+'L.npy')
m=H0.shape[0]
print('seed',m,'target',n,flush=True)
H=np.zeros((n,n,n+1,n+1))
def interp(a,axis,src):
 d=np.arange(n+1)*m/n if src else np.clip((np.arange(n)+.5)*m/n-.5,0,m-1)
 k=np.clip(np.floor(d).astype(int),0,a.shape[axis]-2)
 delta=d-k
 dx=delta.reshape((1,)*axis+(-1,)+(1,)*(3-axis))
 return a.take(k,axis=axis)*(1-dx)+a.take(k+1,axis=axis)*dx
hh=np.pad(H0,[(0,0),(0,0),(1,1),(1,1)])
for z in range(4):
 hh=interp(hh,z,z>=2)
 L0=interp(L0,z,False)
H[:]=hh*(n/m)
del hh,H0
k,l,i,j=np.ogrid[:n,:n,:n,:n]
Xr=(3*k>=2*n)&(3*i<2*n)
Yr=(3*l>=2*n)&(3*j<2*n)
nb=((i+j+2)*100000<=86192*n)|((3*k>=2*n)&((i+j+2)*96<=109*n))
central=(3*k<2*n)&(3*l<2*n)
xb=(3*i<n)|Xr|(central&((i+1)*32<=n*15))
yb=(3*j<n)|Yr|((3*k<2*n)&(2*j<n))
X=(Xr&((i+j+2)*6<=7*n))|(xb&nb)
Y=yb&nb
flag=np.ascontiguousarray(X.astype(np.int8)+Y.astype(np.int8)*2)
FX=xb&~X&~Y
FY=yb&~Y&~X
mask=np.flatnonzero(FX|FY)
both=(FX&FY).ravel()[mask]
sgn=np.where(FX.ravel()[mask],1.,-1.)
L=np.zeros((n,n,n,n))
gl=np.zeros_like(L);gh=np.zeros_like(H)
b=np.zeros((n+1,n))
for v in range(1,n+1):
 for w in range(n): b[v,w]=1.5*v/n - (n/(2*v) if w<v else n*v/(2*w*(w+1)))
p=2*np.sin(np.arange(1,n)*np.pi/(2*n))
pre=1/np.sqrt((p**2)[:,None]+(p**2)[None,:])
def dst(V):return dstn(V,type=1,axes=(2,3),norm='ortho',workers=7)
h=H[:,:,1:n,1:n]
nn=h.size
lst=L0.ravel()[mask]
del L0
x=np.concatenate([(dst(h)/pre).ravel(),np.where(both,lst,np.sqrt(np.maximum(lst*sgn,0)+1e-5))])
t0=time.time()
def fg(x,eps):
 h[:]=dst(x[:nn].reshape(h.shape)*pre)
 y=x[nn:]
 L.ravel()[mask]=np.where(both,y,sgn*y*y)
 gh.fill(0)
 r=f(n,H.ctypes.data,L.ctypes.data,gh.ctypes.data,gl.ctypes.data,b.ctypes.data,flag.ctypes.data,eps)
 g=np.empty_like(x)
 g[:nn]=(dst(gh[:,:,1:n,1:n])*pre).ravel()
 g[nn:]=gl.ravel()[mask]*np.where(both,1.,2*sgn*y)
 return r*.5,g
def measure(x):
 print('value',2*fg(x,1e-8)[0]/n**4,'time',time.time()-t0,flush=True)
measure(x)
if Path(tag+'H.npy').exists() and tag==start: schedule=[(.000025,140),(.000004,220)]
else:schedule=[(.002,24),(.0003,65),(.00008,95),(.00002,120),(.000004,200)]
for eps,its in schedule:
 res=minimize(fg,x,args=(eps,),method='L-BFGS-B',jac=True,options=dict(maxiter=its,ftol=1e-15,gtol=1e-10,maxcor=5))
 x=res.x
 print(n,eps,res.nit,res.nfev,end=' ')
 measure(x)
 np.save(tag+'H.npy',h)
 np.save(tag+'L.npy',L)
