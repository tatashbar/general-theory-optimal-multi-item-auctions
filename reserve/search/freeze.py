import sys,ctypes as ct,time
import numpy as np
from scipy.optimize import minimize
from scipy.fft import dstn
from pathlib import Path
n=36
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
import zlib
def write(tag, *args):
 vals=np.concatenate([np.rint(v).ravel() for v in args])
 assert max(abs(vals))<2**31
 Path('candidates/certificates/'+tag+'.z').write_bytes(zlib.compress(vals.astype('<i4').tobytes(),9))
x=np.load('as2.npy')
hat=x[2*nn:].reshape((2,n,n));h=np.clip(hat/n,0,1)
zone=(k>=24)&(l<k-7)
hs=h*(zone|zone.swapaxes(-1,-2))[0,0]
write('small',hs*1e6,*[dst(x[nn*u:nn*(1+u)].reshape(H0.shape)*pre)*1e8 for u in range(2)])
for name in ['sym22']:
 if not Path(name+'.npz').exists():continue
 ds=np.load(name+'.npz');T=ds['H'].transpose(0,2,1,3).reshape(1260,1260)
 assert np.max(abs(T+T.T))<1e-8
 write(name,ds['h']*1e6,T[np.triu_indices(1260,1)]*1e8)
for s in ['431']:
 ds=np.load('fldz45_23_.'+s+'.npz')
 write('large'+s,ds['h']*1e6,ds['H']*1e8)
