from pathlib import Path
exec(Path('first.py').read_text().split('Xr=')[0])
Xr=(k>=24)&(i<24)
Yr=(l>=24)&(j<24)
T=(1,0,3,2)
def new(M):
 return np.broadcast_to(M,m.shape)
nb=(i+j+2<=31)|((k>=24)&(i+j+2<=40))|((l>=24)&(i+j+2<=31))
# min B central 15/32 and stronger >=.5 from U
central=(k<24)&(l<24)
xb=(i<12)|Xr|(central&(i<16))
yb=(j<12)|Yr|((k<24)&(j<18))
X=new((Xr&(i+j+2<=42))|(xb&nb))
Y=new((Yr&(i+j+2<=31))|(yb&nb))
Q=np.zeros((2,n,n,n,n))
Z=np.array([X,Y.transpose(T)])*(-4.)
FX=new(xb)&~X
FY=new(yb)&~Y
both=FX&FY
mask=FX|FY
L=np.load('firstL.npy')
L[~mask]=0
init=np.load('firstfield.npy')
nn=H0.size
sgn=np.where(FX,1.,-1.)[mask]
free=both[mask]
cap=np.ones([n,n])*.49769
Mv=np.broadcast_to((k>=24),m.shape)[0,0]
def evalfg(x,eps):
 lz=x[nn:-n*n]
 L[mask]=np.where(free,lz,sgn*lz**2)
 Q[0]=Z[0]-L
 Q[1]=Z[1]+L.transpose(T)
 F=np.empty((2,n+1,n,n,n))
 H[1:n,1:n]=dst(x[:nn].reshape(H0.shape)*pre)
 F[0]=b0+np.diff(H,axis=1)
 F[1]=(b0-np.diff(H.transpose(1,0,2,3),axis=1)).swapaxes(-1,-2)
 hat=x[-n*n:].reshape(n,n)
 h=np.clip(hat/n,0,1)*Mv
 G=F.copy(); G[0]*=(1-h);G[1]*=(1-h.T)
 D=np.zeros_like(F); P=np.empty_like(Q)
 r=sum(fun(n,G[u].ctypes.data,G[u].ctypes.data,D[u].ctypes.data,eps,Q[u].ctypes.data,Q[u].ctypes.data,P[u].ctypes.data) for u in range(2))
 r+=(cap*h).sum()*n*n
 gh=(cap*n*n-(F[0]*D[0]).sum((0,1))-(F[1]*D[1]).sum((0,1)).T)/n
 gh*=((hat>0)|(gh<0))&((hat<n)|(gh>0))&Mv
 dl=(P[1].transpose(T)-P[0])[mask]
 dl*=np.where(free,1.,2*lz*sgn)
 dg=(np.diff(D[1,1:n],axis=1).transpose(T)-np.diff(D[0,1:n],axis=1))*(1-h)
 return 2*r,2*np.concatenate([(pre*dst(dg)).ravel(),dl,gh.ravel()])
x=np.concatenate([(dst(init)/pre).ravel(),np.where(free,L[mask],np.sqrt(np.abs(L[mask])+1.e-4)),np.zeros(n*n)])
schedule=[(.0002,20),(.00007,60),(.00002,100),(.000003,180)]
tag='valid'
t0=time.time()
print('start',evalfg(x,1.e-8)[0]/n**4,flush=True)
for step,(eps,its) in enumerate(schedule):
 res=minimize(evalfg,x,args=(eps,),method='L-BFGS-B',jac=True,options=dict(maxiter=its,ftol=1e-15,gtol=1e-10,maxcor=6))
 x=res.x
 print(n,eps,res.nit,res.nfev,evalfg(x,1e-8)[0]/n**4,time.time()-t0,'cap',np.clip(x[-n*n:]/n,0,1).max(),flush=True)
 np.save(tag+'seed.npy',x)
 np.save(tag+'field.npy',H[1:n,1:n])
 np.save(tag+'L.npy',L)
