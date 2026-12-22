"""Rebuild a seed on the archived lattice and the base field endpoints."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'previous'/'code'))
from check_upper import N, D, unpack, raw
from itertools import product
H=unpack()
m=N*(N-1)
seed=np.asarray(H)[N:N+m,N:N+m].reshape(N-1,N,N-1,N).transpose(0,2,1,3)/D
np.save('seed.npy',seed)
F=raw(H)
a,b=np.zeros((2,N,N,N,N))
for i,j,k,l in product(range(N),repeat=4):
    a[i,j,k,l],b[i,j,k,l]=F(i,j,k,l)
np.savez('ab.npz',a=a/(2*D),b=b/(2*D))
