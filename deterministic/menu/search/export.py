"""Quantize a witness for Theorem F.133. Never overwrite the stored streams."""
import zlib
from pathlib import Path
import numpy as np
for sym,name in [('H','field'),('L','charges')]:
    a=np.rint(np.load('f48'+sym+'.npy')*10**8)
    if np.max(abs(a))>=2**31:raise ArithmeticError()
    if sym=='L':
        k,l,i,j=np.ogrid[:48,:48,:48,:48]
        a[(a<0)&(j>=22)&(j<24)&(k<32)&(l<32)]=0
    Path('candidate_'+name+'.z').write_bytes(zlib.compress(a.astype('<i4').tobytes(),7))
