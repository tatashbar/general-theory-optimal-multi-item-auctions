"""Independent field reader and integer evaluation. Compare each of the 48 row totals."""
from array import array
from fractions import Fraction as Q
from pathlib import Path
from subprocess import run,check_output
import os,sys,zlib,tempfile
root=Path(__file__).resolve().parent
def get(name):
    a=array('i')
    a.frombytes(zlib.decompress((root/name).read_bytes()))
    if sys.byteorder=='big':a.byteswap()
    if a.itemsize!=4:raise ValueError()
    return a
H=get('field.z')
L=get('charges.z')
D=10**8
def ceil(a):return -((-a.numerator)//a.denominator)
def radial(i,j):
    if i==0:return 0
    d=Q(1,i) if i>j else Q(i,j*j+j)
    return ceil(D*(Q(i,32)-24*d))
R=[[radial(i,j) for j in range(48)] for i in range(49)]
def pool(l,r,w,dead):
    if dead:return (-8*D,-8*D)
    if l>r:return (l+r+w,)*2
    return 2*l+w,2*r+w
def row(i,j):
    data=array('q')
    for t in range(48):
        for r in range(48):
            z=48*t+r
            def h(i,j):
                if 0<i<48 and 0<j<48:return H[z*2209+47*i+j-48]
                return 0
            ll,lr,ul,ur=h(i,j),h(i+1,j),h(i,j+1),h(i+1,j+1)
            q=L[z*2304+i*48+j]
            central=max(t,r)<32
            sx=i<(32 if t>=32 else 22 if central else 16)
            sy=j<(32 if r>=32 else 22 if central else 16)
            nb=i+j+2<=(54 if t>=32 else 41)
            dx=(sx and nb) or (i<32 and t>=32 and i+j+2<=56)
            dy=sy and nb
            if q and (dx or dy or (not sx if q>0 else not sy)):raise ValueError()
            data.extend(pool(R[i][j]+ul-ll,R[i+1][j]+ur-lr,-2*q,dx))
            data.extend(pool(R[j][i]+ll-lr,R[j+1][i]+ul-ur,2*q,dy))
    if data.itemsize!=8:raise ValueError()
    return data
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'audit'
        flags=['-fopenmp'] if os.environ.get('SERIAL')!='1' else []
        run([os.environ.get('CXX','g++'),'-std=c++17','-O3',*flags,str(root/'audit.cpp'),'-o',str(exe)],check=True)
        os.environ.setdefault('OMP_NUM_THREADS','6')
        with tempfile.TemporaryFile() as f:
            for i in range(48):
                for j in range(48):row(i,j).tofile(f)
            f.seek(0)
            got=list(map(int,check_output([str(exe)],stdin=f).split()))
    want=[int(s.split()[2]) for s in (root/'results.txt').read_text().splitlines() if s.startswith('row ')]
    if got!=want or len(got)!=48 or sum(got)!=61017344880033675584:raise ValueError("inconsistent totals")
    print('PASS independent replay, 48 rows, numerator',sum(got))
