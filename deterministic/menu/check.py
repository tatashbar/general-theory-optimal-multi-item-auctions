"""Run from any directory. Python 3, GNU C++17, optional OpenMP threads."""
import os,sys,zlib,subprocess,tempfile
from pathlib import Path
from fractions import Fraction
from array import array
root=Path(__file__).resolve().parent
def decode(name,length):
    buf=array('i')
    buf.frombytes(zlib.decompress((root/name).read_bytes()))
    if buf.itemsize!=4 or len(buf)!=length: raise ValueError('stream length')
    if sys.byteorder!='little':buf.byteswap()
    return buf.tobytes()
def run():
    n=48
    data=decode('field.z',n*n*(n-1)**2)+decode('charges.z',n**4)
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'verify'
        flags=['-fopenmp'] if os.environ.get('SERIAL')!='1' else []
        subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3',*flags,str(root/'verify.cpp'),'-o',str(exe)],check=True)
        os.environ.setdefault('OMP_NUM_THREADS','6')
        out=subprocess.check_output([str(exe)],input=data).decode()
    print(out,end='')
    rows=[int(x.split()[2]) for x in out.splitlines() if x.startswith('row ')]
    u=next(x for x in out.splitlines() if x.startswith('upper '))
    value=Fraction(int(u.split()[1]),int(u.split()[3]))
    if len(rows)!=48 or sum(rows)!=int(u.split()[1]) or int(u.split()[3])!=16*192**4*8*10**8*4:raise ArithmeticError()
    sys.path.insert(0,str(root.parent/'corner'))
    from lower.lower import calc
    parts=calc()
    exact=sum(parts)
    if not value<Fraction(87697466,10**8)<parts[0]:raise ArithmeticError()
    print("PASS deterministic base revenue",parts[0])
    floor=Fraction(87697798291547,10**14)
    if not value<Fraction(87695727,10**8)<floor<exact:raise ArithmeticError()
    print("PASS exact feasible revenue",exact)
    print("PASS lower benchmark minus upper bound",floor-value)
if __name__=='__main__':run()
