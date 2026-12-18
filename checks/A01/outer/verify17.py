"""Verify eight integral weight-17 cochains on the Jordan plane.

Run python -B verify17.py [path/to/powers17.npz] with a C++20 compiler.
The only third-party Python dependency is NumPy.
"""
from pathlib import Path
import argparse
import math
import os
import subprocess
import tempfile

import numpy as np

HERE=Path(__file__).resolve().parent

def require(ok,message):
    if not ok:
        raise ValueError(message)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate',nargs='?',type=Path,default=HERE/'powers17.npz')
    parser.add_argument('--compiler',default=os.environ.get('CXX','clang++'))
    args=parser.parse_args()
    with np.load(args.certificate,allow_pickle=False) as data:
        triples,values,piv=(data[k] for k in ('triple','values','piv'))
    for obj,shape in ((triples,(122798,3)),(values,(122798,8)),(piv,(8,))):
        require(obj.shape==shape and obj.dtype.kind=='i' and obj.itemsize==4,
                'unexpected array shape or type')
    require(len(set(piv.tolist()))==8 and np.all((0<=piv)&(piv<len(values))),
            'invalid independent-row index')
    minor=values[piv]
    d=tuple(map(int,np.diag(minor)))
    require(np.array_equal(minor,np.diag(d)) and math.prod(d)!=0,
            'the indicated minor is not diagonal and invertible')
    print('Pivot diagonal:',d,flush=True)
    print('Exact determinant:',math.prod(d),flush=True)
    # Each record contains three 32-bit word codes and eight 32-bit
    # cochain values, in native endianness for the locally compiled code.
    with tempfile.TemporaryDirectory(prefix='check-17-') as folder:
        tmp=Path(folder)
        rows=tmp/'table.bin'
        exe=tmp/('check.exe' if os.name=='nt' else 'check')
        np.concatenate((triples,values),axis=1).astype(np.int32,copy=False).tofile(rows)
        static=['-static'] if os.name=='nt' else []
        subprocess.run([args.compiler,'-std=c++20','-O3',*static,
                        str(HERE/'verify17.cpp'),'-o',str(exe)],check=True)
        subprocess.run([str(exe),str(rows)],check=True)
    print('Proved a lower bound of eight for the selected multiplicity.')

if __name__=='__main__':
    main()
