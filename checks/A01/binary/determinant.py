"""Reproduce the invariant determinant block in weight twenty.
The driver shares the word tensors, C++ recouplings, local reductions
and integer arithmetic with replay.py. Set CHECK19_MINORS=1 for an
independent determinant calculation on each reduced matrix.
"""
import argparse,os,sys,tempfile
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import reduce as rank
from replay import run
import dimensions
if not __debug__:raise SystemExit("Keep assertions enabled.")
here=Path(__file__).resolve().parent

def counts():
    # Exterior character in multiplicity (det^10, L(0)).
    from collections import Counter
    from math import comb
    e=Counter({(0,0,0,0):1})
    out={}
    for m in range(1,21):
        for i in range(m+1):
            a,b=dimensions.words(i,m-i)
            for t,h in ((-1,a),(0,a+b),(1,a)):
                if not h:continue
                for (n,x,q,j),c in list(e.items()):
                    for k in range(1,min(h,(20-n)//m)+1):
                        e[n+k*m,x+k*i,q+k*t,j+k]+=c*comb(h,k)
        if m in (12,20):
            out[m]=tuple(e[20,10,0,j]-e[20,11,0,j]-e[20,10,1,j]+e[20,11,1,j] for j in range(1,21))
            assert not any(out[m][12:])
            print('Weight 20, cutoff',m,'chain dimensions',out[m][:13],flush=True)
    assert sum((-1)**j*c for j,c in enumerate(out[20],1))==-1
    dims=out[12]
    goals={12:66,11:1901,10:18827,13:0}
    for j in range(5,10):goals[j]=rank.base20[j]+rank.extra20[j]
    for j in range(5,13):
        assert dims[j-1]-goals[j]-goals[j+1]==int(j==5)
    return dims,goals

def upper(exe,table,dims,goals):
    run(exe,table,'20','0','0','10','d10','d11')
    run(exe,table,'20','0','0','12','d12')
    for j in (12,11,10):
        A=rank.load('d'+str(j))
        m,n=A.shape
        assert (m,n)==(dims[j-2],dims[j-1])
        rng=np.random.default_rng(612+j)
        h=n+128
        rows=rng.integers(h,size=m,dtype=np.int32)
        vals=rng.integers(1,101,size=m,dtype=np.int32)
        U=sp.csr_matrix((vals,(rows,np.arange(m))),shape=(h,m))
        B=U@A
        B.data%=101
        B=B.astype(np.int8).toarray(order='C')
        I,J,d=rank.actual_minor(B,rank.get_device() if j==10 else rank.Host())
        assert len(I)==goals[j] and d=={12:84,11:46,10:36}[j]
        print('d',j,'rank at least',len(I),'minor determinant',d,flush=True)

def one(exe,j,dims,goals):
    ad=j<=7
    run(exe,'large','index',j,'domain.bin',adaptive=ad)
    run(exe,'large','index',j-1,'target.bin',adaptive=ad)
    data=rank.prepare(j,20)
    dc,dr,_,_=data
    assert (len(dr),len(dc))==(dims[j-2],dims[j-1])
    rank.indexfiles(data)
    cap={9:8,8:12,7:6,6:8,5:9}[j]
    run(exe,'large','filtered',j,'matrix',adaptive=ad,bound=cap)
    r=rank.compute(j,data,20)
    assert r==goals[j]
    print('d',j,'rank at least',r,flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--full',action='store_true')
    ap.add_argument('--degrees',nargs='+',type=int,choices=list(range(5,10)))
    ap.add_argument('--compiler',default=os.environ.get('CXX','clang++'))
    opt=ap.parse_args()
    if sys.byteorder!='little':raise SystemExit('Use a little-endian platform.')
    dims,goals=counts()
    selection=opt.degrees or (list(range(9,4,-1)) if opt.full else [])
    root=Path.cwd()
    with tempfile.TemporaryDirectory(prefix='ce20-',dir=root) as scratch:
        os.chdir(scratch)
        try:
            exe=Path('ce20.exe').resolve()
            extra=['-static'] if os.name=='nt' else []
            run(opt.compiler,'-std=c++20','-DDET20','-O3',*extra,here/'coupled.cpp','-o',exe)
            run(sys.executable,'-B','-u',here/'tensors.py',9,'small',20)
            run(sys.executable,'-B','-u',here/'tensors.py',12 if selection else 10,'large',20)
            upper(exe,'large',dims,goals)
            if selection:
                run(exe,'small','locals',3,'local3.bin')
                if any(j<=7 for j in selection):
                    for t in range(4,12):run(exe,'small','locals',t,f'local{t}.bin',adaptive=True)
                for j in selection:one(exe,j,dims,goals)
        finally:os.chdir(root)
    print('Weight twenty passed. Reconstructed lower maps:',selection or 'none (short check).')

if __name__=='__main__':main()
