"""Rebuild the weight-19 calculation in a new temporary directory.
Default: independent dimensions, the small-chain lemma and degrees 10 to 12.
Use --full for all six larger Schur complement calculations.
"""
import argparse,os,shutil,sys,tempfile
import dimensions
import reduce as rank
import subprocess
from pathlib import Path
from collections import Counter
import numpy as np
from flint import nmod_mat
def read(f):
 a=np.fromfile(f,dtype=np.int32); n,m=a[:2];arr=np.zeros((n,m),np.int32)
 ptr=np.r_[0,np.cumsum(a[2:2+m])]
 for i in range(m):
    u=a[2+m+ptr[i]:2+m+ptr[i+1]]
    arr[u//128,i]=u%128
 return arr
def low(compiler,tens,tmp):
    total=0
    dims=Counter()
    for n in range(3,8):
      for w in range(n%2,n+1,2):
       for b in range(0,5,2):
        D={}
        for j in range(2,n+2):
            subprocess.run([compiler,tens,str(n),str(w),str(b),str(j),str(tmp)],check=True,stderr=subprocess.DEVNULL)
            M=read(tmp)
            if j>=3:assert not np.any(D[j-1][0]@M%101)
            D[j]=M,nmod_mat(M.tolist(),101).rank() if M.size else 0
        for j in range(3,n+1):
            c,r=D[j]
            h=c.shape[1]-r-D[j+1][1]
            if h:print('Exception',n,w,b,j,h)
            assert h==0
            dims[n]+=c.shape[1];total+=1
    print('Verified',total,'small CE tests. Sum by weight',dims)

if not __debug__:raise SystemExit("Keep all Python assertions enabled.")
here=Path(__file__).resolve().parent
exe='./ce19.exe' if os.name!='nt' else 'ce19.exe'
def run(*args,adaptive=False,bound=0):
    env=os.environ.copy()
    for name in ('W19_CUT','W19_ADAPT','W19_MAX'):env.pop(name,None)
    if adaptive:env['W19_ADAPT']='1'
    if bound:env['W19_MAX']=str(bound)
    subprocess.run([str(x) for x in args],check=True,env=env)
def tables(n,name):
    run(sys.executable,'-B','-u',here/'tensors.py',n,name)
def upper():
    import scipy.sparse as sp
    run(exe,'small','19','1','2','10','d10','d11')
    run(exe,'small','19','1','2','12','d12')
    for j,goal in ((12,33),(11,1595),(10,21729)):
        A=rank.load('d'+str(j))
        m,n=A.shape
        assert (m,n)=={12:(1628,33),11:(23324,1628),10:(157340,23324)}[j]
        rng=np.random.default_rng(612+j)
        h=n+128
        rows=rng.integers(h,size=m,dtype=np.int32)
        vals=rng.integers(1,101,size=m,dtype=np.int32)
        U=sp.csr_matrix((vals,(rows,np.arange(m))),shape=(h,m))
        B=U@A
        B.data%=101
        B=B.astype(np.int8).toarray(order='C')
        I,J,d=rank.actual_minor(B,rank.get_device() if j==10 else rank.Host())
        assert len(I)==goal
        print('d',j,'rank at least',len(I),'minor determinant',d,flush=True)

def one(j):
    ad=j<=7
    filename='top' if j==4 else 'eleven'
    run(exe,filename,'index',j,'domain.bin',adaptive=ad)
    run(exe,filename,'index',j-1,'target.bin',adaptive=ad)
    data=rank.prepare(j)
    dc,dr,_,_=data
    dims=dimensions.dims()['Q' if j==4 else 11]
    assert (len(dr),len(dc))==(dims[j-2],dims[j-1])
    rank.indexfiles(data)
    cap={9:4,8:9,7:5,6:7,5:11,4:15}[j]
    run(exe,filename,'filtered',j,'matrix',adaptive=ad,bound=cap)
    r=rank.compute(j,data)
    assert r=={9:135611,8:470786,7:985728,6:1254568,5:902858,4:441670}[j]
    print('d',j,'rank at least',r,flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--full',action='store_true')
    ap.add_argument('--degrees',nargs='+',type=int,choices=list(range(4,10)))
    ap.add_argument('--compiler',default=os.environ.get('CXX','clang++'))
    opt=ap.parse_args()
    if sys.byteorder!='little':raise SystemExit('Use a little-endian platform.')
    dimensions.check()
    selection=opt.degrees or (list(range(9,3,-1)) if opt.full else [])
    root=Path.cwd()
    with tempfile.TemporaryDirectory(prefix='ce19-',dir=root) as scratch:
        os.chdir(scratch)
        try:
            global exe
            exe=str(Path('ce19.exe').resolve())
            extra=['-static'] if os.name=='nt' else []
            run(opt.compiler,'-std=c++20','-O3',*extra,here/'coupled.cpp','-o',exe)
            tables(9,'small')
            low(exe,'small','sample.bin')
            upper()
            if selection:
                run(exe,'small','locals',3,'local3.bin')
                if any(j<=7 for j in selection):
                    for t in range(4,15 if 4 in selection else 11):
                        run(exe,'small','locals',t,'local%d.bin'%t,adaptive=True)
                if any(j>=5 for j in selection):tables(11,'eleven')
                if 4 in selection:
                    tables(14,'top')
                    tables('top','probes')
                    with open('top','ab') as out,open('probes','rb') as src:shutil.copyfileobj(src,out)
                for j in selection:one(j)
        finally:os.chdir(root)
    print('Passed. Larger differentials reconstructed:',selection or 'none (short check).')
if __name__=='__main__':main()
