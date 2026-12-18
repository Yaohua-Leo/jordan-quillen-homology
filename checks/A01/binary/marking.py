"""Check the map from invariant degree five to adjoint degree four.

The default computes the image and its pairing. --full also checks the
cycle equation and the annihilation of every column of the other boundary.
It uses the ordinary matrices on coupled multiplicity spaces. It does
not use the triangular pivot computations in reduce.py.
"""
from pathlib import Path
import argparse,os,subprocess,sys,tempfile
import numpy as np
if not __debug__:raise SystemExit('Keep assertions enabled.')
here=Path(__file__).resolve().parent

def vectors():
    with np.load(here/'marking.npz',allow_pickle=False) as z:
        x,y=z['x'],z['y']
    for a,n,k in ((x,1201878,480852),(y,1202191,700910)):
        assert a.dtype==np.uint8 and a.shape==(n,)
        assert np.all(a<101) and np.count_nonzero(a)==k
    return x,y

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--compiler',default=os.environ.get('CXX','clang++'))
    ap.add_argument('--full',action='store_true')
    args=ap.parse_args()
    if sys.byteorder!='little':raise SystemExit('Use a little-endian system.')
    x,y=vectors()
    with tempfile.TemporaryDirectory(dir=Path.cwd(),prefix='mark-') as temp:
        work=Path(temp)
        exe=work/'check.exe'
        def run(*cmd):
            env=os.environ.copy()
            for name in ('W19_MAX','W19_CUT','W19_ADAPT'):env.pop(name,None)
            subprocess.run([str(a) for a in cmd],cwd=work,check=True,env=env)
        static=['-static'] if os.name=='nt' else []
        run(args.compiler,'-std=c++20','-O3',*static,here/'coupled.cpp','-o',exe)
        run(sys.executable,'-B','-u',here/'tensors.py',12,'table',20)
        x.tofile(work/'x')
        y.tofile(work/'y')
        run(exe,'table','mark','x','image')
        img=np.fromfile(work/'image',np.uint8)
        assert img.shape==y.shape and np.all(img<101) and np.count_nonzero(img)==706984
        value=int(y.astype(np.int64)@img)%101
        assert value==10
        print('Pairing on the marked class:',value,'modulo 101.',flush=True)
        if args.full:
            for op,name,n in [('cycle','x',682651),('annihilate','y',2157426)]:
                run(exe,'table',op,name,op)
                result=np.fromfile(work/op,np.uint8)
                assert result.shape==(n,) and not np.any(result)
            print('Both full boundary equations verified.')
        else:print('Run marking.py --full to test both boundary equations.')
if __name__=='__main__':main()
