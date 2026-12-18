"""The (12,8) product on the invariant determinant in weight 20.
Place this file and cupcheck.cpp together in outer/, next to binary/.
Only the small differentials and the five-chain pairing are reconstructed.
"""
from pathlib import Path
import argparse,os,subprocess,sys,tempfile
import numpy as np
from flint import nmod_mat

here=Path(__file__).resolve().parent
if not __debug__:raise SystemExit("Use Python without -O.")
f12=bytes.fromhex("""
085d5d0008080000080010080818304d55183055100010301020203d5d20595d08305d1818101818182820285d085d1400104d1808550010551045005100105545615f005f000a5f5b005d0955105d5d08550e4f590a120014080e5e0a0a630a020e0e0310061412434b573d4f4c065d6302566408081f271f46461f00271f00001f3e080000420027003e424d4d615d511000610849120061554d3510555b106110000000000000000000000000510404590c00610404555d61040000046104020463630c105d085d00610800610000003e1f1f1f46004600274646461f001f0000080000080004006100006100630814550859100600040404630002000463630563046301
""")
g8=bytes.fromhex("""
52204c002a210b00253614530917265d5e3f52004b3c1e56625f5a4a64042316174e00003801000000000000000000000000000000000000000000
""")

def matrix(file,shape):
    z=np.fromfile(file,dtype=np.int32)
    m,n=map(int,z[:2])
    assert (m,n)==shape
    count=z[2:2+n]
    entries=z[2+n:]
    assert np.all(count>=0) and count.sum()==len(entries)
    assert np.all((entries>=0)&(entries//128<m)&(entries%128<101))
    D=np.zeros((m,n),np.int32)
    np.add.at(D,(entries//128,np.repeat(np.arange(n),count)),entries%128)
    return D%101
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--binary',type=Path,default=here.parent/'binary')
    ap.add_argument('--compiler',default=os.environ.get('CXX','clang++'))
    opt=ap.parse_args()
    folder=opt.binary.resolve()
    if sys.byteorder!='little':raise SystemExit('Little-endian platform required.')
    with tempfile.TemporaryDirectory(prefix='product20-',dir=Path.cwd()) as wd:
        work=Path(wd)
        def run(*args,output=False):
            env=os.environ.copy()
            for key in ('W19_CUT','W19_ADAPT','W19_MAX'):env.pop(key,None)
            return subprocess.run([str(x) for x in args],cwd=work,env=env,check=True,
                                  stdout=subprocess.PIPE if output else None,text=True)
        flags=['-std=c++20','-O3']+(['-static'] if os.name=='nt' else [])
        run(opt.compiler,*flags,folder/'coupled.cpp','-o','ce.exe')
        run(opt.compiler,*flags,'-I',folder,here/'cupcheck.cpp','-o','cup.exe')
        run(sys.executable,'-B','-u',folder/'tensors.py',12,'table',20)
        mats={}
        for m,j,s,r in [(8,3,(19,59),19),(8,4,(59,61),39),(8,5,(61,26),22),
                        (12,3,(262,1235),261)]:
            run(work/'ce.exe','table',m,0,4,j,'matrix')
            D=matrix(work/'matrix',s)
            assert nmod_mat(D.tolist(),101).rank()==r
            print('Weight',m,'d',j,'shape',s,'rank',r,flush=True)
            mats[m,j]=D
        assert not np.any(mats[8,3]@mats[8,4]%101)
        assert not np.any(mats[8,4]@mats[8,5]%101)
        for m,j,v,k in [(8,4,g8,33),(12,3,f12,205)]:
            t=np.frombuffer(v,np.uint8)
            assert t.max()<=100 and np.count_nonzero(t)==k
            assert not np.any(t@mats[m,j]%101)
        with np.load(folder/'marking.npz',allow_pickle=False) as source:
            y=source['x']
            assert y.shape==(1201878,) and y.dtype==np.uint8 and y.max()<=100
            y.tofile(work/'cycle')
        (work/'two').write_bytes(f12)
        (work/'three').write_bytes(g8)
        result=run(work/'cup.exe','table',12,0,'two','three','cycle',output=True)
        print(result.stdout,end='')
        assert result.stdout.splitlines()[-1]=='Pairing 93'
if __name__=='__main__':main()
