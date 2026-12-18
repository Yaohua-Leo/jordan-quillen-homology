"""Check the rank bounds and double marking in the binary word model.
The arithmetic proof of the two integral cohomology classes is in exact.py.
Together these give the characteristic-zero result in the paper.
"""
from collections import Counter
from math import comb
from pathlib import Path
import argparse,os,sys,subprocess,tempfile,hashlib
sys.path.append(str(Path(__file__).resolve().parent.parent/'binary'))
from dimensions import words
import support,fourth_power
if not __debug__:raise SystemExit("Keep all assertions enabled.")
here=Path(__file__).resolve().parent

def chars():
    T=Counter({(0,0,0,0):1})
    def c(n,a,t,j):
        return T[n,a,t,j]-T[n,a+1,t,j]-T[n,a,t+1,j]+T[n,a+1,t+1,j]
    for m in range(1,20):
        for a in range(m+1):
            u,v=words(a,m-a)
            for t,r in ((1,u),(-1,u),(0,u+v)):
                if not r:continue
                for (n,x,l,j),k in list(T.items()):
                    for h in range(1,min(r,(19-n)//m)+1):
                        T[n+h*m,x+a*h,l+h*t,j+h]+=k*comb(r,h)
        if m in (12,14,15,18):
            V=[c(18,9,2,j) for j in range(1,19)]
            print('Cutoff',m,'weight 18, determinant and L(4):',V[:12])
            assert not any(V[12:])
            if m==14:assert V[2:5]==[90501,297144,487537]
            if m==15:assert V[2:5]==[96264,299242,487537]
            if m==18:
                assert V[:12]==[0,13238,99352,299242,487537,478252,293366,
                                111952,25280,2986,137,1]
                assert sum((-1)**j*x for j,x in enumerate(V,1))==-1
    assert c(17,9,3,3)==23158 and c(17,9,3,4)==107543
    assert T[17,9,3,3]==122798 and T[17,10,3,3]==99640
    content=[sum((-1)**j*T[19,10,t,j] for j in range(20)) for t in range(3)]
    assert content==[-231,-231,-232]
    print('Weight 19, content (10,9), external half-weights 0,1,2:',content)
    ranks=[0,0,13238,86112,213129,274408,203844,89522,22430,2850,136,1,0]
    assert [V[i]-ranks[i]-ranks[i+1] for i in range(12)]==[0,0,2,1]+[0]*8

def full(compiler,products=False):
    import numpy as np
    import rank18
    if sys.byteorder!='little':raise SystemExit('Little-endian platform required.')
    work=Path.cwd()
    with tempfile.TemporaryDirectory(prefix='coproduct-',dir=work) as directory:
        os.chdir(directory)
        try:
            exe=Path('cuts.exe').resolve()
            def run(*args,ad=False,cut=0):
                env=os.environ.copy()
                for key in ['CUTS_ADAPT','CUTS_MAX','CUTS_CUT']:env.pop(key,None)
                if ad:env['CUTS_ADAPT']='1'
                if cut:env['CUTS_MAX']=str(cut)
                subprocess.run([str(s) for s in args],env=env,check=True)
            run(compiler,'-std=c++20','-O3',*(['-static'] if os.name=='nt' else []),
                here/'coupled.cpp','-o',exe)
            run(sys.executable,'-B','-u',here/'layers.py')
            for n in [9,14]:
                length=int(Path(f'upto{n}.txt').read_text())
                with open('layers15','rb') as src,open(f'layers{n}','wb') as dst:
                    while length:
                        part=src.read(min(length,1048576))
                        assert part
                        dst.write(part)
                        length-=len(part)
            for n in (14,15):
                sha=hashlib.sha256()
                with open(f'layers{n}','rb') as f:
                    for block in iter(lambda:f.read(1048576),b''):
                        sha.update(block.replace(b'\r\n',b'\n'))
                print('Table hash',n,sha.hexdigest(),flush=True)
            os.environ.pop('TYPE_SIX',None)
            for k in range(3,15):
                run(exe,'layers9','locals',k,'local%d.bin'%k,ad=True)
            goals=[(14,4,83112),(14,5,213129),(15,4,86112),
                   (14,6,274408),(14,7,203844),(14,8,89522),
                   (14,9,22430),(14,10,2850),(14,11,136),(14,12,1)]
            dims=[0,13238,99352,299242,487537,478252,293366,
                  111952,25280,2986,137,1]
            for top,j,goal in goals:
                os.environ['TOP']=str(top)
                layers=f'layers{top}'
                run(exe,layers,'index',j,'domain.bin',ad=True)
                run(exe,layers,'index',j-1,'target.bin',ad=True)
                data=rank18.prepare(j)
                expected={(14,4):(90501,297144),(14,5):(297144,487537),
                          (15,4):(96264,299242)}.get((top,j),(dims[j-2],dims[j-1]))
                assert (len(data[1]),len(data[0]))==expected
                if j>=9:
                    assert int(rank18.base[j])==goal
                    print('Diagonal bound alone suffices',j,goal,flush=True)
                    continue
                rank18.indexfiles(data)
                run(exe,layers,'filtered',j,'matrix',ad=True,cut=top)
                r=rank18.compute(j,data)
                assert r==goal
                print('Verified rank lower bound',j,r,flush=True)
            with np.load(here.parent/'binary'/'marking.npz',allow_pickle=False) as old:
                x=old['x']
                assert x.dtype==np.uint8 and x.shape==(1201878,)
                x.tofile('start')
            with np.load(here/'outer.npz',allow_pickle=False) as new:
                lifted,dual=new['lift'],new['dual']
                assert lifted.shape==(1272994,) and dual.shape==(96264,)
                assert lifted.dtype==dual.dtype==np.uint8
                assert np.all(lifted<101) and np.all(dual<101)
                dual.tofile('dual')
            run(exe,'layers15','lift','start','lift')
            assert np.array_equal(lifted,np.fromfile('lift',np.uint8))
            run(exe,'layers15','target','lift')
            run(exe,'layers15','dual','dual')
            run(exe,'layers15','double','lift','mark')
            b=np.fromfile('mark3',np.uint8)
            assert b.shape==dual.shape and int(dual.astype(np.int64)@b)%101==92
            print('Verified auxiliary pairing 92 modulo 101.',flush=True)
            run(exe,'layers15','expand','mark3','expanded')
            run(sys.executable,'-B','-u',here/'pair.py')
            with np.load(here/'class18.npz',allow_pickle=False) as table:
                c=table['cycle']
                assert c.shape==(299242,) and c.dtype==np.uint8 and np.all(c<101)
                assert np.count_nonzero(c)==71139
                c.tofile('class18')
            run(exe,'layers15','adjacent','class18','image17')
            run(sys.executable,'-B','-u',here/'pair.py','--six')
            run(compiler,'-std=c++20','-O3','-DTYPE_SIX',*(['-static'] if os.name=='nt' else []),
                here/'coupled.cpp','-o',exe)
            os.environ['TYPE_SIX']='1'
            os.environ['TOP']='15'
            for k in range(3,15):
                run(exe,'layers9','locals',k,'local%d.bin'%k,ad=True)
            run(exe,'layers15','index',4,'domain.bin',ad=True)
            run(exe,'layers15','index',3,'target.bin',ad=True)
            data=rank18.prepare(4)
            assert (len(data[1]),len(data[0]))==(23158,107543)
            rank18.indexfiles(data)
            run(exe,'layers15','filtered',4,'matrix',ad=True,cut=15)
            assert rank18.compute(4,data)==23150
            print('Verified weight-17 lower rank bound 23150.',flush=True)
            os.environ.pop('TYPE_SIX',None)
            if products:
                # Use the very same bracket tables in the four augmented matrices.
                run(sys.executable,'-B','-u',here/'cuts20.py','--compiler',compiler,
                    '--layers',Path('layers15').resolve())
        finally:
            os.chdir(work)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--full',action='store_true')
    ap.add_argument('--products',action='store_true',
                    help='Also run cuts20.py with the newly built layer tables.')
    ap.add_argument('--compiler',default=os.environ.get('CXX','clang++'))
    args=ap.parse_args()
    fourth_power.verify()
    support.support()
    chars()
    if args.full or args.products:full(args.compiler,args.products)
    else:print('The large ranks and the outer pairing require --full.')
