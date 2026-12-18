"""First filtered component of the fourth homology in weight eighteen.

Place with depth18.cpp in outer/ next to binary/. The default reconstructs
the coefficient equations and the pairing using coupled differential
maps in weights up to thirteen. --full also tests the resulting cocycle
directly on all five-chain columns in the quotient through weight twelve.
"""
from pathlib import Path
import os,sys,subprocess,tempfile,argparse
from itertools import product
import numpy as np
from flint import nmod_mat
if not __debug__:raise SystemExit('Use Python without -O.')
here=Path(__file__).resolve().parent
rank={(6,2):10,(6,4):5,(13,2):1883,(13,4):900}
dims={(5,4):(5,7),(12,4):(262,1235),(6,2):(11,18),(6,4):(6,9),
      (13,2):(2100,7036),(13,4):(900,4698)}

def coefficients(B):
    sol=B.Solver()
    c=(-10,-7,-10,7)
    checks=0
    for u,z,v in product(B.vectors(B.U),B.vectors(B.A),B.vectors(B.O)):
        r=[B.P(B.P(u,z,(0,h)),v,B.O) for h in (2,4)]
        r+=[B.P(z,B.P(u,v,(1,h)),B.O) for h in (2,4)]
        if not any(r):continue
        line=[B.coeff(w) for w in r]
        assert sum(x*y for x,y in zip(line,c))==0
        sol.insert({i:t for i,t in enumerate(line) if t})
        checks+=1
    assert len(sol.piv)==3 and checks==108
    print('Tensor checks',checks,'rank',len(sol.piv),'coefficients',c,flush=True)
    return c

def supplement(words):
    # A block of weight >=13 can occur at most once. Its only role
    # is to locate the discarded rows of the weight-18 class. Thus
    # the list of irreducibles suffices, without basis operators.
    with open('extended','wb') as f,open('table','rb') as s:
        f.write(s.read())
        for n in (13,14,15):
            for i,k in enumerate((2,0)):
                for d in range(n,-1,-2):
                    t=(n+d)//2
                    r=words(t,n-t)[i]-(words(t+1,n-t-1)[i] if t<n else 0)
                    assert r>=0
                    f.write((f'A {n} {d} {k} 1\nS 1 {d} {k}\n'*r).encode('ascii'))

def project(run,exe,outer,load):
    with np.load(outer/'class18.npz',allow_pickle=False) as f:
        v=f['cycle']
        assert v.shape==(299242,) and v.dtype==np.uint8 and np.all(v<101)
        v.tofile('class')
    run(exe,'extended','project','class')
    ops(run,exe,['closed 18 0 4 T12']+
        [f'd {n} {int(n in (5,13))} {h} D{n}-{h}' for n,h in dims])
    for n in (5,12):
        M=load(f'D{n}-4')
        assert M.shape==dims[n,4]
        Z,r=nmod_mat(M.toarray().T.tolist(),101).nullspace()
        assert r==1
        f=np.array(Z.tolist(),np.int32)[:,0]
        assert f[0]
        f=(f*({5:99,12:8}[n]*pow(int(f[0]),-1,101)%101)%101).astype(np.uint8)
        assert np.any(f) and not np.any(f.astype(np.int32)@M%101)
        print('Cocycle weight',n,'equations',M.shape,'support',np.count_nonzero(f),flush=True)
        f.tofile(f'W{n}')
    np.array([1],np.uint8).tofile('theta')
    ops(run,exe,[f'cup 3 1 1 2 theta {n} {int(n==5)} 4 W{n} {int(n==12)} {h} RHS{n+1}-{h}'
                  for n in (5,12) for h in (2,4)])

def ops(run,exe,rows):
    Path('ops').write_text('\n'.join(rows)+'\n',encoding='ascii')
    run(exe,'table','evaluate','ops')

def solve(load):
    for n,h in rank:
        M=load(f'D{n}-{h}')
        assert M.shape==dims[n,h]
        v=np.fromfile(f'RHS{n}-{h}',np.uint8)
        assert len(v)==M.shape[1]
        R,s=nmod_mat(np.column_stack((M.T.toarray(),v)).tolist(),101).rref()
        assert s==rank[n,h]
        Z=np.array(R.tolist(),np.int32)[:s]
        I=np.argmax(Z!=0,axis=1)
        assert max(I)<M.shape[0] and len(set(I))==s
        x=np.zeros(M.shape[0],np.int32)
        x[I]=Z[:,-1]
        assert not np.any((x@M-v)%101)
        x.astype(np.uint8).tofile(f'b{n}-{h}')
        print('Weight, external',n,h,'shape',M.shape,'rank',s,'solution support',
              np.count_nonzero(x),flush=True)
        del R,Z

def evaluate(run,exe,c,full):
    ops(run,exe,[f'cup 4 6 0 {h} b6-{h} 12 0 4 W12 0 4 L{h}' for h in (2,4)]+
                [f'cup 4 5 1 4 W5 13 1 {h} b13-{h} 0 4 R{h}' for h in (2,4)])
    a=np.fromfile('T12',np.uint8).astype(np.int64)
    assert a.shape==(277132,)
    C=np.column_stack([np.fromfile(f,np.uint8) for f in ('L2','L4','R2','R4')])
    assert C.shape==(len(a),4)
    out=(a@C%101).tolist()
    test=(C@np.asarray(c,dtype=np.int64))%101
    result=int(a@test)%101
    print('Pairings',out,'balanced sum',result,flush=True)
    assert out==[88,20,40,38] and result==58
    if full:
        test.astype(np.uint8).tofile('cocycle')
        ops(run,exe,['dual 18 0 4 cocycle'])

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--outer',type=Path,default=here)
    ap.add_argument('--compiler',default=os.environ.get('CXX','clang++'))
    ap.add_argument('--full',action='store_true')
    opt=ap.parse_args()
    outer=opt.outer.resolve()
    binary=outer.parent/'binary'
    sys.path[:0]=[str(outer),str(binary)]
    import bridge_layer as B
    from dimensions import words
    from rank18 import load
    if sys.byteorder!='little':raise SystemExit('Little-endian system required.')
    c=coefficients(B)
    start=Path.cwd()
    with tempfile.TemporaryDirectory(prefix='first-layer-',dir=start) as work:
        os.chdir(work)
        try:
            def run(*cmd):
                env=os.environ.copy()
                for key in ('W19_CUT','W19_ADAPT','W19_MAX'):env.pop(key,None)
                subprocess.run([str(t) for t in cmd],env=env,check=True)
            static=['-static'] if os.name=='nt' else []
            exe=Path('first.exe').resolve()
            run(opt.compiler,'-std=c++20','-O3',*static,'-I',binary,here/'depth18.cpp','-o',exe)
            run(sys.executable,'-u','-B',binary/'tensors.py',12,'table',20)
            supplement(words)
            project(run,exe,outer,load)
            solve(load)
            evaluate(run,exe,c,opt.full)
        finally:os.chdir(start)
    print('Weighted first-layer detection verified.')

if __name__=='__main__':main()
