
"""Consistency check between the exact small coefficient module and the
coupled invariant determinant calculation. Run beside cupcheck.py."""
from functools import cache
from itertools import product
from math import comb
import numpy as np
from flint import nmod_mat
import bridge_layer as B
import depth_exact as d
from support import W
p=101
if not __debug__:raise SystemExit("Use without -O.")
def mod(z):
    return z.numerator * pow(int(z.denominator),-1,p)%p
def build():
    a=d.Provider(d.X,19)
    for k in reversed(range(5)):a.one_layer(k,None)
    a.solve()
    b=d.Provider(d.Z,20)
    for k in reversed(range(1,5)):b.one_layer(k,a,True)
    b.solve()
    return a,b
@cache
def atoms(N):
    a=[]
    for n in range(1,N+1):
        for k in (2,0):
            Z,L=T.word(n,k)
            for j,(c,_) in enumerate(Z.spins):
                a.append((n,(c,k),j))
    return a
def paths(N,l,C):
    A=atoms(N-l+1)
    def f(first,n,j,out,steps):
        if not j:
            if not n and out==C:yield tuple(steps)
            return
        for k in range(first,len(A)):
            r,D,_=A[k]
            if j*r>n:break
            if j==1 and r!=n:continue
            for q in range(1,min(j,(D[0]+1)*(D[1]+1))+1):
                if j==q and q*r!=n:continue
                for t,S in enumerate(T.exteriors(D,q).spins):
                    for h in T.pairs(out,S):
                        if h[0]>(n-q*r)+C[0] or h[1]>2*(j-q)+C[1]:continue
                        steps.append((A[k],q,t,S,out,h))
                        yield from f(k+1,n-q*r,j-q,h,steps)
                        steps.pop()
    yield from f(0,N,l,(0,0),[])
@cache
def embed1(a,b,c,q):
    r=(a+b-c)//2
    out=[]
    for i in range(a+1):
        j=q+r-i
        if 0<=j<=b:
            z=sum((-1)**k * comb(r,k)*B.choose(a-r,i-k)*B.choose(b-r,j-r+k) for k in range(r+1))
            z=z*pow(comb(c,q),-1,p)%p
            if z:out.append((i,j,z))
    return tuple(out)
def embed(a,b,c,q):
    for i,j,t in embed1(a[0],b[0],c[0],q[0]):
        for k,l,z in embed1(a[1],b[1],c[1],q[1]):
            yield (i,k),(j,l),t*z%p
@cache
def atom(atom,monomial):
    n,(c,k),j=atom
    X,_=T.word(n,k)
    return tuple(((k,w,monomial[1]),int(v)) for w,v in X.column(j,(monomial[0],0)))
@cache
def expand(path,monomial=(0,0)):
    if not path:return (((),1),)
    A,q,t,S,b,c=path[-1]
    xs=T.exteriors(A[1],q)
    values=[]
    for prev,cell,scalar in embed(b,S,c,monomial):
        for coords,coef in xs.column(t,cell):
            # coords refer to the atom's basis, colour index first
            pieces=[atom(A,divmod(z,A[1][1]+1)) for z in coords]
            for a,v in expand(path[:-1],prev):
                for sub in product(*pieces):
                    z=v*scalar*int(coef)
                    for _,x in sub:z=z*x%p
                    values.append((a+tuple(m for m,_ in sub),z))
    return tuple(values)
@cache
def onpair(i,j):
    assert i[0]==j[0]==2 and i[2]==j[2]==0
    a,b=i[1],j[1]
    # W uses w+w*, whereas each orientation occurs just once here.
    return mod(W(a,b)) * pow((1+int(a==a[::-1]))*(1+int(b==b[::-1])),-1,p)%p
def solve(a,b,mats,f12,g8):
    @cache
    def ontriple(i,j,k):
        ii,jj,kk=B.ids[i],B.ids[j],B.ids[k]
        y=d.vec(0)[-1]
        # The normalized projection from L4 times L4 to the scalar
        # has coefficient 1/5 on the highest times lowest monomial.
        return mod(5*d.residue(b,a,ii,jj,kk,0,y))
    def extract(n,j,f):
        seq=list(paths(n,j,(0,4)));print('shape',n,j,len(seq))
        return np.array([sum(v*f(*m) for m,v in expand(pth))%p for pth in seq],dtype=np.int32)
    r=extract(8,3,ontriple)
    w=extract(12,2,onpair)
    v=np.frombuffer(g8,np.uint8).astype(np.int32)
    u=np.frombuffer(f12,np.uint8).astype(np.int32)
    d3=mats[8,3];d4=mats[8,4]
    d12=mats[12,3]
    assert not np.any(w@d12%p) and not np.any(r@d4%p)
    i=np.nonzero(u)[0][0];p12=int(w[i])*pow(int(u[i]),-1,p)%p
    assert p12 and np.array_equal(w,p12*u%p)
    zz,t=nmod_mat(d3.tolist(),101).nullspace()
    yy=np.array(zz.tolist(),np.int32)[:,:t]
    d1=v@yy%p;d2=r@yy%p
    i=np.nonzero(d1)[0][0];p8=int(d2[i])*pow(int(d1[i]),-1,p)%p
    assert p8 and np.array_equal(d2,p8*d1%p)
    print("Normalized scalings",p12,p8,"pairing",93*p8*p12%101)
    assert (p12,p8)==(46,43)
    return w,r

def check(folder,work,mats,f12,g8,run):
    global T
    import sys
    sys.path.insert(0,str(folder))
    import tensors as T
    w,r=solve(*build(),mats,f12,g8)
    w.astype(np.uint8).tofile(work/'exact12')
    r.astype(np.uint8).tofile(work/'exact8')
    result=run(work/'cup.exe','table',12,0,'exact12','exact8','cycle',output=True)
    print(result.stdout,end='')
    assert result.stdout.splitlines()[-1]=='Pairing 33'

def main():
    import argparse,os,subprocess,sys,tempfile
    from pathlib import Path
    from cupcheck import matrix,f12,g8
    here=Path(__file__).resolve().parent
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--binary',type=Path,default=here.parent/'binary')
    ap.add_argument('--compiler',default=os.environ.get('CXX','clang++'))
    opt=ap.parse_args()
    folder=opt.binary.resolve()
    if sys.byteorder!='little':raise SystemExit('Use a little-endian system.')
    with tempfile.TemporaryDirectory(prefix='depth-',dir=Path.cwd()) as tmp:
        work=Path(tmp)
        def run(*args,output=False):
            env=os.environ.copy()
            for key in ('W19_CUT','W19_ADAPT','W19_MAX'):env.pop(key,None)
            return subprocess.run([str(x) for x in args],cwd=work,env=env,
                check=True,stdout=subprocess.PIPE if output else None,text=True)
        flags=['-std=c++20','-O3']+(['-static'] if os.name=='nt' else [])
        run(opt.compiler,*flags,folder/'coupled.cpp','-o','ce.exe')
        run(opt.compiler,*flags,'-I',folder,here/'cupcheck.cpp','-o','cup.exe')
        run(sys.executable,'-B','-u',folder/'tensors.py',12,'table',20)
        mats={}
        for m,j,s in [(8,3,(19,59)),(8,4,(59,61)),(12,3,(262,1235))]:
            run(work/'ce.exe','table',m,0,4,j,'matrix')
            mats[m,j]=matrix(work/'matrix',s)
        with np.load(folder/'marking.npz',allow_pickle=False) as source:
            y=source['x']
            assert y.shape==(1201878,) and y.dtype==np.uint8 and y.max()<=100
            y.tofile(work/'cycle')
        check(folder,work,mats,f12,g8,run)

if __name__=='__main__':main()
