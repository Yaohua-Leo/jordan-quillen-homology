"""The four complementary (2,3) components on the weight-twenty class.

Run in outer/, with ../binary/ present. By default all target lengths
are rebuilt. The optional --layers flag reuses an existing layers15 table.
No precomputed rank, reduced matrix or detector is an input.
"""
from collections import Counter
from math import comb
from pathlib import Path
import argparse,os,subprocess,sys,tempfile
import numpy as np
from flint import nmod_mat,fmpz_mat
if not __debug__:raise SystemExit('Do not disable assertions.')
here=Path(__file__).resolve().parent

# At (m,20-m), the two colour highest weights are both 6-m.
# Each tuple contains the full C2, C3, C4 dimensions and the ranks d4,d5.
expected={
    3:(18664,131879,373555,113211,260344),
    4:(8536,56517,149396,47978,101418),
    5:(3357,20678,50638,17319,33319),
    6:(935,5380,12213,4444,7769)}

def low_forms(support):
    # The multiplicity of L(4) in H2 on each colour content is
    # the alternating balanced quotient of the Jordan word space.
    from itertools import combinations
    def dim(a,b):
        n=a+b
        if b<0:return 0
        coords={};rows=[]
        for w in support.words(a,b):
            for i in range(1,n):
                key,sign=support.wedge(support.rep(w[:i]),support.rep(w[i:]))
                if sign:coords.setdefault(key,len(coords))
            for i,k in combinations(range(1,n),2):
                rows.append(support.relation(support.rep(w[:i]),support.rep(w[i:k]),
                                             support.rep(w[k:])))
        if not coords:return 0
        M=np.zeros((len(rows),len(coords)),np.int32)
        for i,row in enumerate(rows):
            for key,z in row.items():
                if z:M[i,coords[key]]+=z
        return len(coords)-fmpz_mat(M.tolist()).rank()
    for m in range(2,7):
        d=abs(6-m) if m>=3 else 0
        for b in range(m//2+1):
            assert dim(m-b,b)==int(m-2*b<=d)
    print('Exact H2 colour supports in weights 2 through 6 verified.',flush=True)

def sizes(words):
    E=Counter({(0,0,0,0):1})
    for n in range(1,18):
        for a in range(n+1):
            u,v=words(a,n-a)
            for h,r in ((-1,u),(0,u+v),(1,u)):
                if r:
                    for (w,i,t,j),z in list(E.items()):
                        for k in range(1,min(4-j,(17-w)//n,r)+1):
                            E[w+n*k,i+a*k,t+h*k,j+k]+=z*comb(r,k)
    for m,(b,c,d,r,s) in expected.items():
        n=20-m
        i=(n+6-m)//2
        def size(j):
            return E[n,i,2,j]-E[n,i+1,2,j]-E[n,i,3,j]+E[n,i+1,3,j]
        assert (size(2),size(3),size(4))==(b,c,d)
        assert d==r+s
        print('Complement',n,'three-chain homology size from rank bounds',c-b-r)

def tables(path):
    # The five-chain coproduct uses the exterior bases, but the
    # virtual bracket is supplied separately. Drop ordinary bracket
    # lines from that table. Real differentials still use all brackets.
    limits={}
    offset=0
    last=0
    with path.open('rb') as src,open('atoms','wb') as dest:
        for line in src:
            if not line.startswith(b'B '):dest.write(line)
            if line.startswith(b'A '):
                n=int(line.split()[1])
                if n!=last:limits[last]=offset;last=n
            offset+=len(line)
    assert last==15
    for n in (6,8,10,11,12,13,14):
        with path.open('rb') as src,open('layers'+str(n),'wb') as dst:
            remaining=limits[n]
            while remaining:
                part=src.read(min(remaining,1048576))
                assert part
                dst.write(part)
                remaining-=len(part)

def append_column(rd,data,b):
    """Apply the same pivot row elimination to one additional column."""
    dc,dr,groups,prefix=data
    # No initial layer with pivots has been discarded.
    assert np.count_nonzero(dc==1)==rd.base[4]
    assert np.count_nonzero(dr==1)==rd.base[4]
    assert b.shape==dr.shape
    F=rd.ops(prefix,dc,dr).tocsr()
    z=np.zeros(len(dc),np.int32)
    out=[]
    for level in sorted(groups):
        for key,I,J,C,U,R,V,X in groups[level]:
            if not len(R)+len(V):continue
            ids=J[:,np.r_[R,V]].ravel()
            left=F[ids]
            assert np.max(np.diff(left.indptr),initial=0)<200000
            a=(b[ids]+left@z)%101
            a=a.reshape(len(I),-1).T
            r=len(R)
            if r:
                L=rd.inverse(X[R][:,C].toarray(order='C'))
                v=(-L.astype(np.int32)@a[:r])%101
                z[I[:,C]]=v.T
                a[r:]=(a[r:]+X[V][:,C]@v)%101
            if len(V):out.append(a[r:].T.ravel())
    return np.concatenate(out)

def one(exe,rd,m,width):
    n=20-m
    d=6-m
    def run(*args,ad=False,cap=0):
        env=os.environ.copy()
        for k in ('W19_MAX','W19_ADAPT','W19_CUT'):
            env.pop(k,None)
        if cap:env['W19_MAX']=str(cap)
        if ad:env['W19_ADAPT']='1'
        env.update(JQ_WEIGHT=str(n),JQ_COLOUR=str(d),JQ_EXTERNAL='4')
        subprocess.run([str(exe),*map(str,args)],env=env,check=True)
    run('layers6',m,d,4,3,'small')
    A=rd.load('small')
    if A.nnz:
        F,r=nmod_mat(A.toarray().T.tolist(),101).nullspace()
        assert r==1
        f=np.asarray(F.tolist(),np.int32)[:,0]
    else:
        assert A.shape[0]==1
        f=np.ones((1,),np.int32)
    assert np.any(f) and not np.any(f@A%101)
    f.astype(np.uint8).tofile('pair')
    run('cap','atoms',m,d,n-3,'pair','parent','vector')
    run('layers'+str(n-3),'closed','vector')
    for t in range(3,n-3):
        run('layers8','locals',t,'local%d.bin'%t,ad=True)
    for j in (5,4):
        top=n-j+1
        os.environ['TOP']=str(top)
        layer='layers'+str(top)
        run(layer,'index',j,'domain.bin',ad=True)
        run(layer,'index',j-1,'target.bin',ad=True)
        data=rd.prepare(j)
        rd.indexfiles(data)
        run(layer,'filtered',j,'matrix',ad=True,cap=top)
        M=rd.compute(j,data,return_matrix=True,panel_width=width)
        I,J,det=rd.actual_minor(M.copy(),rd.get_device())
        r=int(rd.base[j])+len(I)
        print('Weight',n,'length',j,'diagonal',int(rd.base[j]),'test shape',M.shape,
              'additional',len(I),'minor residue',int(det),'bound',r,flush=True)
        assert r==expected[m][j-1]
        if j==4:
            assert len(data[0])==expected[m][2]
            b=np.fromfile('vector',np.uint8).astype(np.int32)
            col=append_column(rd,data,b)
            X=np.column_stack((M,col)).astype(np.int8)
            u,v,q=rd.actual_minor(X,rd.get_device())
            assert len(u)==len(I)+1 and M.shape[1] in v
            print('Cut',(m,n),'augmented bound',int(rd.base[j])+len(u),
                  'augmented minor residue',int(q),'nonzero.',flush=True)
        del M,data

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--compiler',default=os.environ.get('CXX','clang++'))
    ap.add_argument('--outer',type=Path,default=here)
    ap.add_argument('--layers',type=Path)
    ap.add_argument('--weights',nargs='+',type=int,choices=(3,4,5,6),default=(6,5,4,3))
    ap.add_argument('--width',type=int,default=800)
    opt=ap.parse_args()
    outer=opt.outer.resolve()
    binary=outer.parent/'binary'
    sys.path[:0]=[str(outer),str(binary)]
    import support,rank18 as rd
    from dimensions import words
    if sys.byteorder!='little':raise SystemExit('Little-endian system required.')
    low_forms(support)
    sizes(words)
    path=opt.layers.resolve() if opt.layers else None
    root=Path.cwd()
    with tempfile.TemporaryDirectory(prefix='products20-',dir=root) as d:
        os.chdir(d)
        try:
            exe=Path('cuts.exe').resolve()
            static=['-static'] if os.name=='nt' else []
            subprocess.run([opt.compiler,'-std=c++20','-O3',*static,'-I',str(binary),
                            str(here/'cuts20.cpp'),'-o',str(exe)],check=True)
            if path is None:
                subprocess.run([sys.executable,'-B','-u',str(outer/'layers.py')],check=True)
                path=Path('layers15')
            tables(path)
            with np.load(outer/'outer.npz',allow_pickle=False) as data:
                y=data['lift']
                assert y.dtype==np.uint8 and y.shape==(1272994,) and np.all(y<101)
                y.tofile('parent')
            for m in opt.weights:one(exe,rd,m,opt.width)
        finally:os.chdir(root)
    print('All requested (2,3) tests passed.')

if __name__=='__main__':main()
