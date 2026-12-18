"""Project actual fourteen-flag relations onto the old signed coefficients.
Apply (161.70) on all one-relator trees. Subtract a coboundary computed
by pruning each arm, to make this cochain descend to centroid coordinates.
All signed sums use both ordered choices, hence omit a common factor 1/2.
"""
from functools import cache,lru_cache
from itertools import permutations,product
from collections import defaultdict
from pathlib import Path
import os,sys,time
import numpy as np
import scipy.sparse as sp
import centroid as ce
from signed_centroid import Signed,Interval,expand,act,p,D,half,width,rooted,expected
from local_prune import canonical,assign,Pruning
from local_cycles import order,pairings
from characters import shape
from ten_flags import tableaux
if not __debug__:raise SystemExit("Use without -O.")
tic=time.monotonic()
def info(*args):
    print(round(time.monotonic()-tic,2),*args,flush=True)

def merge(t,v):
    if isinstance(t,int):return v[t]
    return tuple(merge(x,v) for x in t)

def vertical(lam,mu):
    nums=[i for i,k in enumerate(lam) if k>(mu+(0,0))[i]]
    assert len(nums)==2 and len(set(nums))==2
    tails=tuple((i,lam[i]-1) for i in nums)
    loc={t:j for j,t in enumerate(tableaux(lam))}
    return np.array([loc[t+tails] for t in tableaux(mu)])

@cache
def decoder(seq):
    # Solve simultaneously for the regular-algebra extension v satisfying
    # b_t v = x_t. Report it on the pivot columns from ce.skew_compress.
    V=Interval(seq)
    r=len(seq[0])
    L=rooted(r,0)
    eye=np.eye(V.f,dtype=D)
    M=np.vstack([expand(V,t,eye) for t in L])
    I=ce.skew_compress(seq)[1]
    T=M[:,I]
    J=ce.rref(T.T)[1]
    assert len(J)==len(I)
    S=np.zeros((V.f,M.shape[0]),D)
    if I:
        R=ce.matrix(T[J,:]).inv()
        S[np.ix_(I,J)]=np.asarray(R.tolist(),D)
        assert np.array_equal(S[I]@T%p,np.eye(len(I)))
    return S,M

class Compression:
    def __init__(self,lam):
        self.tabs=tableaux(lam)
        self.f=len(self.tabs)
    @cache
    def compress(self,off,r):
        K=defaultdict(list)
        for i,t in enumerate(self.tabs):K[t[:off]+t[off+r:]].append(i)
        families=defaultdict(list)
        for g in K.values():
            seq=tuple(self.tabs[i][off:off+r] for i in g)
            families[seq].append(g)
        d=len(rooted(r,0))
        tab=[]
        for mode in (0,1):
            rows=[];cols=[];data=[]
            for seq,groups in families.items():
                ids=np.array(groups,np.int32)
                M=decoder(seq)[mode]
                i,j=np.nonzero(M)
                w=ids.shape[1]
                rows.append((ids[:,i%w]+self.f*(i//w)).ravel())
                cols.append((ids[:,j%w]+self.f*(j//w)).ravel())
                data.append(np.tile(M[i,j],len(groups)))
            size=(self.f,self.f*d)
            tab.append(sp.csr_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),
                                     shape=size if mode==0 else size[::-1],dtype=D))
        return tab
    def recover(self,s,X):
        # Input index order: pattern on each of the five arms, full tableau,
        # then all cochains. Apply the left inverse to one arm at a time.
        h=X.shape[-1]
        for j,r in enumerate(s):
            if r==1:continue
            d=len(rooted(r,0))
            mat=X.reshape(d,-1,self.f,h).transpose(0,2,1,3).reshape(d*self.f,-1)
            Q,B=self.compress(sum(s[:j]),r)
            Y=Q@mat%p
            if np.any(B@Y%p!=mat):
                error=np.count_nonzero(B@Y%p!=mat)
                raise ValueError(('did not descend to ordinary arm',s,j,r,error))
            X=Y.reshape(self.f,-1,h).transpose(1,0,2)
        return X.reshape(self.f,h)

class Probe:
    def __init__(self,A,mu):
        self.A=A
        self.lam=A.lam
        self.S=Signed(mu)
        self.mu=mu
        self.m=self.S.k
        self.vert=vertical(self.lam,mu)
        self.local=Pruning(self.lam)
        self.decoder=Compression(self.lam)
    def insert(self,z):
        v=np.zeros((self.A.f,self.m),D)
        v[self.vert]=z
        return (v-act(self.A.V,v,(1,0),12))%p
    @lru_cache(maxsize=300)
    def direct(self,ts):
        y=self.S.value(tuple(map(width,ts)))
        off=0
        for t in ts:
            y=expand(self.S.A.V,t,y,off)
            off+=width(t)
        return self.insert(y)
    @lru_cache(maxsize=500)
    def correction(self,a,ts):
        # First form omega(H(a), complementary product). In the case
        # with two other arms on the trivalent center this is -tau.
        r=width(a)
        y=self.S.value((r-2,)+tuple(map(width,ts)))
        off=r-2
        for t in ts:
            y=expand(self.S.A.V,t,y,off)
            off+=width(t)
        assert off==12
        v=self.insert(y if len(ts)==1 else (-y)%p)
        g=tuple(range(r-2))+tuple(range(r,14))+(r-2,r-1)
        v=act(self.A.V,v,g)
        return (self.local.op(a)@v)%p
    def pair(self,arms,i):
        terms=np.zeros((self.A.f,self.m),D)
        if isinstance(arms[i],int):
            for j,u in enumerate(arms):
                if i==j or not isinstance(u,int):continue
                lst=[canonical(t) for k,t in enumerate(arms) if k not in (i,j)]
                val=self.direct(tuple(t for t,g in lst))
                g=sum((ids for a,ids in lst),())+(arms[i],u)
                terms+=act(self.A.V,val,g)
        return terms
    def ell(self,arms):
        data=list(map(canonical,arms))
        total=np.zeros((self.A.f,self.m),D)
        for i,(a,x) in enumerate(data):
            if len(x)<4:continue
            others=data[:i]+data[i+1:]
            v=self.correction(a,tuple(t for t,g in others))
            g=x+sum((h for t,h in others),())
            total+=act(self.A.V,v,g)
        return total
    def raw(self,s,ts):
        # Ungauged values at each pointing. Correct the cochain by
        # evaluating ell on the three re-centered expansions of J_i.
        it=iter(range(14))
        arms=tuple(assign(t,it) for t in ts)
        out=[]
        for i in range(5):
            w=self.pair(arms,i)
            for a,b in pairings(tuple(j for j in range(5) if j!=i)):
                star=ce.recenter((i,a,b),s)
                w-=self.ell(tuple(merge(t,arms) for t in star))
            out.append(w%p)
        return np.stack(out,axis=1)
    def coordinates(self,s):
        ref,spans=self.A.pointing(s,True)[2]
        if not spans:return np.zeros((0,self.m),D)
        count=s.count(s[ref])
        vals=[]
        for ts in product(*(rooted(q,0) for q in s)):
            V=self.raw(s,ts)
            avg=V[:,ref:ref+count].sum(axis=1)*pow(count,-1,p)%p
            vals.append(np.hstack([(V[:,i]-avg)%p for i,_,I in spans]))
        w=self.decoder.recover(s,np.stack(vals))
        rows=self.A.ids(s)
        assert np.count_nonzero(w)==np.count_nonzero(w[rows])
        value=w[rows].reshape(len(rows),len(spans),self.m)
        ans=[]
        for j,(i,k,I) in enumerate(spans):
            F=value[:,j]
            T=self.A.sym(s,skip=i)
            if i==ref:T=ce.mod(T-self.A.sym(s))
            assert not np.any((T@F-F)%p),(s,i,self.mu)
            ans.append(F[I])
        return np.vstack(ans)
    def compute(self,verbose=False):
        vs=[]
        for s in self.A.shapes(1):
            z=self.coordinates(s)
            vs.append(z)
            if verbose:info(s,z.shape,np.count_nonzero(z))
        return np.vstack(vs)

def rank(A):
    if os.environ.get('JQ_ACCEL') and p==101:
        from modrank import rank_profile
        return len(rank_profile(A.T))
    return ce.matrix(A.toarray()).rank()

def test(lam,old,save=None,load=None,verbose=False):
    A=ce.Space(lam)
    a,e,b=A.check_widths()
    info("Constructing the dual first boundary")
    M=ce.differential(A,1)
    assert M.shape==(b,a+e)
    r=rank(M)
    info("d1",M.shape,"rank",r)
    assert r==({shape(6611):3045,shape(644):4155}[lam])
    Z={}
    for u in old:
        if expected[u]==0:continue
        if load:
            Y=np.load(Path(load)/f'projection{u}-{p}.npy')
        else:
            pr=Probe(A,shape(u))
            assert pr.m==expected[u]
            Y=pr.compute(verbose)
        assert Y.shape==(b,expected[u])
        info('Cochain',u,Y.shape,np.count_nonzero(Y))
        Z[u]=Y
        if save:np.save(Path(save)/f'projection{u}-{p}.npy',Y)
    info('Constructing the dual second boundary')
    N=ce.differential(A,2)
    print("d2",N.shape,N.nnz,flush=True)
    for u,Y in Z.items():
        assert not np.any(N@Y%p),('nonzero boundary',u,np.count_nonzero(N@Y%p))
        r1=rank(sp.hstack([M,sp.csr_matrix(Y)],format='csr'))
        info("Shape",lam,"old",u,"augmented rank",r1,"gain",r1-r)
        assert r<=r1<=r+1
        if u==66:assert r1==r+1

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('--old',nargs='+',type=int,default=[66,5511,633,543])
    ap.add_argument('--verbose',action='store_true')
    ap.add_argument('--save')
    ap.add_argument('--load')
    args=ap.parse_args()
    for t,old in [(6611,(66,5511)),(644,(633,543))]:
        used=[v for v in old if v in args.old]
        if used:test(shape(t),used,args.save,args.load,args.verbose)
