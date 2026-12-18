"""Independent centroid calculation for the first relation module.
The generator in degree one is the augmentation representation on five flags.
In degree two we construct exact six- and seven-flag cycles (see local_cycles.py).
We work in the dual multiplicity space for a Young seminormal representation.

Consecutive arms of size r<=7 carry P(r) in the regular word representation.
The evaluation space Hom_{S_r}(P(r),V) is V modulo the common kernel of
all word expansions of the unordered binary trees. Thus we can compress
locally along a consecutive tableau interval by row-reducing the stacked
word maps, without ever storing a labelled arity-13 Jordan basis.
"""
import itertools as it
import math, os, time, sys
from collections import defaultdict, Counter
from functools import cache, lru_cache
import numpy as np
import scipy.sparse as sp
from flint import nmod_mat
import ten_flags
from ten_flags import moves,rooted,tableaux
from centroid_characters import parts,shape,specht,chi,multiplicity,widths,jordan,P as Jord
from local_cycles import qsplit, sextic, relab, order, pairings, sign as parity, node
from threadpoolctl import threadpool_limits
if not __debug__:raise SystemExit("Run without -O")
p=int(os.environ.get('JORDAN_PRIME',101))
if p not in (31,97,101,103,1009):
    # For the two-column rational lift at [644] only. Use 64-bit products.
    from sympy import isprime
    assert 10000<p<2**21 and isprime(p)
ten_flags.P=p
half=pow(2,-1,p)
D=np.int32 if p<=103 else np.int64
np.set_printoptions(threshold=70)
threadpool_limits(limits=int(os.environ.get('JORDAN_BLAS',4)))

def mod(A):
    if sp.issparse(A):
        A.data%=p
        A.eliminate_zeros()
        return A
    return A%p

def matrix(rows):
    return nmod_mat((np.asarray(rows)%p).tolist(),p)

def rref(rows):
    if not rows.size:return np.empty((0,rows.shape[1]),dtype=D),[]
    m,rank=matrix(rows).rref()
    if rank==0:return np.empty((0,rows.shape[1]),dtype=D),[]
    rr=np.asarray([ [int(m[i,j]) for j in range(rows.shape[1])] for i in range(rank)],dtype=D)
    return rr, np.argmax(rr!=0,axis=1).tolist()

def size(t):
    return 1 if isinstance(t,(str,int)) else size(t[0])+size(t[1])

def swap_perm(a,b):
    """Move two adjacent arms from order (a,b) to (b,a)."""
    return tuple(range(b,b+a))+tuple(range(b))

def right_action(X,ops,i=0):
    """X rho(g), using explicitly the column version of Young's action."""
    for g in reversed(ops):
        diag,idx,c=right_action.gens[g+i]
        X=(X*diag+X[:,idx]*c)%p
    return X

@cache
def skew_compress(seq):
    """seq lists the box locations for each possible growth in an interval."""
    f=len(seq)
    r=len(seq[0])
    index={x:i for i,x in enumerate(seq)}
    gens=[]
    for k in range(r-1):
        diag=np.array([pow((x[k+1][1]-x[k+1][0])-(x[k][1]-x[k][0]),-1,p) for x in seq],dtype=D)
        swap=np.array([index.get(x[:k]+(x[k+1],x[k])+x[k+2:],f) for x in seq])
        c=(1+diag)%p
        c[swap==f]=0
        swap[swap==f]=np.flatnonzero(swap==f)
        gens.append((diag,swap,c))
    right_action.gens=gens
    def expand(t,x,i):
        if isinstance(t,str):return x
        a,b=map(size,t)
        y=expand(t[1],expand(t[0],x,i),i+a)
        return (y+right_action(y,moves(swap_perm(b,a)),i))%p
    rows=[]
    for tree in rooted(r,0):
        y=expand(tree,np.eye(f,dtype=D),0)
        rows.append(y)
    C,I=rref(np.vstack(rows))
    return C,I

def matrix_entries(m):
    return m.nnz if sp.issparse(m) else m.size

def ident(n):
    return sp.eye(n,format="csr",dtype=D)

def sparse_sum(vs):
    out=None
    for a,x in vs:
        if not a:continue
        if out is None:out=x*a
        else:out=out+x*a
    return mod(out) if out is not None else None

def indep(A,trans=False):
    """Independent columns (or rows) using the bipartite support components."""
    if trans:A=A.T.tocsr()
    if not A.nnz:return np.empty(0,dtype=np.int32)
    from scipy.sparse.csgraph import connected_components
    if A.shape[0]==A.shape[1]:
        ncc,label=connected_components(A,directed=False)
        counts=np.bincount(label)
        ids=np.argsort(label,kind="stable")
        out=list(ids[np.repeat(counts==1,counts) & (A.diagonal()[ids]!=0)])
        js=np.r_[0,np.cumsum(counts)]
        groups=np.flatnonzero(counts>1)
        if not len(groups):return np.array(sorted(out),dtype=np.int32)
        for k in groups:
            idx=ids[js[k]:js[k+1]]
            minor=A[idx,:][:,idx].toarray()
            _,piv=rref(minor)
            out.extend(idx[piv])
        return np.array(sorted(out),dtype=np.int32)
    return np.array(rref(A.toarray())[1],dtype=np.int32)

@lru_cache(maxsize=2048)
def smallspace(n,raw):
    tmp=np.frombuffer(raw,dtype=D).reshape(n,n)
    rr,idx=rref(tmp.T)
    j,i=np.nonzero(rr)
    return np.asarray(idx,dtype=np.int32),i,j,rr[j,i]

def basisproj(A):
    """Return a basis F for im A and coordinate selector J with F[J]=I."""
    from scipy.sparse.csgraph import connected_components
    n=A.shape[0]
    ncc,label=connected_components(A,directed=False)
    counts=np.bincount(label)
    ids=np.argsort(label,kind="stable")
    single=ids[np.repeat(counts==1,counts)&(A.diagonal()[ids]!=0)]
    idx0=np.array(single,dtype=np.int32)
    cuts=np.r_[0,np.cumsum(counts)]
    idx=[idx0]
    r,c,v=[single],[np.arange(len(single))],[np.ones(len(single),dtype=D)]
    m=len(single)
    # Get all support components as dense submatrices using just the nonzeros.
    coo=A.tocoo()
    sorted_data=np.argsort(label[coo.row],kind='stable')
    starts=np.r_[0,np.cumsum(np.bincount(label[coo.row],minlength=ncc))]
    offsets=np.empty(n,dtype=np.int32)
    offsets[ids]=np.arange(n)-np.repeat(cuts[:-1],counts)
    for k in np.flatnonzero(counts>1):
        B=ids[cuts[k]:cuts[k+1]]
        sub=sorted_data[starts[k]:starts[k+1]]
        z=np.zeros((len(B),len(B)),dtype=D)
        z[offsets[coo.row[sub]],offsets[coo.col[sub]]]=coo.data[sub]
        xx,i,j,data=smallspace(len(B),z.tobytes())
        if not len(xx):continue
        idx.append(B[xx])
        r.append(B[i])
        c.append(m+j)
        v.append(data)
        m+=len(xx)
    F=sp.csr_matrix((np.concatenate(v),(np.concatenate(r),np.concatenate(c))),shape=(n,m),dtype=D)
    return F,np.concatenate(idx)

def ordered_patterns(n,r):
    return [a[::-1] for a in parts(n) if len(a)==r and a[0]*2<n]

def slot_perm(t,i):
    return t[:i]+(t[i+1],t[i])+t[i+2:]

class Space:
    def __init__(self,lam):
        self.lam=lam
        self.n=sum(lam)
        self.V=ten_flags.Specht(lam)
        self.f=self.V.f
        self.tabs=tableaux(lam)
        self.Id=ident(self.f)
        self.S=[]
        for d,swap,other in self.V.gens:
            x=sp.diags(d[:,0],dtype=D)+sp.diags(other[:,0],dtype=D)@self.Id[swap]
            self.S.append(mod(x.tocsr()))
        self.interval={}
        self.subspaces={}
        self.moves={}
        self.marksets={}
        self.states={}
        self.verbose='--verbose' in sys.argv
    def arm(self,start,r):
        if (start,r) in self.interval:return self.interval[start,r]
        if r==1:return self.Id,np.ones(self.f,dtype=bool)
        groups=defaultdict(list)
        for k,t in enumerate(self.tabs):
            groups[t[:start]+t[start+r:]].append(k)
        blocks=defaultdict(list)
        for indices in groups.values():
            seq=tuple(self.tabs[k][start:start+r] for k in indices)
            blocks[seq].append(indices)
        a,b,c=[],[],[]
        mask=np.zeros(self.f,dtype=bool)
        for seq,indices in blocks.items():
            V,I=skew_compress(seq)
            if not I:continue
            sub=np.asarray(indices,dtype=np.int32)
            i,j=np.nonzero(V)
            a.append(sub[:,np.array(I)[i]].ravel())
            b.append(sub[:,j].ravel())
            c.append(np.tile(V[i,j],len(indices)))
            mask[sub[:,I]]=True
        X=sp.csr_matrix((np.concatenate(c),(np.concatenate(a),np.concatenate(b))),shape=(self.f,self.f),dtype=D) if a else sp.csr_matrix((self.f,self.f),dtype=D)
        self.interval[start,r]=(X,mask)
        return X,mask
    def ids(self,layout):
        if layout not in self.subspaces:
            mask=np.ones(self.f,dtype=bool)
            off=0
            for r in layout:
                if r!=1:mask &= self.arm(off,r)[1]
                off+=r
            assert off==self.n
            self.subspaces[layout]=np.flatnonzero(mask).astype(np.int32)
        return self.subspaces[layout]
    def transfer(self,src,i,op=None):
        key=(src,i,op)
        if key in self.moves:return self.moves[key]
        off=sum(src[:i])
        if op is None:
            a,b=src[i:i+2]
            tgt=slot_perm(src,i)
            perms=moves(swap_perm(a,b))
        else:
            b,a=op
            assert b+a==src[i]
            tgt=src[:i]+op+src[i+1:]
            perms=moves(swap_perm(a,b))
        si,ti=self.ids(src),self.ids(tgt)
        X=self.Id[si,:].T.tocsr()
        Y=X
        for k in perms:Y=mod(self.S[k+off]@Y)
        if op is not None:Y=mod((Y+X)*half)
        for j,r in ((off,b),(off+b,a)):
            if r>1:Y=mod(self.arm(j,r)[0]@Y)
        out=Y[ti,:]
        self.moves[key]=out
        if self.n<=10 and op is None:
            assert out.shape[0]==out.shape[1]
        return out
    def reorder(self,src,order):
        """Pull back by relabelling arms, with new order listing old indices."""
        v=list(range(len(src)))
        A=ident(len(self.ids(src)))
        for j,k in enumerate(order):
            s=v.index(k)
            while s>j:
                A=mod(self.transfer(src,s-1)@A)
                src=slot_perm(src,s-1)
                v[s],v[s-1]=v[s-1],v[s]
                s-=1
        return A
    def sym(self,s,skip=None,sign=None,colour=None):
        """Project to invariants, or sign, on adjacent equal arms.
        The one skipped pointing must be first in its equal-size group."""
        sign=set(sign or ())
        colour=set(colour or sign)
        active=[j for j in range(len(s)-1) if s[j]==s[j+1] and j!=skip and
                j+1!=skip and ((j in colour)==(j+1 in colour))]
        n=len(self.ids(s))
        A=ident(n)
        # Add each next letter using right cosets of the shorter symmetric group.
        for stop in active:
            acc=A.copy()
            T=A
            j=stop
            while j in active:
                T=mod(self.transfer(s,j)@T)
                if j in sign:T=mod(-T)
                acc=acc+T
                j-=1
            A=mod(acc*pow(stop-j+1,-1,p))
        return A
    def pointing(self,s,marked):
        """Homogeneous basis of all pointed functions modulo diagonal maps."""
        key=(s,marked)
        if key in self.marksets:return self.marksets[key]
        n=len(self.ids(s))
        H=[i for i,r in enumerate(s) if i==0 or s[i-1]!=r]
        if not marked:
            Q=self.sym(s)
            F,rows=basisproj(Q)
            res=([F],F.shape[1],None)
        else:
            ref=min(H,key=lambda j:(s.count(s[j]),j))
            data=[]
            spans=[]
            for i in H:
                arm=s[i]
                if i==ref and s.count(arm)==1:continue
                Q=self.sym(s,skip=i)
                if i==ref:
                    Q=mod(Q-self.sym(s))
                F,I=basisproj(Q)
                if not len(I):continue
                mats=[sp.csr_matrix((n,len(I)),dtype=D)]*len(s)
                mats[i]=F
                for j in range(i+1,i+s.count(arm)):
                    mats[j]=mod(self.transfer(s,j-1)@mats[j-1])
                spans.append((i,len(I),I))
                data.append(mats)
            f=[sp.hstack(list(xs),format='csr',dtype=D) for xs in zip(*data)] if data else [sp.csr_matrix((n,0),dtype=D)]*len(s)
            res=(f,f[0].shape[1],(ref,spans))
        self.marksets[key]=res
        return res
    def shapes(self,degree):
        if degree==0:
            ss=ordered_patterns(self.n,3)
            if self.n%2==0:ss.append((self.n//2,)*2)
        else:ss=ordered_patterns(self.n,5)
        return ss
    def check_widths(self):
        predicted=widths(self.lam)
        total=[]
        for d in [0,1]:
            dims=[]
            for s in self.shapes(d):
                _,w,_=self.pointing(s,d)
                if self.verbose:print(s,"ambient",len(self.ids(s)),"multiplicity",w,flush=True)
                dims.append(w)
            if not d and self.n%2==0:
                total.extend([sum(dims[:-1]),dims[-1]])
            elif not d:total.extend([sum(dims),0])
            else:total.append(sum(dims))
        print('Widths',self.lam,total,predicted[:3],flush=True)
        assert tuple(total)==predicted[:3]
        return total

def weight(t,s):
    if isinstance(t,int):return s[t]
    return weight(t[0],s)+weight(t[1],s)

def recenter(t,s):
    # Start at the central trivalent vertex. Its two double branches
    # have at most two leaves each before expansion.
    a,b,c=sorted(t,key=lambda x:weight(x,s))
    m=weight(c,s)*2-sum(s)
    if m<0:return (a,b,c)
    if not m:return (node(a,b),c)
    return (node(a,b),*c)

def decorate(arms,s,point=None):
    # Put the point first among arms with the same total weight.
    dec=sorted(((weight(t,s),int(t!=point),order(t),t) for t in arms))
    return (tuple(x[0] for x in dec),next((i for i,x in enumerate(dec) if x[1]==0),0),
            tuple(x[3] for x in dec))

@cache
def equiv_group(s,mode,selected):
    red=set(selected)
    blocks=defaultdict(list)
    for i,a in enumerate(s):blocks[a,i in red].append(i)
    res=[]
    for u in it.product(*(it.permutations(v) for v in blocks.values())):
        g=list(range(len(s)))
        for v,w in zip(blocks.values(),u):
            for i,j in zip(v,w):g[i]=j
        res.append((tuple(g),parity([g[i] for i in selected]) if mode=='U' else 1))
    return res

def compress_terms(s,terms,mode,selected):
    # Postcomposition with the output fixed-space projector makes terms
    # related by permutations within equal arms identical up to character.
    group=equiv_group(s,mode,selected)
    out=Counter()
    for point,arms,c in terms:
        if point is not None and any(weight(t,s)*2>=sum(s) for t in arms):continue
        # Choosing one definite representative suffices. A sign-reversing
        # stabilizer kills the orbit.
        best=None
        sign=0
        for g,z in group:
            key=decorate(tuple(relab(t,g) for t in arms),s,relab(point,g) if point is not None else None)
            if best is None or str(key)<str(best):
                best=key
                sign=z
            elif key==best and sign!=z:
                sign=0
        out[best]+=c*sign
    return {k:z%p for k,z in out.items() if z%p}

def templ_one(s,i,ref):
    ns=s.count(s[ref])
    for j,c in [(i,1)]+[(j,-pow(ns,-1,p)) for j in range(ref,ref+ns)]:
        for a,b in pairings(tuple(t for t in range(5) if t!=j)):
            yield None,recenter((j,a,b),s),c

@cache
def triples(s):
    groups=Counter(s)
    out=[]
    for counts in it.product(*(range(i+1) for i in groups.values())):
        if sum(counts)!=3:continue
        other=tuple(d-k for k,d in zip(counts,groups.values()))
        if len(s)==6 and counts<other:continue
        out.append(tuple(s.index(t)+j for t,r in zip(groups,counts) for j in range(r)))
    return out

@cache
def templ_two(s,subset):
    rest=tuple(i for i in range(len(s)) if i not in subset)
    if len(s)==6:
        z=qsplit(subset,rest)
    else:
        f=subset+rest
        z={(relab(a,f),tuple(relab(t,f) for t in v)):c for (a,v),c in sextic().items()}
    return list((a,(a,*v),c) for (a,v),c in z.items())

def decompose(layout,branches):
    """Sequence of adjacent splits and interchanges. Reorder only at the end."""
    out=[]
    while any(not isinstance(t,int) for t in branches):
        j=next(i for i,t in enumerate(branches) if not isinstance(t,int))
        a,b=branches[j]
        r=(weight(a,layout),weight(b,layout))
        out.append((j,r))
        branches=branches[:j]+(a,b)+branches[j+1:]
    v=list(branches)
    for i in range(len(v)):
        j=v.index(i)
        while j>i:
            out.append((j-1,None))
            v[j],v[j-1]=v[j-1],v[j]
            j-=1
    return out

def term_value(A,target,source,which,branches):
    B=A.pointing(source,len(source)==5)[0][which]
    for i,op in decompose(target,branches):
        mat=A.transfer(source,i,op)
        B=mod(mat@B)
        source=slot_perm(source,i) if op is None else source[:i]+op+source[i+1:]
    assert source==target
    return B

@cache
def template(s,mode,sub,ref):
    z=templ_one(s,sub[0],ref) if mode=='D' else templ_two(s,sub)
    return compress_terms(s,z,mode,sub)

def rows_for(A,s,k,inds):
    if k==1:
        ref,spans=A.pointing(s,True)[2]
        specs=[('D',(i,),I) for i,_,I in spans]
    else:
        ref=None
        specs=[('Q' if len(s)==6 else 'U',a,None) for a in triples(s)]
    for mode,sub,rows in specs:
        T=template(s,mode,sub,ref)
        if not T:continue
        proj=A.sym(s,skip=sub[0] if mode=='D' else None,
                   sign=sub if mode=='U' else None,colour=sub)
        if rows is None:
            F,rows=basisproj(proj)
        if not len(rows):continue
        proj=proj[rows,:]
        blocks=defaultdict(list)
        for (src,i,branches),a in T.items():
            blocks[src].append((a,i,branches))
        out=[]
        for src,l in inds.items():
            if src not in blocks or l==0:
                out.append(sp.csr_matrix((len(rows),l),dtype=D))
                continue
            B=sparse_sum((a,term_value(A,s,src,i,arms)) for a,i,arms in blocks[src])
            out.append(mod(proj@B))
        yield sp.hstack(out,format='csr',dtype=D)

def differential(A,k):
    indices={s:A.pointing(s,k==2)[1] for s in A.shapes(k-1)}
    mats=[]
    for j in ([5] if k==1 else [6,7]):
        for s in ordered_patterns(A.n,j):
            start=time.time()
            m=list(rows_for(A,s,k,indices))
            if A.verbose:print(k,s,'rows',sum(x.shape[0] for x in m),'nnz',sum(x.nnz for x in m),
                    'seconds',round(time.time()-start,3),flush=True)
            mats.extend(m)
    return sp.vstack(mats,format='csr') if mats else sp.csr_matrix((0,sum(indices.values())),dtype=D)

def fulltest(lam):
    A=Space(lam)
    time0=time.time()
    a,e,b=A.check_widths()
    M=differential(A,1)
    N=differential(A,2)
    print("Maps:",M.shape,N.shape,"nnz",M.nnz,N.nnz,"time",round(time.time()-time0,2),flush=True)
    assert M.shape==(b,a+e) and N.shape[1]==b
    comp=mod(N@M)
    assert comp.nnz==0, ('Composition failed',comp.nnz,comp.nonzero()[0][:10])
    ranks=[matrix(X.toarray()).rank() if min(X.shape)>0 else 0 for X in (M,N)]
    print(lam, 'ranks',ranks,'residual',b-sum(ranks),'H0',a+e-ranks[0],
          'time',round(time.time()-time0,2),flush=True)
    return b-sum(ranks)

if __name__=='__main__':
    for label in sys.argv[1:]:
        if label[0]!='-':
            if '--widths' in sys.argv:
                space=Space(shape(label))
                space.check_widths()
            else:fulltest(shape(label))
