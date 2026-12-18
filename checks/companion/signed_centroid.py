"""Cyclic duals of balanced alternating forms on 12 old flags.
The vertex orientation changes sign on crossing an internal edge.
All operators act on column vectors. F = P/(x^4) is imposed arm by arm.
"""
from functools import cache
from itertools import permutations, product
from collections import Counter,defaultdict
import numpy as np
import scipy.sparse as sp
import sys,os
import centroid as ce
from centroid import p,D,half,parts,shape
from ten_flags import rooted,moves
from low_arms import marked,width
from local_cycles import order,pairings,node
if not __debug__:raise SystemExit('Use without -O.')

def kernel(A):
    R,I=ce.rref(A)
    rem=np.setdiff1d(np.arange(A.shape[1]),I)
    W=np.zeros((A.shape[1],len(rem)),D)
    W[rem,np.arange(len(rem))]=1
    if len(I):W[I]=(-R[:,rem])%p
    return W

def rotate(a,b):
    return tuple(range(a,a+b))+tuple(range(a))

def act(V,z,g,offset=0):
    for i in moves(tuple(g)):
        d,swap,c=V.gens[offset+i]
        z=(d*z+c*z[swap])%p
    return z

def expand(V,t,X,i=0):
    """Apply the normalized word sum of a labelled tree in leaf order."""
    if isinstance(t,(str,int)):return X
    pos=i
    cells=[]
    for b in t:
        cells.append(tuple(range(pos-i,pos-i+width(b))))
        pos+=width(b)
    if len(t)==2:
        Y=(X+act(V,X,cells[1]+cells[0],i))*half%p
    else:
        assert len(t)==4
        Y=sum((act(V,X,sum(g,()),i) for g in permutations(cells)),np.zeros_like(X))%p
    # The subword permutations act after the block permutation.
    for k,c in enumerate(t):
        Y=expand(V,c,Y,i+cells[k][0])
    return Y

class Interval:
    """One representation of a consecutive interval in a tableau basis."""
    def __init__(self,seq):
        self.f=len(seq)
        self.gens=[]
        idx={t:j for j,t in enumerate(seq)}
        for i in range(len(seq[0])-1):
            d=np.array([pow(t[i+1][1]-t[i+1][0]-t[i][1]+t[i][0],-1,p) for t in seq],D)
            h=np.array([idx.get(t[:i]+(t[i+1],t[i])+t[i+2:],j) for j,t in enumerate(seq)])
            c=(1-d)%p
            c[h==np.arange(len(seq))]=0
            self.gens.append((d[:,None],h,c[:,None]))

@cache
def kill_four(seq):
    r=len(seq[0])
    V=Interval(seq)
    inds=ce.skew_compress(seq)[1]
    if not inds:return np.zeros((0,0),D),[]
    I=np.eye(V.f,dtype=D)[:,inds]
    rows=np.vstack([expand(V,t,I) for t in marked(r)])
    return ce.rref(rows)[0],inds

def four_on_arm(A,s,j):
    """Quartic annihilator equations on the compressed tensor arms."""
    r=s[j]
    off=sum(s[:j])
    n=len(A.ids(s))
    if not n:return sp.csr_matrix((0,0),dtype=D)
    blocks=defaultdict(list)
    for k,t in enumerate(A.tabs):blocks[t[:off]+t[off+r:]].append(k)
    idx={a:i for i,a in enumerate(A.ids(s))}
    ii=[];jj=[];xx=[]
    count=0
    for group in blocks.values():
        if not any(i in idx for i in group):continue
        seq=tuple(A.tabs[k][off:off+r] for k in group)
        R,H=kill_four(seq)
        if not len(R):continue
        indices=np.array([idx[group[k]] for k in H])
        a,b=np.nonzero(R)
        ii.extend((a+count).tolist())
        jj.extend(indices[b].tolist())
        xx.extend(R[a,b].tolist())
        count+=len(R)
    return sp.csr_matrix((xx,(ii,jj)),shape=(count,n),dtype=D)

def constrained(A,s):
    skew=len(s)==2 and s[0]==s[1]
    if skew:F,_=ce.basisproj(A.sym(s,sign=(0,1)))
    else:F=A.pointing(s,False)[0][0]
    for i,r in enumerate(s):
        if r<4 or not F.shape[1] or s.index(r)<i:continue
        X=ce.mod(four_on_arm(A,s,i)@F)
        if X.nnz:
            Z=kernel(X.toarray())
            F=ce.mod(F@sp.csr_matrix(Z))
    return F

def term(A,spaces,s,arms):
    src,i,tree=ce.decorate(arms,s)
    B=spaces[src]
    for j,op in ce.decompose(s,tree):
        B=ce.mod(A.transfer(src,j,op)@B)
        src=ce.slot_perm(src,j) if op is None else src[:j]+op+src[j+1:]
    assert src==s
    return B

def maps(A,s,spaces,terms):
    groups=defaultdict(list)
    for c,t in terms:
        src=ce.decorate(t,s)[0]
        if spaces[src].shape[1]:
            groups[src].append((c,term(A,spaces,s,t)))
    if not groups:return
    res=sp.hstack([ce.sparse_sum(groups[src]) if src in groups else
                  sp.csr_matrix((len(A.ids(s)),F.shape[1]),dtype=D)
                  for src,F in spaces.items()],format='csr')
    if res.nnz:yield res

def constraints(A,spaces):
    for s in spaces:
        if len(s)!=3:continue
        # tau(A,B,C)=omega(AB,C), with the factors sorted in omega.
        for r in set(s):
            if r not in (5,6):continue
            j=s.index(r)
            u,v=[i for i in range(3) if i!=j]
            if r==6:
                arms=(node(u,v),j)
                # For two equal halves, ce.decorate may reverse our orientation.
                c=-1 if ce.decorate(arms,s)[2][0]==arms[0] else 1
            else:
                arms=(j,node(u,v))
                c=1
            yield from maps(A,s,spaces,[(1,(0,1,2)),(c,arms)])
    for s in ce.ordered_patterns(A.n,5):
        for j,r in enumerate(s):
            if s.index(r)!=j:continue
            terms=[]
            for a,b in pairings(tuple(t for t in range(5) if t!=j)):
                if ce.weight(a,s)<ce.weight(b,s):a,b=b,a
                if ce.weight(a,s)>6:terms.append((-1,(*a,node(j,b))))
                else:terms.append((1,(a,b,j)))
            yield from maps(A,s,spaces,terms)

class Signed:
    def __init__(self,mu,verbose=False):
        self.A=A=ce.Space(mu)
        assert sum(mu)==12
        self.mu=mu
        layouts=[t[::-1] for t in parts(12) if len(t)==3 and t[0]<=6]+[(6,6),(5,7)]
        spaces={s:constrained(A,s) for s in layouts}
        if verbose:print('Constrained widths',[(s,F.shape) for s,F in spaces.items()])
        eq=sp.vstack(list(constraints(A,spaces)),format='csr')
        if verbose:print('Signed relations',eq.shape,eq.nnz,flush=True)
        self.equations=eq
        self.spaces=spaces
        K=kernel(eq.toarray())
        assert not np.any(eq@K%p)
        self.k=K.shape[1]
        self.coeff={}
        start=0
        for s,F in spaces.items():
            self.coeff[s]=(F@K[start:start+F.shape[1]])%p
            start+=F.shape[1]
        assert start==K.shape[0]
        print("Balanced",mu,eq.shape,"dimension at prime",p,self.k,flush=True)
    @cache
    def value(self,layout):
        """Return an extension to regular word arms of tau or omega."""
        s=tuple(sorted(layout))
        V=self.coeff[s]
        if s!=layout:
            order0=tuple(sorted(range(len(layout)),key=lambda j:layout[j]))
            order1=tuple(order0.index(j) for j in range(len(layout)))
            V=(self.A.reorder(s,order1)@V)%p
            if len(s)==2:V=(-V)%p
        Z=np.zeros((self.A.f,self.k),dtype=D)
        Z[self.A.ids(layout)]=V
        return Z

expected={66:1,651:0,5511:4,543:2,633:4}
if __name__=='__main__':
    for m in [int(a) for a in sys.argv[1:] if a.isdigit()] or list(expected):
        S=Signed(shape(m),True)
        assert S.k==expected[m]
