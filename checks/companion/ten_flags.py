"""Reconstruct the two final ranks of (161.12) without stored orbit matrices.
Python 3.10+, NumPy and python-flint. All linear algebra is over F_1009.
The only paper data used as numerical inputs are EXPECTED, for comparison.
"""
from collections import Counter,defaultdict
from functools import cache
from itertools import product, permutations
import numpy as np
from flint import nmod_mat
from characters import shape, corners, parts, specht

P=1009
if not __debug__:raise SystemExit("Run without -O")

@cache
def tableaux(lam):
    """A standard tableau is encoded by the box occupied by each label."""
    if not lam:return ((),)
    return tuple(t+((i,r-1),) for i,r in enumerate(lam) if r>(lam+(0,))[i+1]
                 for t in tableaux(tuple(x for x in lam[:i]+(r-1,)+lam[i+1:] if x)))

@cache
def moves(g):
    a=list(g)
    ops=[]
    for i in reversed(range(len(g))):
        j=a.index(i)
        for k in range(j,i):
            a[k],a[k+1]=a[k+1],a[k]
            ops.append(k)
    # Sorting swapped adjacent positions on the right of g. Thus
    # g = s_last ... s_first, and the first swap acts first on a column.
    return tuple(ops)

def rank_and_pivots(m):
    if not m.size:return []
    r,k=nmod_mat((m%P).tolist(),P).rref()
    return [next(j for j in range(m.shape[1]) if int(r[i,j])) for i in range(k)]

class Specht:
    def __init__(self,lam):
        self.lam=lam
        t=tableaux(lam)
        self.f=len(t)
        assert self.f==specht(lam)
        ids={a:i for i,a in enumerate(t)}
        self.gens=[]
        for i in range(sum(lam)-1):
            delta=[a[i+1][1]-a[i+1][0]-a[i][1]+a[i][0] for a in t]
            d=np.array([pow(x,-1,P) for x in delta],dtype=np.int32).reshape(-1,1)
            swap=np.array([ids.get(a[:i]+(a[i+1],a[i])+a[i+2:],self.f) for a in t])
            other=((1-d)%P).copy()
            other[swap==self.f]=0
            swap[swap==self.f]=np.flatnonzero(swap==self.f)
            self.gens.append((d,swap,other))
        test=np.arange(self.f,dtype=np.int64 if P>32000 else np.int32).reshape(-1,1)%P
        for i in range(len(self.gens)):
            assert np.array_equal(self.step(i,self.step(i,test)),test)
            if i:
                assert np.array_equal(self.step(i,self.step(i-1,self.step(i,test))),
                                      self.step(i-1,self.step(i,self.step(i-1,test))))
    def step(self,i,M):
        d,swap,c=self.gens[i]
        return (d*M+c*M[swap])%P
    def apply(self,g,M):
        for i in moves(g):M=self.step(i,M)
        return M
    def bracelet(self,pat):
        # First impose invariance under disjoint adjacent pair flips.
        starts=[sum(pat[:i]) for i,x in enumerate(pat) if x==2]
        labels=np.arange(self.f)
        valid=np.ones(self.f,dtype=bool)
        for i in starts:
            d,swap,c=self.gens[i]
            labels=np.minimum(labels,labels[swap])
            valid=valid & valid[swap] & ((swap!=np.arange(self.f)) | (d[:,0]==1))
        columns={j:i for i,j in enumerate(sorted(set(labels[valid])))}
        vec=np.zeros((self.f,len(columns)),dtype=np.int32)
        vec[np.flatnonzero(valid),[columns[j] for j in labels[valid]]]=1
        for i in starts:assert np.array_equal(self.step(i,vec),vec)
        blocks=blocks_of(pat)
        out=np.zeros_like(vec)
        stab=[]
        for t in dihedral(blocks):
            if tuple(map(len,t))==pat:
                g=sum(t,())
                sign=parity(t)
                stab.append((g,sign))
                out+=sign*self.apply(g,vec)
        out=out[:,rank_and_pivots(out)]%P
        for g,s in stab:assert np.array_equal(self.apply(g,out),(s*out)%P)
        return out

def dihedral(s):
    for u in (s,s[::-1]):
        for i in range(len(u)):yield u[i:]+u[:i]

def bracelets(n,q):
    pats=(a for a in product([1,2], repeat=n-q) if sum(a)==n)
    return sorted(set(min(dihedral(a)) for a in pats))

def blocks_of(pat):
    k=0
    out=[]
    for a in pat:
        out.append(tuple(range(k,k+a)))
        k+=a
    return tuple(out)

def parity(t):
    r=[a[0] for a in t if len(a)==2]
    return (-1)**sum(x>y for i,x in enumerate(r) for y in r[i+1:])

@cache
def rooted(s,p):
    if s+p==1:return ('s' if s else 'p',)
    res=set()
    for a,b in product(range(s+1),range(p+1)):
        if not 0<a+b<s+p:continue
        for L,R in product(rooted(a,b),rooted(s-a,p-b)):
            res.add(tuple(sorted((L,R),key=str)))
    return tuple(sorted(res,key=str))

def unrooted(s,p):
    def key(t):
        edges=defaultdict(list)
        colour={}
        def attach(node,prev):
            j=len(colour)
            edges[j].append(prev)
            edges[prev].append(j)
            colour[j]=node if isinstance(node,str) else ''
            if not colour[j]:
                for sub in node:attach(sub,j)
        colour[0]='s'
        attach(t,0)
        def visit(j,par):
            return colour[j] or '('+''.join(sorted(visit(x,j) for x in edges[j] if x!=par))+')'
        return min(visit(edges[i][0],i) for i in colour if colour[i]=='s')
    forms={}
    for t in rooted(s-1,p):
        forms.setdefault(key(t),t)
    return list(forms.values())

def expansion(tree):
    # One singleton is fixed at the output. Give the other leaves disjoint labels.
    curr=1
    def expand(t):
        nonlocal curr
        if isinstance(t,str):
            size=1 if t=='s' else 2
            block=tuple(range(curr,curr+size))
            curr+=size
            return [(block,)]
        left,right=map(expand,t)
        return [u for a in left for b in right for u in (a+b,b+a)]
    return [((0,),)+word for word in expand(tree)]

def boundary(words):
    for t in words:
        pairs=sorted(a for a in t if len(a)==2)
        for j,block in enumerate(pairs):
            i=t.index(block)
            for u,v in (block,block[::-1]):
                yield t[:i]+((u,),(v,))+t[i+1:],(-1)**j

def coordinates(chain):
    out=Counter()
    for necklace,s in chain:
        canon=min(dihedral(necklace),key=lambda a: (tuple(map(len,a)),a))
        out[tuple(map(len,canon)),sum(canon,())]+=s*parity(canon)
    return {key:z for key,z in out.items() if z}

def seeds():
    T=[coordinates((w,1) for w in expansion(t)) for t in unrooted(6,2)]
    A=[coordinates(boundary(expansion(t))) for t in unrooted(4,3)]
    B=[coordinates(boundary([blocks_of(t)])) for t in bracelets(10,3)]
    assert (len(T),len(A),len(B))==(30,18,4)
    return T,A,B

def evaluate(rho,seq):
    bases={pat:rho.bracelet(pat) for pat in bracelets(10,2)}
    total=sum(u.shape[1] for u in bases.values())
    values=np.zeros((len(seq),rho.f,total),dtype=np.int32)
    start=0
    for pat,U in bases.items():
        sz=U.shape[1]
        if not sz:continue
        tree={}
        for i,term in enumerate(seq):
            for (a,g),z in term.items():
                if pat!=a:continue
                ptr=tree
                for j in moves(g):ptr=ptr.setdefault(j,{})
                ptr.setdefault(-1,[]).append((i,z))
        def visit(ptr,M):
            for j,t in ptr.items():
                if j==-1:
                    for i,z in t:values[i,:,start:start+sz]+=z*M
                else:visit(t,rho.step(j,M))
        visit(tree,U)
        start+=sz
    return values%P

def rank(mats):
    # Keep only a basis after each small group of seeds.
    cols=mats.shape[-1]
    rows=np.empty((0,cols),dtype=np.int32)
    for mat in mats:
        reduced,n=nmod_mat(np.concatenate((rows,mat)).tolist(),P).rref()
        if n==cols:return n
        if n:rows=np.array(reduced.tolist()[:n],dtype=np.int32)
    return len(rows)

EXPECTED={
532:(270,161,266,156,270), 5311:(291,163,273,151,285),
5221:(256,141,246,132,255), 442:(124,68,123,67,124),
4411:(159,92,151,85,158), 433:(114,68,111,65,114),
4321:(336,181,321,169,333),4222:(104,50,102,48,104),
3331:(78,40,73,37,76),3322:(99,54,96,50,99)}

def check(label):
    T,A,B=seeds()
    rho=Specht(shape(label))
    values=evaluate(rho,T+A+B)
    t=values[:30]
    a=values[30:48]
    b=values[48:]
    result=(values.shape[-1],rank(b),rank(t),rank(a),rank(np.concatenate((b,t))))
    print(label,rho.f,result,flush=True)
    assert result==EXPECTED[label], (label,result,EXPECTED[label])
    _,rb,rt,ra,rbt=result
    assert rb+rt-ra-rbt==int(label in [532,3322])

if __name__=="__main__":
    import sys
    candidates=[p for p in parts(10) if all(v[0]<=5 and 3<=len(v)<=4 for v in corners(p))]
    assert set(map(shape,EXPECTED))==set(candidates)
    print("Shape, Specht dimension, (c2, B, T, A, B+T) over F_1009")
    for label in (list(map(int,sys.argv[1:])) or list(EXPECTED)):
        check(label)
