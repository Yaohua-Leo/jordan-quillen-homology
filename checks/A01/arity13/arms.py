"""Small rooted operation modules over F_101, computed in two ways.

On each straight shape, impose all tree symmetries and all placements of
one polarized identity. Compare with word sums in the regular algebra.
Equality modulo 101 bounds the ordinary quotient from above and its
word image from below in characteristic zero.
"""
from functools import cache
from itertools import product
import numpy as np
from flint import nmod_mat
from combinatorics import P,parts,rooted,tableaux,specht,shape
from specht import Specht
from cycles import order
p=101
if not __debug__:raise SystemExit("Use without -O.")

@cache
def width(t):
    return 1 if isinstance(t,(str,int)) else sum(width(a) for a in t)

@cache
def formal_trees(n):
    """All shapes with one symmetric 4-ary vertex before pointing."""
    if n<4:return ()
    data=set()
    for s in parts(n):
        if len(s)==4:
            for a in product(*(rooted(r,0) for r in s)):
                data.add(tuple(sorted(a,key=str)))
    for i in range(4,n):
        for a,b in product(formal_trees(i),rooted(n-i,0)):
            data.add(tuple(sorted((a,b),key=str)))
    return tuple(sorted(data,key=str))

def number(t,seq):
    if t=='s':return next(seq)
    return tuple(number(a,seq) for a in t)

def canonical(t):
    if isinstance(t,int):return 's',(t,)
    x,y=map(canonical,t)
    if str(x[0])>str(y[0]):x,y=y,x
    return (x[0],y[0]),x[1]+y[1]

def internal(t,off=0):
    if t=='s':return
    a,b=t
    if a==b:yield off,width(a)
    yield from internal(a,off)
    yield from internal(b,off+width(a))

def locate(t):
    if isinstance(t,int):return None
    if len(t)==4:return t,()
    a,b=t
    q=locate(a)
    if q is None:
        q=locate(b)
        if q is None:return None
        v,path=q
        return v,path+(a,)
    v,path=q
    return v,path+(b,)

def graft(t,path):
    for b in path:t=(t,b)
    return t

def relations(r):
    for tree in formal_trees(r):
        u,path=locate(number(tree,iter(range(r))))
        for i,d in enumerate(u):
            x,y,z=[b for j,b in enumerate(u) if j!=i]
            terms=[]
            for a,b,c in ((x,y,z),(y,z,x),(z,x,y)):
                terms.append((1,graft((((a,b),d),c),path)))
                terms.append((-1,graft(((a,b),(c,d)),path)))
            yield terms,u,i,path

def constraints(lam):
    r=sum(lam)
    V=Specht(lam)
    f=V.f
    I=np.eye(f,dtype=np.int32)
    trees={t:k for k,t in enumerate(rooted(r,0))}
    eq=[]
    info=[]
    def fresh():return np.zeros((f,f*len(trees)),np.int32)
    for t,k in trees.items():
        for i,a in internal(t):
            g=list(range(r))
            g[i:i+2*a]=g[i+a:i+2*a]+g[i:i+a]
            A=fresh()
            A[:,k*f:k*f+f]=I-V.apply(tuple(g),I)
            eq.append(A)
            info.append(None)
    for terms,u,i,path in relations(r):
        A=fresh()
        for c,t in terms:
            b,g=canonical(t)
            k=trees[b]
            A[:,k*f:k*f+f]+=c*V.apply(g,I)
        eq.append(A)
        info.append((u,i,path))
    if not eq:return np.zeros((0,f*len(trees)),np.int32),info
    return np.vstack(eq)%p,info

def word_matrices(lam):
    V=Specht(lam)
    r=sum(lam)
    I=np.eye(V.f,dtype=np.int32)
    @cache
    def word(t,off):
        if t=='s':return I
        a,b=t
        m,n=width(a),width(b)
        g=list(range(r))
        g[off:off+m+n]=g[off+m:off+m+n]+g[off:off+m]
        return ((word(a,off)@word(b,off+m)%p)@((I+V.apply(tuple(g),I))*51%p))%p
    return np.vstack([word(t,0) for t in rooted(r,0)])

def check():
    for r in range(1,8):
        total=0
        for lam in parts(r):
            A,info=constraints(lam)
            W=word_matrices(lam)
            b=A.shape[1]-(nmod_mat(A.tolist(),p).rank() if len(A) else 0)
            q=nmod_mat(W.tolist(),p).rank()
            assert A.shape[1]==W.shape[0]
            assert not np.any(A@W%p)
            assert b==q==P[r].get(int(''.join(map(str,lam))),0),(lam,b,q)
            total+=specht(lam)*b
        print('Arity',r,'binary patterns',len(rooted(r,0)),'quartic patterns',
              len(formal_trees(r)),'dimension',total,flush=True)
        assert total==[0,1,1,3,11,55,330,2345][r]
if __name__=='__main__':check()
