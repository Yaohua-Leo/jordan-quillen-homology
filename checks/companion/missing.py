"""Duals of the missing reversible cyclic words on 9, 10, 11 flags.
The expansion of every ordinary tree is imposed. Equality of the dimensions
with the exact branching bounds shows that the computed vectors lift.
"""
import sys,os
import numpy as np
from functools import cache
from itertools import product
from flint import nmod_mat
import ten_flags
from ten_flags import Specht,tableaux,moves,rooted
from characters import shape,parts,specht,corners,horizontal
from branch_bounds import gaps,dihedral
from threadpoolctl import threadpool_limits
p=1009
ten_flags.P=p
threadpool_limits(limits=2)
if not __debug__:raise SystemExit('Do not suppress assertions')

def matrix(a):
    return nmod_mat((a%p).tolist(),p)

def reduced(m):
    if not m.size:return [],np.empty((0,m.shape[1]),np.int32)
    rr,r=matrix(m).rref()
    if not r:return [],np.empty((0,m.shape[1]),np.int32)
    A=np.asarray([[int(rr[i,j]) for j in range(m.shape[1])] for i in range(r)],np.int32)
    return np.argmax(A!=0,axis=1).tolist(),A

def kernel(m):
    I,A=reduced(m)
    free=np.setdiff1d(np.arange(m.shape[1]),I)
    ans=np.zeros((m.shape[1],len(free)),np.int32)
    ans[free,np.arange(len(free))]=1
    if I:ans[I,:]=(-A[:,free])%p
    return ans

def productmod(A,B):
    assert A.shape[1]<8500
    return np.rint(A.astype(np.float64)@B.astype(np.float64)).astype(np.int64).__mod__(p).astype(np.int32)

@cache
def wordmap(T,i=0):
    if isinstance(T,str):return 1,()
    a,X=wordmap(T[0],i)
    b,Y=wordmap(T[1],i+a)
    rot=tuple(range(a,a+b))+tuple(range(a))
    # Concatenation uses (u tensor v)(1+B), so B acts on the column first.
    return a+b,(tuple(j+i for j in moves(rot)),)+X+Y

def basis(n,v):
    A=Specht(v)
    r=dihedral(v)
    if r==0:return np.empty((A.f,0),np.int32)
    rng=np.random.default_rng(100*n+specht(v))
    u=rng.integers(p,size=(A.f,r+10),dtype=np.int32)
    cycle=tuple(range(1,n))+(0,)
    reversal=tuple(reversed(range(n)))
    w=(u+A.apply(reversal,u))%p
    acc=w.copy()
    for _ in range(1,n):
        w=A.apply(cycle,w)
        acc+=w
    I,_=reduced(acc)
    assert len(I)==r
    X=acc[:,I]%p
    assert np.array_equal(A.apply(cycle,X),X) and np.array_equal(A.apply(reversal,X),X)
    for t in rooted(n-1,0):
        z=X
        for swaps in wordmap(t)[1]:
            y=z
            for j in swaps:y=A.step(j,y)
            z=(z+y)%p
        if not z.any():continue
        T=kernel(z)
        X=productmod(X,T)
        if X.shape[1]==0:break
    return X

def all_missing(n,show=False):
    lo,hi=gaps(n,False)
    assert lo==hi
    D={}
    for lam in parts(n):
        if not hi[lam]:continue
        X=basis(n,lam)
        assert X.shape[1]==hi[lam],(lam,X.shape[1],hi[lam])
        D[lam]=X
        if show:print(n,lam,X.shape,flush=True)
    print("Missing dual",n,len(D),sum(specht(l)*X.shape[1] for l,X in D.items()),flush=True)
    return D

@cache
def row_tuples(lam):
    return [tuple(v[0] for v in a) for a in tableaux(lam)]

def insertions(lower,upper):
    # A fixed pair opens in both orders. The commuting scalings are common
    # to all terms of a differential and are irrelevant to these ranks.
    from pieri import pieri,row
    u=next(iter(lower))
    n=sum(u)
    spaces={}
    for mu,x in lower.items():
        for prefix in corners(mu):
            I=[i for i,t in enumerate(row_tuples(mu)) if t[-1]==next(
                j for j,z in enumerate(mu) if z!=(prefix+(0,))[j])]
            assert len(I)==specht(prefix)
            spaces.setdefault(prefix,[]).append((mu,x[I]))
    res={l:[{} for _ in range(y.shape[1])] for l,y in upper.items()}
    opened={l:(a+Specht(l).step(n-1,a))%p for l,a in upper.items()}
    for prefix,group in spaces.items():
        M=np.hstack([v for u,v in group])
        cols=[(u,j,prefix) for u,v in group for j in range(v.shape[1])]
        nb=len(cols)
        C,_=reduced(M.T)
        assert len(C)==nb
        inv=np.asarray(matrix(M[C]).inv().tolist(),np.int32)
        for l,y in upper.items():
            if not horizontal(l,prefix):continue
            T=pieri(row(prefix),l)
            tail=next(iter(T))
            scale=T[tail]
            v=pow(int(scale.numerator),-1,p)*int(scale.denominator)%p
            I=[i for i,t in enumerate(row_tuples(l)) if t[-2:]==tail[-2:]]
            assert len(I)==specht(prefix)
            b=opened[l][I]*v%p
            K=productmod(inv,b[C])
            assert np.array_equal(productmod(M,K),b)
            for i,col in enumerate(cols):
                for j,x in enumerate(K[i]):
                    if x:res[l][j][col]=int(x)
    return res

if __name__=='__main__':
    from pathlib import Path
    D={}
    for n in (9,10,11):
        D[n]=all_missing(n,True)
        if n>9:
            arr=insertions(D[n-1],D[n])
            print('Opens',n-1,n,sum(len(x) for x in arr.values()))
        if '--cache' in sys.argv:
            np.savez(Path(sys.argv[sys.argv.index('--cache')+1])/f'D{n}.npz',
                     **{'_'.join(map(str,a)):v for a,v in D[n].items()})
