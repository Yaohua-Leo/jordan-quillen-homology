"""Uncompressed certificates. The old forms are tested over the integers.
The two cycles and their pairings are tested over the prime field. This
file does not use the centroid reduction or any modular linear solver.
"""
from pathlib import Path
import gzip,json
from math import factorial
import numpy as np
from combinatorics import tableaux,shape,moves
from raw_trees import IntegerSpecht,centers,autos,patterns,label,central
from specht import Specht
from deletions import test
from cycles import qsplit,sextic

p=101
data=Path(__file__).resolve().parent/'data'

def pairings(v):
    a,b,c,d=v
    return [((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))]

def resolutions(arms,i,n):
    for x,y in pairings([a for j,a in enumerate(arms) if j!=i]):
        yield central((arms[i],x,y),n,n==12)

def swapblocks(k,r,n):
    return tuple(range(k))+tuple(range(k+r,k+2*r))+tuple(range(k,k+r))+tuple(range(k+2*r,n))

def old_test(mu,array):
    A=IntegerSpecht(mu)
    trees=list(centers(12))
    assert len(trees)==37 and array.shape==(37,A.f)
    assert array.dtype==object and all(isinstance(a,int) for a in array.flat)
    # Only to clear denominators. IntegerSpecht.step verifies each division.
    F=dict(zip(trees,(array*factorial(14)**5).reshape(37,A.f,1)))
    n=0
    for ts,x in F.items():
        for off,r,c in autos(ts,True):
            assert np.array_equal(A.act(x,swapblocks(off,r,12)),c*x),(ts,off,r)
            n+=1
    assert n==204
    m=0
    for ts in patterns(12,5):
        arms=label(ts)
        for i in range(5):
            y=sum(c*A.act(F[t],g) for t,g,c in resolutions(arms,i,12))
            assert not np.any(y),(ts,i)
            m+=1
    assert m==345
    print(mu,'over Z: trivalent types',len(F),'automorphisms',n,'pointed sums',m,flush=True)

def transpose(V,g,Y):
    """Apply the transpose, without assuming an orthogonal basis."""
    for i in reversed(moves(g)):
        d,h,c=V.gens[i]
        Y=(d*Y+c[h]*Y[h])%p
    return Y

def raw_boundary(V,X):
    marked=list(patterns(14,5))
    assert X.shape==(321,5,V.f) and len(marked)==321
    assert not np.any(X.sum(axis=1)%p)
    assert np.all((0<=X)&(X<p))
    W={t:np.zeros((V.f,1),np.int32) for t in centers(14)}
    for ts,M in zip(marked,X):
        arms=label(ts)
        for i,x in enumerate(M):
            if not np.any(x):continue
            for t,g,c in resolutions(arms,i,14):
                assert c==1
                W[t]+=transpose(V,g,x[:,None])
    assert len(W)==135
    return {t:x%p for t,x in W.items()}

def cycle_test(V,X):
    W=raw_boundary(V,X)
    n=0
    for ts,Z in W.items():
        # Unnormalized Reynolds operator on the dual. Each binary node
        # has order-two symmetry when the two subtrees agree. At the
        # centre there cannot be three equal branches since 3 does not divide 14.
        assert len(ts)==2 or not ts[0]==ts[1]==ts[2]
        for off,r,c in autos(ts,False):
            Z=(Z+transpose(V,swapblocks(off,r,14),Z))%p
            n+=1
        assert not np.any(Z),(ts,'boundary')
    assert n==809
    print(V.lam,'over F_101: tested',len(W),'unmarked types,',n,'averaging steps,',
          np.count_nonzero(X),'nonzero entries',flush=True)

def pairing(V,mu,array,X):
    tails=tuple((i,r-1) for i,r in enumerate(V.lam) if r>(mu+(0,0))[i])
    assert len(tails)==2 and tails[0][1]==tails[1][1]
    ids={t:i for i,t in enumerate(tableaux(V.lam))}
    I=[ids[t+tails] for t in tableaux(mu)]
    F={}
    for t,y in zip(centers(12),array):
        z=np.zeros((V.f,1),np.int32)
        z[I,0]=np.asarray(y%p,dtype=np.int32)
        assert not np.any((V.step(12,z)+z)%p)
        F[t]=z
    ans=0
    for ts,M in zip(patterns(14,5),X):
        arms=label(ts)
        for i,a in enumerate(arms):
            if not isinstance(a,int):continue
            for j in range(i+1,5):
                b=arms[j]
                if not isinstance(b,int):continue
                t,g,c=central(tuple(u for k,u in enumerate(arms) if k not in (i,j)),12,True)
                z=V.apply(g+(a,b),F[t])
                ans+=c*int(np.sum((M[i]-M[j])*z[:,0],dtype=np.int64))
    return ans%p

def main():
    test(qsplit((0,1,2),(3,4,5)),4)
    test(sextic(),5)
    with gzip.open(data/'forms.json.gz','rt',encoding='ascii') as stream:
        old=json.load(stream)
    for lam,mu in [(6611,66),(644,633)]:
        V=Specht(shape(lam))
        A=np.array(old[str(mu)],dtype=object)
        old_test(shape(mu),A)
        with np.load(data/f'cycle-{lam}.npz',allow_pickle=False) as file:
            assert file['x'].dtype==np.uint8
            X=file['x'].astype(np.int32)
        cycle_test(V,X)
        b=pairing(V,shape(mu),A,X)
        assert b=={6611:80,644:12}[lam]
        print(lam,'pairing',b,'modulo',p,flush=True)

if __name__=='__main__':main()
