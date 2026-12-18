"""Independently reconstruct the [644] missing-word maps by intertwiners.
Tests d5, d4 and d3. No sampled minor or matrix data from the paper are used.
"""
from itertools import product,permutations
from functools import cache
from collections import Counter
from math import factorial
import sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from missing import p,productmod,reduced,matrix,all_missing,insertions
from centroid_characters import chi,zeta
from characters import shape,parts,contains,horizontal
from exceptional import byprefix
from pieri import row,diagram,swap_data,pieri,perm

if not __debug__:raise SystemExit('Use Python without -O.')
lam=(6,4,4)

def residue(x):
    return (int(x.numerator)*pow(int(x.denominator),-1,p))%p

@cache
def induced(lam,mu,q):
    """Signed inner product on singleton permutations and the wreath product."""
    n=sum(lam)
    v=F(0)
    for b in parts(q):
        for a in parts(n-2*q):
            val=chi(mu,tuple(sorted(a+b,reverse=True)))
            if not val:continue
            s=0
            for bits in product((0,1),repeat=len(b)):
                r=tuple(x for k,j in zip(b,bits) for x in ((2*k,) if j else (k,k)))
                s+=chi(lam,tuple(sorted(a+r,reverse=True)))
            v+=F(s*val*(-1)**(q-len(b)),zeta(a)*zeta(b)*2**len(b))
    assert v.denominator==1
    return int(v)

@cache
def tail(S,a):
    return byprefix(S,sum(a)).get(a,[])

@cache
def adjacent(S,a,i):
    v=tail(S,a)
    index={t:j for j,t in enumerate(v)}
    h=row(a)
    n=len(h)
    X=np.zeros((len(v),len(v)),np.int32)
    for j,t in enumerate(v):
        for b,c in swap_data(h+t,n+i):
            X[index[b[n:]],j]=residue(c)
    return X

@cache
def fixed(a):
    """Pair-flip invariants use equal coordinates on each legal swap orbit."""
    seq=tail(lam,a)
    q=(sum(lam)-sum(a))//2
    m=sum(a)
    ids={}
    orbit={}
    for j,t in enumerate(seq):
        x=row(a)+t
        if any(swap_data(x,k)[0][1]==-1 for k in range(m,sum(lam),2)):continue
        k=tuple(z for i in range(0,len(t),2) for z in sorted(t[i:i+2]))
        ids.setdefault(k,len(ids))
        orbit[j]=ids[k]
    y=np.zeros((len(seq),len(ids)),np.int32)
    for j,z in orbit.items():y[j,z]=1
    jj=[seq.index(t) for t in ids]
    assert np.array_equal(y[jj],np.eye(len(ids)))
    from scipy.sparse import csr_matrix
    P=[csr_matrix(adjacent(lam,a,i)) for i in range(2*q-1)]
    for j in range(q):assert not np.any((P[2*j]@y-y)%p)
    acts=[]
    for j in range(q-1):
        X=y
        for i in (2*j+1,2*j,2*j+2,2*j+1):
            X=(P[i]@X)%p
        T=X[jj]
        assert np.array_equal(X,productmod(y,T))
        acts.append(T)
    return y,tuple(ids),acts

def average(Z,a,mu,full=True):
    """Sum signed conjugations on Hom. Each product is reduced separately."""
    left=fixed(a)[2]
    q=len(left)+1
    def apply(V,j):
        b,d,w=V.shape
        R=adjacent(mu,a,j)
        T=productmod(V.reshape(b*d,w),R).reshape(b,d,w)
        T=productmod(left[j],T.transpose(1,0,2).reshape(d,b*w))
        return (-T.reshape(d,b,w).transpose(1,0,2))%p
    if full:
        for stop in range(q-1):
            z=Z.copy()
            for j in reversed(range(stop+1)):
                z=apply(z,j)
                Z=(Z+z)%p
    else:
        # All but the first pair already alternate.
        z=Z.copy()
        for j in range(q-1):
            z=apply(z,j)
            Z=(Z+z)%p
    return Z

@cache
def equiv(mu,q):
    m=sum(lam)-2*q
    cap=induced(lam,mu,q)
    if cap==0:return 0,{}
    rng=np.random.default_rng(1050+q+sum(x*x for x in mu))
    ans={}
    start=0
    for a in byprefix(lam,m):
        if not tail(mu,a):continue
        y,slots,_=fixed(a)
        if not slots:continue
        d,r=len(slots),len(tail(mu,a))
        nr=cap+8
        Z=rng.integers(p,size=(nr,d,r),dtype=np.int32)
        Z=average(Z,a,mu)
        ids,_=reduced(Z.reshape(nr,-1).T)
        if len(ids):
            X=productmod(y,Z[ids].transpose(1,0,2).reshape(d,-1))
            ans[a]=(start,X.reshape(len(y),len(ids),r).transpose(1,0,2))
            start+=len(ids)
    assert start==cap,(mu,q,start,cap)
    return start,ans

@cache
def opening(a,mu,nu,delta):
    # First pair is moved to the end, then it opens into two singletons.
    m=sum(a)
    q=sum(mu)-m
    D={t:j for j,t in enumerate(tail(nu,a))}
    E=np.zeros((len(D),len(tail(mu,a))),np.int32)
    for j,t in enumerate(tail(mu,a)):
        v=perm({row(a)+t:1},(q-1,)+tuple(range(q-1)),m)
        for w,z in v.items():
            if diagram(w[:-1])!=delta:continue
            b=pieri(w[:-1],nu)
            T=perm(b,tuple(range(2,q+1))+(0,1),m)
            for u,x in T.items():E[D[u[m:]],j]+=residue(z*x)
    return E%p

@cache
def enlarged(a,nu,q):
    """Put the two exposed labels before the other pairs in both tableaux."""
    n=len(fixed(a)[1])
    y=tail(nu,a)
    d,space=equiv(nu,q-1)
    W=np.zeros((d,n,len(y)),np.int32)
    for i,t in enumerate(fixed(a)[1]):
        b=diagram(row(a)+t[:2])
        if b not in space:continue
        offset,z=space[b]
        cut=tail(lam,b).index(t[2:])
        for k,v in enumerate(tail(nu,b)):
            j=y.index(t[:2]+v)
            W[offset:offset+len(z),i,j]=z[:,cut,k]
    return W

def face(q,lower,upper):
    # lower stores the source after q pairs have been compressed. Both
    # the domain and the target are the complete missing-word spaces.
    opens=insertions(lower,upper)
    cols={}
    w=0
    for nu,y in upper.items():
        width=equiv(nu,q-1)[0]
        if width:
            cols[nu]=(w,width)
            w+=width*y.shape[1]
    print("q",q,"target dimension",w,flush=True)
    source=sum(induced(lam,mu,q)*y.shape[1] for mu,y in lower.items())
    rref=np.empty((0,w),np.int32)
    m=sum(lam)-2*q
    for mu,x in lower.items():
        if not induced(lam,mu,q):continue
        for a in byprefix(lam,m):
            s=len(tail(mu,a))
            if not s:continue
            d=len(fixed(a)[1])
            if not d:continue
            # Expand the elementary face on every coordinate of the target.
            blocks=[np.zeros((w,d,s),np.int32) for _ in range(x.shape[1])]
            for nu,(off,t) in cols.items():
                v=enlarged(a,nu,q)
                if v.size==0 or not np.any(v):continue
                stack={}
                for j,e in enumerate(opens[nu]):
                    for (xi,k,delta),c in e.items():
                        if xi!=mu:continue
                        if delta not in stack:
                            op=opening(a,mu,nu,delta)
                            z=productmod(v.reshape(t*d,-1),op).reshape(t,d,s)
                            stack[delta]=z
                        f=blocks[k][off+j*t:off+(j+1)*t]
                        f[:]=(f+c*stack[delta])%p
            for Z in blocks:
                if not Z.any():continue
                v=average(Z,a,mu,False)
                raw=v.reshape(w,-1).T
                raw=raw[raw.any(axis=1)]
                if not len(raw):continue
                _,rref=reduced(np.vstack([rref,raw]))
    print("q",q,"source",source,"target",w,"rank",len(rref),flush=True)
    return source,w,len(rref)

def main():
    D={}
    for n in (9,10,11):
        if '--read' in sys.argv:
            path=Path(sys.argv[sys.argv.index('--read')+1])/f'D{n}.npz'
            with np.load(path) as a:
                D[n]={tuple(map(int,k.split('_'))):a[k] for k in a.files}
        else:D[n]=all_missing(n)
    u,v,r=face(5,D[9],D[10])
    v1,t,s=face(4,D[10],D[11])
    assert v==v1==234 and r==162 and s==72 and t==76
    print("H4(D)[644] is zero by the two rational rank lower bounds.")
if __name__=='__main__':main()
