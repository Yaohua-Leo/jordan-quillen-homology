"""Direct projections for the negative pure-spine images on sets of marks.
Fixed output 14. Use ordinary branching for a characteristic-zero upper bound
and an actual rank computation on Young's seminormal matrices for the lower.
"""
import os,sys
from math import prod
from collections import Counter
from time import monotonic
import numpy as np
import ten_flags
from characters import parts,lr,shape,corners,specht,contains
from flint import nmod_mat
from threadpoolctl import threadpool_limits
p=101
ten_flags.P=p
threadpool_limits(limits=int(os.environ.get('JORDAN_BLAS','3')))
if not __debug__:raise SystemExit('Run without -O.')
def upper(lam,mu,m):
    if not m:return 0
    data=[(alpha,beta,sum(lr(mu,u,beta) for u in corners(alpha)),
                       sum(lr(v,alpha,beta) for v in corners(lam)))
           for alpha in parts(m) for beta in parts(13-m)]
    return sum(specht(a)*specht(b)*min(u,v) for a,b,u,v in data)

def fallback(panel):
    # A slower compact implementation for systems without the C++ panel.
    n=panel.shape[0]
    T=panel.astype(np.int32)
    cols=np.nonzero(np.any(T!=0,axis=0))[0]
    if not len(cols):return np.empty((0,n),np.float32),[]
    L=nmod_mat(np.hstack([T[:,cols],np.eye(n,dtype=np.int32)]).tolist(),p).rref()[0]
    idx=[]
    k=0
    for i in range(n):
        while k<len(cols) and not L[i,k]:k+=1
        if k==len(cols):break
        idx.append(cols[k])
        k+=1
    I=np.array([[int(L[i,len(cols)+j]) for j in range(n)] for i in range(len(idx))],np.float32)
    return I,idx
def reduce_panel(A):
    if os.environ.get('JQ_ACCEL'):
        from modrank import pivot_panel,reduce,subtract
        R,J,_,_=pivot_panel(A)
        return R,J
    return fallback(A)

def rank_profile(mat,step,maxm):
    cur=0
    ranks=[0]
    for m in range(1,maxm+1):
        for i in range((m-1)*step,m*step,352):
            j=min(m*step,i+352)
            R,J=reduce_panel(mat[i:j])
            if not len(J):continue
            # At most 352 products of values bounded by 100.
            B=(R@mat[i:j])%p
            assert np.array_equal(B[:,J],np.eye(len(J)))
            for k in range(j,len(mat),1024):
                rows=mat[k:k+1024]
                D=np.ascontiguousarray(rows[:,J])
                if not np.any(D):continue
                if os.environ.get('JQ_ACCEL'):
                    from modrank import reduce,subtract
                    subtract(D,B,rows)
                    reduce(rows)
                else:
                    rows-=D@B
                    rows[:]=rows.astype(np.int32)%p
            cur+=len(J)
        ranks.append(cur)
        print(m,cur,flush=True)
    return ranks

def compute(lam,mu):
    A=ten_flags.Specht(lam)
    tabs=ten_flags.tableaux(lam)
    bound=[upper(lam,mu,i) for i in range(14)]
    print('Upper',lam,mu,bound)
    k=bound.index(len(tabs))
    # The first twelve labels have shape mu, the last two are alternating.
    add=tuple((i,u-1) for i,u in enumerate(lam) if u>(mu+(0,0))[i])
    idx={t:i for i,t in enumerate(tabs)}
    ids=[idx[t+add] for t in ten_flags.tableaux(mu)]
    n=len(ids)
    assert n==specht(mu)
    M=np.empty((k*n,A.f),np.float32)
    W=np.zeros((A.f,n),np.float32)
    W[ids,np.arange(n)]=1
    def apply(i,X):
        a,b,c=A.gens[i]
        return (a.astype(np.float32)*X+c.astype(np.float32)*X[b]).astype(np.int32).__mod__(p).astype(np.float32)
    W=(W-apply(12,W))%p
    assert not np.any((W+apply(12,W))%p)
    for j in range(k):
        if j:W=apply(12-j,W)
        M[j*n:(j+1)*n]=W.T
    del W
    rank=rank_profile(M,n,k)
    print('Actual lower',lam,mu,rank,flush=True)
    return rank,bound
if __name__=='__main__':
    for lab,mu in [(6611,651),(644,543)]:
        t=monotonic()
        r,u=compute(shape(lab),shape(mu))
        if mu==651:
            assert r==[0,1155,2310,3423,4356,5115,5742,6237,6601,6839,6965,7007]
        print('Elapsed',monotonic()-t,flush=True)
        assert r==u[:len(r)]
