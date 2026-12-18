"""Reconstruct three integral quartic functionals from their reductions.
The only final acceptance test is native661.py --verify on integer vectors.
"""
import os
from math import isqrt
import ctypes as ct
from threadpoolctl import threadpool_limits
from native661 import *
dll=ct.CDLL(str(Path(os.environ['JQ_PANEL64']).resolve()))
ptr=ct.c_void_p
pp=ct.c_int64
ii=ct.c_int
dll.panel_d.argtypes=[ii,ii,ptr,ptr,ptr,pp]
dll.reduce_d.argtypes=[ii,ii,ptr,pp]
threadpool_limits(limits=int(os.environ.get('JORDAN_BLAS','5')))
def red(A,p):
    assert A.flags.c_contiguous and A.dtype==np.float64
    dll.reduce_d(*A.shape,A.ctypes.data,p)
def null(A,p):
    # A.ncols pivot choices are recorded. During forward elimination
    # transform the other panels and separately store the pivot columns.
    assert A.flags.c_contiguous
    b=256
    assert (b+1)*p*p<2**53
    piv=[]
    r=0
    for a in range(0,len(A),b):
        panel=A[a:a+b]
        z=len(panel)
        X=np.ascontiguousarray(panel.T,dtype=np.int32)
        R=np.zeros((z,z),np.float64)
        J=np.zeros(z,np.int32)
        k=dll.panel_d(z,A.shape[1],X.ctypes.data,J.ctypes.data,R.ctypes.data,p)
        if not k:continue
        J=J[:k]
        B=R[:k]@panel
        red(B,p)
        assert np.array_equal(B[:,J],np.eye(k))
        for j in range(a+z,len(A),1024):
            block=A[j:j+1024]
            block-=block[:,J]@B
            red(block,p)
        A[r:r+k]=B
        piv.extend(J)
        r+=k
        if r>=A.shape[1]:break
    free=np.setdiff1d(np.arange(A.shape[1]),piv)
    ans=np.zeros((A.shape[1],len(free)),np.int64)
    ans[free,np.arange(len(free))]=1
    for i in range(r-1,-1,-1):
        ans[piv[i]]=(-A[i].astype(np.int64)@ans)%p
    return ans

def recover(m,p):
    x,y=p,m
    a,b=0,1
    lim=isqrt((p-1)//2)
    while y>lim:
        k=x//y
        x,y,a,b=y,x-k*y,b,a-k*b
    if not b or abs(b)>lim or gcd(y,b)!=1:raise ValueError((m,y,b))
    return (y if b>0 else -y,abs(b))

def solve_mod(p,C,E,G):
    W=project(C,E,p)
    W=W.astype(np.int64)
    A=(G@W).tocsr()
    A.data%=p;A.eliminate_zeros()
    timing(p,"Projected",A.shape,A.nnz)
    h=A.shape[1]+40
    rng=np.random.default_rng(75513)
    B=sp.csr_matrix((rng.integers(1,p,size=A.shape[0],dtype=np.int64),
                     (rng.integers(h,size=A.shape[0]),np.arange(A.shape[0]))),shape=(h,A.shape[0]))
    small=(B@A).tocsr()
    small.data%=p
    vals=small.astype(np.float64).toarray()
    del small
    timing(p,"Dense",vals.shape)
    K=null(vals,p)
    timing(p,"Kernel",K.shape)
    assert K.shape[1]==3
    R=(W@K)%p
    assert not np.any(G@R%p) and not np.any(E@R%p)
    return R

def alpha(R,p):
    lines=Counter()
    at={}
    for i,t in enumerate(R):
        tt=tuple(map(int,t))
        z=next((k for k in tt if k),None)
        if z is None:continue
        y=tuple(v*pow(z,-1,p)%p for v in tt)
        lines[y]+=1
        at.setdefault(y,i)
    rows=[]
    for v,c in lines.most_common():
        if nmod_mat([list(x) for x in rows+[v]],p).rank()>len(rows):rows.append(v)
        if len(rows)==3:break
    return [at[x] for x in rows]

def normalize(R,p,piv):
    C=np.asarray(nmod_mat(R[piv].tolist(),p).inv().tolist(),np.int64)
    return (R@C)%p

def reconstruct(R,mod):
    W=np.zeros(R.shape,dtype=np.int64)
    for j,y in enumerate(R.T):
        v=set(map(int,y))
        r={k:recover(k,mod) for k in v}
        d=lcm(*(b for _,b in r.values()))
        vals={k:n*(d//m) for k,(n,m) in r.items()}
        W[:,j]=[vals[int(t)] for t in y]
        timing("Column",j,"support",np.count_nonzero(y),"maximum",abs(W[:,j]).max())
    return W

def main():
    from sympy import isprime
    C=system()
    E,G=lowerings(C),quintics(C)
    pivot=None;mod=1
    for p in (1000003,1000033,1000037):
        assert isprime(p)
        R=solve_mod(p,C,E,G)
        if not pivot:pivot=alpha(R,p)
        S=normalize(R,p,pivot)
        if mod==1:V=S
        else:
            V=V+((S-V%p)*pow(mod,-1,p)%p)*mod
        mod*=p
        timing('anchor indices',pivot)
        try:W=reconstruct(V,mod)
        except (ValueError,OverflowError) as e:
            print(e,flush=True)
            continue
        if (W.max()<2**40 and W.min()>-2**40 and not (G@W).any() and not (E@W).any()):
            save(Path(__file__).with_name('native661-witness.txt'),C,W)
            timing("Integral quintic witness saved.")
            return
    raise ArithmeticError("Additional primes or better normalization needed.")
if __name__=='__main__':main()
