"""Blocked modular Gaussian elimination. The modulus is 101.
All BLAS inputs are exact nonnegative integers at most 100. At most 1024
products and one previous entry are accumulated, so no result reaches
2**24 in absolute value. Thus each FP32 multiply/add is exact, including
partial sums of either sign. Modular reduction uses integer arithmetic.
Set JQ_ACCEL to the compiled panel library path to use this implementation.
"""
import ctypes as C
import os,sys
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from threadpoolctl import threadpool_limits,threadpool_info
from flint import nmod_mat
if not __debug__: raise SystemExit("Run without -O")
dll=None
INT=C.c_int
PTR=C.c_void_p
if os.environ.get('JQ_ACCEL'):
    dll=C.CDLL(str(Path(os.environ['JQ_ACCEL']).resolve()))
    red=dll.reduce_mod
    red.argtypes=[INT,INT,INT,PTR]
    red.restype=None
    panel=dll.panel
    panel.argtypes=[INT,INT,PTR,PTR,PTR,PTR]
    panel.restype=INT
blas=None
for info in threadpool_info():
    if info.get('internal_api')!='openblas':continue
    lib=C.CDLL(info['filepath'])
    for name,dim in [('scipy_cblas_sgemm64_',C.c_longlong),('scipy_cblas_sgemm',INT),
                     ('cblas_sgemm64_',C.c_longlong),('cblas_sgemm',INT)]:
        blas=getattr(lib,name,None)
        if blas is not None:
            blas.argtypes=[INT,INT,INT,dim,dim,dim,C.c_float,PTR,dim,PTR,dim,C.c_float,PTR,dim]
            blas.restype=None
            break
    if blas is not None:break

def reduce(x):
    assert x.dtype==np.float32 and x.strides[1]==4
    if dll is None:
        x[:]=x.astype(np.int32)%101
        return
    red(*x.shape,x.strides[0]//4,x.ctypes.data)

def subtract(X,Y,A):
    if blas is None:
        for k in range(0,len(A),1024):A[k:k+1024]-=X[k:k+1024]@Y
    else:
        assert X.flags.c_contiguous and Y.flags.c_contiguous
        blas(101,111,111,*A.shape,X.shape[1],-1,X.ctypes.data,X.shape[1],Y.ctypes.data,
             Y.shape[1],1,A.ctypes.data,A.strides[0]//4)


def python_panel(B,js,R,rec):
    # Same pivot order as panel.cpp. Used as the portable fallback.
    b,n=B.shape
    X=np.ascontiguousarray(B,dtype=np.float32)
    T=np.ascontiguousarray(X.T)
    r=0
    for i in range(b):
        t=np.zeros(b,np.float32)
        t[i]=1
        if r:t-=(X[i,js[:r]]@R[:r])
        t%=101
        at=-1
        for left in range(0,n,2048):
            w=((T[left:left+2048]@t).astype(np.int32)%101)
            indexes=np.flatnonzero(w)
            if len(indexes):
                at=left+int(indexes[0])
                pivot=int(w[indexes[0]])
                break
        if at<0:continue
        rec[r]=(i,pivot)
        s=(pow(pivot,-1,101)*t)%101
        if r:
            coeff=(R[:r]@T[at])%101
            R[:r]=(R[:r]-coeff[:,None]*s)%101
        R[r]=s
        js[r]=at
        r+=1
        if r==n:break
    return r

def pivot_panel(B,record=None,offset=0):
    b,n=B.shape
    assert 0<b<=1024
    js=np.zeros(b,dtype=np.int32)
    R=np.zeros((b,b),dtype=np.float32)
    rec=np.empty((b,2),dtype=np.int32)
    if dll is None:
        k=python_panel(B,js,R,rec)
    else:
        Bt=np.ascontiguousarray(B.T,dtype=np.int32)
        k=panel(b,n,Bt.ctypes.data,js.ctypes.data,R.ctypes.data,rec.ctypes.data)
    assert 0<=k<=min(b,n)
    js=js[:k]
    if record is not None:
        record.extend([(offset+int(i),int(z)) for i,z in rec[:k]])
    cols=np.ones(n,dtype=bool)
    cols[js]=False
    dst=js[js<n-k]
    src=np.flatnonzero(cols[n-k:]).astype(np.int32)+n-k
    assert len(src)==len(dst) and len(set(js))==len(js)
    return R[:k],js,dst,src

def rank_profile(A,block=384,record=None):
    """CPU implementation. The matrix is overwritten, in blocks."""
    assert 0<block<=1024
    if not min(A.shape):return np.array([],dtype=np.int32)
    assert A.dtype==np.int8 and A.flags.c_contiguous
    assert 0<=A.min() and A.max()<=100
    m,n=A.shape
    cols=np.arange(n,dtype=np.int32)
    piv=[]
    for i in range(0,m,block):
        top=A[i:i+block,:n]
        R,J,dst,src=pivot_panel(top,record,i)
        k=len(J)
        if not k:continue
        piv.extend(cols[J])
        if k==n or i+len(top)==m:break
        B=R@top.astype(np.float32)
        reduce(B)
        assert np.array_equal(B[:,J],np.eye(k))
        B[:,dst]=B[:,src]
        B=np.ascontiguousarray(B[:,:n-k])
        cols[dst]=cols[src]
        cols=cols[:n-k]
        for j in range(i+len(top),m,768):
            H=A[j:j+768,:n]
            L=np.ascontiguousarray(H[:,J],dtype=np.float32)
            H[:,dst]=H[:,src]
            W=np.ascontiguousarray(H[:,:n-k],dtype=np.float32)
            subtract(L,B,W)
            reduce(W)
            H[:,:n-k]=W
        n-=k
    return np.array(piv,dtype=np.int32)

class Host:
    """CPU operations only. Products have integral summands and exact sums."""
    def profile(self,A,block=384,record=None):
        return rank_profile(A,block,record)

    def product(self,A,B):
        m,k=A.shape
        assert k==B.shape[0] and k<=100000
        # Float64 is exact for sums <= 10**9.
        out=np.empty((m,B.shape[1]),dtype=np.int8)
        for j in range(0,B.shape[1],1024):
            b=B[:,j:j+1024].astype(np.float64)
            for i in range(0,m,1024):
                y=A[i:i+1024].astype(np.float64)@b
                out[i:i+1024,j:j+1024]=y.astype(np.int64)%101
        return out

    def sparse_product(self,A,B):
        assert A.shape[1]<=100000
        out=np.empty((A.shape[0],B.shape[1]),dtype=np.int8)
        for j in range(0,B.shape[1],1024):
            out[:,j:j+1024]=(A@B[:,j:j+1024].astype(np.int32))%101
        return out

    def transfer(self,f,indices,gens,compress):
        out=np.empty((compress[-1].shape[0],len(indices)),np.int8)
        for j in range(0,len(indices),192):
            a=indices[j:j+192]
            X=np.zeros((f,len(a)),dtype=np.int32)
            X[a,np.arange(len(a))]=1
            for d,swap,c in gens:
                X=(d*X+c*X[swap])%101
            for A in compress:
                X=(A@X)%101
            out[:,j:j+192]=X
        return out

def get_device():
    if os.environ.get('JQ_CUDA'):
        from cuda_rank import get_device as gpu
        return gpu()
    return Host()

def actual_minor(M,backend,block=384):
    """Indices and determinant of a nonzero minor in the input matrix.
    Pivot rows and columns are listed in elimination order. Skipped rows
    are dependent. The Schur complement pivots multiply to the determinant.
    M may be overwritten by the CPU routine.
    """
    rec=[]
    J=backend.profile(M,block=block,record=rec)
    assert len(rec)==len(J)
    det=1
    for _,v in rec:
        assert 0<v<101
        det=det*v%101
    I=np.array([i for i,_ in rec],dtype=np.int32)
    assert np.all(I[1:]>I[:-1]) and len(set(J))==len(J)
    return I,J,det

def test():
    backend=get_device()
    gen=np.random.default_rng(2414)
    for m,n,k in [(1,5,1),(80,62,0),(13,60,12),(39,19,19),(33,33,33),
                  (124,156,97),(322,270,265),(268,320,248),(451,532,380)]:
        Z=gen.integers(101,size=(m,k),dtype=np.int32)@gen.integers(101,size=(k,n),dtype=np.int32)
        if m>100:Z[:,0:7]=0;Z[2]=Z[1];Z[17]=0
        A=(Z%101).astype(np.int8)
        I,J,d=actual_minor(A.copy(),backend,block=64)
        assert nmod_mat(A.tolist(),101).rank()==len(I)
        if len(I):assert int(nmod_mat(A[np.ix_(I,J)].tolist(),101).det())==d
        else:assert d==1
        print(m,n,len(I),d)
    print('Independent FLINT ranks and minor determinants agree.')
if __name__=='__main__':test()
