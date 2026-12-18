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
dll=C.CDLL(str(Path(os.environ['JQ_ACCEL']).resolve()))
INT=C.c_int
PTR=C.c_void_p
red=dll.reduce_mod
red.argtypes=[INT,INT,INT,PTR]
red.restype=None
extract=dll.extract
extract.argtypes=[INT,INT,INT,INT,PTR,PTR,PTR,PTR,PTR,INT]
extract.restype=None
panel=dll.panel
panel.argtypes=[INT,INT,PTR,PTR,PTR]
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
    red(*x.shape,x.strides[0]//4,x.ctypes.data)

def subtract(X,Y,A):
    if blas is None:
        for k in range(0,len(A),1024):A[k:k+1024]-=X[k:k+1024]@Y
    else:
        assert X.flags.c_contiguous and Y.flags.c_contiguous
        blas(101,111,111,*A.shape,X.shape[1],-1,X.ctypes.data,X.shape[1],Y.ctypes.data,
             Y.shape[1],1,A.ctypes.data,A.strides[0]//4)

def pivot_panel(B):
    b,n=B.shape
    Bt=np.ascontiguousarray(B.T,dtype=np.int32)
    js=np.zeros(b,dtype=np.int32)
    R=np.empty((b,b),dtype=np.float32)
    k=panel(b,n,Bt.ctypes.data,js.ctypes.data,R.ctypes.data)
    assert 0<=k<=min(b,n)
    js=js[:k]
    cols=np.ones(n,dtype=bool)
    cols[js]=False
    dst=js[js<n-k]
    src=np.flatnonzero(cols[n-k:]).astype(np.int32)+n-k
    assert len(dst)==len(src)
    return R[:k],js,dst,src

def rank_profile(A,block=384):
    assert 0<block<=1024
    if not min(A.shape):return np.array([],dtype=np.int32)
    if sp.issparse(A):
        # Convert one row block at a time to limit memory.
        X=A.tocsr()
        A=np.empty(X.shape,dtype=np.float32)
        for i in range(0,len(A),1024):
            A[i:i+1024]=X[i:i+1024].toarray()
    else:
        A=np.array(A,dtype=np.float32,copy=True,order='C')
    if max(abs(float(A.max())),abs(float(A.min())))>100 or A.min()<0:
        raise ValueError('Input entries outside F_101 representatives')
    cols=np.arange(A.shape[1],dtype=np.int32)
    piv=[]
    while min(A.shape):
        b=min(len(A),block)
        R,js,dst,src=pivot_panel(A[:b])
        k=len(js)
        if k==0:
            A=A[b:]
            continue
        piv.extend(cols[js])
        n=A.shape[1]
        if k==n or b==len(A):break
        B=R@A[:b]
        reduce(B)
        assert np.array_equal(B[:,js],np.eye(k,dtype=np.float32))
        B[:,dst]=B[:,src]
        B=np.ascontiguousarray(B[:,:n-k])
        cols[dst]=cols[src]
        cols=cols[:n-k]
        A=A[b:]
        L=np.empty((len(A),k),dtype=np.float32)
        extract(len(A),n,A.strides[0]//4,k,A.ctypes.data,js.ctypes.data,L.ctypes.data,
                dst.ctypes.data,src.ctypes.data,len(dst))
        A=A[:,:n-k]
        subtract(L,B,A)
        reduce(A)
    return np.array(piv,dtype=np.int32)

def test():
    g=np.random.default_rng(185)
    for a,b,c in [(172,186,163),(102,71,41),(33,85,0),(173,133,162),(786,812,436),(31,37,35)]:
        M=(g.integers(101,size=(a,c))@g.integers(101,size=(c,b)))%101
        if c:M[2]=M[3]
        M[:,:4]=0
        true=nmod_mat(M.tolist(),101).rank()
        idx=rank_profile(M,block=32 if a<200 else 384)
        assert len(idx)==true
        if true:assert nmod_mat(M[:,idx].tolist(),101).rank()==true
        print(a,b,c,true)
    print('All modular panel tests agree with FLINT.')
if __name__=='__main__':test()
