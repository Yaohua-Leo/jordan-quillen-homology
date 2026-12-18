"""Find modular lifts of the two old [543] cochains to trivalent charts.
These are construction aids only. Modular solvability alone cannot certify
rational solvability. Use the exact verifier on the final reconstruction.
"""
import sys,os
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from spine_projection import Probe
from spine_projection import ce,info,shape,p,D
from rebuild_native661 import red,ptr,ii,pp,dll
from flint import nmod_mat
from functools import cache
assert p<2**21
def panel(A,b=256):
    assert A.flags.c_contiguous and A.dtype==np.float64
    assert (b+1)*p*p<2**53
    n=A.shape[1]
    piv=[]
    for a in range(0,len(A),b):
        S=A[a:a+b]
        z=len(S)
        X=np.ascontiguousarray(S.T,dtype=np.int32)
        R=np.zeros((z,z),np.float64)
        J=np.zeros(z,np.int32)
        t=dll.panel_d(z,n,X.ctypes.data,J.ctypes.data,R.ctypes.data,p)
        if not t:continue
        J=J[:t]
        B=R[:t]@S
        red(B,p)
        assert np.array_equal(B[:,J],np.eye(t))
        for j in range(a+z,len(A),768):
            block=A[j:j+768]
            block-=block[:,J]@B
            red(block,p)
        A[len(piv):len(piv)+t]=B
        piv.extend(J)
    return np.array(piv,dtype=np.int32)

def select(M):
    A=np.empty(M.shape[::-1],np.float64)
    X=M.T.tocsr()
    for i in range(0,len(A),256):
        A[i:i+256]=X[i:i+256].toarray()
    J=panel(A)
    assert len(J)==4155
    return J

def solve(M,G,J,rng=123521):
    # Columns of G are considered last and should not become pivots.
    m,n=M.shape
    l=G.shape[1]
    A=np.zeros((len(J),n+l),np.float64)
    A[:,:n]=M[J].toarray()
    A[:,n:]=G[J]
    P=panel(A)
    assert len(P)==len(J) and max(P)<n
    free=np.setdiff1d(np.arange(n),P)
    Z=np.zeros((n,l+6),np.int64)
    Z[free,l:]=np.random.default_rng(rng).integers(p,size=(len(free),6))
    H=A.astype(np.int64)
    for j in range(len(P)-1,-1,-1):
        w=-H[j,:n]@Z
        w[:l]+=H[j,n:]
        Z[P[j]]=w%p
    y=(M@Z)%p
    assert np.array_equal(y[:,:l],G) and not y[:,l:].any(),np.count_nonzero((y[:,:l]-G)%p)
    return Z

def raw(A,Z):
    out={}
    pos=0
    for s in A.shapes(0):
        F,k,_=A.pointing(s,False)
        V=(F[0]@Z[pos:pos+k])%p
        out[s]=V
        pos+=k
    assert pos==len(Z)
    return out

def names(data,sym):
    return {sym+''.join(map(str,s)):v for s,v in data.items()}

def compute(folder):
    A=ce.Space(shape(644))
    A.check_widths()
    info('first map at',p)
    M=ce.differential(A,1)
    info('assembled',M.shape,M.nnz)
    path=folder/'base_rows.npy'
    if path.exists():
        J=np.load(path)
    else:
        J=select(M)
        np.save(path,J)
    info("selected",len(J))
    pr=Probe(A,shape(543))
    assert pr.m==2
    G=pr.compute()
    info("cochains",G.shape,np.count_nonzero(G))
    Z=solve(M,G,J)
    info("solved",Z.shape)
    A0=raw(A,Z)
    B0=pr.S.coeff
    file=folder/f'sol{p}.npz'
    np.savez(file,**names(A0,'t'),**names(B0,'s'))
    info("wrote",file)
    return A,pr,A0,B0

if __name__=='__main__':
    home=Path(sys.argv[1])
    home.mkdir(parents=True,exist_ok=True)
    A,pr,A0,B0=compute(home)
    from dihedral_gauge import write
    write(home,A,A0,B0)
