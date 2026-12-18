"""Memory-limited implementation of the same dual centroid maps.
Both JQ_ACCEL=<compiled panel.cpp> and JQ_CUDA=<CUDA libraries directory> are optional.
All arithmetic is over F_101. Projection onto fewer test rows only decreases
their rank. The comparison with the middle term is always made using the
full rational multiplicity obtained from the character calculation.
"""
import os, sys, time, gc, ctypes, csv
from pathlib import Path
from collections import OrderedDict,defaultdict
import numpy as np
import scipy.sparse as sp
import centroid as ce
from combinatorics import widths,specht,parts,shape
from eliminate import pivot_panel,reduce,subtract,dll,PTR,INT,get_device
import hashlib
if not __debug__:raise SystemExit("Run without -O")
assert ce.p==101 and ce.D==np.int32
pre_rref=ce.rref
p=101
def rref(rows):
    if min(rows.shape)<145:return pre_rref(rows)
    # RREF using a small exact pivot panel. The panel rows are applied
    # both above and below the block to normalize all pivot columns.
    A=np.require(rows%p,dtype=np.float32,requirements=['C','O'])
    u=0
    idx=[]
    for i in range(0,len(A),256):
        b=min(len(A)-i,256)
        R,J,_,_=pivot_panel(A[i:i+b])
        if not len(J):continue
        B=R@A[i:i+b]
        reduce(B)
        assert np.array_equal(B[:,J],np.eye(len(J),dtype=np.float32))
        for h in (A[:u],A[i+b:]):
            if len(h):
                F=np.ascontiguousarray(h[:,J])
                subtract(F,B,h)
                reduce(h)
        idx.extend(J.tolist())
        A[u:u+len(J)]=B
        u+=len(J)
    assert np.array_equal(A[:u,idx],np.eye(u,dtype=np.float32))
    return A[:u].astype(np.int32),idx
ce.rref=rref

def nbytes(A):
    return A.data.nbytes+A.indices.nbytes+A.indptr.nbytes if sp.issparse(A) else A.nbytes

def storage(A):
    return A.astype(np.int8).toarray(order='C') if sp.issparse(A) else np.ascontiguousarray(A,dtype=np.int8)

def ascsr(A):
    if sp.issparse(A):return A
    m,n=A.shape
    if A.size<5000000:return sp.csr_matrix(A,dtype=np.int32)
    blocks=[sp.csr_matrix(A[i:i+512],dtype=np.int32) for i in range(0,m,512)]
    return sp.vstack(blocks,format='csr')

def restored(A):
    if A.size>6000000 and np.count_nonzero(A)>.12*A.size:
        return np.ascontiguousarray(A,np.int8)
    return ascsr(A)

class Budget(OrderedDict):
    def __init__(self,limit):
        super().__init__()
        self.used=0
        self.limit=limit
    def __getitem__(self,key):
        x=super().__getitem__(key)
        self.move_to_end(key)
        return x
    def __setitem__(self,key,val):
        sz=nbytes(val)
        if sz>self.limit:return
        while self and self.used+sz>self.limit:
            self.used-=nbytes(self.popitem(last=False)[1])
        self.used+=sz
        super().__setitem__(key,val)
    def clear(self):
        super().clear()
        self.used=0

def mul(A,B):
    m,k=A.shape
    n=B.shape[1]
    assert k==B.shape[0]
    if not m or not n or not k:return sp.csr_matrix((m,n),dtype=np.int32)
    dA=sp.issparse(A)
    dB=sp.issparse(B)
    if dA and dB:
        if not A.nnz or not B.nnz:return sp.csr_matrix((m,n),dtype=np.int32)
        work=int(A.nnz)*int(B.nnz)//k
        if work<=24000000 or (work<85000000 and work<m*n*4):
            return ce.mod(A@B)
    if min(m,n,k)<=12:
        return ce.mod(ascsr(A)@ascsr(B))
    gpu=get_device()
    if dA and A.nnz<64*m:
        C=gpu.sparse_product(A,storage(B))
    else:
        C=gpu.product(storage(A),storage(B))
    return restored(C)

def reduce_terms(terms):
    out=None
    for coeff,x in terms:
        if not coeff or sp.issparse(x) and not x.nnz:continue
        if out is None and sp.issparse(x):
            out=x*coeff
        elif sp.issparse(x) and sp.issparse(out):
            out=out+x*coeff
        elif out is None:
            out=(x.astype(np.int32)*coeff%101).astype(np.int8)
        else:
            if sp.issparse(out):
                out=storage(ce.mod(out))
            xx=storage(x)
            for j in range(0,len(out),256):
                out[j:j+256]=(out[j:j+256]+coeff*xx[j:j+256].astype(np.int32))%101
    if sp.issparse(out):return ce.mod(out)
    return out

class FastSpace(ce.Space):
    def __init__(self,lam):
        super().__init__(lam)
        self.moves=Budget(int(os.environ.get("JQ_CACHE_MB",1750))*1024**2)
    def wide_swap(self,s,i):
        key=(s,i,None)
        if key in self.moves:return self.moves[key]
        a,b=s[i:i+2]
        off=sum(s[:i])
        si=self.ids(s)
        ti=self.ids(ce.slot_perm(s,i))
        V0,mask=self.arm(off,b)
        V1,_=self.arm(off+b,a)
        I=np.flatnonzero(mask)
        X=[V0[I,:],V1[ti,:][:,I]]
        g=[self.V.gens[j+off] for j in ce.moves(ce.swap_perm(a,b))]
        Y=get_device().transfer(self.f,si,g,X)
        W=restored(Y)
        self.moves[key]=W
        return W
    def transfer(self,s,i,op=None):
        if op is None and (sum(s[i:i+2])>=9 and len(self.ids(s))*self.f>=4000000):
            return self.wide_swap(s,i)
        return super().transfer(s,i,op)
    def pointing(self,s,marked):
        if (s,marked) in self.marksets:return self.marksets[s,marked]
        n=len(self.ids(s))
        H=[i for i,r in enumerate(s) if i==0 or s[i-1]!=r]
        if not marked:
            if len(H)==len(s):
                F=ce.ident(n)
            elif n<520 or len(s)-len(H)!=1:
                F,_=ce.basisproj(self.sym(s))
            else:
                # In valence two or three at 14 flags there is a single
                # exchange of equal arms. Only the span is needed here.
                assert len(s)-len(H)==1
                start=next(i for i in H if s.count(s[i])>1)
                Q=storage(self.transfer(s,start)).copy()
                Q.ravel()[::n+1]+=1
                Q.ravel()[::n+1]%=101
                piv=get_device().profile(Q.copy())
                F=restored(Q[:,piv])
            res=([F],F.shape[1],None)
        else:
            ref=min(H,key=lambda j:(s.count(s[j]),j))
            data=[]
            spans=[]
            for i in H:
                arm=s[i]
                if i==ref and s.count(arm)==1:continue
                Q=self.sym(s,skip=i)
                if i==ref:Q=ce.mod(Q-self.sym(s))
                F,I=ce.basisproj(Q)
                if not len(I):continue
                mats=[sp.csr_matrix((n,len(I)),dtype=np.int32)]*len(s)
                mats[i]=F
                for j in range(i+1,i+s.count(arm)):
                    mats[j]=ascsr(mul(self.transfer(s,j-1),mats[j-1]))
                spans.append((i,len(I),I))
                data.append(mats)
            f=[sp.hstack(list(xs),format='csr',dtype=np.int32) for xs in zip(*data)] if data else [sp.csr_matrix((n,0),dtype=np.int32)]*len(s)
            res=(f,f[0].shape[1],(ref,spans))
        self.marksets[s,marked]=res
        return res
    def sym(self,s,skip=None,sign=None,colour=None):
        sign=set(sign or ())
        colour=set(colour or sign)
        active=[j for j in range(len(s)-1) if s[j]==s[j+1] and j!=skip and
                j+1!=skip and ((j in colour)==(j+1 in colour))]
        n=len(self.ids(s))
        A=ce.ident(n)
        for stop in active:
            acc=A.copy()
            T=A
            j=stop
            while j in active:
                T=ascsr(mul(self.transfer(s,j),T))
                if j in sign:T=ce.mod(-T)
                acc=acc+T
                j-=1
            A=ce.mod(acc*pow(stop-j+1,-1,p))
        return A

def treeop(A,tgt,src,arms,B=None):
    for i,op in ce.decompose(tgt,arms):
        T=A.transfer(src,i,op)
        B=T if B is None else mul(T,B)
        src=ce.slot_perm(src,i) if op is None else src[:i]+op+src[i+1:]
    assert src==tgt
    return B

def partial(A,k):
    """Yield one row strip (a family of compatible block columns) at a time."""
    shapes=A.shapes(k-1)
    starts=np.cumsum([0]+[A.pointing(t,k==2)[1] for t in shapes])
    for j in ([5] if k==1 else [6,7]):
        for s in ce.ordered_patterns(A.n,j):
            t0=time.time()
            if k==1:
                ref,spans=A.pointing(s,True)[2]
                specs=[('D',(i,),I) for i,_,I in spans]
            else:
                ref=None
                specs=[('Q' if len(s)==6 else 'U',u,None) for u in ce.triples(s)]
            for mode,sub,rows in specs:
                T=ce.template(s,mode,sub,ref)
                if not T:continue
                proj=A.sym(s,skip=sub[0] if mode=='D' else None,
                           sign=sub if mode=='U' else None,colour=sub)
                if rows is None:
                    _,rows=ce.basisproj(proj)
                if not len(rows):continue
                proj=proj[rows,:]
                bysrc=defaultdict(list)
                for (src,i,arms),c in T.items():bysrc[src].append((c,i,arms))
                def blocks():
                    for pos,src in enumerate(shapes):
                        if src not in bysrc or starts[pos]==starts[pos+1]:continue
                        terms=bysrc[src]
                        fs=A.pointing(src,k==2)[0]
                        if k==1:
                            Q=reduce_terms((coeff,treeop(A,s,src,arms)) for coeff,_,arms in terms)
                            if Q is None:continue
                            yield starts[pos],mul(mul(proj,Q),fs[0])
                        else:
                            Q=reduce_terms((coeff,treeop(A,s,src,arms,fs[i])) for coeff,i,arms in terms if fs[i].nnz)
                            if Q is None:continue
                            yield starts[pos],mul(proj,Q)
                yield len(rows),blocks()
            if A.verbose:print("Strip",k,s,"cache MB",A.moves.used//1048576,
                                "seconds",round(time.time()-t0,3),flush=True)

def cproduct(Y,X):
    if sp.issparse(Y):return Y@X
    return Y.astype(np.int32)@X

def matrix1(A,tot,b):
    mat=np.zeros((tot,b),dtype=np.int8)
    row=0
    for n,blocks in partial(A,1):
        for k,x in blocks:
            mat[k:k+x.shape[1],row:row+n]=storage(x).T
        row+=n
    assert row==b
    return mat

def matrix2(A,b,idx,checks,extra=128):
    # Extra rows are mixed into the initial ones over the prime field.
    # This can lose rank, but cannot make the lower bound too large.
    width=len(idx)
    height=width+extra
    dest=np.zeros((height,width),dtype=np.int8)
    m=0
    if dll is not None:
        mix=dll.mix
        mix.argtypes=[PTR,INT,INT,INT,PTR,PTR,PTR,PTR,PTR]
        mix.restype=None
    for nr,blocks in partial(A,2):
        keep=min(nr,max(0,height-m))
        to,coeff=mixing(m+keep,nr-keep,height)
        check=np.zeros((nr,checks.shape[1]),dtype=np.int32)
        for pos,x in blocks:
            j1=pos+x.shape[1]
            ia,ib=np.searchsorted(idx,[pos,j1])
            check=(check+cproduct(x,checks[pos:j1]))%101
            if ia==ib:continue
            cols=idx[ia:ib]-pos
            sl=x[:,cols]
            if keep:dest[m:m+keep,ia:ib]=storage(sl[:keep,:])
            if keep<nr:
                u=ascsr(sl[keep:,:])
                assert u.data.dtype==u.indptr.dtype==u.indices.dtype==np.int32
                if u.nnz:
                    if dll is not None:
                        mix(dest.ctypes.data+int(ia),width,nr-keep,to.shape[1],to.ctypes.data,
                            coeff.ctypes.data,u.indptr.ctypes.data,u.indices.ctypes.data,u.data.ctypes.data)
                    else:
                        portable_mix(dest[:,ia:ib],to,coeff,u)
        assert not np.any(check),('d squared',A.lam,m)
        m+=nr
    return dest,m


def mixing(start,count,height):
    # Exactly 96 bytes per row. Two little-endian 32-bit values per sample.
    raw=b''.join(hashlib.shake_128(f'J13/{i}'.encode('ascii')).digest(96)
                 for i in range(start,start+count))
    pairs=np.frombuffer(raw,dtype='<u4').reshape(count,12,2)
    return (np.ascontiguousarray(pairs[:,:,0]%height,np.int32),
            np.ascontiguousarray(1+pairs[:,:,1]%100,np.int32))

def portable_mix(dest,to,coeff,u):
    for i in range(u.shape[0]):
        a,b=u.indptr[i:i+2]
        cols=u.indices[a:b]
        if not len(cols):continue
        for j,k in zip(to[i],coeff[i]):
            dest[j,cols]=(dest[j,cols].astype(np.int32)+k*u.data[a:b])%p
