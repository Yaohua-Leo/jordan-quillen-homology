"""Rank lower bounds for the binary adjoint and invariant calculations.
Rows and columns are grouped by unchanged tensor factors. A nonzero minor
on each diagonal block is eliminated before propagating test columns.
The two-step bound is the sum of diagonal pivots and the tested minor order.
"""

import numpy as np,scipy.sparse as sp
import os,time
if not __debug__:raise SystemExit("Assertions are required")
from eliminate import get_device,actual_minor,Host,pivot_panel,reduce,subtract
def load(path):
    u=np.fromfile(path,dtype=np.int32)
    n,m=u[:2]
    ptr=np.r_[0,np.cumsum(u[2:2+m])].astype(np.int32)
    z=u[2+m:]
    return sp.csc_matrix(((z%128).astype(np.int8),z//128,ptr),shape=(n,m))

from collections import defaultdict
def localfile(name):
 f=np.fromfile(name,dtype=np.int32)
 r=0
 while r<len(f):
  n,a,b,j,h,w=map(int,f[r:r+6]);r+=6
  ptr=np.r_[0,np.cumsum(f[r:r+w])].astype(np.int32);r+=w
  z=f[r:r+ptr[-1]];r+=ptr[-1]
  yield (n,j,a,b//2),sp.csc_matrix(((z%128).astype(np.int8),z//128,ptr),shape=(h,w))

from flint import nmod_mat
def piv(X):
    if not min(X.shape) or not X.nnz:return np.empty(0,np.int32),np.empty(0,np.int32)
    if max(X.shape)>300:
        i,j,d=actual_minor(X.toarray(order='C'),get_device())
        return i,j
    def ind(M):
        R,r=nmod_mat(M.toarray().tolist(),101).rref()
        return np.array([next(i for i in range(M.shape[1]) if R[j,i]) for j in range(r)],np.int32)
    j=ind(X)
    return ind(X[:,j].T),j
def group(path,adaptive):
    L=np.fromfile(path,dtype=np.int32).reshape(-1,8 if adaptive else 7)
    if not adaptive:L=np.column_stack((L,np.full(len(L),3,np.int32)))
    # group suffix by the pair of coordinates (spin and shape path).
    K=L[:,7]*100000000+L[:,0]*1000000+L[:,1]*10000+L[:,2]*100+L[:,3]
    ids=np.lexsort((L[:,4],L[:,5],L[:,6],K))
    d=L[ids]
    c=np.r_[0,np.flatnonzero(np.diff(K[ids]))+1,len(L)]
    out={}
    for a,b in zip(c,c[1:]):
        w=d[a:b];f=w[:,4].max()+1
        assert (b-a)%f==0
        blocks=w.reshape(-1,f,8)
        assert np.all(blocks[:,:,4]==np.arange(f))
        assert np.all(blocks[:,:,5:]==blocks[:,0:1,5:])
        key=tuple(map(int,w[0,:4]))+(int(w[0,7]),)
        out[key]=ids[a:b].reshape(-1,f).astype(np.int32)
    return len(L),out
def pred(k):n,p,a,b,r=k;return n,p-1,a,b,r
def succ(k):n,p,a,b,r=k;return n,p+1,a,b,r
base={9:135589,8:467347,7:981532,6:1247816,5:889778,4:428686}
extra={9:22,8:3439,7:4196,6:6752,5:13080,4:12984}
# Last active layer in the triangular solve.
last={9:(-15,-1),8:(-10,-2),7:(4,2),6:(6,1),5:(10,1),4:(14,1)}
base20={5:499790,6:694485,7:573979,8:296706,9:97266}
extra20={5:2177,6:5425,7:3778,8:3027,9:94}
last20={5:(8,2),6:(7,1),7:(5,1),8:(-4,-4),9:(-12,-2)}
def prep(j,weight=19,plane=False):
    adaptive=plane or j<=7
    if plane:
        assert 8<=weight<=19 and 5<=j<=12
        cutoff=max(7,weight-8)-1
    else:
        assert weight in (19,20)
        cutoff=(11 if j<=7 else 3) if weight==20 else (14 if j==4 else 10 if j<=7 else 3)
    n,iplus=group(f'level{j}.bin' if plane else 'domain.bin',adaptive)
    m,iminus=group(f'level{j-1}.bin' if plane else 'target.bin',adaptive)
    mats={k+(w,): M for w in range(3,cutoff+1) for k,M in localfile(f'local{w}.bin')}
    globalA=np.zeros(n,np.int8)
    globalB=np.zeros(m,np.int8)
    pieces=defaultdict(list)
    for key in set(iplus)|set(succ(x) for x in iminus):
        n0,degree,a,b,w=key
        k1,k2=pred(key),succ(key)
        I,J=iplus.get(key),iminus.get(k1)
        if I is None:I=np.empty((len(J),0),np.int32)
        if J is None:J=np.empty((len(I),0),np.int32)
        assert len(I)==len(J)
        u=I.shape[1];v=J.shape[1]
        X=mats.get(key,sp.csc_matrix((v,u),dtype=np.int8))
        assert X.shape==(v,u),(key,X.shape,(v,u))
        R,C=piv(X)
        U=np.setdiff1d(np.arange(u),C)
        V=np.setdiff1d(np.arange(v),R)
        if k2 in mats and len(U):
            h,_=piv(mats[k2][U])
            U=np.delete(U,h)
        if k1 in mats and len(V):
            _,h=piv(mats[k1][:,V])
            V=np.delete(V,h)
        globalA[I[:,C]]=1;globalA[I[:,U]]=2
        globalB[J[:,R]]=1;globalB[J[:,V]]=2
        q=j-degree
        if len(C)+len(U)+len(V):pieces[(w,q) if adaptive else (-n0,-q)].append((key,I,J,C,U,R,V,X))
    def cnt(z):return np.bincount(z,minlength=3).tolist()
    print('Domain',cnt(globalA),'target',cnt(globalB))
    for k in sorted(pieces):
        r,u,v=[sum(len(Z[1])*len(Z[i]) for Z in pieces[k]) for i in (3,4,6)]
        print(k,r,u,v)
    diagonal=int(np.count_nonzero(globalA==1))
    assert diagonal==int(np.count_nonzero(globalB==1))
    if not plane:assert diagonal==(base20 if weight==20 else base)[j]
    return globalA,globalB,pieces

def prepare(j,weight=19,plane=False):
    dc,dr,groups=prep(j,weight,plane)
    if plane:
        diagonal=int(np.count_nonzero(dc==1))
        final=max([tag for tag,src in groups.items() if any(len(z[6]) for z in src)]+[(3,0)])
    else:final=(last20 if weight==20 else last)[j]
    pre='matrix'
    # Discard a final segment of the filtration. Blocks which precede
    # the first nonzero source carry no off-diagonal updates.
    pos=False
    act={}
    for k in sorted(groups):
        if any(len(Z[4]) for Z in groups[k]):pos=True
        if pos and k<=final:
            act[k]=groups[k];continue
        for key,I,J,*rest in groups[k]:
            dc[I]=0;dr[J]=0
    if plane:return dc,dr,act,pre,diagonal
    return dc,dr,act,pre
def indexfiles(data):
    dc,dr,groups,pre=data[:4]
    dc.tofile(pre+'-c.bin');dr.tofile(pre+'-r.bin')

p=101
def rref(rows):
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


def mm(A,B):
    if not A.shape[0] or not B.shape[1] or not A.shape[1]:return np.zeros((A.shape[0],B.shape[1]),np.int8)
    if A.shape[0]*A.shape[1]*B.shape[1]<=8000000:
        return ((A.astype(np.int32)@B.astype(np.int32))%101).astype(np.int8)
    if B.shape[1]>65536:
        out=np.empty((A.shape[0],B.shape[1]),np.int8)
        for i in range(0,B.shape[1],65536):out[:,i:i+65536]=mm(A,B[:,i:i+65536])
        return out
    return get_device().product(np.ascontiguousarray(A,dtype=np.int8),np.ascontiguousarray(B,dtype=np.int8))
def inverse(A):
    n=len(A)
    if n<180:
        if not n:return np.empty((0,0),np.int8)
        return np.array(nmod_mat(A.tolist(),101).inv().tolist(),np.int8)
    X,I=rref(np.hstack((A,np.eye(n,dtype=np.int8))))
    assert sorted(I)==list(range(n))
    W=X[np.argsort(I),n:].astype(np.int8)
    assert np.array_equal(mm(W,A),np.eye(n,dtype=np.int8))
    return W
def ops(pre,dc,dr):
    val=np.memmap(pre+'-entries.bin',dtype=np.int32,mode='r')
    cnt=np.fromfile(pre+'-ptr.bin',dtype=np.int32)
    mask=dc!=0
    assert sum(map(int,cnt))==len(val) and mask.sum()==len(cnt)
    lengths=np.zeros(len(dc),np.int32)
    lengths[mask]=cnt
    ptr=np.r_[0,np.cumsum(lengths)].astype(np.int32)
    assert ptr[-1]==len(val)
    W=sp.csc_matrix(((val%128).astype(np.int8),val//128,ptr),shape=(len(dr),len(dc)))
    return W
def shiftblock(U,T):
    for i in range(0,len(U),1024):
        u=U[i:i+1024]
        u[:]=(u.astype(np.int16)+T[i:i+1024])%101
def compute(j,data,weight=19):
    t=time.monotonic()
    plane=len(data)==5
    dc,dr,groups,pre=data[:4]
    F=ops(pre,dc,dr).tocsr()
    print('sparse',F.nnz,round(time.monotonic()-t,1),flush=True)
    ids=np.cumsum(dc==2)-1
    width=int((dc==2).sum())
    select=np.cumsum(dc!=0,dtype=np.int32)-1
    inverts={}
    def panel(lo,hi):
        dim=hi-lo
        L=np.zeros((int((dc!=0).sum()),dim),np.int8)
        L[select[dc==2][lo:hi],np.arange(dim)]=1
        done=np.zeros(len(dc),bool)
        accum=[]
        for kk in sorted(groups):
            sl=groups[kk]
            rc=np.concatenate([J[:,np.r_[R,V]].ravel() for key,I,J,C,U,R,V,X in sl])
            sub=F[rc,:]
            assert np.all(done[sub.indices])
            incoming=np.zeros((len(rc),dim),np.int8)
            if sub.nnz:
                mask=np.zeros(len(dc),bool)
                mask[sub.indices]=True
                which=np.flatnonzero(mask)
                code=(np.cumsum(mask,dtype=np.int32)-1)[sub.indices]
                # Multiplication is split by the number of supplying rows.
                D=sp.csr_matrix((sub.data,code.astype(np.int32),sub.indptr),shape=(len(rc),len(which)))
                for i in range(0,len(which),64000):
                    s=D[:,i:i+64000]
                    z=L[select[which[i:i+64000]]]
                    if s.nnz==0:continue
                    if dim<100:inc=(s@z.astype(np.int32))%101
                    else:inc=get_device().sparse_product(s,z)
                    shiftblock(incoming,inc)
                    del z,inc
                del s,D,code
            del sub
            offset=0
            for key,I,J,C,U,R,V,X in sl:
                b=len(I);r=len(C);v=len(V)
                done[I.ravel()]=True
                if not (r+v):continue
                vals=incoming[offset:offset+b*(r+v)].reshape(b,r+v,dim)
                offset+=b*(r+v)
                T=vals[:,:r].transpose(1,0,2).copy().reshape(r,b*dim)
                if len(U):
                    xt=X[R][:,U].toarray()
                    uu=ids[I[:,U]]-lo
                    for i in range(b):
                        step=T[:,i*dim:(i+1)*dim]
                        mask=(uu[i]>=0)&(uu[i]<dim)
                        step[:,uu[i,mask]]=(step[:,uu[i,mask]].astype(np.int16)+xt[:,mask])%101
                if np.any(T):
                    C0=X[R][:,C].toarray(order='C')
                    if key not in inverts:inverts[key]=inverse(C0)
                    W=inverts[key]
                    Z=mm((-W)%101,T)
                    L[select[I[:,C]]]=Z.reshape(r,b,dim).transpose(1,0,2)
                else:Z=np.zeros_like(T)
                if v:
                    Y=vals[:,r:].transpose(1,0,2).copy().reshape(v,b*dim)
                    if r:shiftblock(Y,mm(X[V][:,C].toarray(),Z))
                    if len(U):
                        for i in range(b):
                            step=Y[:,i*dim:(i+1)*dim]
                            mask=(uu[i]>=0)&(uu[i]<dim)
                            step[:,uu[i,mask]]=(step[:,uu[i,mask]].astype(np.int16)+X[V][:,U].toarray()[:,mask])%101
                    accum.append(Y.reshape(v,b,dim).transpose(1,0,2).reshape(b*v,dim))
            assert offset==len(rc)
            if offset:del vals,incoming
            print('progress',lo,kk,round(time.monotonic()-t,1),flush=True)
        return np.vstack(accum)
    z=[]
    step=int(os.environ.get('JQ_PANEL_WIDTH','4096' if plane else '6700'))
    assert step>0
    for lo in range(0,width,step):
        block=panel(lo,min(lo+step,width))
        z.append(block)
    M=np.ascontiguousarray(np.hstack(z))
    if not plane and os.environ.get("CHECK19_MINORS")=="1":
        from minor_check import check,certify
        if weight==20:certify(M,f'd{j}-20','minors20.json.gz')
        elif j in (4,5):check(M,j)
    I,J,d=actual_minor(M,get_device())
    print('reduced rank',j,M.shape,len(I),d,round(time.monotonic()-t,1),flush=True)
    if plane:return I,J,d
    assert len(I)==(extra20 if weight==20 else extra)[j]
    return (base20 if weight==20 else base)[j]+len(I)
