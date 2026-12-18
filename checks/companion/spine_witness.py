"""Sparse detecting vectors over a prime field for the augmented d1 ranks.
A witness is an element of the full middle multiplicity space. It pairs
to zero with every column of the first dual map and detects a given
two-flag projection. Integral lifting follows from the rank equality.
"""
import sys,os,csv,json
from pathlib import Path
import numpy as np
import scipy.sparse as sp
from spine_projection import Probe,ce,info,shape,p,D,expected
if not __debug__:raise SystemExit('Use without -O.')
base=Path(__file__).parent

def find(M,Y):
    # Compute an echelon form of the augmented transpose. Only for generation.
    # The verification below does not use the accelerator.
    from rebuild_native661 import red,ptr,ii,pp,dll
    X=sp.hstack([M,sp.csr_matrix(Y)],format='csc').T
    A=np.empty(X.shape,np.float64)
    for i in range(0,len(A),128):A[i:i+128]=X[i:i+128].toarray()
    b=224
    assert (b+1)*p*p<2**53
    piv=[]
    r=0
    # Insert the old map first, and then the complementary rows.
    ns=M.shape[1]
    for a in list(range(0,ns,b))+[ns]:
        k=ns if a<ns else len(A)
        panel=A[a:min(k,a+b)]
        z=len(panel)
        X=np.ascontiguousarray(panel.T,dtype=np.int32)
        R=np.zeros((z,z),np.float64)
        J=np.zeros(z,np.int32)
        t=dll.panel_d(z,A.shape[1],X.ctypes.data,J.ctypes.data,R.ctypes.data,p)
        if t:
            J=J[:t]
            B=R[:t]@panel
            red(B,p)
            assert np.array_equal(B[:,J],np.eye(t))
            for j in range(a+z,len(A),384):
                block=A[j:j+384]
                block-=block[:,J]@B
                red(block,p)
            A[r:r+t]=B
            piv.extend(J)
            r+=t
        if a+z==ns:rank=r
    info('Old and augmented ranks',rank,r)
    if rank==r:return rank,None
    assert rank+1==r
    v=np.zeros(A.shape[1],np.int64)
    v[piv[-1]]=1
    for i in range(rank-1,-1,-1):
        v[piv[i]]=(-A[i].astype(np.int64)@v)%p
    return rank,v

def test(tag,olds,args):
    lam=shape(tag)
    A=ce.Space(lam)
    a,e,b=A.check_widths()
    M=ce.differential(A,1)
    info('Shape',lam,'matrix',M.shape)
    path=base/f'spine-{tag}-p{p}.json'
    Y={}
    for m in olds:
        if args.load:
            y=np.load(Path(args.load)/f'projection{m}-{p}.npy')
        else:
            pr=Probe(A,shape(m))
            assert pr.m==expected[m]
            y=pr.compute()
        if args.cache:
            np.save(Path(args.cache)/f'projection{m}-{p}.npy',y)
        assert y.shape==(b,expected[m])
        info('Computed',m,'coordinates',y.shape)
        Y[m]=y
    H=np.hstack(list(Y.values()))
    if args.build:
        r,x=find(M,H)
        assert r=={6611:3045,644:4155}[tag]
        assert x is not None
    else:
        cert=json.loads(path.read_text())
        assert cert['flag_type']==tag and cert['prime']==p
        x=np.zeros(b,np.int64)
        for k,j in cert['values']:x[k]=j
    assert int(x.min())>=0 and int(x.max())<p
    assert not np.any(M.T@x%p)
    vals={str(t):(y.T@x%p).tolist() for t,y in Y.items()}
    info('Witness support',np.count_nonzero(x),'pairings',vals)
    if args.build:
        record=dict(flag_type=tag,prime=p,dimension=b,pairings=vals,
                    values=[[int(i),int(x[i])] for i in np.flatnonzero(x)])
        path.write_text(json.dumps(record,separators=(',',':'))+'\n',encoding='ascii')
        if tag==644 and not any(vals['543']):
            r0,v0=find(M,Y[543])
            assert r0==4155 and v0 is None
    else:
        assert vals==cert['pairings']
        for m in olds:
            if m!=543:assert any(vals[str(m)])
    if args.boundary:
        N=ce.differential(A,2)
        assert not np.any(N.astype(np.int64)@H.astype(np.int64)%p)
        info('All projected forms annihilate every tested boundary.')

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument('--build',action='store_true')
    ap.add_argument('--boundary',action='store_true')
    ap.add_argument('--tag',type=int)
    ap.add_argument('--load')
    ap.add_argument('--cache')
    args=ap.parse_args()
    for tag,mu in [(6611,(66,5511)),(644,(633,543))]:
        if args.tag and args.tag!=tag:continue
        test(tag,mu,args)
