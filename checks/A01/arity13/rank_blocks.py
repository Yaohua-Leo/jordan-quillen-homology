"""Deterministic rank certificates for one or more cyclic multiplicity spaces.
By default recompute and compare with the certificate for each requested
shape. Use --write DIR to generate a fresh, separate set of certificates.
"""
from pathlib import Path
import argparse,csv,gc,gzip,hashlib,json,os,time
import numpy as np
from flint import nmod_mat
import blocks,centroid as ce
from eliminate import actual_minor,get_device,Host
from combinatorics import parts,specht,widths,parse_partition,partition_name
home=Path(__file__).resolve().parent
published=home/'data'/'minors'
if not __debug__:raise SystemExit("This program requires assertions.")

def identity_check(X,m):
    if max(X.shape,default=0)>550:return
    i,j,d=m
    if X.size:
        A=nmod_mat(X.tolist(),101)
        assert A.rank()==len(i)
        if len(i):assert int(nmod_mat(X[np.ix_(i,j)].tolist(),101).det())==d
    else:assert len(i)==0 and d==1

def digest(A):
    return hashlib.sha256(memoryview(A).cast('B') if A.size else b'').hexdigest()
def eliminate(A,dev):
    h=digest(A)
    check=A.copy() if max(A.shape)<=550 else None
    I,J,d=actual_minor(A,dev)
    if check is not None:identity_check(check,(I,J,d))
    return {'size':list(A.shape),'sha256':h,'rows':I.tolist(),'columns':J.tolist(),'det':int(d)}

def compute(lam,verbose=False):
    t0=time.monotonic()
    A=blocks.FastSpace(lam)
    a,e,b=A.check_widths()
    m=blocks.matrix1(A,a+e,b)
    # Auxiliary direct test of the two maps. The proof of the zero
    # composite is the integral local relation check, independent of this.
    x=np.random.default_rng(349).integers(101,size=(m.shape[0],8),dtype=np.int32)
    test=np.zeros((b,8),dtype=np.int32)
    for i in range(0,b,1024):
        test[i:i+1024]=m[:,i:i+1024].T.astype(np.int32)@x%101
    dev=get_device() if b>380 else Host()
    one=eliminate(m,dev)
    r=len(one['columns'])
    free=np.setdiff1d(np.arange(b),np.array(one['columns'],dtype=np.int32))
    del m
    for s in A.shapes(0):A.marksets.pop((s,False),None)
    A.moves.clear()
    gc.collect()
    t1=time.monotonic()
    print('First',lam,a+e,b,r,len(free),round(t1-t0,2),flush=True)
    n,nr=blocks.matrix2(A,b,free,test)
    A.moves.clear()
    del A
    gc.collect()
    t2=time.monotonic()
    print('Second',lam,n.shape,nr,round(t2-t1,2),flush=True)
    two=eliminate(n,dev)
    s=len(two['columns'])
    assert r+s<=b
    result=dict(flags=sum(lam),partition=partition_name(lam),prime=101,
                zero_stars=a,zero_edges=e,one_stars=b,tested_rows=nr,
                rank_one=r,rank_two=s,upper=b-r-s,first=one,second=two)
    print('Finished',lam,r,s,one['det'],two['det'],'residual',b-r-s,
          'time',round(time.monotonic()-t0,2),flush=True)
    return result

def cert_name(lam):return f'{sum(lam):02d}--{partition_name(lam)}.json.gz'

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--start',type=int,default=5)
    ap.add_argument('--end',type=int,default=14)
    ap.add_argument('--shapes',nargs='+',help='partitions separated by spaces, e.g. 6-6-1-1 6-4-4')
    ap.add_argument('--min-specht',type=int,default=0)
    ap.add_argument('--max-specht',type=int,default=200000)
    ap.add_argument('--write',type=Path)
    ap.add_argument('--resume',action='store_true')
    ap.add_argument('--verbose',action='store_true')
    args=ap.parse_args()
    assert 5<=args.start<=args.end<=14 and (not args.resume or args.write is not None)
    labs=[parse_partition(z) for z in args.shapes] if args.shapes else [
        t for n in range(args.start,args.end+1) for t in parts(n)
        if args.min_specht<=specht(t)<=args.max_specht]
    assert labs and all(5<=sum(t)<=14 for t in labs)
    labs.sort(key=lambda t:(sum(t),specht(t),widths(t)[2]))
    folder=args.write or published
    if args.write:
        folder.mkdir(parents=True,exist_ok=True)
    for i,lam in enumerate(labs):
        path=folder/cert_name(lam)
        if args.write and path.exists():
            if not args.resume:raise FileExistsError(path)
            with gzip.open(path,'rt',encoding='ascii') as f:
                d=json.load(f)
            assert d['partition']==partition_name(lam) and d['flags']==sum(lam)
            continue
        print('Start',i+1,len(labs),lam,flush=True)
        actual=compute(lam,args.verbose)
        if args.write is None:
            with gzip.open(path,'rt',encoding='ascii') as f:
                gold=json.load(f)
            assert gold==actual,(lam,'reconstruction differs')
        else:
            data=json.dumps(actual,sort_keys=True,separators=(',',':')).encode('ascii')
            with path.open('xb') as f:f.write(gzip.compress(data,compresslevel=4,mtime=0))
        gc.collect()
    print("Validated" if not args.write else "Generated or resumed",len(labs),"blocks.",flush=True)
if __name__=='__main__':main()
