"""Run the independent cyclic centroid comparison, recording per-shape ranks.
Use --start n --end n to check every partition for n flags.
"""
import argparse,csv,time,sys,os,gc
from pathlib import Path
import centroid as ce
from centroid_characters import parts, widths, specht
from contextlib import redirect_stdout
import numpy as np

def compute(la,quick=False):
    start=time.monotonic()
    x=ce.Space(la)
    a,e,b=x.check_widths()
    M=ce.differential(x,1)
    N=ce.differential(x,2)
    assert M.shape==(b,a+e) and N.shape[1]==b
    t=time.monotonic()-start
    if quick and b>350:
        import modrank
        assert ce.p==101
        # The two local cycles expand to zero, so the maps compose to
        # zero over the rationals. Check on all columns in small blocks
        # and a set of auxiliary vectors in larger multiplicity spaces.
        if b<=2400:
            assert ce.mod(N@M).nnz==0
        else:
            probes=np.random.default_rng(98731).integers(ce.p,size=(M.shape[1],6),dtype=np.int64)
            assert not np.any(N@(M@probes%ce.p)%ce.p)
        def profile(X):
            if os.environ.get("JQ_CUDA") and min(X.shape)>750:
                import gpu_rank
                a=X.astype(np.int8).toarray(order="C")
                return gpu_rank.get_device().profile(a)
            return modrank.rank_profile(X)
        piv=profile(M.T)
        r=len(piv)
        relevant=np.setdiff1d(np.arange(b),piv)
        s=len(profile(N[:,relevant].T))
    else:
        assert ce.mod(N@M).nnz==0
        r,s=(ce.matrix(m.toarray()).rank() if min(m.shape) else 0 for m in (M,N))
    assert r+s<=b
    return (sum(la),'-'.join(map(str,la)),specht(la),ce.p,a,e,b,N.shape[0],r,s,a+e-r,b-r-s,
            round(t,2),round(time.monotonic()-start,2))

header="flags partition specht_dim prime zero_stars zero_edges one_stars tested_rows rank_one rank_two H0_mod_p H1_upper assembly_s total_s".split()
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--start',type=int,default=5)
    ap.add_argument('--end',type=int,default=11)
    ap.add_argument('--output',required=True)
    ap.add_argument('--shapes',nargs='*',help='comma-separated parts, e.g. 6,6,1,1')
    ap.add_argument('--quick',action='store_true')
    ap.add_argument('--max-specht',type=int,default=1000000)
    ap.add_argument('--min-specht',type=int,default=0)
    ap.add_argument('--skip-parents',action='store_true')
    args=ap.parse_args()
    table=Path(args.output)
    prior=set()
    if table.exists():
        with table.open(newline='') as f:
            for row in csv.DictReader(f):
                assert int(row['prime'])==ce.p
                prior.add(tuple(map(int,row['partition'].split('-'))))
    shapes=[tuple(map(int,v.split(','))) for v in args.shapes] if args.shapes else [
        a for n in range(args.start,args.end+1) for a in parts(n)]
    shapes=[a for a in shapes if args.min_specht<=specht(a)<=args.max_specht]
    if args.skip_parents:shapes=[a for a in shapes if a not in ((6,6,1,1),(6,4,4))]
    if args.end==14:shapes.sort(key=lambda a:(specht(a),widths(a)[2]))
    with table.open('a',newline='') as f:
        wr=csv.writer(f)
        if not f.tell():wr.writerow(header)
        for la in shapes:
            if la in prior:continue
            print("Start",la,flush=True)
            record=compute(la,args.quick)
            print(*record,flush=True)
            wr.writerow(record)
            f.flush()
            gc.collect()
