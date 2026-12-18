"""An alternative to the mixed enveloping-algebra rewrite ranks on p.787.
Only first maps are needed. They give upper bounds on the positive
endpoint part of E. No conclusion on cyclic homology at fifteen flags
is obtained from this script alone.
"""
import os,sys,csv,time,gc
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import centroid_characters as cc
cc.MAX=15
from characters import parts,lr,specht
from large_centroid import FastSpace,matrix1,storage,restored,get_device,ce
assert ce.p==101
if not __debug__:raise SystemExit('Use without -O.')
CONTENTS=[(8,5),(7,6),(5,8)]
def hooks(a,b):
    return [t for t in parts(a+b) if lr(t,(a,) if a else (),(1,)*b)]
def needed():
    return sorted({v for a,b in CONTENTS for u in hooks(a,b)
                   for v in parts(15) if lr(v,u,(2,))},
                  key=lambda t:(specht(t),cc.widths(t)[2]))
class HookSpace(FastSpace):
    def pointing(self,s,marked):
        if (s,marked) in self.marksets:return self.marksets[s,marked]
        if not marked and s==(5,5,5) and len(self.ids(s))>=520:
            Q=storage(self.sym(s))
            piv=get_device().profile(Q)
            F=restored(Q[:,piv])
            res=([F],len(piv),None)
            self.marksets[s,marked]=res
            return res
        return super().pointing(s,marked)
def main(target,maxf):
    prior=set()
    if target.exists():
        for r in csv.DictReader(target.open()):prior.add(r['partition'])
    for la in needed():
        key='-'.join(map(str,la))
        if key in prior or specht(la)>maxf:continue
        t0=time.monotonic()
        print('Start',la,flush=True)
        A=HookSpace(la)
        a,e,b=A.check_widths()
        assert e==0
        M=matrix1(A,a,b)
        rank=len(get_device().profile(M))
        val=a-rank
        print('Modular lower rank and upper on H0',la,rank,val,round(time.monotonic()-t0,1),flush=True)
        with target.open('a',newline='') as f:
            out=csv.writer(f)
            if not f.tell():out.writerow(['partition','prime','zero','one','rank_lower','H0_upper'])
            out.writerow([key,101,a,b,rank,val])
        del M,A
        gc.collect()
if __name__=='__main__':
    main(Path(__file__).with_name('mixed15.csv'),int(sys.argv[1]) if len(sys.argv)>1 else 100000)
