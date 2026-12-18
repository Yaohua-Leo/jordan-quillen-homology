
"""Integral certificate for the oriented [5511] form and its [6611] pairing.

The sibling arity13 directory supplies the original cycle and tree routines.
"""
import argparse,gzip,json,sys
from pathlib import Path
from math import gcd
import numpy as np
if not __debug__:raise SystemExit("Keep assertions enabled.")

def main():
    home=Path(__file__).resolve().parent
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--arity13',type=Path,default=home.parent/'arity13')
    ap.add_argument('--form',type=Path,default=home/'form-5511.json.gz')
    opt=ap.parse_args()
    source=opt.arity13.resolve()
    sys.path.insert(0,str(source))
    from witness import Specht,shape,old_test,cycle_test,pairing
    with gzip.open(opt.form,'rt',encoding='ascii') as stream:
        F=np.asarray(json.load(stream)['5511'],dtype=object)
    assert F.shape==(37,1485) and all(type(x) is int for x in F.flat)
    assert np.count_nonzero(F)==3177 and max(map(abs,F.flat))==376320
    assert gcd(*F.flat)==1
    old_test(shape(5511),F)
    with np.load(source/'data'/'cycle-6611.npz',allow_pickle=False) as d:
        assert d['x'].dtype==np.uint8 and d['x'].shape==(321,5,7007)
        X=d['x'].astype(np.int32)
    V=Specht(shape(6611))
    cycle_test(V,X)
    residue=pairing(V,shape(5511),F,X)
    assert residue==49
    print('Integral form [5511] in [6611], pairing',residue,'modulo 101.')

if __name__=='__main__':main()
