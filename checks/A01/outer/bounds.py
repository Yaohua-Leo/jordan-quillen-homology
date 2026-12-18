"""Certify coefficient and denominator bounds by induction on the gauge DAG.
No test vector, random number or prime enters this check.
"""
from math import gcd
from pathlib import Path
import sys
if not __debug__: raise SystemExit('Keep assertions enabled.')
from collections import Counter
import numpy as np

def certify(path):
    z=np.load(path,allow_pickle=False)
    n=len(z['inputs'])
    ptr=z['ptr'].tolist()
    idx=z['cols'].tolist()
    coef=z['coef'].tolist()
    den=z['den'].tolist()
    out=z['rows'].tolist()
    assert len(out)==len(z['pairs']) and len(ptr)==len(den)+1 and ptr[0]==0
    assert ptr[-1]==len(idx)==len(coef)
    assert all(x<y for x,y in zip(ptr,ptr[1:]))
    assert all(v>0 for v in den)
    assert all(n<=i<n+len(den) for i in out)
    # b bounds the 1-norm of a row in original inputs, multiplied by 96.
    # r bounds the denominator, supplying a termwise certificate even
    # without cancellation among distinct ancestors.
    b=[96]*n
    r=[1]*n
    depth=[0]*n
    for i,d in enumerate(den):
        a=0
        h=1
        height=0
        for j in range(ptr[i],ptr[i+1]):
            k=idx[j]
            assert 0<=k<n+i
            c=abs(coef[j])
            a+=c*b[k]
            t=d*r[k]//gcd(d*r[k],c)
            h=h//gcd(h,t)*t
            height=max(height,depth[k]+1)
        assert 96%h==0 and a%d==0
        b.append(a//d)
        r.append(h)
        depth.append(height)
    k=max(out,key=b.__getitem__)
    print('input, registers, nonzeros, outputs:',n,len(den),len(idx),len(out))
    print('raw row denominators',Counter(den))
    print('max absolute integer numerator',max(map(abs,coef)))
    print('max row length',max(y-x for x,y in zip(ptr,ptr[1:])))
    print('max depth, propagation denominator:',max(depth),max(r))
    print('max triangle bound, multiplied by 96:',max(b))
    print('max output triangle bound, multiplied by 96:',b[k])
    d=gcd(96,b[k])
    print('max output triangle bound:',b[k]//d,'/',96//d)
    print('normalized coefficient bit bound when the outgoing row norm is at most 32:',
          (max(b)*32+96).bit_length())
    print('zeroed input count:',np.count_nonzero(np.max(z["inputs"],axis=1)>=2**16))
    assert (n,len(den),len(idx),len(out))==(372904,380396,5378152,137446)
    assert np.count_nonzero(np.max(z['inputs'],axis=1)>=2**16)==24380
    assert max(b)==246582123517232244 and max(map(abs,coef))==24
    assert set(den)=={1,2,4,6}
    assert max(r)==96
    assert max(b)<96*2**52
    assert max(b)==b[k]
    assert max(b)*32+96<2**63

if __name__=='__main__':
    certify(Path(sys.argv[1]) if len(sys.argv)==2 else Path('full.npz'))
