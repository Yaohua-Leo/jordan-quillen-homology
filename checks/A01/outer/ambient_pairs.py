"""Additional test in the full exterior square of associative words.
This does not reduce the output words to Jordan or scalar pivots.
"""
from collections import Counter
from functools import cache
from pathlib import Path
import numpy as np
import sys
from itertools import product
if not __debug__:raise SystemExit('Run with assertions enabled')

@cache
def oriented(w):
    t=bin(w%(1<<18))[3:]
    if w<1<<18:
        return [(s,1) for s in set([t,t[::-1]])]
    terms=[(t,1),(t[::-1],-1)]
    orbit={t[k:]+t[:k] for k in range(len(t))}
    if t[::-1] not in orbit:
        u=min(orbit)
        terms.extend([(u,-1),(u[::-1],1)])
    return terms

def run(path):
    with np.load(path,allow_pickle=False) as f:
        keys,pairs=f["cycle_keys"],f["cycles"]
    for column in range(2):
        v=Counter()
        for key,ss in zip(keys,pairs[:,column]):
            if not ss:continue
            a,b,c=map(int,key)
            # In d(e_a,e_b,H_c) the two products have the same
            # relative coefficients. For S_c they have opposite signs.
            cartan=c<1<<18
            scale=1 if cartan else 2
            for (u,x),(w,y),(t,z) in product(*map(oriented,(a,b,c))):
                coeff=int(ss)*x*y*z*scale
                for left,right,sign in ((u+t,w,-1),(t+u,w,-1 if cartan else 1),
                                        (w+t,u,1),(t+w,u,1 if cartan else -1)):
                    if left==right:continue
                    if left>right:left,right,sign=right,left,-sign
                    v[left,right]+=coeff*sign
        assert not any(v.values())
        print('column',column,'in full word pairs',len(v),'max word length',max(max(len(a),len(b)) for a,b in v))
if __name__=='__main__':run(Path(sys.argv[1]))
