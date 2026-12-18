"""Small-rank cross-check with direct, unmixed matrices and FLINT.

Reassemble the maps without the streaming routines in blocks.py and
without removing the first-map pivots from the second map. By default
check through ten flags. Only modest dimensions are appropriate here.
"""
import argparse,gzip,json
from pathlib import Path
import numpy as np
from flint import nmod_mat
import centroid as ce
from combinatorics import parts,partition_name

def rank(X):
    if not min(X.shape):return 0
    return nmod_mat((X.toarray()%101).tolist(),101).rank()

def check(limit=10):
    assert 5<=limit<=11
    count=0
    home=Path(__file__).resolve().parent/'data'/'minors'
    for n in range(5,limit+1):
        for lam in parts(n):
            file=home/f'{n:02d}--{partition_name(lam)}.json.gz'
            with gzip.open(file,'rt',encoding='ascii') as f:record=json.load(f)
            V=ce.Space(lam)
            M=ce.differential(V,1)
            N=ce.differential(V,2)
            assert M.shape==(record['one_stars'],record['zero_stars']+record['zero_edges'])
            assert N.shape==(record['tested_rows'],record['one_stars'])
            assert not np.any((N@M).data%101)
            a,b=rank(M),rank(N)
            assert a==record['rank_one'] and b==record['rank_two']
            assert a+b==M.shape[0]
            count+=1
        print('Unmixed maps and FLINT agree for all',len(parts(n)),'partitions of',n,flush=True)
    print('Direct checks:',count,'blocks.')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--through',type=int,default=10)
    check(ap.parse_args().through)
