"""Weight 13. Check widths, gains and the two routes to the sixth cutoff.
--recompute rebuilds the actual regular-ideal first-operator matrices.
In ordinary mode the matrix ranks are inputs and only the other data
and their implications are checked. No private coefficient files are used.
"""
import csv,sys
from pathlib import Path
from characters import shape,corners,specht,lr,parts
from branch_bounds import genuine,rooted
from true_cut import Tests,source,coeff_table,pieces,operator_maps,actual
from cutoff import dim
from lowerings import check as lowering
from beck_relations import binary,content
from polynomial import gauss
from functools import cache
from itertools import product
if not __debug__:raise SystemExit('Use without -O.')
home=Path(__file__).parent
bounds={
 661:(415,(205,124,66,31),(205,124,66,18)),
 76:(151,(85,46,22,7),(85,46,19,1)),
 544:(750,(282,208,149,91),(282,208,149,87)),
 643:(1932,(816,555,324,201),(816,555,324,192)),
 6511:(1706,(756,497,249,156),(756,497,249,141))}
@cache
def words(a,b):
    if a==b==0:return ((),)
    if min(a,b)<0:return ()
    return tuple((u,)+w for u in ('x','y','xx','xy','yy') for w in words(a-u.count('x'),b-u.count('y')))
def check_binary_lifts():
    R=binary()
    byweight={content(t) for t in R}
    for a,b in sorted(byweight):
        P={}
        for r in R:
            g,h=content(r)
            if (a,b)==(g,h):continue
            for m,n in product(range(a-g+1),range(b-h+1)):
                for u,v in product(words(m,n),words(a-g-m,b-h-n)):
                    gauss({u+t+v:c for t,c in r.items()},P)
        d=len(P)
        for r in R:
            if content(r)==(a,b):gauss(r.copy(),P)
        assert len(P)-d==1
        if (a,b)==(3,3):
            assert (len(words(a,b)),d,len(P))==(157,86,87)
    print('The chosen lower binary relations are minimal and the sextic raises rank 86 to 87.')

def check(force=False):
    check_binary_lifts()
    with (home/'cutoff5.csv').open(newline='') as f:
        old={int(a['rooted_shape']):a for a in csv.DictReader(f)}
    assert set(old)=={661,544,643,6511}
    tables={}
    for t,(width,columns,gains) in bounds.items():
        lam=shape(t)
        c=tuple(source(lam,i) for i in range(3,7))
        assert c==columns
        assert sum(actual[mu] for mu,nu in pieces(lam))==width
        if force:
            for mu,nu in pieces(lam):
                if mu not in tables:tables[mu]=coeff_table(mu)
            Q=Tests(lam,tables)
            assert tuple(Q.run(j) for j in range(3,7))==gains
            operator_maps.cache_clear()
        print('Type',t,'columns',sum(c),'quadratic row',width,'rank bound',sum(gains),
              'kernel bound',sum(c)-sum(gains),flush=True)
        if t in (661,76):
            first=sum(rooted(v) for v in corners(lam))
            assert first==rooted(lam)=={661:651,76:217}[t]
            assert first+width-rooted(lam)-sum(gains)=={661:2,76:0}[t]
        else:
            assert lowering(lam)==sum(c)-sum(gains)
        if t!=76:
            assert int(old[t]['class'])==5 and int(old[t]['homology_upper'])==0
            assert dim(lam,5)==int(old[t]['root_width'])==int(old[t]['low_rank_mod101'])
    print('Verified all widths, projected independence and endpoint arithmetic.',
          'Rebuilt the genuine quadratic faces.' if force else 'Use --recompute to rebuild the quadratic faces.')
if __name__=='__main__':check('--recompute' in sys.argv)
