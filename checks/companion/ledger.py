"""Audit the saved rank tables, compute characters, and check the two ideal
matching widths used in the independent [644] argument. Run this script
separately from the programs selecting a different prime or a GPU.
"""
import sys,csv
from pathlib import Path
from collections import Counter,defaultdict
from math import factorial
from characters import parts,corners,shape,specht,schur
from centroid_characters import widths,chi
from branch_bounds import root,dihedral,gaps,genuine,SJ
from euler_comparison import predicted,rooted
from missing_faces import induced
if not __debug__:raise SystemExit('Use without -O.')
def ledger():
    records=defaultdict(dict)
    for fn in sorted(root.glob('flags*.csv')):
        with fn.open(newline='') as stream:
            for v in csv.DictReader(stream):
                lam=tuple(map(int,v['partition'].split('-')))
                n=int(v['flags'])
                assert n==sum(lam) and lam in parts(n)
                assert n in range(5,15) and lam not in records[n]
                assert int(v['prime'])==101 and specht(lam)==int(v['specht_dim'])
                a,e,b,c=widths(lam)
                assert (a,e,b)==tuple(int(v[k]) for k in ('zero_stars','zero_edges','one_stars'))
                r,s,h,k=tuple(int(v[t]) for t in ('rank_one','rank_two','H0_mod_p','H1_upper'))
                assert 0<=r<=min(a+e,b) and 0<=s<=min(c,b,int(v['tested_rows']))
                assert h==a+e-r and k==b-r-s
                assert k==int(lam in (shape(6611),shape(644)))
                records[n][lam]=v
    return records
def check_widths():
    target={644:([49,167,194,78,7],[0,4,76,234,218]),
            6611:([17,82,114,57,9],[2,36,157,256,165])}
    for q in range(1,6):
        n=14-q
        J=genuine(n)
        A,B=gaps(n,False)
        assert A==B
        I={t:y-dihedral(t)+A[t] for t,y in J.items()}
        assert min(I.values())>=0
        assert sum(y*specht(t) for t,y in I.items())==[7302867,431365,24145,1188,42][q-1]
        for tag,(ie,de) in target.items():
            lam=shape(tag)
            i,d=[sum(y*induced(lam,t,q) for t,y in data.items() if y) for data in (I,A)]
            assert (i,d)==(ie[q-1],de[q-1])
            print('Matching',tag,'pairs',q,'exceptional',i,'missing',d)
    assert [dihedral(shape(t)) for t in (6611,644)]==[224,363]
def check(full=True,save=False):
    records=ledger()
    check_widths()
    pred=predicted()
    total=0
    cyclic=[]
    for n in range(5,15):
        table=records[n]
        reported=len(table)
        total+=reported
        if not full and reported!=len(parts(n)):
            print('Incomplete',n,reported,'of',len(parts(n)))
            continue
        assert set(table)==set(parts(n)),(n,len(table),len(parts(n)))
        # For the two positive types use also the direct rational H0
        # lower bounds and nonzero cochain witnesses in Negative-Spines.
        M={t:int(table[t]['H0_mod_p']) for t in parts(n)}
        if n==14:
            assert M[shape(6611)]==224 and M[shape(644)]==363+4
        Y={t:int(table[t]['H1_upper']) for t in parts(n)}
        H=lambda D:sum(specht(a)*v for a,v in D.items())
        J=rooted(M,n-1)
        delta={u:z-pred[n-1][u] for u,z in J.items() if z!=pred[n-1][u]}
        G=rooted(Y,n-1)
        assert delta=={u:z for u,z in G.items() if z}
        assert H(J)==H(M) and H(Y)==H(G)==(16016 if n==14 else 0)
        print('Flags',n,reported,'actual dimension',H(J),'predicted',H(pred[n-1]),'difference',delta)
        for t,v in M.items():
            cyclic.append([n,'-'.join(map(str,t)),specht(t),v,Y[t],table[t]['rank_one'],
                           table[t]['rank_two'],table[t]['one_stars']])
        if n==14:
            assert H(J)==3209405771 and H(pred[n-1])==3209389755
            print('Plane and higher evaluations')
            for d in range(1,7):
                print(d,*[sum(schur(t,d)*m for t,m in obj.items()) for obj in (J,pred[n-1],G)])
    print('Number of checked blocks',total)
    if full:
        assert total==496
        if save:
            with (root/'cyclic-characters.csv').open('w',newline='') as f:
                w=csv.writer(f)
                w.writerow(['flags','partition','Specht_dimension','Jordan_cyclic',
                           'low_relation_H1','first_rank','second_rank','middle_width'])
                w.writerows(cyclic)
if __name__=='__main__':check('--partial' not in sys.argv,'--save' in sys.argv)
