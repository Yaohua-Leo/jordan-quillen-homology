"""Read the recorded minors, compute the multiplicity bounds, restrict the
cyclic modules, and compare the ordinary character with the independent
Euler recursion. Run rank_blocks.py to check the minors against the maps.
"""
from pathlib import Path
import argparse,csv,gzip,io,json
from collections import defaultdict,Counter
from fractions import Fraction as Q
from combinatorics import (parts,shape,partition_name,chi,specht,corners,
                             schur,widths,P)

folder=Path(__file__).resolve().parent/'data'
special={shape(6611):224,shape(644):367}
first={shape(x) for x in (661,6511,643,544)}

def predicted(nmax=13):
    # F=exp(-sum_r psi_r((1+t+t^-1)*A+B)/r).
    # nth log-derivative coefficient H[n]; for n>=2 first insert
    # lower-degree data only. The two missing virtual characters
    # are then forced by the external L(2) and L(0) multiplicities.
    T=[defaultdict(int) for _ in range(nmax+1)]
    L=[defaultdict(int) for _ in range(nmax+1)]
    T[0][(),0]=1
    data={}
    for n in range(1,nmax+1):
        z=T[n]
        for i in range(1,n+1):
            for (a,x),u in L[i].items():
                for (b,y),v in T[n-i].items():
                    if u and v:z[tuple(sorted(a+b,reverse=True)),x+y]+=Q(u*v,n)
        A,B={},{}
        for rho in parts(n):
            A[rho]=z[rho,1]-z[rho,2]+int(n==1)
            B[rho]=z[rho,0]-z[rho,1]
        for r in range(1,nmax//n+1):
            for rho in parts(n):
                w=tuple(r*x for x in rho)
                for i in (0,r,-r):
                    d=-n*(A[rho]+(B[rho] if i==0 else 0))
                    if not d:continue
                    L[n*r][w,i]+=d
                    if r==1:z[rho,i]+=Q(d,n)
        for rho in parts(n):
            assert z[rho,0]-z[rho,1]==0 and z[rho,1]-z[rho,2]==-int(n==1)
        G={t:sum(a*chi(t,r) for r,a in A.items()) for t in parts(n)}
        assert all(x.denominator==1 for x in G.values())
        data[n]={t:int(x) for t,x in G.items()}
    return data

def rooted(cyclic,n):
    return {t:sum(cyclic[v] for v in parts(n+1) if t in corners(v)) for t in parts(n)}


def check_minor(m,size,order):
    assert m['size']==list(size)
    assert 0<m['det']<101 and len(m['rows'])==len(m['columns'])==order
    if not order:assert m['det']==1
    assert len(m['sha256'])==64 and len(bytes.fromhex(m['sha256']))==32
    for name,n in zip(('rows','columns'),size):
        ids=m[name]
        assert len(set(ids))==order
        assert all(type(x) is int and 0<=x<n for x in ids)
    assert all(i<j for i,j in zip(m['rows'],m['rows'][1:]))

def row(t):
    n=sum(t)
    name=partition_name(t)
    path=folder/'minors'/f'{n:02d}--{name}.json.gz'
    with gzip.open(path,'rt',encoding='ascii') as h:rec=json.load(h)
    assert (rec['flags'],rec['prime'],rec['partition'])==(n,101,name)
    a,e,b,_=widths(t)
    assert (rec['zero_stars'],rec['zero_edges'],rec['one_stars'])==(a,e,b)
    r,s=rec['rank_one'],rec['rank_two']
    h=b-r-s
    assert rec['upper']==h==int(t in special)
    assert rec['tested_rows']>=s
    check_minor(rec['first'],(a+e,b),r)
    check_minor(rec['second'],(b-r+128,b-r),s)
    z=a+e-r
    assert z>=0
    if t in special:
        # Use the degree-zero lower bounds and the two cochains in
        # the paper to turn these particular upper bounds into equalities.
        assert z==special[t]
        assert (rec['first']['det'],rec['second']['det'])=={
            shape(6611):(12,37),shape(644):(82,61)}[t]
    return (n,name,specht(t),a,e,b,rec['tested_rows'],r,s,
            rec['first']['det'],rec['second']['det'],z,h)

def table(name,rows,write):
    out=io.StringIO(newline='')
    csv.writer(out,lineterminator='\n').writerows(rows)
    path=folder/name
    if write:path.write_bytes(out.getvalue().encode('ascii'))
    else:assert path.read_text(encoding='ascii')==out.getvalue(),name

def check(write=False):
    pred=predicted(13)
    cols=['flags','partition','specht_dimension','zero_vertices','zero_edges',
          'one_vertices','test_rows','rank_one','rank_two','det_one','det_two',
          'cyclic_Jordan','first_homology']
    rows=[cols]
    char=[['arity','partition','specht_dimension','Jordan','KM_prediction',
           'Jordan_minus_KM','adjoint_H3']]
    summary=[['flags','partitions','sum_b','sum_r','sum_s','sum_residual',
              'Jordan_dimension','KM_dimension']]
    reference=[(1,1,0),(8,6,2),(46,32,14),(182,91,91),
               (1067,512,555),(4446,1616,2830),(26861,9957,16904),
               (116463,33264,83199),(720869,213462,507407),
               (3309054,771562,2537490)]
    assert len(list((folder/'minors').glob('*.json.gz')))==496
    assert set(t for t in parts(14) if set(corners(t))<=first)==set(special)
    assert Counter(x for t in special for x in corners(t))==Counter(first)
    assert sum(map(specht,first))==sum(map(specht,special))==16016
    assert sum(schur(t,3) for t in first)==39
    assert sum(schur(t,3) for t in special)==6
    assert all(schur(t,2)==0 for t in first)
    for n in range(1,14):
        if n<4:
            genuine={t:P[n].get(int(''.join(map(str,t))),0) for t in parts(n)}
            h={t:0 for t in parts(n)}
        else:
            blocks={t:row(t) for t in parts(n+1)}
            rows.extend(blocks.values())
            sums=tuple(sum(v[j] for v in blocks.values()) for j in (5,7,8,12))
            assert sums[:3]==reference[n-4] and sums[3]==2*int(n==13)
            genuine=rooted({t:v[11] for t,v in blocks.items()},n)
            h=rooted({t:v[12] for t,v in blocks.items()},n)
        true=sum(specht(t)*x for t,x in genuine.items())
        pred_dim=sum(specht(t)*x for t,x in pred[n].items())
        if n>=4:
            assert true==sum(v[2]*v[11] for v in blocks.values())
            summary.append((n+1,len(blocks),*sums,true,pred_dim))
        if n<=7:assert genuine=={t:P[n].get(int(''.join(map(str,t))),0) for t in parts(n)}
        for t,m in genuine.items():
            q=pred[n][t]
            assert m-q==h[t]==int(n==13 and t in first),(t,m,q,h[t])
            char.append((n,partition_name(t),specht(t),m,q,m-q,h[t]))
        print('Arity',n,'ordinary',true,'prediction',pred_dim,'difference',true-pred_dim,flush=True)
    assert len(rows)==497 and (true,pred_dim)==(3209405771,3209389755)
    assert [genuine[shape(t)] for t in (661,6511,643,544)]==[651,2884,3284,1338]
    assert sum(x*schur(t,3) for t,x in genuine.items())==801996
    assert sum(x*schur(t,3) for t,x in pred[13].items())==801957
    assert (3**13+3**7)//2==798255 and 801996-798255==3741
    table('cyclic.csv',rows,write)
    table('rooted.csv',char,write)
    table('summary.csv',summary,write)
    print(len(rows)-1,'cyclic blocks,',len(char)-1,'rooted coefficients, all checks passed.')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--write',action='store_true',help='regenerate the three CSV files')
    check(ap.parse_args().write)
