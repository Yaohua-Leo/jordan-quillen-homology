"""Character checks for the two discrepancies. Pure Python 3, integer arithmetic.

The exterior product keeps homological degree. A separate logarithmic
recurrence computes its specialization at -1 and solves the predicted
character equations. No differential rank is inferred from this script.
"""
from collections import Counter
from functools import cache
from pathlib import Path
from math import comb,gcd
import csv

if not __debug__:raise SystemExit('Run without -O.')
HOME=Path(__file__).resolve().parent
LIMIT=20

@cache
def counts(a,b):
    n=a+b
    assert n>0
    def fixed(k):
        # A permutation with k fixed points and the rest transpositions.
        return sum(comb(k,j)*comb((n-k)//2,(a-j)//2)
                   for j in range(min(k,a)+1) if (a-j)%2==0)
    p=fixed(n%2)
    rotations=0
    for i in range(n):
        d=gcd(i,n)
        if a*d%n==0:rotations+=comb(d,a*d//n)
    assert rotations%n==0
    necklaces=rotations//n
    fixed_necklaces=p if n%2 else (p+fixed(2))//2
    d=comb(n,a)
    assert (d+p)%2==0 and (d-p-necklaces+fixed_necklaces)%2==0
    return (d+p)//2,(d-p-necklaces+fixed_necklaces)//2

def recurrence(predict):
    # Tables indexed by content (a,b), each row a Laurent polynomial in t.
    weights={}
    F={(0,0):Counter({0:1})}
    for n in range(1,LIMIT+1):
        for a in range(n+1):
            b=n-a
            row=Counter()
            for (i,j),(u,v) in weights.items():
                if i>a or j>b or not (u or v):continue
                bound=min(a//i if i else n,b//j if j else n)
                for r in range(1,bound+1):
                    for k,c in F[a-r*i,b-r*j].items():
                        z=-(i+j)*c
                        row[k]+=z*(u+v)
                        row[k-r]+=z*u
                        row[k+r]+=z*u
            assert all(x%n==0 for x in row.values())
            row=Counter({k:x//n for k,x in row.items() if x})
            if predict:u,v=row[1]-row[2]+int(n==1),row[0]-row[1]
            else:u,v=counts(a,b)
            weights[a,b]=u,v
            row[-1]-=u
            row[1]-=u
            row[0]-=u+v
            if predict:
                assert row[1]-row[2]==-int(n==1) and row[0]==row[1]
            F[a,b]=Counter({k:x for k,x in row.items() if x})
    return weights,F

def exterior():
    # A monomial is (total degree, x count, external half weight, CE length).
    E=Counter({(0,0,0,0):1})
    def get(n,a,t):
        return tuple(E[n,a,t,j]-E[n,a+1,t,j]-E[n,a,t+1,j]+E[n,a+1,t+1,j]
                     for j in range(1,n+1))
    table={}
    for n in range(1,LIMIT+1):
        for a in range(n+1):
            u,v=counts(a,n-a)
            for t,r in ((1,u),(0,u+v),(-1,u)):
                if not r:continue
                for (w,b,h,j),c in list(E.items()):
                    for ell in range(1,min((LIMIT-w)//n,r)+1):
                        E[w+n*ell,b+a*ell,h+t*ell,j+ell]+=c*comb(r,ell)
        if n in (11,14,19):table[19,n]=get(19,10,1)
        if n in (12,20):table[20,n]=get(20,10,0)
    return E,table

def thirteen():
    path=HOME/'arity13'/'data'/'rooted.csv'
    with path.open(encoding='ascii') as f:rows=list(csv.DictReader(f))
    diff={}
    for row in rows:
        x=int(row['Jordan'])-int(row['KM_prediction'])
        assert x==int(row['adjoint_H3'])
        if x:diff[row['partition']]=x
    assert diff=={'6-6-1':1,'6-5-1-1':1,'6-4-3':1,'5-4-4':1}
    assert all(len(a.split('-'))>2 for a in diff)
    print('Stable discrepancies through arity 13:',diff)

def residue(A,I):
    # Equation (7) of Dotsenko and Hentzel, with input weight q.
    T=Counter({(0,0):1})
    for m in range(1,20):
        a=sum(counts(i,m-i)[0] for i in range(m+1))
        for e in (-1,1):
            for (n,h),v in list(T.items()):
                for r in range(1,min(a,(19-n)//m)+1):
                    T[n+m*r,h+e*r]+=v*(-1)**r*comb(a,r)
    res=[T[n,-1]-T[n,-2]+2*(T[n-1,0]-T[n-1,-1]) for n in range(20)]
    assert res==[0]*19+[2]
    for n in range(20):
        assert sum(A[i,n-i] for i in range(n+1))+2*sum(I[i,n-i-1] for i in range(n))==res[n]
    print('Dotsenko-Hentzel residue, weights 0 through 19:',res)

def check():
    thirteen()
    ordinary,F=recurrence(False)
    predicted,_=recurrence(True)
    differences={(a,b):u-predicted[a,b][0] for (a,b),(u,v) in ordinary.items()
                 if a+b<=19 and u!=predicted[a,b][0]}
    assert differences=={(9,10):-1,(10,9):-1}
    for ab,x,y in [((10,9),46252,46253),((9,10),46252,46253),((11,8),37854,37854)]:
        assert ordinary[ab][0]==x and predicted[ab][0]==y
    assert [sum(d[i,19-i][0] for i in range(20)) for d in (ordinary,predicted)]==[262656,262658]
    print('Two-letter differences through degree 19:',differences)
    E,table=exterior()
    summed=Counter()
    for (w,a,h,j),z in E.items():summed[a,w-a,h]+=(-1)**j*z
    assert {k:v for k,v in summed.items() if v}=={
        (a,b,h):c for (a,b),row in F.items() for h,c in row.items()}
    A=Counter({k:row[1]-row[2] for k,row in F.items()})
    I=Counter({k:row[0]-row[1] for k,row in F.items()})
    residue(A,I)
    assert {k:v for k,v in I.items() if v}=={(0,0):1,(10,10):-1}
    assert {k:v for k,v in A.items() if v and sum(k)<=19}=={
        (1,0):-1,(0,1):-1,(9,10):1,(10,9):1}
    assert [sum(F[i,19-i][h] for i in range(20)) for h in range(3)]==[-1292,-1292,-1294]
    for a,b in F:
        if a+b<=19:
            assert A[a,b]+I[a-1,b]+I[a,b-1]==-differences.get((a,b),0)
    print('Adjoint Euler term at 19: x^10 y^9 + x^9 y^10.')
    print('Invariant Euler term at 20: -x^10 y^10.')
    for key,v in table.items():
        print('Weight and cutoff',key,'chain dimensions',v[:13])
        assert not any(v[12:])
    assert table[19,19][:12]==(8398,119681,588131,1507151,2319121,2277147,
                               1459114,606397,157340,23324,1628,33)
    assert table[20,20][:12]==(7908,77016,334916,825707,1275332,1294581,
                               878882,397093,116187,20728,1967,66)
    assert table[20,12][:12]==(0,19552,200726,682651,1201878,1277667,
                               877490,397093,116187,20728,1967,66)
    for n,sign in ((19,1),(20,-1)):
        assert sum((-1)**j*c for j,c in enumerate(table[n,n],1))==sign
    assert comb(20,10)-comb(20,9)==comb(19,9)-comb(19,8)==16796
    print('The binomial product and logarithmic recurrence agree in all contents through 20.')
if __name__=='__main__':check()
