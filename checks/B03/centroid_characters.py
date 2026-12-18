"""Recompute unrooted tree and centroid multiplicities from cycle indices.
The low-arity Jordan characters are those in Dotsenko--Hentzel, Prop. 4.2.
Matrix ranks do not follow from these width calculations.
"""
from math import prod, factorial
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from characters import parts,shape,transpose,specht,corners,contains

P={
1:{1:1},2:{2:1},3:{3:1,21:1},
4:{211:1,22:2,31:1,4:1},
5:{2111:1,221:3,311:2,32:3,41:2,5:1},
6:{21111:1,2211:3,222:4,3111:4,321:8,33:1,411:4,42:6,51:2,6:1},
7:{211111:1,22111:4,2221:7,31111:5,3211:16,322:12,331:9,
   4111:8,421:18,43:7,511:6,52:8,61:3,7:1}}
MAX=14

@cache
def zeta(rho):
    return prod(k**n*factorial(n) for k,n in Counter(rho).items())

@cache
def rim(lam,k):
    # Replace a bead of the beta-set by the empty site k steps earlier.
    ell=len(lam)
    beta=[x+ell-1-i for i,x in enumerate(lam)]
    out=[]
    for j,a in enumerate(beta):
        if a<k or a-k in beta:continue
        b=sorted(beta[:j]+[a-k]+beta[j+1:],reverse=True)
        nu=tuple(z for i,x in enumerate(b) if (z:=x-ell+1+i)>0)
        out.append((nu,(-1)**(b.index(a-k)-j)))
    return tuple(out)

@cache
def chi(lam,rho):
    if not rho:return int(not lam)
    if rho[0]==1:return specht(lam)
    return sum(s*chi(mu,rho[1:]) for mu,s in rim(lam,rho[0]))

def mul(A,B):
    out=Counter()
    for x,a in A.items():
        n=MAX-sum(x)
        for y,b in B.items():
            if sum(y)<=n:out[tuple(sorted(x+y,reverse=True))]+=a*b
    return out

def add(*args):
    out=Counter()
    for c,A in args:
        for x,z in A.items():out[x]+=z*c
    return {x:z for x,z in out.items() if z}

def pleth(lam,base):
    lam=shape(lam)
    terms=[]
    for rho in parts(sum(lam)):
        c=chi(lam,rho)
        if not c:continue
        u={():Q(1)}
        for j in rho:u=mul(u,{tuple(a*j for a in x):y for x,y in base.items() if sum(x)*j<=MAX})
        terms.append((Q(c,zeta(rho)),u))
    return add(*terms)

def jordan(j):
    return {r:Q(sum(c*chi(shape(lam),r) for lam,c in P[j].items()),zeta(r)) for r in parts(j)}

def multiplicity(lam,obj):
    n=sum(lam)
    s=sum(y*chi(lam,x) for x,y in obj.items() if sum(x)==n)
    assert s.denominator==1
    return int(s)

@cache
def centroid(n):
    a=(n-1)//2
    B=add(*((1,jordan(i)) for i in range(1,a+1)))
    edge=pleth(2,jordan(n//2)) if n%2==0 else {}
    return (pleth(3,B),edge,pleth(41,B),add(*[(1,pleth(i,B)) for i in (51,33,511)]))

@cache
def tree():
    leaf={(1,):Q(1)}
    T=leaf
    for _ in range(MAX-1):T=add((1,leaf),(1,pleth(2,T)))
    tbar=add((1,T),(-1,leaf))
    return (add((1,pleth(3,T)),(-1,pleth(11,tbar))),pleth(41,T))

def widths(lam):
    return tuple(multiplicity(lam,m) for m in centroid(sum(lam)))

def candidates(n):
    return [p for p in parts(n) if all(3<=len(u)<=n-6 and u[0]<=n-5 and
            (n<12 or len(u)!=3 or u[2]!=1 or u==shape(661)) for u in corners(p))]

def check():
    for j in P:
        assert sum(c*specht(shape(s)) for s,c in P[j].items())==[0,1,1,3,11,55,330,2345][j]
    for n in range(10,15):
        data=[(widths(p),p) for p in candidates(n)]
        print("Flags",n,"corner filter",len(data),"largest degree-one block",max(data,key=lambda x:x[0][2]))
    for label,pivot,zero,one,two in [(43331,2313,5316,22844,25980),
             (43322,2877,6587,28057,31593),(433211,4989,10913,43807,47908)]:
        a,e,b,c=widths(shape(label))
        print(label,"before cancelling supplied edge pivots:",a,e,b,c)
        assert (a+e-pivot,b-pivot,c)==(zero,one,two)
    t,f=tree()
    assert (t[(1,)*11]*factorial(11),f[(1,)*11]*factorial(11))==(34459425,75675600)
    for p in (6611,644,4411,4331,533,5431,432211):
        print(p,widths(shape(p)))
if __name__=='__main__':check()
