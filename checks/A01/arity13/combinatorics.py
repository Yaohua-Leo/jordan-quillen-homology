"""Partitions, tableaux, the hook formulas and Frobenius characteristics.
All character arithmetic is over the rational numbers.
"""
from collections import Counter
from functools import cache
from itertools import product
from fractions import Fraction as Q
from math import factorial, comb, gcd, prod

if not __debug__:
    raise SystemExit("Run without -O")

@cache
def parts(n, bound=100):
    if n == 0:
        return ((),)
    return tuple((k,)+t for k in range(min(n,bound),0,-1) for t in parts(n-k,k))

def shape(s):
    return tuple(map(int,str(s)))

def transpose(lam):
    return tuple(sum(i>=j for i in lam) for j in range(1,max(lam,default=0)+1))

def corners(lam):
    return tuple(tuple(z for z in lam[:i]+(x-1,)+lam[i+1:] if z)
                 for i,x in enumerate(lam) if (lam+(0,))[i+1]<x)

def contains(lam, mu):
    return len(lam)>=len(mu) and all(a>=b for a,b in zip(lam,mu))

def horizontal(lam,mu):
    return contains(lam,mu) and all(a>=b for a,b in zip(mu+(0,),lam[1:]))

def hooks(lam):
    t=transpose(lam)
    return prod(r-j+t[j]-i-1 for i,r in enumerate(lam) for j in range(r))

def specht(lam):
    return factorial(sum(lam))//hooks(lam)

def schur(lam,d):
    return prod(d+j-i for i,r in enumerate(lam) for j in range(r))//hooks(lam)

def determinant(rows):
    rows = [[Q(z) for z in r] for r in rows]
    result = 1
    for j in range(len(rows)):
        i=next((i for i in range(j,len(rows)) if rows[i][j]),None)
        if i is None:return 0
        if i!=j:
            rows[i],rows[j]=rows[j],rows[i]
            result=-result
        p=rows[j][j]
        result*=p
        for r in rows[j+1:]:
            if r[j]:
                f=r[j]/p
                for k in range(j,len(r)):r[k]-=f*rows[j][k]
    assert result.denominator==1
    return int(result)

@cache
def tableaux(lam):
    """A standard tableau is encoded by the box occupied by each label."""
    if not lam:return ((),)
    return tuple(t+((i,r-1),) for i,r in enumerate(lam) if r>(lam+(0,))[i+1]
                 for t in tableaux(tuple(x for x in lam[:i]+(r-1,)+lam[i+1:] if x)))

@cache
def moves(g):
    a=list(g)
    ops=[]
    for i in reversed(range(len(g))):
        j=a.index(i)
        for k in range(j,i):
            a[k],a[k+1]=a[k+1],a[k]
            ops.append(k)
    # Sorting swapped adjacent positions on the right of g. Thus
    # g = s_last ... s_first, and the first swap acts first on a column.
    return tuple(ops)

@cache
def rooted(s,p):
    if s+p==1:return ('s' if s else 'p',)
    res=set()
    for a,b in product(range(s+1),range(p+1)):
        if not 0<a+b<s+p:continue
        for L,R in product(rooted(a,b),rooted(s-a,p-b)):
            res.add(tuple(sorted((L,R),key=str)))
    return tuple(sorted(res,key=str))


# Low Jordan multiplicities. The program arms.py verifies them from the
# defining relations and the independent associative word expansions.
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
    return (pleth(3,B),edge,pleth(41,B),add(*[(1,pleth(i,B)) for i in (51,33,511,4111)]))


def widths(lam):
    return tuple(multiplicity(lam,m) for m in centroid(sum(lam)))

def partition_name(lam):
    return '-'.join(map(str,lam))

def parse_partition(name):
    result=tuple(map(int,name.split('-')))
    assert result in parts(sum(result))
    return result
