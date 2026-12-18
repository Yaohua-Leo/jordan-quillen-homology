"""Direct low-arity check of the adjoint third Chevalley--Eilenberg group.

Chain bases here use labelled trees, not Specht multiplicity spaces.
All Jordan and symbol relations and the highest weight spaces are reduced
over the rationals. Both boundary ranks are certified by prime-field
lower bounds in the same rational bases. No Jordan character data are read.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import gcd, lcm
import sys
if not __debug__:raise SystemExit("Use without -O.")
prime=101

@cache
def partitions(S,r):
    """Unordered partitions in increasing order of first element."""
    if r==1:return ((S,),) if S else ()
    if r<1 or len(S)<r:return ()
    return tuple((A,)+c for i in range(1,len(S)-r+2)
                 for t in combinations(S[1:],i-1) for A in ((S[0],)+t,)
                 for c in partitions(tuple(j for j in S if j not in A),r-1))

def first(x):
    while isinstance(x,tuple):x=x[0]
    return x

def times(x,y):return (x,y) if first(x)<first(y) else (y,x)

@cache
def trees(S):
    if len(S)==1:return (S[0],)
    return tuple((x,y) for a,b in partitions(S,2) for x in trees(a) for y in trees(b))

@cache
def labels(x):
    if isinstance(x,int):return (x,)
    return tuple(sorted(labels(x[0])+labels(x[1])))

def combination(values):
    z=Counter()
    for key,n in values:z[key]+=n
    return {k:v for k,v in z.items() if v}

def echelon(basis,relations):
    """Return the normal form of every monomial and the free basis."""
    positions={w:i for i,w in enumerate(basis)}
    piv={}
    for rel in relations:
        row={positions[t]:Q(n) for t,n in rel.items() if n}
        while row:
            j=max(row)
            q=row.pop(j)
            if j not in piv:
                piv[j]={k:-x/q for k,x in row.items()}
                break
            for k,a in piv[j].items():
                v=row.get(k,0)+a*q
                if v:row[k]=v
                else:row.pop(k,None)
    free=[t for j,t in enumerate(basis) if j not in piv]
    normal={}
    for j,t in enumerate(basis):
        normal[t]=(combination((u,a*b) for k,a in piv[j].items()
                               for u,b in normal[basis[k]].items()) if j in piv else {t:1})
    return tuple(free),normal

def jordan_relations(S):
    for x,y in partitions(S,2):
        for A,B in [(x,y),(y,x)]:
            for z in jordan_relations(A):
                for b in trees(B):
                    yield {times(t,b):v for t,v in z.items()}
    for sets in partitions(S,4):
        for h in product(*(trees(v) for v in sets)):
            for j,d in enumerate(h):
                x,y,z=[t for i,t in enumerate(h) if i!=j]
                row=Counter()
                for a,b,c in ((x,y,z),(y,z,x),(z,x,y)):
                    row[times(times(a,b),times(c,d))]+=1
                    row[times(c,times(times(a,b),d))]-=1
                yield row

@cache
def jordan(S):return echelon(trees(S),jordan_relations(S))

def normal(t):return jordan(labels(t))[1][t]
def cyclic_rows(S):
    for sets in partitions(S,3):
        for a,b,c in product(*(jordan(v)[0] for v in sets)):
            row=Counter()
            for x,y,z in ((a,b,c),(b,c,a),(c,a,b)):
                for t,q in normal(times(x,y)).items():
                    row[times(t,z)]+=q*(1 if first(t)<first(z) else -1)
            yield row
@cache
def symbols(S):
    basis=tuple((a,b) for U,V in partitions(S,2)
                for a in jordan(U)[0] for b in jordan(V)[0])
    return echelon(basis,cyclic_rows(S))
def symbol(a,b):
    t=times(a,b)
    h=1 if first(a)<first(b) else -1
    return {w:h*c for w,c in symbols(labels(t))[1][t].items()}

# External Cartan weights are halved. 0 denotes h, not a trivial factor.
lie={(1,0):(-2,1),(0,1):(2,1),(-1,0):(2,-1),(0,-1):(-2,-1),
     (1,-1):(1,0),(-1,1):(-1,0)}
metric={(1,-1):2,(-1,1):2,(0,0):4}
def inner(a,b,t):
    return combination((w,s*n) for u,v,s in [(a,b,1),(b,a,-1)]
                       for w,n in normal(times(u,times(v,t))).items())
@cache
def bracket(A,B):
    i,a=A
    j,b=B
    out=Counter()
    if i is None:
        u,v=a
        if j is None:
            x,y=b
            for t,h in inner(u,v,x).items():
                for w,z in symbol(t,y).items():out[None,w]+=h*z
            for t,h in inner(u,v,y).items():
                for w,z in symbol(x,t).items():out[None,w]+=h*z
        else:
            for t,h in inner(u,v,b).items():out[j,t]+=h
    elif j is None:
        return {t:-z for t,z in bracket(B,A).items()}
    else:
        if (i,j) in lie:
            s,h=lie[i,j]
            for t,q in normal(times(a,b)).items():out[h,t]+=s*q
        if (i,j) in metric:
            for t,q in symbol(a,b).items():out[None,t]+=metric[i,j]*q
    return {k:v for k,v in out.items() if v}

@cache
def highest(r):
    """Integral lifts of the kernel of raising from weight 2 to weight 4."""
    marks=[z for z in product((1,0,-1),repeat=r) if sum(z)==1]
    equations={}
    for z in marks:
        for i,j in enumerate(z):
            if j==1:continue
            h=z[:i]+(j+1,)+z[i+1:]
            equations.setdefault(h,{})[z]=-2 if j==0 else 1
    free,T=echelon(marks,equations.values())
    assert len(free)==(0,1,1,3,6)[r]
    return [{z:T[z][t] for z in marks if t in T[z]} for t in free]

def adjoint(S,q):
    for subsets in partitions(S,q):
        for kinds in product((0,1),repeat=q):
            W=sum(kinds)
            if not W:continue
            choices=[(jordan if mark else symbols)(T)[0] for T,mark in zip(subsets,kinds)]
            for ts in product(*choices):
                for h in highest(W):
                    row={}
                    for colors,c in h.items():
                        it=iter(colors)
                        row[tuple((next(it) if flag else None,t)
                                  for t,flag in zip(ts,kinds))]=c
                    yield row
def boundary(v):
    out=Counter()
    for z,n in v.items():
        for i,j in combinations(range(len(z)),2):
            # Place the bracket in position i after moving it past i factors.
            c=n if j%2 else -n
            for t,h in bracket(z[i],z[j]).items():
                out[z[:i]+(t,)+z[i+1:j]+z[j+1:]]+=c*h
    return {k:z for k,z in out.items() if z}
def modular(c):
    c=Q(c)
    return c.numerator*pow(c.denominator,-1,prime)%prime

def rank_image(S,q):
    ids={}
    piv={}
    dim=0
    for v in adjoint(S,q):
        dim+=1
        z=boundary(v)
        if q==4:assert not boundary(z)
        row={ids.setdefault(t,len(ids)):modular(a) for t,a in z.items() if modular(a)}
        while row:
            i=min(row)
            a=row[i]
            if i not in piv:
                inv=pow(a,-1,prime)
                piv[i]={j:(inv*b)%prime for j,b in row.items()}
                break
            for j,b in piv[i].items():
                x=(row.get(j,0)-a*b)%prime
                if x:row[j]=x
                else:row.pop(j,None)
    return dim,len(piv)

def check():
    numbers=[]
    for n in range(3,7):
        S=tuple(range(n))
        b,r=rank_image(S,3)
        c,s=rank_image(S,4)
        print('input, C3, C4, rank d3, rank d4, residual:',n,b,c,r,s,b-r-s,flush=True)
        assert s+r==b
        numbers.append((n,b,c,r,s))
    for n in range(1,6):
        S=tuple(range(n))
        print('J and B',n,len(jordan(S)[0]),len(symbols(S)[0]))
    return numbers
if __name__=='__main__':check()
