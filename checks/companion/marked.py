"""Rebuild the one-fresh-letter calculation of Theorem 161.13 from scratch.
The target and all context rows live in a free bimodule before imposing
relations. Coordinates are triples (left unordered pair, symbol, right pair).
No rank computed modulo a prime is used as a test for non-membership.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations_with_replacement, product
from fractions import Fraction as Q
from math import gcd, lcm
from quartic import add, plus, times, linear, scale_primitive, basis, sym
from balanced import W

unit = ('','')
zero = ('','')
Z = {(unit,'z',unit):1}

def pair(a,b):
    return (a,b) if a<=b else (b,a)

@cache
def bprod(u,v):
    """The empty pair is 1. Every nonempty orbit sum counts both orders."""
    if u==unit: return (v,)
    if v==unit: return (u,)
    a,b=u
    c,d=v
    return pair(a+c,b+d),pair(a+d,b+c)

def context(u, p, v):
    return add(((i,z,j),c) for (a,z,b),c in p.items()
               for i in bprod(u,a) for j in bprod(b,v))

def mul(l, p, r=None):
    if r is None: r={unit:1}
    return add((w,c*s*t) for i,c in l.items() for j,s in r.items()
               for w,t in context(i,p,j).items())

def left(u,p):
    return mul(u,p)

def right(p,u):
    return mul({unit:1},p,u)

@cache
def root(w):
    """Write h(w) as a sum of Jordan products h(u) o h(v)."""
    assert len(w)>=2
    a,t=w[0],w[1:]
    if len(w)%2:
        terms=add(((w[i],w[i+1:]+w[:i]),(-1)**i) for i in range(len(w)))
    elif t==t[::-1]:
        terms={(a,t):1}
    elif w[0]==w[-1]:
        s=w[1:-1]
        terms=add([((a,a+s),1),((a,s+a),1),((a+a,s),-1)])
    else:
        terms=plus({(a,t):2}, times(-1,root(t+a)))
    expand=add((u+v,c) for (b,d),c in terms.items() for s,t in ((b,d),(d,b))
               for u in (s,s[::-1]) for v in (t,t[::-1]))
    assert expand==add([(w,4),(w[::-1],4)]), (w, expand)
    return terms

@cache
def L(w):
    return add([(('',w),Q(1,4)),(('',w[::-1]),Q(1,4))])

@cache
def lift(w):
    if len(w)==1:
        return {(unit,w+'z',unit):1}
    def term(t):
        a,b=t
        return plus(right(lift(a), L(b)),right(lift(b),L(a)),
                    times(-1,mul(L(a),Z,L(b))),times(-1,mul(L(b),Z,L(a))))
    return plus(left(L(w),Z),linear(root(w),term))

def seed(w):
    def term(t):
        a,b=t
        return plus(right(lift(a), L(b)),right(lift(b),L(a)),
                    times(-1,left(L(b),lift(a))),times(-1,left(L(a),lift(b))))
    return plus(left(L(w),Z),times(-1,right(Z,L(w))),linear(root(w),term))

def old_degree(w):
    return (w.count('x'),w.count('y'))

def sub(a,b):
    return tuple(i-j for i,j in zip(a,b))

@cache
def orbit(a,b):
    if min(a,b)<0:return ()
    return tuple((l,r) for i in range(a+b+1) for l in binary(i) for r in binary(a+b-i)
                 if l<=r and (l+r).count('x')==a)

@cache
def binary(n):
    return tuple(''.join(t) for t in product('xy',repeat=n))

def basis_old(a,b):
    """Independent fixed vectors for the quotient by fourth powers."""
    pivots={}
    for w in basis[a+b]:
        if old_degree(w)!=(a,b):continue
        p=sym(w)
        while p:
            k=max(p)
            if k in pivots:
                p=plus(p,times(-p[k],pivots[k]))
            else:
                pivots[k]=times(Q(1,p[k]),p)
                yield w
                break

def sides(a,b):
    for i,j in product(range(a+1),range(b+1)):
        yield from product(orbit(i,j),orbit(a-i,b-j))

def problem(a=6,b=4,target="xxxyxyxyyx"):
    symbols=['z','xz','yz']
    coordinates=[[(l,z,r) for l,r in sides(*sub((a,b),old_degree(z)))] for z in symbols]
    columns=sum(coordinates,[])
    ids={c:j for j,c in enumerate(columns)}
    assert len(ids)==len(columns)
    print('Bimodule widths:',list(map(len,coordinates)))
    counts=Counter()
    rows=[]
    for d in range(2,a+b):
        for i in range(max(0,d-b),min(a,d)+1):
            for v in basis_old(i,d-i):
                p,_=scale_primitive(seed(v))
                for l,r in sides(a-i,b-d+i):
                    row=context(l,p,r)
                    rows.append({ids[t]:z for t,z in row.items()})
                    counts[d]+=1
    q,factor=scale_primitive(seed(target))
    target_row={ids[t]:z for t,z in q.items()}
    print("Contexts by weight:",sorted(counts.items()))
    nnz=sum(len(r) for r in rows)
    print("Rows, lower nonzeros, target nonzeros, clearing factor:",
          len(rows),nnz,len(target_row),factor)
    if (a,b)==(6,4):
        assert list(map(len,coordinates))==[16862,7892,5292]
        assert [counts[j] for j in range(2,10)]==[7424,5536,1858,1016,270,112,23,6]
        assert W('yy',target)==-6
    return rows, target_row, columns

def solve(lower, target, columns, verbose=False):
    """Exact sparse integer elimination. Eliminate low occurrence columns
    first, leaving an affine system for the requested functional. Discard
    content gcds, and solve the pivots backwards over Q."""
    import heapq
    source=lower+[target]
    rhs=len(columns)
    mat=[r.copy() for r in source]
    mat[-1][rhs]=1
    incidence=[set() for _ in range(rhs+1)]
    for i,row in enumerate(mat):
        for c in row:incidence[c].add(i)
    heap=[(len(s),c) for c,s in enumerate(incidence[:-1]) if s]
    heapq.heapify(heap)
    stack=[]
    while heap:
        cost,j=heapq.heappop(heap)
        s=incidence[j]
        if len(s)!=cost:continue
        i=min(s,key=lambda i:(len(mat[i]),abs(mat[i][j]),i))
        row=mat[i]
        a=row[j]
        stack.append((j,row))
        for c in row:incidence[c].remove(i)
        mat[i]=None
        affected=set(row)
        for k in list(s):
            other=mat[k]
            b=other[j]
            g=gcd(a,b)
            f,t=a//g,b//g
            if f!=1:
                for c in other:other[c]*=f
            for c,z in row.items():
                v=other.get(c,0)-t*z
                if v==0:
                    incidence[c].remove(k)
                    del other[c]
                else:
                    if c not in other:incidence[c].add(k)
                    other[c]=v
            if other:
                if len(other)==1 and rhs in other:
                    raise ValueError("Rational dependence on lower contexts")
                g=gcd(*other.values())
                if g>1:
                    for c in other:other[c]//=g
        for c in affected:
            if c!=rhs and incidence[c]:
                heapq.heappush(heap,(len(incidence[c]),c))
        if len(heap)>8*rhs:
            heap=[(len(s),c) for c,s in enumerate(incidence[:-1]) if s]
            heapq.heapify(heap)
        if verbose and len(stack)%1000==0:
            print("Pivots",len(stack),"cost",cost,"length",len(row))
    assert all(not row for row in mat)
    sol={rhs:Q(-1)}
    for j,row in reversed(stack):
        z=sum(a*sol[c] for c,a in row.items() if c in sol)
        if z:sol[j]=-Q(z,row[j])
    del sol[rhs]
    witness,denom=scale_primitive(sol)
    def value(row):
        return sum(z*witness.get(j,0) for j,z in row.items())
    assert all(value(row)==0 for row in lower)
    val=value(target)
    assert val==denom and val>0
    print("Exact lower rank:",len(stack)-1)
    print("Integral functional support, target value:",len(witness),val)
    return witness,val

if __name__=="__main__":
    import sys
    lower,target,columns=problem()
    assert (len(lower),sum(map(len,lower)),len(target))==(16245,563679,122)
    if "--verify" in sys.argv:
        from pathlib import Path
        cert=Path(__file__).with_name("marked-witness.txt")
        witness=dict(tuple(map(int,line.split())) for line in cert.read_text().splitlines())
        assert all(0<=j<len(columns) for j in witness)
        def dot(r):
            return sum(z*witness.get(j,0) for j,z in r.items())
        assert not any(dot(row) for row in lower)
        assert dot(target)!=0
        print("Checked all context dot products. Target value:",dot(target))
    else:
        witness,val=solve(lower,target,columns,"--verbose" in sys.argv)
        if "--save" in sys.argv:
            from pathlib import Path
            cert=Path(__file__).with_name("marked-witness.txt")
            cert.write_text(''.join(f'{i} {z}\n' for i,z in sorted(witness.items())),encoding='ascii')
