"""Projected lower bounds supplied by the binary regular syzygies.
Use the Pluecker model for S_33(V) and quotient by all simple lowerings.
"""
from functools import cache
from itertools import product,combinations,permutations,combinations_with_replacement
from collections import Counter
from characters import shape,corners,contains
from polynomial import gauss,matrix_column

@cache
def words(mult):
    if min(mult)<0:return ()
    if sum(mult)==0:return ((),)
    return tuple((i,)+w for i,k in enumerate(mult) if k for w in words(mult[:i]+(k-1,)+mult[i+1:]))

@cache
def J(u):
    if len(u)==1:return ((u,),)
    out=set()
    for n in range(1,len(u)//2+1):
        for a in set(combinations(u,n)):
            b=tuple(sorted((Counter(u)-Counter(a)).elements()))
            for x in J(a):
                for y in J(b):
                    out.add(tuple(sorted(v+w for v in x for w in y))+
                            tuple(sorted(w+v for v in x for w in y)))
    return tuple(out)

@cache
def normalize(label):
    if (0,3) in label and (1,2) in label:
        v=list(label)
        v.remove((0,3));v.remove((1,2))
        return matrix_column((k,c*d) for a,b,c in [((0,2),(1,3),1),((0,1),(2,3),-1)]
            for k,d in normalize(tuple(sorted(v+[a,b]))).items())
    return {label:1}

def all_basis(w):
    for L in combinations_with_replacement(combinations(range(len(w)),2),3):
        if (0,3) in L and (1,2) in L:continue
        used=Counter(sum(L,()))
        for t in words(tuple(v-used[i] for i,v in enumerate(w))):
            yield L,t

def down(L,t,j):
    for i,ab in enumerate(L):
        if j in ab and j+1 not in ab:
            d=tuple(x+int(x==j) for x in ab)
            for u,c in normalize(tuple(sorted(L[:i]+(d,)+L[i+1:]))).items():
                yield (u,t),c
    for k,i in enumerate(t):
        if i==j:yield (L,t[:k]+(i+1,)+t[k+1:]),1

def check(w,prime=101):
    basis={x:k for k,x in enumerate(all_basis(w))}
    P={}
    def insert(entries):
        r=matrix_column((basis[q],v) for q,v in entries)
        gauss({j:v%prime for j,v in r.items() if v%prime},P,prime)
    lower=[]
    for j in range(len(w)-1):
        u=w[:j]+(w[j]+1,w[j+1]-1)+w[j+2:]
        for L,t in all_basis(u):insert(down(L,t,j))
        lower.append(len(P))
    # By one-box branching the multiplicity of w in S_33 times seven
    # tensor letters is the number of standard skew tableaux of w/33.
    # Equality guarantees that the simple lowering span lifts without
    # a rank loss, so the gains after projection are rational lower bounds.
    @cache
    def paths(t):
        if not contains(t,(3,3)):return 0
        if t==(3,3):return 1
        return sum(paths(v) for v in corners(t))
    assert len(basis)-len(P)==paths(w)
    gains=[]
    for m in range(3):
        old=len(P)
        for a in range(m+1):
            b=m-a
            inv=(w[0]-4-a,w[1]-4-b)+w[2:]
            if min(inv)<0:continue
            ind=tuple(i for i,n in enumerate(inv) for _ in range(n))
            for q in J(ind):
                def images():
                    for h in words((a,b)):
                        for c,z in (((1,0),1),((0,1),-1)):
                            for y in q:
                                yield (((0,1),)*3,h+c+y),z
                                yield (((0,1),)*3,y+c+h),-z
                insert(images())
        gains.append(len(P)-old)
    print("Content",w,"dimension",len(basis),"lowering ranks",lower,
          "gains by m=0,1,2",gains,"total",sum(gains))
    return sum(gains)
if __name__=='__main__':
    for w,k in [(661,12),(643,9),(544,4),(6511,15)]:
        assert check(shape(w))==k
