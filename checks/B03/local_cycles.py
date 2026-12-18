"""Low-degree unrooted Jordan relations used in centroid.py.
The sextic cycle is reconstructed by exact arithmetic from the kernel in
seven flags, independent of any tabulation of it. No private data inputs.
"""
import itertools as it
from functools import cache
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import gcd,lcm
from polynomial import gauss

def order(t):
    if isinstance(t,int):return (t,)
    return order(t[0])+order(t[1])

def sort(a):
    return tuple(sorted(a,key=order))

def node(a,b):
    return sort((a,b))

def relab(t,f):
    if isinstance(t,int):return f[t]
    return node(relab(t[0],f),relab(t[1],f))

def pointing(point,arms):
    return point,sort(arms)

def act(term,f):
    u,v=term
    return pointing(relab(u,f),[relab(x,f) for x in v])

def reduce_to_root(i,a,b):
    # Reroot the unrooted trivalent tree (i,a,b) at 0.
    u,v,w=sorted((i,a,b),key=lambda r:min(order(r)))
    while u!=0:
        x,y=sorted(u,key=lambda r:min(order(r)))
        u,v,w=x,y,node(v,w)
    return order_code(node(v,w))

def order_code(tree):
    return str(tree)

def pairings(arms):
    x,y,z,t=arms
    return [(node(x,y),node(z,t)),(node(x,z),node(y,t)),(node(x,t),node(y,z))]

def norm(v):
    v={k:z for k,z in v.items() if z}
    if not v:return {}
    scale=lcm(*(z.denominator for z in v.values()))
    d=gcd(*(int(z*scale) for z in v.values()))
    k=min(v,key=str)
    return {a:int(z*scale)//d*(1 if v[k]>0 else -1) for a,z in v.items()}

def combine(terms):
    out=Counter()
    for w,z in terms:out[w]+=z
    return {w:z for w,z in out.items() if z}

def expand(cyc):
    return combine((reduce_to_root(i,a,b),z) for (i,arms),z in cyc.items() for a,b in pairings(arms))

def qsplit(A,B):
    out=Counter()
    for X,Y,c in ((A,B,1),(B,A,-1)):
        for i in range(3):
            a=X[i]
            bc=node(X[(i+1)%3],X[(i+2)%3])
            out[pointing(bc,[a,*Y])]+=c
            out[pointing(a,[bc,*Y])]-=c
    return out

def checks(t):
    assert not expand(t)
    f=combine((sort((a,*b)),z) for (a,b),z in t.items())
    assert not f

def corollas7():
    F=tuple(range(7))
    for x,y in it.combinations(F,2):
        rest=tuple(z for z in F if z!=x and z!=y)
        for a in rest:
            yield sort((node(node(x,y),a),*(w for w in rest if w!=a)))
        for a,b in it.combinations(rest,2):
            if a>x:
                yield sort((node(x,y),node(a,b),*(w for w in rest if w!=a and w!=b)))

def sign(t):
    return (-1)**sum(x>y for j,x in enumerate(t) for y in t[j+1:])

def alternating7():
    perm=[(a+b,sign(a)) for a in it.permutations(range(3)) for b in it.permutations(range(3,7))]
    covered=set()
    for g in corollas7():
        for a in g:
            t=pointing(a,[x for x in g if x!=a])
            if t in covered:continue
            v=Counter()
            for f,y in perm:
                w=act(t,f)
                covered.add(w)
                v[w]+=y
            if not any(v.values()):continue
            # Project from pointing permutations to the augmentation module.
            yield norm(combine((pointing(i,[j for j in (a,*bs) if j!=i]),z*(4 if a==i else -1))
                       for (a,bs),z in v.items() for i in (a,*bs)))

def inject(vec,pivots):
    data={str(t):z for t,z in vec.items()}
    n=len(pivots)
    gauss(data,pivots)
    return len(pivots)>n

@cache
def sextic():
    import sympy as sy
    code=[]
    pivots={}
    for y in alternating7():
        if inject(y,pivots):code.append(y)
    exp=[expand(y) for y in code]
    words=sorted(set().union(*exp))
    mat=sy.Matrix([[v.get(w,0) for v in exp] for w in words])
    vs=[]
    for u in mat.nullspace():
        m=norm(combine((j,Q(int(c.p),int(c.q))*z) for c,col in zip(u,code) for j,z in col.items()))
        checks(m)
        vs.append(m)
    old={}
    for i,j in it.combinations(range(7),2):
        rest=[x for x in range(7) if x not in (i,j)]
        for a,b in it.combinations(rest,2):
            q=qsplit(((i,j),a,b),tuple(x for x in rest if x not in (a,b)))
            checks(q)
            inject(q,old)
    assert len(old)==210
    # Pick a short lift linearly independent of old quintics.
    candidates=[norm(combine((k,z*c) for c,t in zip(w,vs) for k,z in t.items()))
                for w in it.product(range(-4,5),repeat=len(vs)) if any(w)]
    for x in sorted(candidates,key=lambda t:(len(t),sum(map(abs,t.values())))):
        if inject(x,old):
            checks(x)
            for A in it.combinations(range(7),3):
                f=A+tuple(i for i in range(7) if i not in A)
                y={act(t,f):z for t,z in x.items()}
                checks(y)
                inject(y,old)
            assert len(old)==225
            return x
    raise ValueError("Missing primitive sextic")

if __name__=="__main__":
    v={}
    for a,b in it.combinations(range(1,6),2):
        q=qsplit((0,a,b),tuple(i for i in range(1,6) if i not in (a,b)))
        checks(q)
        inject(q,v)
    assert len(v)==10
    t=sextic()
    print("Six flags: 10 quintics. Seven flags: 210 old + 15 new.")
    print("Pointed terms of the signed lift:",len(t),"coefficient norm",sum(map(abs,t.values())))
    print(list(t.items())[:4])
