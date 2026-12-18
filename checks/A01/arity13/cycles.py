"""Integral attaching cycles for the cyclic Jordan presentation.
The six and seven positions are numbered from zero. No nullspace
choices enter the definitions.
"""
import itertools as it
from functools import cache
from collections import Counter, defaultdict

from math import gcd,lcm
if not __debug__:raise SystemExit("Run without -O.")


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

def sign(t):
    return (-1)**sum(x>y for j,x in enumerate(t) for y in t[j+1:])


def sextic_seed():
    a,b,c,d,e,f,g=range(7)
    ad=node(a,d)
    bd=node(b,d)
    yield  2,pointing(node(ad,b),(c,e,f,g))
    yield -2,pointing(a,(node(bd,c),e,f,g))
    yield -6,pointing(ad,(node(b,e),c,f,g))
    yield  3,pointing(a,(node(b,node(d,e)),c,f,g))

@cache
def sextic():
    out=Counter()
    for alpha in it.permutations(range(3)):
        for beta in it.permutations(range(3,7)):
            for scale,t in sextic_seed():
                out[act(t,alpha+beta)]+=scale*sign(alpha)
    assert all(s%12==0 for s in out.values())
    z={k:v//12 for k,v in out.items() if v}
    assert len(z)==156 and max(map(abs,z.values()))==1
    checks(z)
    return z

def matrix_column(ts, entries=4):
    a=Counter()
    for i,z in ts:a[i]+=z
    return {i:z for i,z in a.items() if z}

def gauss(v,pivots,prime=None):
    """Use primitive integer rows if no prime is supplied."""
    while v:
        j=max(v)
        if j not in pivots:
            if prime:
                inv=pow(v[j],-1,prime)
                v={c:y*inv%prime for c,y in v.items() if y%prime}
            pivots[j]=v
            return
        b=pivots[j]
        a=v[j]
        if prime:
            for col,x in b.items():
                u=(v.get(col,0)-a*x)%prime
                if u:v[col]=u
                else:v.pop(col,None)
        else:
            d=b[j]
            g=gcd(a,d)
            v=matrix_column([(i,(d//g)*z) for i,z in v.items()]+
                            [(i,-(a//g)*z) for i,z in b.items()])
            common=gcd(*v.values())
            if common>1:v={i:z//common for i,z in v.items()}

def inject(vec,pivots):
    data={str(t):z for t,z in vec.items()}
    n=len(pivots)
    gauss(data,pivots)
    return len(pivots)>n


def check_local():
    v={}
    for a,b in it.combinations(range(1,6),2):
        q=qsplit((0,a,b),tuple(i for i in range(1,6) if i not in (a,b)))
        checks(q)
        inject(q,v)
    assert len(v)==10
    old={}
    for i,j in it.combinations(range(7),2):
        rest=[x for x in range(7) if x not in (i,j)]
        for a,b in it.combinations(rest,2):
            q=qsplit(((i,j),a,b),tuple(x for x in rest if x not in (a,b)))
            checks(q)
            inject(q,old)
    assert len(old)==210
    z=sextic()
    for A in it.combinations(range(7),3):
        g=A+tuple(i for i in range(7) if i not in A)
        y={act(t,g):s for t,s in z.items()}
        checks(y)
        inject(y,old)
    assert len(old)==225
    print('Local cycle ranks over Q: 10, 210, 225. Seven-flag seed terms:',len(z))

if __name__=='__main__':check_local()
