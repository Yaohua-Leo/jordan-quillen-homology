"""Verify the scalar moment calculation and the integral attaching cycle.
Run python -B verify.py, with SymPy available and assertions enabled.
Use --rebuild to reconstruct the integral cycle instead of reading it.
"""
from pathlib import Path
import json,sys
from math import gcd
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import combinations,product
from functools import cache
import sympy as sy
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

def add(*terms):
    return matrix_column((k,a*b) for a,t in terms for k,b in t.items())

def mon(*terms):
    if not terms:return {():1}
    return matrix_column((i+j,x*y) for i,x in terms[0].items() for j,y in mon(*terms[1:]).items())

def treeword(t):
    return t if isinstance(t,str) else treeword(t[0])+treeword(t[1])

@cache
def L(t):
    if isinstance(t,str):return {(t,):1}
    if all(isinstance(x,str) for x in t):return {(''.join(sorted(t)),):1}
    u,c=t
    if isinstance(u,str):u,c=c,u
    a,b=u
    return add((1,mon(L(u),L(c))),(1,mon(L((b,c)),L(a))),(1,mon(L((a,c)),L(b))),
               (-1,mon(L(b),L(c),L(a))),(-1,mon(L(a),L(c),L(b))))

def relation(a,b,c):
    res={}
    for x,y,z in ((a,b,c),(b,c,a),(c,a,b)):
        res=add((1,res),(1,mon(L((x,y)),L(z))),(-1,mon(L(z),L((x,y)))))
    return res

if not __debug__:raise SystemExit('Run without -O.')
x,y='x','y'
xx,xy,yy=(x,x),(x,y),(y,y)
xxx=(xx,x)
triples=[(x,x,x),(x,x,y),(x,y,y),(y,y,y),(xx,yy,x),(xx,yy,y),
         (x,x,xy),(x,x,yy),(x,y,yy),(xxx,y,yy)]
def moments():
    p,q,a,h,c=sy.symbols('p q a h c')
    vars=[p,q,a,h,c]
    @cache
    def spin(z):
        if z=='x':return (p,1,0)
        if z=='y':return (q,0,1)
        f,r,s=spin(z[0])
        g,t,u=spin(z[1])
        return (f*g+a*r*t+h*(r*u+s*t)+c*s*u,f*t+g*r,f*u+g*s)
    @cache
    def der(z):return [sy.diff(spin(z)[0],v).subs({p:0,q:0}) for v in vars]
    out=[]
    for A,B,C in triples:
        w=Counter()
        for i,j,l in ((A,B,C),(B,C,A),(C,A,B)):
            f,g=der((i,j)),der(l)
            for r,t in combinations(range(5),2):w[r,t]+=f[r]*g[t]-f[t]*g[r]
        out.append([sy.expand(w[r,t]) for r,t in combinations(range(5),2)])
    M=sy.Matrix(out)
    d=sy.factor(M.det())
    print('Moment determinant',d)
    print(M)
    assert sy.expand(d-576*(a*c-h*h)**2)==0
    assert [M.subs({a:i,c:j,h:0}).rank() for i,j in ((0,0),(1,0),(1,1))]==[7,8,10]

basis='abcde'
gens='ABCDEFGHIJ'
operators=('x','y','xx','xy','yy')
weights={a:(t.count('x'),t.count('y')) for a,t in zip(basis,operators)}
rel={}
for a,tri in zip(gens,triples):
    data=relation(*tri)
    rel[a]={''.join(basis[operators.index(q)] for q in z):c for z,c in data.items()}
    w=str(tri)
    weights[a]=(w.count('x'),w.count('y'))

@cache
def words(nx,ny,d):
    if min(nx,ny,d)<0:return ()
    if nx+ny==0:return ('',) if d==0 else ()
    return tuple(a+z for a in basis+gens for z in words(nx-weights[a][0],ny-weights[a][1],d-int(a in gens)))

def clean(r):return {j:v for j,v in r.items() if v}
@cache
def diff(w):
    z=Counter()
    s=1
    for i,t in enumerate(w):
        if t not in gens:continue
        for r,k in rel[t].items():z[w[:i]+r+w[i+1:]]+=s*k
        s=-s
    return clean(z)

def apply(v):
    z=Counter()
    for w,n in v.items():
        for h,k in diff(w).items():z[h]+=k*n
    return clean(z)
def first_cycle(L0,L1,p=1009):
    ids={w:j for j,w in enumerate(L0)}
    P={}
    z=None
    m=len(L0)
    for j,w in enumerate(L1):
        r={ids[t]:n%p for t,n in diff(w).items()}
        r[m+j]=1
        while r:
            i=min(r)
            if i>=m:
                if m+L1.index('abJ') in r and z is None:
                    z={L1[t-m]:((6*c+p//2)%p)-p//2 for t,c in r.items()}
                break
            if i not in P:
                t=pow(r[i],-1,p)
                P[i]={k:q*t%p for k,q in r.items()}
                break
            t=r[i]
            for k,q in P[i].items():
                u=(r.get(k,0)-t*q)%p
                if u:r[k]=u
                else:r.pop(k,None)
    print('First rank',len(P),'first cycle support',len(z),'maximum',max(map(abs,z.values())))
    return z,len(P)

def leading():
    # Check the lower relations in every bidegree of a minimal generator.
    for X,Y in sorted(set(weights[a] for a in gens)):
        piv={};current=[]
        L=words(X,Y,1)
        for w in L:
            if len(w)==1:current.append(w)
            else:gauss(diff(w).copy(),piv)
        r=len(piv)
        for w in current:gauss(diff(w).copy(),piv)
        assert len(piv)==r+len(current)
        if (X,Y)==(3,3):
            assert (len(words(X,Y,0)),r,len(piv))==(157,86,87)
            print('Sextic test: 157 words, ranks 86 and 87.')

@cache
def expansion(w):
    if not w:return {('',''):Q(1)}
    x=operators[basis.index(w[0])]
    data=Counter()
    for (a,b),c in expansion(w[1:]).items():
        for t in (x,x[::-1]):
            data[t+a,b]+=c/4
            data[a,t+b]+=c/4
    return data
def times(a,b):return tuple(x+y for x,y in zip(a,b))
def bar(v):
    data=Counter()
    for w,z in v.items():
        if w[-1] not in gens:continue
        for r,q in rel[w[-1]].items():
            for (a,m),(b,n),(c,h) in product(expansion(w[:-1]).items(),expansion(r[:-1]).items(),
                                              expansion(r[-1]).items()):
                data[a,b,c]+=z*q*m*n*h
    data=clean(data)
    coord=data.get((('x','xy'),('xx','yy'),('','y')))
    print('Actual three-bar support, test coordinate',len(data),coord)
    assert (len(data),coord)==(1328,Q(9,16))
    A,B=Counter(),Counter()
    for (a,b,c),n in data.items():
        A[times(a,b),c]+=n
        B[a,times(b,c)]+=n
    assert not clean(A) and not clean(B)

def check():
    moments()
    leading()
    L0,L1,L2=[words(4,4,i) for i in range(3)]
    assert (len(L0),len(L1),len(L2))==(1239,1079,157)
    z=json.loads(Path(__file__).with_name('attachment.json').read_text(encoding='utf8'))
    assert set(z)<=set(L1) and all(type(t)==int and t for t in z.values())
    assert all(not apply(diff(w)) for w in L2)
    if '--rebuild' in sys.argv:
        zz,r=first_cycle(L0,L1)
        assert zz==z
    else:
        # Rank is supplementary. Check it from the columns, never from a stored scalar.
        piv={}
        for w in L1:gauss({j:y%1009 for j,y in diff(w).items() if y%1009},piv,1009)
        r=len(piv)
        print('Integral cycle support',len(z),'first rank',r)
    assert not apply(z)
    assert (len(z),max(map(abs,z.values())))==(433,72)
    assert {k:v for k,v in z.items() if 'J' in k}==dict(abJ=6,baJ=-6,Jab=-6,Jba=6)
    W={u:1 for u in 'eBB BeB BF CeA CAe CE FB HBb'.split()}
    assert all(w in L2 for w in W)
    rot=Counter(z)
    rot.subtract(apply(W))
    assert not any(n%2 for n in rot.values())
    v={k:n//2 for k,n in rot.items() if n}
    assert (v['abJ'],v['aabDc'])==(3,1) and not apply(v)
    P={}
    for w in L2:
        t=diff(w)
        assert not apply(t) and not t.get('aabDc') and not t.get('abJ')
        gauss({j:y%1009 for j,y in t.items()},P,1009)
    print('Second rank, residual',len(P),len(L1)-r-len(P))
    assert (r,len(P),len(L1)-r-len(P))==(921,157,1)
    bar(z)
    print('All signed-cycle tests passed.')
if __name__=='__main__':check()
