"""Minimal generator words and independently constructed binary syzygies.
Multipliers are encoded as strings of length one or two on named inputs.
Operadic words are unordered binary products. All certificates are integral.
"""
from collections import Counter,defaultdict
from functools import cache
from itertools import product,permutations,combinations
from math import gcd,lcm
from fractions import Fraction
from pathlib import Path
import json
from polynomial import matrix_column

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

def binary():
    x,y="x","y"
    xx,yy=(x,x),(y,y)
    xxx,yyy=(xx,x),(yy,y)
    return [relation(x,x,x),relation(x,x,y),relation(x,y,y),relation(y,y,y),
        relation(xx,x,y),relation(xx,y,y),relation(yy,x,y),relation(xxx,y,y),
        relation(yyy,x,x),relation(xxx,yy,y)]

def content(r):
    s=''.join(next(iter(r)))
    return s.count('x'),s.count('y')

def marked(u,v):
    if u<0 or v<0:return
    for pos in combinations(range(u+v),u):
        t=''.join('x' if i in pos else 'y' for i in range(u+v))
        for j in range(u+v+1):
            s=t[:j]+'t'+t[j:]
            if s<=s[::-1]:yield s

def rev(w):
    return min(w,w[::-1])

@cache
def apply(suffix,t):
    # e(t)=t+t^rev, even for palindromes. Denominators 2^degree(suffix)
    # are suppressed here, and restored in the common scaling below.
    if not suffix:return {rev(t):1}
    a=suffix[0]
    return matrix_column((rev(t0),c) for w,c in apply(suffix[1:],t).items()
         for x in ((a,) if len(a)==1 else (a,a[::-1])) for t0 in (x+w,w+x))

def cut(r,t):
    # Multiply each one-letter row by 2^5 and each two-letter row by 2^4.
    scale=2**(6-sum(content(r)))
    return matrix_column(((w[0],q),n*m*scale) for w,n in r.items()
                        for q,m in apply(w[1:],t).items())

def primitive(r):
    if not r:return {}
    d=gcd(*r.values())
    return {i:z//d for i,z in r.items()}

def reduce_cols(cols):
    piv={}
    keys=list(cols)
    for j,key in enumerate(keys):
        r=cols[key].copy()
        r['proof',j]=1
        while True:
            k=max((i for i in r if i[0]!='proof'),default=None)
            if k is None:
                yield {keys[i]:v for (_,i),v in r.items()}
                break
            if k not in piv:
                piv[k]=r
                break
            z=piv[k]
            g=gcd(r[k],z[k])
            r=primitive(add((z[k]//g,r),(-r[k]//g,z)))

def regular(m):
    R=binary()
    cols={}
    for i,r in enumerate(R[:9]):
        a,b=content(r)
        for t in marked(4+m-a,4-b):cols[i,t]=cut(r,t)
    z1,z2=rev('x'*m+'yxt'),rev('x'*(m+1)+'yt')
    x=add((1,cut(R[-1],z1)),(-1,cut(R[-1],z2)))
    cols[9,'h']=x
    zs=list(reduce_cols(cols))
    assert len(zs)==1 and zs[0].get((9,'h'))
    rel=zs[0]
    c=rel.pop((9,'h'))
    rel[9,z1]=c
    rel[9,z2]=-c
    if c<0:rel={k:-v for k,v in rel.items()}
    print('m, lower column count, support, top coefficient, max coeff',m,len(cols)-1,len(rel),abs(c),
          max(map(abs,rel.values())),flush=True)
    assert not add(*[(v,cut(R[i],t)) for (i,t),v in rel.items()])
    return [[i,t,z] for (i,t),z in sorted(rel.items())]

def verify(cert):
    R=binary()
    for m,data in enumerate(cert):
        assert not add(*[(v,cut(R[i],t)) for i,t,v in data])
        for i,t,z in data:
            a,b=content(R[i])
            assert t.count("t")==1 and (a+t.count("x"),b+t.count("y"))==(m+4,4)
        top={t:z for i,t,z in data if i==9}
        z1,z2=rev('x'*m+'yxt'),rev('x'*(m+1)+'yt')
        assert set(top)=={z1,z2} and top[z1]==-top[z2]!=0
    assert len(cert)==3
    print('Both marked operator rows vanish over the integers in all three syzygies.')

if __name__=='__main__':
    import sys
    path=Path(__file__).with_name('binary-syzygies.json')
    if '--verify' in sys.argv:cert=json.loads(path.read_text())
    else:
        cert=[regular(i) for i in range(3)]
        if '--save' in sys.argv:path.write_text(json.dumps(cert),encoding='ascii')
    verify(cert)
