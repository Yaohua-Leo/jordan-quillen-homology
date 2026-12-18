"""Exact independent reconstruction of the two-letter algebra in Section 158.
All reductions use the 11 polarizations and 6 overlaps, with no external data.
Run under Python 3.10+ without -O. Used also by marked.py.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import prod

if not __debug__:
    raise SystemExit("Run without -O")

def add(terms):
    out = defaultdict(int)
    for w, v in terms:
        if v:
            out[w] += v
    return {w:v for w,v in out.items() if v}

def plus(*ps):
    return add(t for p in ps for t in p.items())

def times(a, p):
    return {w:a*v for w,v in p.items() if a*v}

def linear(p, f):
    return add((w,c*v) for u,c in p.items() for w,v in f(u).items())

def scale_primitive(p):
    from math import lcm, gcd
    d = lcm(*(c.denominator for c in p.values()))
    d = Q(d, gcd(*(int(d*c) for c in p.values())) or 1)
    return {j:int(d*z) for j,z in p.items()}, d

def shift(p, l='', r=''):
    return {l+w+r:v for w,v in p.items()}

A, B, C = 'yx', 'yxx', 'yyx'
heads = ('xxxx','yxxx','yyxx','yyyx','yyyy',A+B,C+A,B*2,A*3,C*2,B+A+C,
         B+A*2+C, 'x'+B+A*2+'yyy','xx'+B+A*2+'yy','xx'+A*2+C+'yyy',
         'xxx'+A*2+C+'yy','xxx'+B+C+'yyy')
origins = ('x x x x','x x x y','x x y y','x y y y','y y y y',
           'x x x yy','x x y yy','x x x yxy','x x x yyy','x x y yyy','x x x yyxyy',
           (6,11,3),(3,12,3),(8,11,3),(4,12,2),(6,12,3),(8,14,5))
leads = (1,1,1,1,1,-1,-1,-1,1,-1,1,1,-8,-6,18,Q(13,2),Q(8,13))
rules = []

@cache
def normal(w, m=17):
    for i, head in enumerate(heads[:m]):
        k = w.find(head)
        if k != -1:
            return linear(shift(rules[i], w[:k], w[k+len(head):]), lambda t:normal(t,m))
    return {w:1}

def overlap(a, b, k):
    x, y = heads[a], heads[b]
    assert x[-k:] == y[:k]
    return plus(shift(rules[a], r=y[k:]), times(-1,shift(rules[b],l=x[:-k])))

def build():
    for m,(o,hd,lead) in enumerate(zip(origins,heads,leads)):
        if isinstance(o, str):
            p = Counter(''.join(w) for w in set(permutations(o.split())))
        else:
            a,b,k = o
            p = overlap(a-1,b-1,k)
        f = linear(p,lambda t:normal(t,m))
        assert (max(f), f[max(f)]) == (hd, lead), (m+1, max(f),f[max(f)])
        rules.append(plus({hd:1},times(-Q(1,lead),f)))
    assert all(h not in g for h in heads for g in heads if g != h)
    layers=[['']]
    while layers[-1]:
        layers.append([w+c for w in layers[-1] for c in 'xy' if not (w+c).endswith(heads)])
    return layers

basis = build()

def sym(w):
    return plus(normal(w),normal(w[::-1]))

def anticom(p, q):
    return add((w,r*s*t) for a,r in p.items() for b,s in q.items() for u in (a+b,b+a)
               for w,t in normal(u).items())

def quartic(a,b,c,d):
    def bracket(i,j,k,l):
        return anticom(anticom(i,j),anticom(k,l))
    return plus(bracket(a,b,c,d),bracket(a,c,b,d),bracket(a,d,b,c))

def check():
    overlap_counts=Counter()
    for i,a in enumerate(heads):
        for j,b in enumerate(heads):
            for k in range(1,min(len(a),len(b))):
                n = len(a)+len(b)-k
                if a[-k:]==b[:k] and n <= 11:
                    assert not linear(overlap(i,j,k), normal)
                    overlap_counts[n]+=1
    def lists(w, start, room, k):
        if k==0:
            yield ()
        else:
            for j in range(start,len(w)):
                if k*len(w[j])>room:
                    break
                for z in lists(w,j,room-len(w[j]),k-1):
                    yield (w[j],)+z
    wc = [len(t) for t in basis]
    print("Normal words in lengths 0-12:",wc)
    assert wc==[1,2,4,8,11,16,20,22,23,20,16,8,0]
    print("Overlaps in lengths 4-11:", [overlap_counts[i] for i in range(4,12)])
    assert [overlap_counts[i] for i in range(4,12)] == [0,6,10,18,14,14,8,8]
    words = sum(basis[1:9],[])
    s = {w:sym(w) for w in words}
    count=Counter()
    for ts in lists(words,0,11,4):
        assert not quartic(*(s[w] for w in ts)), ts
        count[sum(map(len,ts))]+=1
    print("Quartic checks in lengths 4-11:",[count[i] for i in range(4,12)])
    assert [count[i] for i in range(4,12)]==[5,16,62,180,499,1204,2754,5788]
    def forms(a,b):
        return [w for w in basis[a+b] if w.count("x")==a]
    for (a,b), pivs, entries in [
        ((5,3),(1,),[(1,),(0,),(-1,),(-1,),(1,),(0,)]),
        ((5,4),(2,6),[(-1,-1),(1,0),(-1,0),(1,1),(-1,-2),(0,1),(1,0)]),
        ((6,4),(3,),[(2,),(-1,),(1,),(1,)]),
        ((6,5),(1,),[(1,),(1,),(0,)]),((7,4),(),[()])]:
        z = [sym(w) for w in forms(a,b)]
        assert len(z)==len(entries)
        for p,r in zip(z, entries):
            assert p==plus(*(times(c,z[i-1]) for c,i in zip(r,pivs)))
    letters = {w:{s:1} for w,s in zip("xyXY",["x","y","xx","yy"])}
    letters["M"]={"xy":Q(1,2),"yx":Q(1,2)}
    def mul(a,b):
        return times(Q(1,2),anticom(a,b))
    def rung(t, initial=None):
        q=initial if initial is not None else letters['y']
        for s in t[::-1]:
            q=mul(letters[s],q)
        return q
    for (a,b),word,i,c in [((5,3),'XXYx',1,Q(1,4)),((5,4),'XXMY',2,Q(1,4)),
                            ((5,4),'XMYX',6,Q(1,8)),((6,4),'XXMYx',3,-Q(1,8))]:
        assert plus(rung(word),times((-1)**len(word),rung(word[::-1]))) == times(c,sym(forms(a,b)[i-1]))
    p,q,r = forms(6,5)
    target = {p:Q(2,24),q:Q(1,24),r:-Q(1,24)}
    marks = [rung("XXMMY"),rung("YMMXX"),times(-1,rung("x",mul(rung("MY"),rung("XX")))),
             rung("x",mul(rung("Y"),rung("MXX"))),times(-1,rung("yyMMXX"))]
    for mark in marks:
        assert mark == target, (mark,target)
    print("Tables (158.6)-(158.7) and the six marked values agree, f =",target)

if __name__=="__main__":
    check()
