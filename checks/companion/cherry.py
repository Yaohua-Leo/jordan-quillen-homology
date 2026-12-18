"""The first product substitution on the third Beck Tor (pp. 774-775).
Integer word pairings, exact adjacent-transposition traces, and the full
rational fourth-power ranks on eight letters in the special image.
"""
from collections import Counter
from functools import cache
from itertools import product,permutations,combinations
from flint import fmpq as Q
from low_arms import marked,inv_beck,dim,expansion
from characters import shape,specht,parts
from pieri import row,tables,diagram,swap,combination

probe={s:c for c,words in [(1,'012543 014253 015423 021354 023145 025134 031245 102435 103254'),
                         (-1,'012453 014523 015243 021345 023154 024135 031254 102534 103245')]
       for s in words.split()}
@cache
def expand(t):
    if isinstance(t,str):return (t,)
    return tuple(''.join(q) for args in permutations(t) for q in product(*(expand(a) for a in args)))

def number(t,it):
    if t=='s':return next(it)
    return tuple(number(a,it) for a in t)

def labels(t):
    return t if isinstance(t,str) else ''.join(labels(a) for a in t)

def root(a,b,p='6'):
    if p in labels(b):
        s,t=root(b,a,p)
        return -s,t
    if a==p:return 1,b
    x,y=a
    if p in labels(y):x,y=y,x
    s,q=root(x,(y,b),p)
    return -s,q

def pairing(pi):
    z=0
    a,b,c,d,e,f,g=pi
    for x,y,u in ((a,b,c),(a,c,b),(b,c,a)):
        w=((x,y),u)
        for coef,t in ((1,(d,(e,w))),(1,(e,(d,w))),(-1,((d,e),w))):
            sign,v=root((f,g),t)
            z+=sign*coef*sum(probe.get(j,0) for j in expand(v))
    # Full coefficient of x0 x1 x2 y3 y4. The inner square contributes
    # 2, and polarizing 2L_y^2-L_(y^2) contributes another factor of 2.
    return 4*z

def check_words():
    for pat in marked(6):
        base=expand(number(pat,iter('012345')))
        for pi in permutations('012345'):
            trans=str.maketrans('012345',''.join(pi))
            assert sum(probe.get(w.translate(trans),0) for w in base)==0
    z=pairing('0123456')
    w=0
    for i,j in combinations(range(7),2):
        pi=list('0123456')
        pi[i],pi[j]=pi[j],pi[i]
        w+=pairing(pi)
    print('Functional on v and C7 v',z,w)
    assert z==0 and w==16

def summand(q,mu):
    return {t:z for t,z in q.items() if diagram(t[:7])==mu}

def switch(q):
    for i in (6,7,5,6):q=swap(q,i)
    return q

def trace(lam,mu):
    path=[t for t in tables(lam,5) if t[:5]==row((3,2))]
    out=Q(0)
    for t in path:
        z=switch({t:1})
        z=combination(((Q(1,2),z),(-Q(1,2),swap(z,5))))
        z=combination(((Q(1,2),z),(Q(1,2),swap(z,7))))
        z=summand(z,(4,3))
        z=summand(switch(z),mu)
        out+=z.get(t,0)
    return out

def check():
    check_words()
    for lam,target in [(63,(0,0)),(54,(0,0)),(531,(Q(112,135),0)),
                       (441,(0,0)),(432,(Q(1,5),Q(3,5)))]:
        t=tuple(trace(shape(lam),shape(mu)) for mu in (421,322))
        print(lam,t)
        assert t==target
    assert len(marked(8))==29
    ranks=[expansion(t)[1] for t in parts(8)]
    print('Fourth-power ranks',ranks)
    assert ranks==[1,3,12,8,11,25,8,8,23,23,20,3,11,12,16,5,0,5,2,0,0,0]
    r=sum(s*specht(t) for s,t in zip(ranks,parts(8)))
    assert r==10233
    B=inv_beck(9)
    assert dim(B[9])==8484
    assert 19089-r-dim(B[9])==sum(specht(shape(t)) for t in [54,531,432])==372
    print('Upper and lower dimensions agree at 372.')

if __name__=='__main__':check()
