"""Rebuild the four-point functional of the complete graph on four vertices.
Use path reversals, integer row operations and an independent Vandermonde test.
"""
from itertools import permutations,combinations,product
from collections import Counter,defaultdict
from functools import cache
from math import comb,prod
from math import gcd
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


if not __debug__:raise SystemExit('Use without -O.')

def path(s):return tuple(map(int,str(s)))
def rev(t):return min(t,t[::-1])
def wedge(a,b):return ((a,b),1) if a<b else ((b,a),-1) if b<a else (None,0)
def permute(g,w):return tuple(g[j] for j in w)
def sign(g):return (-1)**sum(a>b for i,a in enumerate(g) for b in g[i+1:])
def end(*w):return tuple(sorted(a for t in w for a in (t[0],t[-1])))
def edge(a,b):return (a,b) if a<=b else (b,a)
def graph(*w):return tuple(sorted(edge(t[i],t[i+1]) for t in w for i in range(len(t)-1)))

complete=tuple(combinations(range(4),2))
vertices=(0,1,2,3)
@cache
def allpaths(G):
    W=defaultdict(dict)
    available=Counter(G)
    links=defaultdict(set)
    for a,b in G:links[a].add(b);links[b].add(a)
    def walk(t,left):
        if len(t)>1 and t<=t[::-1]:W[t]=tuple(sorted(left.elements()))
        i=t[-1]
        for j in links[i]:
            a=edge(i,j)
            if left[a]:
                left[a]-=1
                walk(t+(j,),left)
                left[a]+=1
    for v in links:walk((v,),available)
    return W
@cache
def whole(G):
    return [t for t,x in allpaths(G).items() if not x]

def pairs(G,ep):
    return sorted([(a,c) for a,x in allpaths(G).items() for c in whole(x)
                   if a<c and end(a,c)==ep])

def triples(G):
    for a,X in allpaths(G).items():
        if len(X)<2:continue
        for c,Z in allpaths(X).items():
            if a<c:
                for b in whole(Z):yield a,b,c
@cache
def doubled(a,b):
    ans=Counter()
    for l,r in ((a,b),(b,a)):
        for u in {l,l[::-1]}:
            for v in {r,r[::-1]}:
                if u[-1]!=v[0]:continue
                q=u+v[1:]
                if q<=q[::-1]:ans[q]+=1
    return dict(ans)

def face(a,b,c,ep):
    def append(A,C,left):
        row=Counter()
        for u,k in A.items():
            if end(u,C)!=ep:continue
            t,h=wedge(u,C) if left else wedge(C,u)
            if h:row[t]+=k*h
        return row
    u=append(doubled(a,b),c,True)
    v=append(doubled(b,c),a,False)
    return u,v
def plus(a,b):
    r=a.copy()
    r.update(b)
    return {t:q for t,q in r.items() if q}
def project(a,b,ep):
    row=Counter()
    for x,h in a.items():
        for y,k in b.items():
            if end(x,y)!=ep:continue
            t,s=wedge(x,y)
            if s:row[t]+=s*h*k
    return row

def comm(u,v,t):
    R=Counter()
    for p,q,c in ((u,v,1),(v,u,-1)):
        for a,z in doubled(q,t).items():
            for b,h in doubled(p,a).items():R[b]+=c*z*h
    return R

def functional():
    F={}
    for a,b,count,z in [('01','203123',24,1),('01','203213',12,-1),('012','13023',24,1),
                        ('0123','1302',6,-1)]:
        old=len(F)
        for g in permutations(vertices):
            t,s=wedge(rev(permute(g,path(a))),rev(permute(g,path(b))))
            assert s and t is not None
            assert F.setdefault(t,s*sign(g)*z)==s*sign(g)*z
        assert len(F)==old+count
    return F

def eigen(t,i):return int(t[0]==i)+int(t[-1]==i)
def test():
    F=functional()
    assert len(F)==66 and set(F)==set(pairs(complete,vertices))
    def dot(r):return sum(v*F[k] for k,v in r.items())
    positive={}
    tripcount=0
    module={}
    prime={}
    for a,b,c in triples(complete):
        tripcount+=1
        u,v=face(a,b,c,vertices)
        q=plus(u,v)
        assert dot(u)==-dot(v)
        if q:
            positive[a,b,c]=(dot(u),dot(v))
            gauss(q.copy(),module)
            gauss({j:y%1009 for j,y in q.items()},prime,1009)
        for i in vertices:
            # Use twice the Peirce eigenvalue and twice the Jordan product.
            first={h:v*(eigen(h,i)-eigen(a,i)) for h,v in doubled(a,b).items()}
            second={h:v*(eigen(h,i)-eigen(c,i)) for h,v in doubled(c,b).items()}
            z=plus(project(first,{c:1},vertices),project({a:1},second,vertices))
            factor=1-eigen(a,i)-eigen(c,i)
            assert z=={h:v*factor for h,v in q.items() if v*factor} and dot(z)==0
    print('Rows, nonzero rows, rational rank, rank mod 1009',tripcount,len(positive),len(module),len(prime))
    assert (tripcount,len(positive),len(module),len(prime))==(312,264,65,65)
    # The thirteen orbit representatives, including the doubled product signs.
    probes=[('01','02','03123',24,-1),('01','02','03213',24,1),('01','0213','032',24,-1),
            ('01','02130','23',12,0),('01','02132','03',24,1),('01','023','0312',24,1),
            ('01','0230','213',12,0),('01','203','2132',24,0),('01','2032','213',24,0),
            ('01','23','20312',12,0),('012','023','031',24,-1),('012','03','0231',24,1),
            ('012','13','3023',12,0)]
    total=set()
    for a,b,c,n,z in probes:
        ids=set()
        A,B,C=map(path,(a,b,c))
        assert positive[A,B,C]==(z,-z)
        for g in permutations(vertices):
            x,y,w=[rev(permute(g,v)) for v in (A,B,C)]
            if x>w:x,w=w,x
            ids.add((x,y,w))
        assert len(ids)==n and not ids&total
        total.update(ids)
    assert total==set(positive)
    trials=0
    for a,x in allpaths(complete).items():
        for c,y in allpaths(x).items():
            if a>=c:continue
            for u,z in allpaths(y).items():
                for v in whole(z):
                    if u>=v:continue
                    q=plus(project(comm(u,v,a),{c:1},vertices),
                           project({a:1},comm(u,v,c),vertices))
                    assert not dot(q)
                    trials+=1
    print('Idempotent and positive commutator tests',4*tripcount,trials)
    assert trials==324
    Z=Counter()
    for (a,b),v in F.items():
        for i in vertices:assert eigen(a,i)+eigen(b,i)==1
        if len(a)==6:a,b,v=b,a,-v
        if len(a)!=2:continue
        m=Counter([b[0],b[1],b[1],b[4],b[4],b[5]])
        Z[tuple(m[i] for i in vertices)]+=v
    Z={u:v for u,v in Z.items() if v}
    assert Z=={g:-sign(g) for g in permutations(vertices)}
    value=sum(v*prod((j+1)**k for j,k in enumerate(c)) for c,v in Z.items())
    print('Vandermonde monomials, value',len(Z),value)
    assert value==-12

if __name__=='__main__': test()
