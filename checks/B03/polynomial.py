"""Quintic and sextic matrices of Sections 161.37 and 161.39.
Exact sparse elimination over Q for polynomial weights. Modular calculation
for the nine-label alternator. This program uses only the standard library.
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from functools import cache
from math import gcd
from characters import parts, specht
if not __debug__:raise SystemExit("Run without -O")

def delta(vs):
    return tuple(sum(u) for u in zip(*vs))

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

def q5(x,y,z,p,q):
    yield ((x,y,z,p+q),1)
    for a,b,c in ((x,y,z),(y,z,x),(z,x,y)):
        yield ((a+b,p,q,c),1)
        yield ((p,q,c,a+b),-1)

def q6(w,x,y,z,h,t):
    for a,b,c,d in permutations((w,x,y,z)):
        yield ((a+b+c,d,h,t),1)
        yield ((a+b+h,c,d,t),-1)
        yield ((a+b,c+d,h,t),-1)
        yield ((a+h,b+c,d,t),1)

def cycle5(a,b,c,d,e):
    yield ((a+b,c,e,d),1)
    yield ((a+b,c,d,e),-1)
    yield ((a+c,b,e,d),-1)
    yield ((a+c,b,d,e),1)

def alternating():
    import heapq
    # First three input labels alternate. Slot colours are quotiented by
    # the symmetric groups on the first three and the last q-3 colours.
    def sign(seq):
        return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])
    @cache
    def actions(m):
        return list(a+b for a in permutations(range(3)) for b in permutations(range(3,m)))
    @cache
    def canonical(m,v):
        if len(set(v[:3]))<3:return None,0
        best=None
        bestsign=0
        for g in actions(m):
            a=tuple(g[i] for i in v[:3])
            f=tuple(sorted(a))+tuple(g[i] for i in v[3:])
            s=sign(a)
            if best is None or f<best:
                best,bestsign=f,s
            elif f==best and s!=bestsign:
                bestsign=0
        return best,bestsign
    def all_words(m):
        for a in combinations(range(m),3):
            for s in product(range(m),repeat=6):
                v=a+s
                if len(set(v))!=m:continue
                k,z=canonical(m,v)
                if k==v and z:yield v
    target={v:i for i,v in enumerate(all_words(4))}
    source=list(all_words(5))
    rows=[]
    for w in source:
        blocks=[tuple(i for i,c in enumerate(w) if c==a) for a in range(5)]
        terms=[]
        for row,coeff in q5(*blocks):
            v=[0]*9
            for j,group in enumerate(row):
                for i in group:v[i]=j
            k,z=canonical(4,tuple(v))
            if z:terms.append((target[k],coeff*z))
        rows.append(matrix_column(terms))
    print("Alternating target, source, nonzeros:",len(target),len(rows),sum(map(len,rows)))
    assert (len(target),len(rows),sum(map(len,rows)))==(2182,6210,29970)
    inc=[set() for _ in target]
    queue=[]
    for j,r in enumerate(rows):
        for c in r:inc[c].add(j)
        if r:heapq.heappush(queue,(len(r),j))
    minor=1
    rank=0
    while queue:
        size,i=heapq.heappop(queue)
        row=rows[i]
        if not row or len(row)!=size:continue
        c=min(row,key=lambda j:(len(inc[j]),j))
        pivot=row[c]%1009
        minor=minor*pivot%1009
        rank+=1
        for col in row:inc[col].remove(i)
        rows[i]=None
        inv=pow(pivot,-1,1009)
        for j in list(inc[c]):
            a=rows[j]
            f=a[c]*inv%1009
            for col,z in row.items():
                v=(a.get(col,0)-f*z)%1009
                if v:
                    if col not in a:inc[col].add(j)
                    a[col]=v
                else:
                    inc[col].remove(j)
                    del a[col]
            if a:heapq.heappush(queue,(len(a),j))
    print("Alternating rank and determinant in pivot order mod 1009:",rank,minor)
    assert rank==2182 and minor

@cache
def tuples(a,j):
    # A monomial is a sorted tuple of indices of letters.
    if j==1:
        return ( (tuple(i for i,b in enumerate(a) for _ in range(b)),), )
    res=[]
    for x in product(*(range(b+1) for b in a)):
        if not 0<sum(x)<=sum(a)-j+1:continue
        b=tuple(y-z for y,z in zip(a,x))
        w=tuple(i for i,n in enumerate(x) for _ in range(n))
        res.extend((w,)+r for r in tuples(b,j-1))
    return tuple(res)

def cut(a,b,c,d):
    def pair(u,v):
        return tuple(sorted((tuple(sorted(u)),tuple(sorted(v)))))
    return matrix_column([(pair(a+b,c+d),1),(pair(b+c,a+d),1),(pair(a+c,b+d),1),
                          (pair(a,b+c+d),-1),(pair(b,a+c+d),-1),(pair(c,a+b+d),-1)])

def sym4(t):
    a,b,c,d=[tuple(sorted(w)) for w in t]
    return tuple(sorted((a,b,c)))+(d,)

def polynomial(alpha):
    coords=sorted(set(map(sym4,tuples(alpha,4))))
    idx={q:i for i,q in enumerate(coords)}
    cuts=[cut(*q) for q in coords]
    P={}
    for row in cuts:gauss(row.copy(),P)
    rank_cut=len(P)
    P={}
    def insert(terms):
        v=matrix_column((idx[sym4(w)],c) for w,c in terms)
        if v:
            assert not matrix_column((t,z*c) for i,c in v.items() for t,z in cuts[i].items())
            gauss(v,P)
    for args in tuples(alpha,5):
        if args[0]<=args[1]<=args[2] and args[3]<=args[4]:insert(q5(*args))
    if sum(alpha)!=9:
        for args in tuples(alpha,6):
            if args[0]<=args[1]<=args[2]<=args[3]:insert(q6(*args))
    r=len(P)
    if sum(alpha)<=6:
        for args in tuples(alpha,5):insert(cycle5(*args))
        assert len(P)+rank_cut==len(coords)
    if alpha in [(2,2,2,2),(5,4)]:
        print(alpha,"quartic coordinates, cut rank, boundary rank:",len(coords),rank_cut,r)
    return len(coords)-rank_cut-r

@cache
def kostka(lam,alpha):
    if not alpha:return int(not lam)
    from characters import horizontal
    return sum(kostka(mu,alpha[:-1]) for mu in parts(sum(lam)-alpha[-1]) if horizontal(lam,mu))

def check_q2():
    expected={5:16,6:65,7:105,8:56}
    for n in range(5,9):
        alphas=[x for x in parts(n) if len(x)<=4]
        if n==6:assert sum(len(tuples(x,5)) for x in alphas)==1590
        h={a:polynomial(a) for a in alphas}
        coeffs={}
        for a,t in h.items():
            m=t-sum(m*kostka(l,a) for l,m in coeffs.items())
            if m:coeffs[a]=m
        dim=sum(m*specht(l) for l,m in coeffs.items())
        print(n,list(h.values()),"Specht",coeffs,"dimension",dim)
        assert dim==expected[n]
        tuples.cache_clear()
    assert polynomial((5,4))==0

if __name__=="__main__":
    import sys
    if len(sys.argv)==1 or '--alt' in sys.argv:alternating()
    if len(sys.argv)==1 or '--q2' in sys.argv:check_q2()
