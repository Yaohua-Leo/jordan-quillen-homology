"""Integer character and dimension checks. No numerical linear algebra.
The rank inputs copied from the paper are hypotheses, not recomputed minors.
"""
from collections import Counter
from functools import cache
from itertools import product
from fractions import Fraction as Q
from math import factorial, comb, gcd, prod

if not __debug__:
    raise SystemExit("Run without -O")

@cache
def parts(n, bound=100):
    if n == 0:
        return ((),)
    return tuple((k,)+t for k in range(min(n,bound),0,-1) for t in parts(n-k,k))

def shape(s):
    return tuple(map(int,str(s)))

def transpose(lam):
    return tuple(sum(i>=j for i in lam) for j in range(1,max(lam,default=0)+1))

def corners(lam):
    return tuple(tuple(z for z in lam[:i]+(x-1,)+lam[i+1:] if z)
                 for i,x in enumerate(lam) if (lam+(0,))[i+1]<x)

def contains(lam, mu):
    return len(lam)>=len(mu) and all(a>=b for a,b in zip(lam,mu))

def horizontal(lam,mu):
    return contains(lam,mu) and all(a>=b for a,b in zip(mu+(0,),lam[1:]))

def hooks(lam):
    t=transpose(lam)
    return prod(r-j+t[j]-i-1 for i,r in enumerate(lam) for j in range(r))

def specht(lam):
    return factorial(sum(lam))//hooks(lam)

def schur(lam,d):
    return prod(d+j-i for i,r in enumerate(lam) for j in range(r))//hooks(lam)

@cache
def lr(lam,mu,nu):
    """Semistandard lattice-word count, including empty skew diagrams."""
    if not contains(lam,mu) or sum(lam)!=sum(mu)+sum(nu):
        return 0
    t = mu+(0,)*(len(lam)-len(mu))
    cells = [(i,j) for i,row in enumerate(lam) for j in range(row-1,t[i]-1,-1)]
    used = [0]*len(nu)
    filling = {}
    def visit(l):
        if l==len(cells):return 1
        i,j=cells[l]
        lo=filling.get((i-1,j),-1)+1
        hi=filling.get((i,j+1),len(nu)-1)
        total=0
        for v in range(lo,hi+1):
            if used[v]==nu[v] or (v and used[v]>=used[v-1]):continue
            used[v]+=1
            filling[i,j]=v
            total+=visit(l+1)
            del filling[i,j]
            used[v]-=1
        return total
    return visit(0)

def rational_rank(rows):
    pivots={}
    for row in rows:
        r={i:Q(v) for i,v in enumerate(row) if v}
        while r:
            j=min(r)
            if j not in pivots:
                pivots[j]={c:x/r[j] for c,x in r.items()}
                break
            f=r[j]
            for c,x in pivots[j].items():
                t=r.get(c,0)-x*f
                if t:r[c]=t
                else:r.pop(c,None)
    return len(pivots)

def determinant(rows):
    rows = [[Q(z) for z in r] for r in rows]
    result = 1
    for j in range(len(rows)):
        i=next((i for i in range(j,len(rows)) if rows[i][j]),None)
        if i is None:return 0
        if i!=j:
            rows[i],rows[j]=rows[j],rows[i]
            result=-result
        p=rows[j][j]
        result*=p
        for r in rows[j+1:]:
            if r[j]:
                f=r[j]/p
                for k in range(j,len(r)):r[k]-=f*rows[j][k]
    assert result.denominator==1
    return int(result)

def binary_counts(a,b):
    n=a+b
    def fixed(f):
        return sum(comb(f,i)*comb((n-f)//2,(a-i)//2)
                   for i in range(min(a,f)+1) if (a-i)%2==0)
    D=comb(n,a)
    P=fixed(n%2)
    N=sum(comb(gcd(n,i),a*gcd(n,i)//n) for i in range(n) if a*gcd(n,i)%n==0)//n
    H=P if n%2 else (P+fixed(2))//2
    return (D+P)//2,(D-P-N+H)//2

def euler(n=19):
    """Multiply the factors of (56.4), bypassing log differentiation."""
    table={(0,0,0):1}
    for m in range(1,n+1):
        for a in range(m+1):
            b=m-a
            u,v=binary_counts(a,b)
            for t,h in [(-1,u),(0,u+v),(1,u)]:
                if not h:continue
                updated=Counter(table)
                for (aa,bb,e),s in table.items():
                    for k in range(1,min(h,(n-aa-bb)//m)+1):
                        updated[aa+k*a,bb+k*b,e+k*t]+=s*(-1)**k*comb(h,k)
                table={k:v for k,v in updated.items() if v}
    c=Counter(table)
    weight=[sum(c[a,n-a,j] for a in range(n+1)) for j in range(3)]
    adj={a:c[a,n-a,1]-c[a,n-a,2] for a in range(n+1) if c[a,n-a,1]!=c[a,n-a,2]}
    print("Weight 19: external coefficients",weight,"adjoint Euler terms indexed by x-count",adj)
    assert weight==[-1292,-1292,-1294] and adj=={9:1,10:1}

def reconstruction():
    short=[p for p in parts(13) if all(mu[0]<=8 and 3<=len(mu)<=7 and
           not(len(mu)==3 and mu[-1]==1) for mu in corners(p))]
    print("Thirteen-flag candidates",len(short),Counter(map(len,short)))
    assert len(short)==59
    omit=list(map(shape, [9221,92111,2222222,22222211,3222221,32222111]))
    candidates=[p for p in parts(14) if p[0]<=9 and len(p)<=8 and sum(p[2:])>2 and
                p not in omit and all(len(mu)>=3 and not(len(mu)==3 and mu[2]==1
                and mu!=shape(661)) for mu in corners(p))]
    assert len(candidates)==84
    B=[[lr(p,m,v) for p in candidates] for m in parts(11) if len(m)<4 or m[3]<=1 for v in parts(3)]
    C=[[int(m in corners(p)) for p in candidates] for m in parts(13)]
    ranks=[rational_rank(B),rational_rank(B+C)]
    for a,b in [(82,22),(64,4),(64,22)]:
        B.append([lr(p,shape(a),shape(b)) for p in candidates])
        ranks.append(rational_rank(B))
    print("Corollary 161.64 rational ranks",ranks)
    assert ranks==[81,81,82,83,84]
    return candidates

def final_bounds(candidates):
    # Columns w,d,l,j,s,D transcribed from p.810. Only the implications
    # of the displayed data are being checked, not the unprinted matrices.
    table=[
    (7322,506,172,51,385,385,667),(731111,201,77,11,135,135,488),
    (64211,1108,427,86,767,87,671),(6332,757,302,86,541,90,46),
    (63311,863,352,79,590,82,16),(63221,1075,442,90,723,92,598),
    (632111,688,300,44,432,45,345),(5522,429,164,31,296,34,837),
    (551111,162,71,7,98,98,300),(5432,1067,440,99,726,104,424),
    (54311,1194,512,95,777,99,112),(54221,1237,536,93,794,95,571),
    (542111,785,362,46,469,47,65),(5333,368,163,43,248,45,293),
    (53321,1265,580,112,797,117,333),(533111,650,308,41,383,43,326),
    (53222,611,282,41,370,42,376),(44411,292,135,22,179,179,356),
    (44321,965,454,77,588,80,264),(443111,485,238,29,276,30,500),
    (442211,563,279,29,313,30,522),(43331,466,233,43,276,276,200),
    (43322,526,263,41,304,304,954),(433211,715,358,42,399,399,792)]
    for lam,w,d,l,j,s,D in table:
        assert w-d==j-l and 0<s<=j and D%1009 and shape(lam) in candidates
    assert 82-17-66+2==167-45-134+13==1
    labels=sorted([shape(r[0]) for r in table]+[shape(644)],reverse=True)
    assert len(set(labels))==25
    selected=list(map(shape,[732,72111,642,6411,633,6321,63111,6222,552,543,5421,54111,5331,
                            5322,53211,52221,4431,4422,44211,4332,43311,43221,42222,3333,33321]))
    det=determinant([[horizontal(p,m) for p in labels] for m in selected])
    print("Corollary 161.161 Pieri determinant",det,"and all 24 printed bound identities checked")
    assert abs(det)==2
    prior=labels+list(map(shape,[33332,4442,4433]))
    ranks=[rational_rank([[lr(p,m,v) for p in prior] for m in parts(14-r)
                          if ok(m) for v in parts(r)])
           for r,ok in [(3,lambda m:len(m)<=3 or m[0]<=3),(4,lambda m:m[1:2]<=(2,))]]
    print("28-column reconstruction ranks",ranks)
    assert ranks==[28,28]
    m=[[0,23,4,30,19],[3,14,13,29,25],[29,8,0,12,28],[10,10,19,24,7],[26,21,12,7,9]]
    sub=[[ (row[j]-sum(row[i]*c for i,c in enumerate(v)))%31 for row in m]
         for j,v in [(3,(8,19,30)),(4,(18,8,13))]]
    print("(161.100) leading, Schur complement, full determinants mod 31:",
          determinant([r[:3] for r in m[:3]])%31,determinant([r[3:] for r in sub])%31,
          determinant(m)%31)
    assert sub==[[0,0,0,21,1],[0,0,0,27,23]] and determinant(m)%31==7

def dimensions():
    parents=list(map(shape,[6611,644]))
    root=list(map(shape,[661,6511,643,544]))
    assert Counter(t for p in parents for t in corners(p))==Counter(root)
    print("Full flags:",[specht(p) for p in parents])
    print("Rooted:",[specht(p) for p in root])
    for n in range(2,5):print("Rank",n,[schur(p,n) for p in root])
    assert sum(map(specht,root))==16016
    assert [schur(p,3) for p in root]==[21,0,15,3]
    assert [schur(p,4) for p in root]==[504,280,540,120]
    assert sum(schur(transpose(p),5) for p in root)==15
    for a,b in product(range(8),repeat=2):
        assert any((p+(0,)*8)[a]<=b for p in root)==any(a>=i and b>=j for i,j in [(3,0),(2,1),(1,4),(0,5)])
    def edge(v):
        return [m for m in parts(14-sum(v)) for p in parents for _ in range(lr(p,m,v))]
    for v in [(2,),(1,1),(2,2)]:
        print(v,edge(v),sum(map(specht,edge(v))))
    terms=[comb(13,j)*sum(map(specht,edge((j+1,)))) for j in range(14)]
    print("Mark complex",terms)
    assert terms==[16016,123266,317460,370370,205205,45045]+[0]*8
    assert sum((-1)**j*t for j,t in enumerate(terms))==0
    assert sum(map(specht,edge((2,2))))==1557
    for i in range(4):
        ms=[m for m in range(1,14) if any((t+(0,)*5)[i]==i+1 and contains(p,t)
             for t in parts(m+1) for p in parents)]
        print("Predicted nonempty intersection homology, degree",i,ms)

if __name__=="__main__":
    dimensions()
    euler()
    final_bounds(reconstruction())
