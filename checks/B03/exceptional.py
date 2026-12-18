"""Exact compressed [644] exceptional differential in Theorem 161.162.
Uses the two explicitly printed Pieri charts (161.62) in pieri.py.
The rational ranks are computed on generated exceptional coordinates.
"""
from collections import defaultdict, Counter
from functools import cache
from itertools import product, permutations
from flint import fmpq as Q,fmpq_mat as Mat
from pieri import (row,diagram,tables,swap,perm,combination,opened,coordinates,
                   incidence,annihilator,twelve)
from characters import shape,parts,horizontal,corners
from local_cycles import sign

@cache
def byprefix(lam,m):
    z=defaultdict(list)
    for t in tables(lam,m):z[diagram(t[:m])].append(t[m:])
    return z

def antisym(q):
    for a in permutations(range(q)):
        inv=tuple(a.index(i) for i in range(q))
        yield a,tuple(2*i+j for i in inv for j in range(2)),sign(a)

def operator(lam,mu,q):
    """Basis of signed intertwiners under simultaneous pair permutation."""
    m=sum(lam)-2*q
    M=byprefix(lam,m)
    V=byprefix(mu,m)
    out=defaultdict(list)
    width=0
    for prefix in set(V)&set(M):
        t=row(prefix)
        src=V[prefix]
        dst=M[prefix]
        proj=[]
        for d in dst:
            y={t+d:1}
            for i in range(q):y=combination([(1,y),(1,swap(y,m+2*i))])
            if y:proj.append(y)
        if not proj:continue
        # Compute sign projection on Hom via block permutations.
        # In Q, rational RREF selects a basis regardless of normalization.
        srcperms={a:[perm({t+u:1},a,m) for u in src] for a,g,s in antisym(q)}
        rows=[]
        for y in proj:
            images=[(a,s,perm(y,g,m)) for a,g,s in antisym(q)]
            for u0 in src:
                cells=[]
                for i in range(len(src)):
                    z=combination((s*srcperms[a][i].get(t+u0,0),v) for a,s,v in images)
                    cells.extend(z.get(t+b,0) for b in dst)
                if any(cells):rows.append(cells)
        if not rows:continue
        B,d=Mat(rows).rref()
        for i,u in enumerate(src):
            for j in range(d):
                z={v:B[j,i*len(dst)+k] for k,v in enumerate(dst) if B[j,i*len(dst)+k]}
                if z:out[prefix,u].append((width+j,z))
        width+=d
    return out,width

def gen_basis(lam,coeff,q):
    offsets={}
    total=0
    for mu,c in coeff.items():
        op,r=operator(lam,mu,q)
        if not r:continue
        for i in range(len(c)):
            offsets[mu,i]=(total,op)
            total+=r
    return offsets,total

def face(lam,dom,cod,q,verbose=False):
    """Return multiplicity rank, full source and full target dimensions.
    Open one of q pairs, put the two new singleton labels before all
    unopened pairs, then return the full label order with its sign.
    """
    n=sum(lam)
    m=n-2*q
    tests,w=gen_basis(lam,cod,q-1)
    ranks={}
    width=0
    selectors=[]
    # Use one tableau prefix for each old singleton shape.
    for mu,cs in dom.items():
        if not any(t in byprefix(lam,m) for t in byprefix(mu,m)):continue
        rank=operator(lam,mu,q)[1]
        width+=rank*len(cs)
        if rank==0:continue
        if verbose:print("Incoming",mu,len(cs),rank,flush=True)
        for copy in range(len(cs)):
            for tab in tables(mu,m):
                if diagram(tab[:m]) not in byprefix(lam,m):continue
                for j in range(q):
                    order=tuple(q-1 if i==j else i-(i>j) for i in range(q))
                    before=perm({tab:1},order,m)
                    full=tuple([2*j,2*j+1]+[i for i in range(q*2) if i//2!=j])
                    mid=tuple(list(range(2,q+1))+[0,1])
                    for name,v in opened(cod,(mu,copy),before).items():
                        if name not in tests:continue
                        start,test=tests[name]
                        for t,coeff in perm(v,mid,m).items():
                            key=diagram(t[:m+2]),t[m+2:]
                            for col,tail in test.get(key,()):
                                from_d={t[:m+2]+u:a for u,a in tail.items()}
                                for r,z in perm(from_d,full,m).items():
                                    k=mu,copy,tab,r
                                    if k not in ranks:ranks[k]=Counter()
                                    ranks[k][col+start]+=(-1)**j*coeff*z
    # Keep independent rational equations. Once the dimension of the
    # space of all signed intertwiners is exhausted, no more suffice.
    pivots={}
    for k,qrow in ranks.items():
        r={i:x for i,x in qrow.items() if x}
        while r:
            i=min(r)
            z=r[i]
            if i not in pivots:
                pivots[i]={j:Q(v)/z for j,v in r.items()}
                selectors.append(k)
                break
            for j,t in pivots[i].items():
                u=r.get(j,0)-t*z
                if u:r[j]=u
                else:r.pop(j,None)
    print("Boundary rank, source width, target width",len(pivots),width,w)
    assert len(pivots)<=width
    return len(pivots),width,w

def target13(lam,C,E):
    B={}
    chosen=sorted(set(u for f in parts(12) if horizontal(lam,f)
                  for u in parts(13) if f in corners(u)))
    for u in chosen:
        cols=coordinates(u,E)
        if not cols:continue
        eq=incidence(u,E,C)
        g=annihilator(cols,eq)
        print("Thirteen-flag generated upper",u,len(cols),len(g),flush=True)
        if g:B[u]=g
    return B

if __name__=='__main__':
    C,E=twelve(False)
    lam=shape(644)
    r,w,y=face(lam,C,E,3,True)
    assert (r,w,y)==(121,194,167)
    B=target13(lam,C,E)
    a,y1,z=face(lam,E,B,2)
    assert z==49 and y1==y and a==45
    print("Residual dimension in the generated model:",y-r-a)
