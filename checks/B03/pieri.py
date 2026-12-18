"""Exact Pieri coordinates of the exceptional insertion maps.
This file also checks the two proposed rational subspaces (161.62) against
all incidence equations. Tableaux are growing sequences of row indices.
"""
from collections import Counter,defaultdict
from itertools import permutations,combinations,product
from functools import cache
from flint import fmpq as Q, fmpq_mat as Mat
from characters import shape,corners,horizontal,contains,parts
from ten_flags import moves
from local_cycles import sign

def row(lam):
    return tuple(i for i,x in enumerate(lam) for _ in range(x))

@cache
def diagram(t):
    return tuple(t.count(i) for i in range(max(t,default=-1)+1))

@cache
def tables(lam,prefix):
    if sum(lam)==prefix:return (row(lam),)
    out=[]
    for mu in corners(lam):
        b=next(i for i,a in enumerate(lam) if (mu+(0,))[i]!=a)
        out.extend(t+(b,) for t in tables(mu,prefix))
    return tuple(out)

def combination(weighted):
    v=defaultdict(int)
    for c,t in weighted:
        if c:
            for i,x in t.items():v[i]+=x*c
    return {i:x for i,x in v.items() if x}

@cache
def swap_data(t,i):
    a,b=t[i:i+2]
    r=a-b+t[:i+1].count(b)-t[:i].count(a)
    assert r
    if r==1 or r==-1:return ((t,r),)
    return ((t,Q(1,r)),(t[:i]+(b,a)+t[i+2:],1+Q(1,r)))

def swap(z,i):
    out=defaultdict(int)
    for t,c in z.items():
        for v,a in swap_data(t,i):out[v]+=a*c
    return {i:x for i,x in out.items() if x}

def perm(z,g,start=0):
    for i in moves(tuple(g)):
        z=swap(z,start+i)
    return z

@cache
def pieri(t,lam):
    mu=diagram(t)
    assert horizontal(lam,mu) and sum(lam)==sum(mu)+2
    c=t+tuple(i for i,k in enumerate(lam) for _ in range(k-(mu+(0,))[i]))
    return combination([(1,{c:1}),(1,swap({c:1},len(t)))])

def coordinates(lam,prev):
    return [(mu,k,v) for mu in prev for k in range(len(prev[mu]))
            for v in corners(mu) if horizontal(lam,v)]

def op_columns(lam,typename,V):
    """One last binary expansion as a list of Pieri-coordinate vectors."""
    mu,k=typename
    out=defaultdict(list)
    for t,z in V.items():
        delta=diagram(t[:-1])
        if horizontal(lam,delta):
            out[mu,k,delta].append((z,pieri(t[:-1],lam)))
    return {key:combination(v) for key,v in out.items()}

def opened(linear,typename,V):
    out={}
    for lam,words in linear.items():
        entries=op_columns(lam,typename,V)
        if not entries:continue
        for i,word in enumerate(words):
            z=combination((word.get(k,0),v) for k,v in entries.items())
            if z:out[lam,i]=z
    return out

def collect(mat,tag,terms):
    for column,values in terms.items():
        for t,x in values.items():
            mat[tag,t][column]+=x

def incidence(lam,prev,prevprev):
    n=sum(lam)
    mat=defaultdict(Counter)
    def two(lab,inp):
        out={}
        for name,V in opened(prev,lab,inp).items():
            v=perm(V,(2,0,1),n-4)
            for col,q in op_columns(lam,name,v).items():out[col]=q
        return out
    for mu,w in prevprev.items():
        for j in range(len(w)):
            lab=mu,j
            for t in tables(mu,n-4):
                x=two(lab,{t:1})
                y=two(lab,swap({t:1},n-4))
                z={col:combination([(1,x.get(col,{})),(-1,perm(y.get(col,{}),(2,3,0,1),n-4))])
                   for col in set(x)|set(y)}
                collect(mat,(lab,t),z)
    return mat

def annihilator(cols,eq):
    rows=[[r.get(c,0) for c in cols] for r in eq.values() if any(r.values())]
    if not rows:return [{c:1} for c in cols]
    mat=Mat(rows)
    red,r=mat.rref()
    js=[next(j for j in range(red.ncols()) if red[i,j]) for i in range(r)]
    return [{**{cols[t]:1},**{cols[q]:-red[j,t] for j,q in enumerate(js) if red[j,t]}}
            for t in range(len(cols)) if t not in js]

def d2_image(n,prev,prevprev):
    space={}
    sizes={}
    for lam in parts(n):
        cols=coordinates(lam,prev)
        if not cols:continue
        eq=incidence(lam,prev,prevprev)
        N=annihilator(cols,eq)
        sizes[lam]=(len(cols),len(cols)-len(N))
        if N:space[lam]=N
    return space,sizes

def short(space):
    return {'%s'%''.join(map(str,s)):len(v) for s,v in space.items()}

def initial():
    A={shape(333):[{}]}
    B={shape(s):[{(shape(333),0,shape(332)):1}] for s in (433,4321,3331)}
    return A,B

def calibrations():
    keys=[(433,333),(433,432),(4321,3321),(4321,4311),(4321,432),(3331,3321),(3331,333)]
    vals={533:[ [1,0,Q(4,3),Q(3,4)],[0,1,Q(-3,5),Q(-33,80)] ],
       4331:[ [1,0,0,Q(4,3),4,Q(5,4),-3],[0,1,0,Q(-8,15),Q(-8,5),Q(1,2),Q(8,5)],
               [0,0,1,-3,-10,Q(-5,2),8] ]}
    return {shape(lam):[{(shape(a),0,shape(b)):y for (a,b),y in zip(
      [keys[i] for i in ([0,1,4,6] if lam==533 else range(7))],v) if y} for v in values]
      for lam,values in vals.items()}

def eleven(report=True):
    A,B=initial()
    D,sz=d2_image(11,B,A)
    for lam,rows in calibrations().items():
        eq=incidence(lam,B,A)
        assert len(D[lam])==len(rows)+1
        for r in rows:
            errs=[sum(x*r.get(j,0) for j,x in w.items()) for w in eq.values()]
            assert not any(errs),(lam,r,errs)
        D[lam]=rows
    if report:print("Eleven exceptional flags",short(D))
    assert short(D)=={'533':2,'3332':3,'4322':2,'4331':3,'4421':2,
              '5321':2,'33221':1,'43211':2,'44111':1,'52211':1}
    return D

def path_rows(lam,B,C):
    # Evaluate the quartic attached at the ninth flag of the exceptional
    # generator. The canonical final labels are old(0:8), a,b,c,i.
    result=defaultdict(Counter)
    first=opened(B,(shape(333),0),{row(shape(333)):1})
    for a,b,c in ((0,1,2),(1,2,0),(2,0,1)):
        # 1. Open the last flag of (pair, ci) or (c, pair*i).
        # 2. Move the compressed pair last. 3. Restore ordinary order.
        for coeff,order0 in ((1,(2,0,1)),(-1,(0,2,1))):
            for t,V in first.items():
                for key,V2 in opened(C,t,V).items():
                    V3=perm(V2,order0,8)
                    for col,z in op_columns(lam,key,V3).items():
                        value=perm(z,(c,3,a,b),8)
                        for tab,v in value.items():result[tab][col]+=coeff*v
    return result

def twelve(report=True):
    _,B=initial()
    C=eleven(report)
    result,sz=d2_image(12,C,B)
    for v in (4431,43311):
        lam=shape(v)
        cols=coordinates(lam,C)
        assert sz[lam]==(21 if v==4431 else 23,15)
        eq=incidence(lam,C,B)
        eq.update(path_rows(lam,B,C))
        g=annihilator(cols,eq)
        assert len(g)==len(result[lam])-1, (v,len(g),len(result[lam]))
        result[lam]=g
    if report:print('Twelve exceptional flags',short(result))
    return C,result

if __name__=='__main__':
    C,E=twelve()
    from characters import specht
    print('Dimensions',sum(specht(l)*len(g) for l,g in C.items()),
          sum(specht(l)*len(g) for l,g in E.items()))
    assert sum(specht(l)*len(g) for l,g in E.items())==431365
