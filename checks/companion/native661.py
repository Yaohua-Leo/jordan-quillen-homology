"""Native quartic coordinates for the old GL2 determinant at cutoff six.
Evaluate words in x,y,t, with t present once. Each basis word e(u)=u+u*
uses both orientations even for palindromes. Rows are c(a,b,c|d).
"""
from itertools import product,permutations
from functools import cache,lru_cache
from collections import Counter,defaultdict
from pathlib import Path
from time import monotonic as clock
from math import gcd,lcm
import sys
import numpy as np
import scipy.sparse as sp
from flint import nmod_mat
from characters import determinant
if not __debug__:raise SystemExit('Run without -O')
start=clock()
def timing(*x):
    print(round(clock()-start,2),*x,flush=True)
def rev(w):
    return min(w,w[::-1])
def wt(w):
    return w.count('x'),w.count('y'),w.count('t')
def minus(a,b):
    return tuple(x-y for x,y in zip(a,b))
words=sorted([w for n in range(1,7) for t in product('xyt',repeat=n)
         if t.count('t')<=1 for w in (''.join(t),) if w<=w[::-1]])
ids={w:i for i,w in enumerate(words)}
weights=[wt(w) for w in words]
bydeg=defaultdict(list)
for i,w in enumerate(weights):bydeg[w].append(i)
bare=[ids[rev(w.replace('y','x'))] for w in words]

@lru_cache(maxsize=40000)
def blocks(m,r,lo=0):
    if r==1:return tuple((v,) for v in bydeg.get(m,()) if v>=lo)
    if min(m)<0 or sum(m)<r or sum(m)>6*r:return ()
    vs=[]
    for w,items in bydeg.items():
        n=minus(m,w)
        if min(n)<0 or sum(n)<r-1 or sum(n)>6*(r-1):continue
        for i in items:
            if i>=lo:vs.extend((i,)+q for q in blocks(n,r-1,i))
    return tuple(vs)

def labels(m,r,s):
    for a in product(*(range(x+1) for x in m)):
        b=minus(m,a)
        if not r<=sum(a)<=6*r or not s<=sum(b)<=6*s:continue
        left=blocks(a,r)
        right=blocks(b,s)
        for x in left:
            for y in right:yield x+y

def key(a,b,c,d):
    x,y,z=sorted((a,b,c))
    return (x,y,z,d)

def system():
    coords={x:i for i,x in enumerate(labels((6,6,1),3,1))}
    assert len(coords)==61596
    return coords

@cache
def L(x,y):
    a,b=words[x],words[y]
    if len(a)+len(b)>6:return ()
    return tuple(ids[rev(i+j)] for i in (a,a[::-1]) for j in (b,b[::-1]))

@cache
def allwords(x,y):
    b=L(x,y)
    return tuple(Counter(b).items())

def packseq(V):
    return sp.csr_matrix((V[0],V[1],V[2]),shape=V[3])

def quintics(C):
    values=[]
    ix=[]
    ptr=[0]
    for a,b,c,d,e in labels((6,6,1),3,2):
        for i in L(d,e):
            ix.append(C[a,b,c,i]);values.append(1)
        for x,y,t in ((a,b,c),(b,c,a),(c,a,b)):
            for i in L(x,y):
                ix.extend([C[key(i,d,e,t)],C[key(d,e,t,i)]])
                values.extend((1,-1))
        ptr.append(len(ix))
    assert len(ptr)-1==105117,(len(ptr)-1,)
    A=sp.csr_matrix((np.array(values,dtype=np.int32),np.array(ix,np.int32),np.array(ptr,np.int32)),
                    shape=(len(ptr)-1,len(C)))
    A.sum_duplicates();A.eliminate_zeros()
    return A

def lowerings(C,a='x',b='y'):
    m=(7,5,1) if a=='x' else (5,7,1)
    lookup=[[ids[rev(w[:i]+b+w[i+1:])] for i,s in enumerate(w) if s==a] for w in words]
    ix=[]
    ptr=[0]
    for t in labels(m,3,1):
        for j,v in enumerate(t):
            for u in lookup[v]:
                ix.append(C[key(*(t[:j]+(u,)+t[j+1:]))])
        ptr.append(len(ix))
    assert len(ptr)-1==53919
    A=sp.csr_matrix((np.ones(len(ix),dtype=np.int32),np.array(ix,np.int32),np.array(ptr,np.int32)),shape=(len(ptr)-1,len(C)))
    A.sum_duplicates()
    return A

def layout(t):
    return key(*(bare[i] for i in t))

def project(C,lower,p):
    groups=defaultdict(list)
    for q,i in C.items():groups[layout(q)].append(i)
    rows=defaultdict(list)
    for j,q in enumerate(labels((7,5,1),3,1)):rows[layout(q)].append(j)
    I=[];J=[];V=[]
    shift=0
    for k,cols in groups.items():
        A=lower[rows[k],:][:,cols]
        rr,rk=nmod_mat(A.toarray().tolist(),p).rref()
        if rk==len(cols):continue
        piv=[]
        for a in range(rk):
            j=next(q for q in range((piv[-1]+1 if piv else 0),len(cols)) if rr[a,q])
            piv.append(j)
        for j in sorted(set(range(len(cols)))-set(piv)):
            I.append(cols[j]);J.append(shift);V.append(1)
            for a,i in enumerate(piv):
                z=int(rr[a,j])
                if z:
                    I.append(cols[i]);J.append(shift);V.append(-z if z<p//2 else p-z)
            shift+=1
    assert shift==7677,shift
    M=sp.csr_matrix((np.asarray(V,np.int32),(I,J)),shape=(len(C),shift))
    R=lower@M
    assert not (R.data%p).any()
    return M

def save(path,C,W):
    with Path(path).open('w',encoding='ascii') as f:
        for i,t in enumerate(C):
            if np.any(W[i]):
                f.write(' '.join([*(words[j] for j in t),*(str(int(c)) for c in W[i])])+'\n')

def load(path,C):
    W=np.zeros((len(C),3),dtype=np.int64)
    for line in Path(path).read_text().splitlines():
        a,b,c,d,*v=line.split()
        W[C[key(ids[a],ids[b],ids[c],ids[d])]]=list(map(int,v))
    return W

def sextic_seed(v):
    # (94.3), coefficient of four independent copies of x.
    # Symmetries divide out the common harmless multiplicities.
    terms=Counter()
    *xx,y=v
    for a,b,c,d in permutations(xx):
        for i,ci in allwords(a,b):
            for j,cj in allwords(i,c):
                terms[tuple(sorted((j,d,y)))]+=ci*cj
            for j,cj in allwords(i,y):
                terms[tuple(sorted((j,c,d)))]-=2*ci*cj
            for j,cj in allwords(c,d):
                terms[tuple(sorted((i,j,y)))]-=ci*cj
            for j,cj in allwords(c,y):
                terms[tuple(sorted((i,j,d)))]+=ci*cj
        for i,ci in allwords(b,y):
            for j,cj in allwords(a,i):
                terms[tuple(sorted((j,c,d)))]+=ci*cj
    return {t:z for t,z in terms.items() if z}

def sextic_check(C,W):
    # Compute the triple once when several distinguished words occur
    # with the same four symmetric inputs and one extra input.
    count=0
    for m in product(range(7),range(7),range(2)):
        base=blocks(m,4)
        rest=minus((6,6,1),m)
        if not base or sum(rest)<2:continue
        for d,q in bydeg.items():
            tail=bydeg.get(minus(rest,d),[])
            if not tail:continue
            for z in base:
                for a in q:
                    result=sextic_seed(z+(a,))
                    for v in tail:
                        count+=1
                        if not result:continue
                        ids0=[C[t+(v,)] for t in result]
                        x=np.asarray(list(result.values()),np.int64)@W[ids0]
                        assert not np.any(x),(z,a,v,x)
    assert count==129635,count
    timing("All sextic columns:",count)

def verify():
    C=system()
    W=load(Path(__file__).with_name('native661-witness.txt'),C)
    assert int(np.max(np.abs(W)))*24*6*16<2**63-1
    r=nmod_mat((W%101).tolist(),101).rank()
    assert r==3
    for A in [lowerings(C),lowerings(C,'y','x'),quintics(C)]:
        assert not np.any(A@W)
        timing("Checked all integer pairings:",A.shape)
    sextic_check(C,W)
    print('Three independent integral functionals, all four annihilator lists verified.')

if __name__=='__main__':
    if '--verify' in sys.argv:verify()
    else:
        C=system();timing("Coordinate count",len(C))
        Lx=lowerings(C);timing("Lowering",Lx.shape)
        Q=quintics(C);timing("Quintic",Q.shape,Q.nnz)
        W=project(C,Lx,1000003);timing("Projection",W.shape,W.nnz)
        B=Q@W
        timing("Compressed matrix",B.shape,B.nnz,max(abs(B.data)))
