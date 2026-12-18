"""First quadratic operator cut in total weight 13, computed in genuine
Jordan coordinates, using the twelve-flag centroid modules. No special
approximation of the tail of length 7--10 is taken.
"""
import numpy as np
import scipy.sparse as sp
from functools import cache
from collections import defaultdict,Counter
import itertools as it
import sys,os,time
from pathlib import Path
import centroid as ce
from characters import parts,corners,horizontal,shape,specht,lr
from branch_bounds import genuine
from beck_relations import L,relation
from pieri import row,diagram,pieri,swap_data
from exceptional import byprefix
from ten_flags import moves,rooted

assert ce.p==101
p=ce.p
if not __debug__:raise SystemExit('Use without -O')
if os.environ.get('JQ_ACCEL'):
    from large_centroid import rref
else:rref=ce.rref
actual=genuine(12)
def kernel(A):
    R,I=rref(A)
    rem=np.setdiff1d(np.arange(A.shape[1]),I)
    W=np.zeros((A.shape[1],len(rem)),np.int32)
    W[rem,np.arange(len(rem))]=1
    if len(I):W[I]=(-R[:,rem])%p
    return W
def mm(A,B):
    assert A.shape[1]*10000<2**50
    V=np.asarray(A,dtype=np.float64)@np.asarray(B,dtype=np.float64)
    return (V.astype(np.int64)%p).astype(np.int32)

def first_head(j):
    # Every polarized commutator, up to permuting its j ordinary labels.
    from local_cycles import order
    def decorate(t):
        if isinstance(t,str):return next(names)
        return tuple(decorate(u) for u in t)
    for a,b,c in [x for x in parts(j) if len(x)==3]:
        for aa,bb,cc in it.product(rooted(a,0),rooted(b,0),rooted(c,0)):
            names=iter("abcdef"[:j])
            yield relation(decorate(aa),decorate(bb),decorate(cc))

def prefix_local(r):
    if r==0:return ((),)
    return tuple((a,)+v for a in (1,2) if r>=a for v in prefix_local(r-a))

@cache
def expansion(j):
    answer=[]
    for rel in first_head(j):
        w=defaultdict(Counter)
        for mon,n in rel.items():
            if len(mon[0])!=2:continue
            pair=tuple(ord(i)-97 for i in mon[0])
            others=tuple(i for i in range(j) if i not in pair)
            start=[(j-2,)]  # formal compressed pair is last
            # Moving the successive suffix multipliers across the invariant
            # form reverses their order. The first one acts on the root first.
            for letter in mon[1:]:
                a=tuple(others.index(ord(i)-97) for i in letter)
                start=[x for t in start for q in it.permutations(a) for x in (q+t,t+q)]
            for g in start:w[others+pair][g]+=n
        v={q:[(g,c) for g,c in d.items() if c] for q,d in w.items()}
        answer.append({q:x for q,x in v.items() if x})
    return answer

def coeff_table(mu):
    A=ce.Space(mu)
    M=ce.differential(A,1)
    Z=kernel(M.toarray())
    assert Z.shape[1]==actual[mu]
    assert not np.any((M@Z)%p)
    byarm={}
    start=0
    for s in A.shapes(0):
        ff,k,_=A.pointing(s,False)
        F=(ff[0]@Z[start:start+k])%p
        start+=k
        for r in set(s):
            if r<2:continue
            j=s.index(r)
            order=tuple(i for i in range(len(s)) if i!=j)+(j,)
            S=tuple(s[i] for i in order)
            Y=(A.reorder(s,order)@F)%p
            ids=A.ids(S)
            data=defaultdict(list)
            for i,b in enumerate(ids):
                rows=tuple(v[0] for v in A.tabs[b])
                data[diagram(rows[:-r])].append((rows[:-r],rows[-r:],i))
            for d,items in data.items():
                prefixes=sorted(set(t[0] for t in items))
                tails=sorted(set(t[1] for t in items))
                lookup={(a,b):i for a,b,i in items}
                block=np.array([[lookup[h,w] for w in tails] for h in prefixes])
                byarm[S,d]=(prefixes,tails,Y[block])
    assert start==Z.shape[0]
    return byarm

def frac(z):return int(z.numerator)*pow(int(z.denominator),-1,p)%p
@cache
def axis(mu,alpha):
    pre=row(alpha)
    tail=tuple(byprefix(mu,len(pre)).get(alpha,()))
    ids={w:i for i,w in enumerate(tail)}
    out=[]
    for i in range(sum(mu)-len(pre)-1):
        d=np.zeros(len(tail),dtype=np.int32)
        k=np.zeros(len(tail),dtype=np.int32)
        c=np.zeros(len(tail),dtype=np.int32)
        for j,t in enumerate(tail):
            for v,z in swap_data(pre+t,len(pre)+i):
                if v==pre+t:d[j]=frac(z)
                else:
                    h=ids[v[len(pre):]]
                    k[h]=j
                    c[h]=frac(z)
        out.append((d[:,None],k,c[:,None]))
    return tail,out

def action(G,W,g,offset=0):
    for i in moves(tuple(g)):
        d,k,c=G[offset+i]
        W=(d*W+c*W[k])%p
    return W

@cache
def subgroup(mu,alpha,nu,lam):
    a=row(alpha)
    Y,_=axis(mu,alpha)
    T,_=axis(lam,alpha)
    index={t:i for i,t in enumerate(T)}
    out=np.zeros((len(T),len(Y)),np.int32)
    for j,t in enumerate(Y):
        if diagram(a+t[:-1])!=nu:continue
        for u,c in pieri(a+t[:-1],lam).items():
            out[index[u[len(a):]],j]=frac(c)
    return out

def prefix_action(G,r,j,seq,V):
    # Ordered exterior complement of r-j+1 ordinary old leaves. Each
    # multiplier either adds one old letter or a symmetric old pair.
    start=0
    for size in seq:
        rot=tuple(range(size,r-start))+tuple(range(size))
        V=(V+action(G,V,rot,start))%p
        if size==2:V=(V+action(G,V,(1,0),start))%p
        start+=size
    assert start==r-j+1
    return V

@cache
def operator_maps(mu,alpha,nu,lam,tails,j):
    r=sum(mu)-sum(alpha)
    k=r-j+1
    T,G=axis(mu,alpha)
    _,R=axis(lam,alpha)
    E=np.zeros((len(T),len(tails)),np.int32)
    for i,t in enumerate(tails):E[T.index(t),i]=1
    A=subgroup(mu,alpha,nu,lam)
    ans=[]
    for seq in prefix_local(k):
        V=prefix_action(G,r,j,seq,E)
        for rel in expansion(j):
            res=np.zeros((A.shape[0],V.shape[1]),np.int32)
            for restore,words in rel.items():
                U=sum((c*action(G,V,g,k) for g,c in words),np.zeros_like(V))%p
                local=(A@U)%p
                res+=action(R,local,restore,k)
            ans.append(res%p)
    return np.vstack(ans)

def pieces(lam):
    return [(mu,nu) for mu in actual for nu in corners(mu) if horizontal(lam,nu) and actual[mu]]

class Tests:
    def __init__(self,lam,table):
        self.lam=lam
        self.forms=pieces(lam)
        self.d=sum(actual[mu] for mu,nu in self.forms)
        self.groups=defaultdict(list)
        pos=0
        for mu,nu in self.forms:
            for (s,alpha),(prefix,tails,W) in table[mu].items():
                if not contains0(nu,alpha):continue
                self.groups[s,alpha].append((pos,mu,nu,prefix,tuple(tails),W))
            pos+=actual[mu]
        self.K=np.eye(self.d,dtype=np.int32)
    def run(self,j,trace=False):
        old=self.K.shape[1]
        for s,alpha in sorted(self.groups,key=lambda item:(-item[0][-1],item[0],item[1])):
            r=s[-1]
            if r<j-1:continue
            terms=self.groups[s,alpha]
            first=terms[0][3]
            # All linear combinations of the branches away from the marked
            # branch are allowed. The prefix coordinate basis depends on
            # (s,alpha) only, including the case of equal branch sizes.
            maps=[];blocks=[]
            for pos,mu,nu,pr,tails,V in terms:
                assert pr==first
                mats=operator_maps(mu,alpha,nu,self.lam,tails,j)
                maps.append(mats)
                blocks.append(mm(V.reshape(-1,actual[mu]),self.K[pos:pos+actual[mu]]).reshape(
                              len(pr),len(tails),self.K.shape[1]))
            if not maps:continue
            Z=np.hstack(maps)
            V=np.concatenate(blocks,axis=1)
            rows,_=rref(Z)
            if not rows.size:continue
            for k in range(0,len(rows),24):
                loc=mm(rows[k:k+24],V.transpose(1,0,2).reshape(V.shape[1],-1))
                loc=loc.reshape(-1,V.shape[2])
                small=kernel(loc)
                if small.shape[1]!=V.shape[2]:
                    self.K=mm(self.K,small)
                    V=mm(V.reshape(-1,V.shape[2]),small).reshape(len(first),V.shape[1],small.shape[1])
                if not self.K.shape[1]:break
            if trace:print(j,s,alpha,len(rows),'remaining',self.K.shape[1],flush=True)
            if not self.K.shape[1]:break
        return old-self.K.shape[1]

def contains0(nu,alpha):
    return len(alpha)<=len(nu) and all(x>=y for x,y in zip(nu,alpha))

R2={3:[3],4:[31],5:[32,221],6:[411,33,321,222,2211]}
def source(lam,j):
    prev=genuine(14-j)
    return sum(lr(lam,shape(m),v)*sum(d for t,d in prev.items() if v in corners(t))
               for m in R2[j] for v in parts(13-j))

if __name__=='__main__':
    labs=[shape(int(a)) for a in sys.argv[1:] if a.isdigit()] or [shape(x) for x in [661,544,643,6511]]
    cache0={}
    t0=time.time()
    for lam in labs:
        for mu,nu in pieces(lam):
            if mu not in cache0:
                cache0[mu]=coeff_table(mu)
                print("Actual 12-flag quotient",mu,actual[mu],round(time.time()-t0,1),flush=True)
        Q=Tests(lam,cache0)
        print("Target width",lam,Q.d,flush=True)
        gains=[]
        widths=[]
        for j in range(3,7):
            op=Q.run(j,'--verbose' in sys.argv)
            gains.append(op)
            widths.append(source(lam,j))
            print("Operator weight",j,"rank gain",op,"source",widths[-1],
                  "elapsed",round(time.time()-t0,1),flush=True)
            assert op<=widths[-1]
        print("Result",lam, widths,gains,'upper bound on the actual kernel',
              sum(widths)-sum(gains),flush=True)
        operator_maps.cache_clear()
