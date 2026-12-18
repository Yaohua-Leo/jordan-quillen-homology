"""Exhaustive rational certificate at negative [543] inside [644].
This checker works on uncompressed non-plane trees. It requires only
Python, NumPy, the standard-tableau and tree enumerators, and the compact
integer recipe. No modular solve is used. Common denominators are cleared
before testing all identities. Every integer division checks its remainder.
"""
from collections import defaultdict,Counter
from functools import cache
from itertools import product,combinations
from math import lcm,factorial,gcd
from pathlib import Path
import json,sys,time
import numpy as np
from characters import parts,shape
from ten_flags import tableaux,rooted,moves
if not __debug__:raise SystemExit('Run without -O.')
start=time.monotonic()
def log(*x):
    print(round(time.monotonic()-start,2),*x,flush=True)

def exact(x,d):
    y=x//d
    assert np.array_equal(y*d,x),('nonexact division',str(d)[:40])
    return y

class IntegerSpecht:
    """Two columns of vectors in Young's rational seminormal form."""
    def __init__(self,lam):
        self.lam=lam
        self.n=sum(lam)
        self.tabs=tableaux(lam)
        self.f=len(self.tabs)
        ids={t:j for j,t in enumerate(self.tabs)}
        self.generators=[]
        for i in range(self.n-1):
            negative=[]
            a=[];b=[];d=[]
            for j,t in enumerate(self.tabs):
                delta=t[i+1][1]-t[i+1][0]-t[i][1]+t[i][0]
                if delta==-1:negative.append(j)
                if abs(delta)==1:continue
                h=ids[t[:i]+(t[i+1],t[i])+t[i+2:]]
                if h<j:continue
                a.append(j);b.append(h);d.append(delta)
            self.generators.append((np.array(negative,dtype=np.int32),
                    np.array(a,dtype=np.int32),np.array(b,dtype=np.int32),
                    np.asarray(d,dtype=object)[:,None]))
    def step(self,X,i):
        z,u,v,d=self.generators[i]
        A=X[u];B=X[v]
        q=exact(A-B,d)
        Y=X.copy()
        Y[u]=B+q
        Y[v]=A+q
        Y[z]=-X[z]
        return Y
    def act(self,X,g,off=0):
        for j in moves(tuple(g)):X=self.step(X,off+j)
        return X
    def zeros(self):
        return np.zeros((self.f,2),dtype=object)
    def product(self,X,t,i):
        if t=='s':return X
        a,b=t
        k=width(a)
        order=tuple(range(k,k+width(b)))+tuple(range(k))
        Y=exact(X+self.act(X,order,i),2)
        return self.product(self.product(Y,a,i),b,i+k)
    @cache
    def first(self,r):
        groups=defaultdict(lambda:defaultdict(list))
        for j,t in enumerate(self.tabs):
            u=t[:r]
            mu=tuple(u0 for i in range(len(self.lam)) if (u0:=sum(h==i for h,c in u)))
            groups[mu][t[r:]].append(j)
        poles=[]
        for mu,B in groups.items():
            ids=np.array(list(B.values()),dtype=np.int32)
            for v in ids:assert tuple(self.tabs[j][:r] for j in v)==tableaux(mu)
            poles.append((mu,ids))
        return poles

@cache
def width(t):
    return 1 if isinstance(t,(str,int)) else width(t[0])+width(t[1])
@cache
def key(t):
    return width(t),str(t)
def number(t,seq):
    if t=='s':return next(seq)
    return (number(t[0],seq),number(t[1],seq))
def label(ts):
    g=iter(range(sum(map(width,ts))))
    return tuple(number(t,g) for t in ts)
def canonical(t):
    if isinstance(t,int):return 's',(t,)
    a,b=map(canonical,t)
    if str(a[0])>str(b[0]):a,b=b,a
    return (a[0],b[0]),a[1]+b[1]
def central(trees,n,signed):
    # Start at the vertex carrying the three given branches. A move
    # across an internal edge negates a balanced form and preserves a
    # usual cyclic Jordan operation. At a bisection remember orientation.
    assert sum(map(width,trees))==n
    c=1
    while True:
        a,b,h=sorted(trees,key=width)
        if 2*width(h)<n:
            z=sorted(map(canonical,(a,b,h)),key=lambda x:key(x[0]))
            break
        if 2*width(h)==n:
            left=canonical((a,b))
            right=canonical(h)
            z=[left,right]
            if key(left[0])>key(right[0]):
                z.reverse()
                if signed:c=-c
            break
        if signed:c=-c
        trees=(h[0],h[1],(a,b))
    return tuple(t for t,v in z),sum((v for t,v in z),()),c

def patterns(n,r):
    for s in parts(n):
        if len(s)!=r or (r==3 and s[0]*2>=n):continue
        for t in product(*(rooted(k,0) for k in s[::-1])):
            if all(key(a)<=key(b) for a,b in zip(t,t[1:])):yield t
def centers(n):
    yield from patterns(n,3)
    L=rooted(n//2,0)
    for i,t in enumerate(L):
        for u in L[i:]:yield (t,u)

def internal(t,off):
    if t=='s':return
    a,b=t
    if a==b:yield off,width(a)
    yield from internal(a,off)
    yield from internal(b,off+width(a))
def autos(ts,signed):
    pos=0
    for j,t in enumerate(ts):
        r=width(t)
        for k,q in internal(t,pos):yield k,q,1
        if j and ts[j-1]==t:yield pos-r,r,(-1 if signed and len(ts)==2 else 1)
        pos+=r

def embed(old,big):
    index={t:j for j,t in enumerate(big.tabs)}
    return np.array([index[t+((0,5),(2,3))] for t in old.tabs],dtype=np.int32)

class Recipe:
    """Decode the integer data. The global checks below do not assume
    that the auxiliary pruning maps have any mathematical properties."""
    def __init__(self,filepath):
        self.F=IntegerSpecht((5,4,3))
        self.V=IntegerSpecht((6,4,4))
        self.vert=embed(self.F,self.V)
        data=json.loads(Path(filepath).read_text(encoding='ascii'))
        small=lcm(*(d[0] for key,d in data.items() if key[0]=='h'))
        large=lcm(*(d[0] for key,d in data.items() if key[0]!='h'))
        self.unit=small*large*2**16*factorial(14)**5
        self.vectors={}
        self.local={}
        for name,x in data.items():
            if name[0]=='h':
                typ,j=name[1:].split('-')
                mu=shape(typ)
                t=rooted(sum(mu),0)[int(j)]
                d,M=x
                self.local[mu,t]=d,np.array(M,dtype=object)
                continue
            d,I,B=x
            W=self.V if name[0]=='t' else self.F
            A=W.zeros()
            assert all(0<=i<W.f for i in I) and len(set(I))==len(I)
            A[I]=np.asarray(B,dtype=object)*(self.unit//d)
            self.vectors[name[0],shape(name[1:])]=A
    def lift(self,X):
        Y=self.V.zeros()
        Y[self.vert]=X
        return Y-self.V.step(Y,12)
    def word(self,tag,ts):
        A=self.F if tag=='s' else self.V
        X=self.vectors[tag,tuple(map(width,ts))]
        j=0
        for t in ts:
            X=A.product(X,t,j)
            j+=width(t)
        return X
    @cache
    def pruned(self,r,others):
        # Output slots are r-2 ordinary singletons, then the two oriented
        # slots, then the complementary trees. The first r-2 positions
        # are regular-word positions and are not multiplied together here.
        arms=[r-2]+list(map(width,others))
        permutation=sorted(range(len(arms)),key=lambda i:arms[i])
        offsets=np.cumsum([0]+arms).tolist()
        g=sum((tuple(range(offsets[j],offsets[j+1])) for j in permutation),())
        X=self.vectors['s',tuple(sorted(arms))]
        X=self.F.act(X,g)
        for j,t in enumerate(others):X=self.F.product(X,t,offsets[j+1])
        U=self.lift(X if len(others)==1 else -X)
        shuffle=tuple(range(r-2))+tuple(range(r,14))+(r-2,r-1)
        return self.V.act(U,shuffle)
    def correction(self,t,others):
        r=width(t)
        W=self.pruned(r,others)
        Y=self.V.zeros()
        for mu,I in self.V.first(r):
            d,M=self.local[mu,t]
            x=W[I].transpose(1,0,2).reshape(M.shape[1],-1)
            y=exact(M@x,d)
            Y[I]=y.reshape(M.shape[0],-1,2).transpose(1,0,2)
        return Y
    def full(self,ts):
        ans=self.word('t',ts)
        off=0
        for i,t in enumerate(ts):
            r=width(t)
            if r>=4:
                U=self.correction(t,ts[:i]+ts[i+1:])
                g=tuple(range(off,off+r))+tuple(range(off))+tuple(range(off+r,14))
                ans+=self.V.act(U,g)
            off+=r
        return ans
    def make(self):
        F={ts:self.word('s',ts) for ts in centers(12)}
        Y={}
        for i,t in enumerate(centers(14)):
            Y[t]=self.full(t)
            if i%20==0:log('Decoded',i+1,'trivalent patterns')
        self.pruned.cache_clear()
        return F,Y

def verify_symmetry(store,A,signed):
    assert set(store)==set(centers(A.n))
    count=0
    for ts,z in store.items():
        for off,r,c in autos(ts,signed):
            y=A.act(z,tuple(range(r,2*r))+tuple(range(r)),off)
            assert np.array_equal(y,c*z),(ts,off,r,c)
            count+=1
    log('Automorphism generators',A.n,len(store),count)

def pairs(v):
    a,b,c,d=v
    return [((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))]

def verify_stars(A,store,marks=None):
    count=0
    for q,ts in enumerate(patterns(A.n,5)):
        arms=label(ts)
        base=None
        for i,a in enumerate(arms):
            value=A.zeros()
            for x,y in pairs([b for j,b in enumerate(arms) if j!=i]):
                key,g,c=central((a,x,y),A.n,marks is None)
                value+=c*A.act(store[key],g)
            if marks is None:
                assert not np.any(value),(ts,i,'old balanced relation')
            else:
                if isinstance(a,int):
                    for j,b in enumerate(arms):
                        if i==j or not isinstance(b,int):continue
                        key,g,c=central(tuple(t for k,t in enumerate(arms) if k not in (i,j)),12,True)
                        value-=c*A.act(marks[key],g+(a,b))
                if i==0:base=value
                else:assert np.array_equal(base,value),(ts,i,'quartic extension')
            count+=1
        if q%25==0:log('Checked stars',A.n,q+1)
    log('All pointed sums',A.n,count)
    assert count=={12:345,14:1605}[A.n]

def independent(F):
    first=None
    for w in F.values():
        for a,b in w:
            if a or b:
                if first is None:first=a,b
                if a*first[1]!=b*first[0]:return True
    return False

def verify(R,F,Y):
    assert independent(F)
    verify_symmetry(F,R.F,True)
    verify_stars(R.F,F)
    verify_symmetry(Y,R.V,False)
    lifted={s:R.lift(v) for s,v in F.items()}
    verify_stars(R.V,Y,lifted)
    log('Two independent old forms. Both admit exact rational extensions.')

if __name__=='__main__':
    r=Recipe(Path(__file__).with_name('spine-543-rational.json'))
    F,Y=r.make()
    log('Integer vector pairs',len(F),len(Y))
    verify(r,F,Y)
