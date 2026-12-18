"""A rational left inverse to the degree-two coboundary on the balanced block.

Inputs are coefficients of Omega(e_Oa ^ e_Ob ^ h_Oc), where Oa adds
the distinct orientations of a reversible word, with palindromes counted
once. Pair outputs are omega(e_Oa ^ e_Ob). The Cartan matrix h is diag(1,-1).
All word codes start with an initial 1 bit, then x=0 and y=1. Reverse
an index by reversing the bits after the initial 1, and take the minimum.

The program generates a DAG of sparse rational forms. No prime enters
the construction. Zero slots for words longer than a specified bound
implement the pullback of the truncated cochain.
"""
from functools import cache,lru_cache
from collections import Counter
from array import array
from itertools import combinations,permutations
from math import gcd
from time import monotonic
from pathlib import Path
import sys
import numpy as np
if not __debug__:raise SystemExit('Run the certificate with assertions enabled.')
D=384
home=Path(__file__).resolve().parent
SEEDS=["x x x x","x x x y","x x y y","x y y y","y y y y",
       "x x x yy","x x y yy","x x x yxy","x x x yyy","x x y yyy"]
BLOCKS=[tuple(sorted(set(permutations(s.split())))) for s in SEEDS]
POLYS=[Counter(''.join(t) for t in g) for g in BLOCKS]
def build_rules():
    # H - tail = sum c (prefix) P_i (suffix) in the free tensor algebra.
    rules=[]
    for i,P in enumerate(POLYS):
        ans=Counter({(i,'*'):1})
        w=P.copy()
        while True:
            hit=None
            for h in sorted(w,reverse=True):
                if not w[h]:continue
                for lhs,t,expr in rules:
                    k=h.find(lhs)
                    if k>=0:
                        hit=(h,k,lhs,t,expr)
                        break
                if hit:break
            if not hit:break
            h,k,lhs,t,expr=hit
            a,b=h[:k],h[k+len(lhs):]
            c=w.pop(h)
            for x,y in t.items():w[a+x+b]+=c*y
            for (j,pattern),z in expr.items():ans[j,a+pattern+b]-=c*z
        h=max(q for q in w if w[q]);v=w.pop(h)
        assert abs(v)==1
        expr={k:v*c for k,c in ans.items() if c}
        t={k:-v*c for k,c in w.items() if c}
        u=Counter({h:-1})
        u.update(t)
        for (j,pattern),z in expr.items():
            for a,b in POLYS[j].items():u[pattern.replace('*',a)]+=b*z
        assert not any(u.values())
        rules.append((h,t,expr))
    return rules
RULES=build_rules()
@cache
def rep(w):
    return min(w,w[::-1])
@cache
def num(w):
    a=1
    for c in rep(w):a=a*2+(c=='y')
    return a
def decode(n):
    return bin(int(n))[3:].replace('0','x').replace('1','y')
def d(w):return 1+(w==w[::-1])
def ori(w):return (w,) if w==w[::-1] else (w,w[::-1])
def pairs(nx,ny):
    n=nx+ny
    for t in combinations(range(n),ny):
        w=['x']*n
        for i in t:w[i]='y'
        q=''.join(w)
        for h in range(1,n//2+1):
            a,b=q[:h],q[h:]
            if a==rep(a) and b==rep(b) and num(a)<num(b):yield a,b

@cache
def plan(u):
    # Decompose [u]=u+reverse(u) by a cyclic rotation, using quadratic
    # operators at equal ends or a single product at a palindromic tail.
    n=len(u)
    assert n>1
    options=[]
    for offset in range(n):
        q=u[offset:]+u[:offset]
        r=min(offset,n-offset)
        if d(q[1:])==2:options.append((r,0,offset))
        if d(q[:-1])==2:options.append((r,1,offset))
        if q[0]==q[-1] and n>2:options.append((r,2,offset))
    if not options:
        assert n%2==1
        return tuple((1,u[i],u[i+1:]+u[:i],(-1)**i) for i in range(n))
    _,typ,j=min(options)
    out=[]
    if j<=n-j:
        for i in range(j):out.append((1,u[i],u[i+1:]+u[:i],2*(-1)**i))
    else:
        for i in range(n-1,j-1,-1):out.append((1,u[i],u[i+1:]+u[:i],2*(-1)**(n-i-1)))
    q=u[j:]+u[:j]
    c=(-1)**len(out)
    if typ==0:out.append((1,q[0],q[1:],c))
    if typ==1:out.append((1,q[-1],q[:-1],c))
    if typ==2:out.append((2,q[0],q[1:-1],c))
    return tuple(out)
def div(z,d):
    q,r=divmod(z,d)
    if r:raise ValueError((z,d))
    return q
def linear_sum(items):
    z=Counter()
    for x,c in items:z[x]+=c
    return tuple((x,c) for x,c in z.items() if c)
@cache
def prod(a,b):
    # Coefficients of 2*(Oa circ Ob) in the single-count orbit basis.
    return linear_sum((x,1) for u in ori(a) for v in ori(b)
                      for x in (u+v,v+u) if x==rep(x))
@cache
def wrap(a,v):
    # a^2 v + v a^2 + ava for an associative monomial a and orbit sum v.
    return linear_sum((x,1) for w in ori(v)
              for x in (a+a+w,w+a+a,a+w+a) if x==rep(x))
class Build:
    def __init__(self,nx=9,ny=9,maxlen=15):
        self.nx=nx;self.ny=ny;self.maxlen=maxlen
        self.clock=monotonic()
        self.inputs={}
        self.cached={}
        self.ptr=array('I',[0])
        self.index=array('i')
        self.coef=array('i')
        self.den=array('I')
        self.results=array('I')
        self.outid=array('I')
        self.stats=Counter()
        self.pwords=0
    def report(self):
        print(round(monotonic()-self.clock,2),len(self.den),'rows',len(self.index),
              'terms',len(self.inputs),'inputs',len(self.results),'outputs',
              self.stats,flush=True)
    def row(self,z,kind):
        z={k:v for k,v in z.items() if v}
        self.stats[kind]+=1
        h=gcd(D,*z.values())
        self.den.append(D//h)
        self.index.extend(z)
        self.coef.extend(c//h for c in z.values())
        self.ptr.append(len(self.index))
        return len(self.den)-1
    def add(self,z,a,b,c,v):
        # Add v * Omega on e_a,e_b,h_c in ordinary orbit coordinates.
        if max(len(a),len(b),len(c))>self.maxlen:return
        j,k=num(a),num(b)
        if j==k:return
        if j>k:j,k,v=k,j,-v
        t=(j<<34)|(k<<17)|num(c)
        z[-self.inputs.setdefault(t,len(self.inputs))-1]+=v
    def pure(self,z,i,v):
        # The polarized 6a^4 wedge v formula, using a^2,a^3 as
        # associative powers and 2a(av)-3a^2v=ava-a^2v-va^2.
        L=self.add
        def scalar(a,b,c,q):
            # Each monomial in a symmetric slot may be averaged with
            # its reverse. O is always in the middle Lie slot here.
            L(z,a,b,c,div(q*d(a)*d(b)*d(c),8))
        for a,b,c,t in BLOCKS[i]:
            # [P]=2P. Thus 2/6 divided by the CE scale 2.
            q=D//6
            for tail in ori(v):
                scalar(a,tail,b+c+t,q)
                scalar(a+b+c,tail,t,2*q)
                scalar(a+b,tail,c+t,3*q)
                scalar(a+b,t+tail,c,-q)
                scalar(a+b,tail+t,c,-q)
                scalar(a,c+tail+t,b,q)
                scalar(a,c+t+tail,b,-q)
                scalar(a,tail+c+t,b,-q)
    def gtag(self,z,i,u,v,a,q):
        for w,b in POLYS[i].items():
            r=u.replace('*',w)
            self.add(z,r,v,a,div(q*b*d(r),2))
    def tagged(self,i,u,v):
        u=rep(u)
        k=(i,u,v)
        if k in self.cached:return self.cached[k]
        z=Counter()
        if u=='*':
            self.pure(z,i,v)
            ans=self.row(z,'power')
        else:
            for case,a,s,c in plan(u):
                q=c*D
                if case==1 and a=='*':
                    # [s]oP. Use one half of [P] for P.
                    self.gtag(z,i,'*',v,s,div(q*d(s),2))
                    for r,w in prod(s,v):
                        z[self.tagged(i,'*',r)]-=div(q*d(s)*w,4)
                elif case==1:
                    self.gtag(z,i,s,v,a,q)
                    for r,w in prod(a,v):z[self.tagged(i,s,r)]-=div(q*w,2)
                else:
                    assert case==2 and a!='*'
                    self.gtag(z,i,a+s,v,a,q)
                    self.gtag(z,i,s+a,v,a,q)
                    self.gtag(z,i,s,v,a+a,-q)
                    for r,w in prod(a,v):self.gtag(z,i,s,r,a,-q*w)
                    for r,w in wrap(a,v):z[self.tagged(i,s,r)]+=q*w
            ans=self.row(z,'marked')
        self.cached[k]=ans
        return ans
    def normal(self,u,a):
        # Return a node for f([u],a), length of u = 17.
        u=rep(u)
        t=(-1,u,a)
        if t in self.cached:return self.cached[t]
        z=Counter()
        for h,tail,expressions in RULES:
            r=u.find(h)
            if r<0:continue
            x,y=u[:r],u[r+len(h):]
            for j,q in tail.items():
                assert rep(x+j+y)<u
                z[self.normal(x+j+y,a)]+=D*q
            for (i,b),q in expressions.items():
                z[self.tagged(i,x+b+y,a)]+=D*q
            break
        else:raise ValueError(u)
        row=self.row(z,'normal')
        self.cached[t]=row
        return row
    def letter(self,z,a,u,v,q):
        # f(a o [u],v) = Omega(a,v,[u])/2 + f([u]o v,a)
        self.add(z,a,v,u,div(q*d(u),2))
        for r,w in prod(u,v):
            z[self.normal(r,a)]+=div(q*d(u)*w,2*d(r))
    def pair(self,u,v):
        z=Counter()
        if len(u)==1:
            z[self.normal(v,u)]-=D//d(v)
        else:
            for case,a,s,c in plan(u):
                q=div(c*D,d(u))
                if case==1:self.letter(z,a,s,v,q)
                else:
                    assert case==2
                    self.letter(z,a,a+s,v,q)
                    self.letter(z,a,s+a,v,q)
                    self.add(z,a+a,v,s,-div(q*d(s),2))
                    for r,w in prod(s,v):
                        # f(a^2 o [s],v)= G(a^2,[s],v) - f(a^2,[s]v)
                        # f(a²,[s]v)=G(a,a,[s]v)+f(a([s]v),a)
                        self.add(z,a,r,a,div(q*d(s)*w,4))
                        for j,f in prod(a,r):
                            z[self.normal(j,a)]+=div(q*d(s)*w*f,4*d(j))
        self.results.append(self.row(z,'output'))
        self.outid.extend((num(u),num(v)))
    def build(self):
        # Resolve every pair with generator x or y first.
        for a in 'xy':
            n=self.nx+self.ny-1
            for t in combinations(range(n),self.ny-int(a=='y')):
                w=['x']*n
                for i in t:w[i]='y'
                q=''.join(w)
                if q==rep(q):self.normal(q,a)
            self.report()
        for u,v in pairs(self.nx,self.ny):
            self.pair(u,v)
        self.report()
    def write(self,path):
        x=np.fromiter(self.inputs,dtype=np.uint64)
        inp=np.column_stack((x>>34,(x>>17)%131072,x%131072)).astype(np.uint32)
        out=np.array(self.outid,dtype=np.uint32).reshape(-1,2)
        idx=np.array(self.index)
        # Use zero-based ids: input columns followed by register slots.
        idx=np.where(idx<0,-idx-1,idx+len(inp)).astype(np.int32)
        np.savez(path,inputs=inp,pairs=out,ptr=np.array(self.ptr),cols=idx,
                 coef=np.array(self.coef),den=np.array(self.den),
                 rows=np.array(self.results)+len(inp))
        print('max denominator',max(self.den),'max coefficients',max(self.coef),min(self.coef),flush=True)
if __name__=='__main__':
    target = Path(sys.argv[1]) if len(sys.argv) == 2 else Path('full.npz')
    m = Build(maxlen=16)
    m.build()
    m.write(target)
