
"""Small rational CE calculations with two commuting actions.

Weights are twice the spins. Normalized monomials are X^(d-i)Y^i.
"""
from itertools import product,combinations
from functools import cache
from math import comb
from fractions import Fraction as Q
import time
if not __debug__:raise SystemExit("Keep assertions enabled.")
clock=time.monotonic()
def show(*args):print(round(time.monotonic()-clock,3),*args,flush=True)
def add(d,key,v):
    if not v:return
    v+=d.get(key,0)
    if v:d[key]=v
    else:d.pop(key,None)
def scale(d,a):return {k:v*a for k,v in d.items() if v*a}
def plus(d,s,b=1):
    for k,v in s.items():add(d,k,v*b)
def choose(a,i):return comb(a,i) if 0<=i<=a else 0
@cache
def clebsch(a,b,c,i,j):
    r=(a+b-c)//2
    q=i+j-r
    if (a+b-c)%2 or not 0<=r<=min(a,b) or not 0<=q<=c:return Q(0),0
    N=Q(comb(a+b-r+1,r),comb(a,r)*comb(b,r))
    e=sum((-1)**t*comb(r,t)*choose(a-r,i-t)*choose(b-r,j-r+t) for t in range(r+1))
    return Q(e,comb(a,i)*comb(b,j))/N,q
def mul(v,w,z):
    if not v or not w:return
    a,i,x=v;b,j,y=w
    h,r=clebsch(a[0],b[0],z[0],i[0],j[0])
    k,s=clebsch(a[1],b[1],z[1],i[1],j[1])
    c=x*y*h*k
    if c:return z,(r,s),c

def words(n):
    for m in product('xy',repeat=n):yield ''.join(m)
def neck(w):return min(w[i:]+w[:i] for i in range(len(w)))
V=[];ids={};degree=[];wt=[];components=[];ext=[]
def make():
    for n in range(1,8):
        for c in [2,0]:
            for w in words(n):
                rev=w[::-1]
                if c==2:
                    if w>rev:continue
                    coords=[(w,1)] if w==rev else [(w,1),(rev,1)]
                else:
                    l,r=neck(w),neck(rev)
                    if l==r:
                        if w>=rev:continue
                        coords=[(w,1),(rev,-1)]
                    else:
                        if l>r or w==l:continue
                        coords=[(w,1),(rev,-1),(l,-1),(l[::-1],1)]
                for i in range(c+1):
                    ids[c,w,i]=len(V)
                    V.append((c,w,i));degree.append(n)
                    wt.append((n-2*w.count('y'),c-2*i))
                    components.append(coords)
                    ext.append(c)
make()
@cache
def change(x,k,step):
    c,w,i=V[x];d={}
    if k==1:
        a=i if step==1 else c-i
        if a:d[ids[c,w,i-step]]=a
    else:
        f,g='yx' if step==1 else 'xy'
        for v,z in components[x]:
            for j,s in enumerate(v):
                if s!=f:continue
                t=v[:j]+g+v[j+1:]
                if (c,t,i) in ids:add(d,ids[c,t,i],z)
    return d

# d is twice the commutator, basis e,-h/2,-f for external spin one.
M=[((0,1),(0,0)),((Q(-1,2),0),(0,Q(1,2))),((0,0),(-1,0)),((1,0),(0,1))]
def mat(a,b):
    r,s=M[a],M[b]
    u,v,w,z=[sum(r[i][k]*s[k][j] for k in range(2)) for i,j in product(range(2),repeat=2)]
    return [2*v,2*(z-u),-2*w,u+z]
MM=[[mat(a,b) for b in range(4)] for a in range(4)]
@cache
def bracket(x,y):
    a=V[x][2] if ext[x] else 3
    b=V[y][2] if ext[y] else 3
    d={}
    for q,r,sign in [(x,y,1),(y,x,-1)]:
        for i,h in enumerate(MM[a][b] if sign==1 else MM[b][a]):
            if not h:continue
            c,j=(2,i) if i<3 else (0,0)
            for u,z in components[q]:
                for v,w in components[r]:
                    item=(c,u+v,j)
                    if item in ids:add(d,ids[item],sign*h*z*w)
    return d
@cache
def pairs(n):
    return [(x,y) for x,y in combinations(range(len(V)),2) if degree[x]+degree[y]==n]
@cache
def triples(n):
    ids0=[i for i in range(len(V)) if degree[i]<=n-2]
    L=[]
    for x,y in combinations(ids0,2):
        r=n-degree[x]-degree[y]
        if r<degree[y]:continue
        L.extend((x,y,z) for z in ids0 if z>y and degree[z]==r)
    return L

class Solver:
    def __init__(self):self.piv={}
    def insert(self,d):
        while d:
            j=max(d)
            if j==-1:raise ValueError(('inconsistent',d))
            t=d.pop(j)
            if j in self.piv:plus(d,self.piv[j],-t)
            else:
                self.piv[j]=scale(d,Q(1)/t)
                return
    def result(self,n,one):
        ans=[0]*n
        if one:ans[next(j for j in range(n) if j not in self.piv)]=1
        for j,d in sorted(self.piv.items()):ans[j]=-sum((ans[i] if i>=0 else 1)*v for i,v in d.items())
        return ans
def solve(n,D,RHS=None):
    idx={};where={}
    for x,y in pairs(n):
        w=tuple(wt[x][i]+wt[y][i] for i in range(2))
        if any(abs(v)>c or (v-c)%2 for v,c in zip(w,D)):continue
        where[x,y]=tuple((c-v)//2 for c,v in zip(D,w));idx[x,y]=len(idx)
    def term(d,x,y,v):
        if x>y:x,y,v=y,x,-v
        if (x,y) in idx:add(d,idx[x,y],v)
    sol=Solver()
    for x,y in pairs(n):
        for i,u in product(range(2),(1,-1)):
            row={}
            if (x,y) in idx:
                r=where[x,y][i];term(row,x,y,-(r if u==1 else D[i]-r))
            for z,w in change(x,i,u).items():term(row,z,y,w)
            for z,w in change(y,i,u).items():term(row,x,z,w)
            sol.insert(row)
    show(n,D,len(idx),'equivariant width',len(idx)-len(sol.piv))
    for x,y,z in triples(n):
        row={}
        for a,b,c in ((x,y,z),(y,z,x),(z,x,y)):
            for h,k in bracket(a,b).items():term(row,h,c,k)
        if RHS:add(row,-1,-RHS(x,y,z))
        sol.insert(row)
    if RHS is None:assert len(idx)-len(sol.piv)==1
    ans=sol.result(len(idx),RHS is None)
    show('result',n,D,len(idx)-len(sol.piv),sum(bool(t) for t in ans))
    def op(a,b):
        e=1
        if a>b:a,b,e=b,a,-1
        if (a,b) not in idx:return
        q=ans[idx[a,b]]
        return (D,where[a,b],e*q) if q else None
    return op
U=(1,2);A=(1,4);O=(0,4);G=(2,2)
def theta(i):
    if degree[i]==1:return U,(V[i][1].count('y'),V[i][2]),Q(1)
def rho(i):
    if degree[i]!=2:return
    c,w,j=V[i]
    if c==2:return G,(w.count('y'),j),Q(2 if w[0]!=w[1] else 1)
    return None
def cup(t,D):
    def rhs(i,j,k):
        out=Q(0)
        for x,y,z in ((i,j,k),(j,k,i),(k,i,j)):
            for f,g,a in t:
                if not a:continue
                v=mul(f(x),g(y,z),D)
                if v:out+=a*v[2]
        return out
    return rhs

# Tensor conventions. A spin is the pair of highest weights for colour
# and the external action. A vector is (spin,monomial,coefficient).
def vectors(D):
    return [(D,t,Q(1)) for t in product(range(D[0]+1),range(D[1]+1))]
L=((0,2),(0,4),(2,2),(2,4))
T=((1,2),(1,4))
M=(0,4)
Z=(0,0)
def P(s,t,D):return mul(s,t,D)
def coeff(s):return s[2] if s else Q(0)
def times(t,k):
    if t and k:return t[0],t[1],t[2]*k
def metric(x,y):return coeff(mul(x,y,Z))
def br(x,y):return times(P(x,y,G),4)
def entries(t,w,a,b):
    return [P(P(t,a,l),P(w,b,r),U) for l in L for r in T]+[None,None]
def insert(vector,k=1):return [k*coeff(x) for x in vector]
DD=(-2,0,0,0,1,0,0,0,0,0)
EE=(0,Q(-40,27),Q(40,27),-2,0,Q(20,27),Q(-20,27),1,0,0)
JJ=(0,0,0,0,0,0,0,0,Q(-20,27),1)
def highest(*args):
    return sum(x[0][0]-2*x[1][0] for x in args)==1 and sum(x[0][1]-2*x[1][1] for x in args)==2
def rows():
    # Coefficient of the highest output on all monomial inputs.
    for t,w,a,b in product(vectors(U),vectors(U),vectors(A),vectors(O)):
        if not highest(t,w,a,b):continue
        c=insert(entries(t,w,a,b));d=insert(entries(w,t,a,b))
        ans=[x-y for x,y in zip(c,d)]
        for h in (2,4,6):ans.append(-coeff(P(P(br(t,w),a,(1,h)),b,U)))
        yield 'bracket',ans
    for i,l in enumerate(L+(M,)):
        if l[1]!=4:continue
        for t,a,b in product(vectors(U),vectors(l),vectors(O)):
            if t[1][1] or a[1][1] or not highest(t,a,b):continue
            c=[Q(0)]*13
            for j,r in enumerate(T):c[2*i+j]=coeff(P(a,P(t,b,r),U))
            yield 'high-left',c
    for w,a,b in product(vectors(U),vectors(A),vectors((1,4))):
        if w[1][1] or b[1][1] or not highest(w,a,b):continue
        c=[Q(0)]*13
        for i,l in enumerate(L):c[2*i+1]=coeff(P(P(w,a,l),b,U))
        yield 'high-right',c
def rank_test():
    equations=list(rows())
    def rank(matrix):
        sol=Solver()
        for row in matrix:sol.insert({i:x for i,x in enumerate(row) if x})
        return len(sol.piv)
    print('Initial restrictions',len(equations),'rank',rank([v for k,v in equations]))
    assert rank([v for k,v in equations])==10
    assert rank([v[10:] for k,v in equations])==3
    assert rank([DD,EE,JJ])==3
    for c in [DD,EE,JJ]:
        assert rank([v[10:]+[sum(x*y for x,y in zip(c,v[:10]))] for k,v in equations])==3

@cache
def Dprod(u,t,w,a,b,c):
    # determinant on U paired with an output of X
    return 6*sum(k*metric(u,y) for k,y in zip(c,entries(t,w,a,b)))
def coefficient_test():
    rank_test()
    const={2:(-6,0,3,-9,Q(-3,2)),4:(9,0,Q(9,2),0,Q(-81,40))}
    ctr=0
    for u,t,w,a,b in product(vectors(U),vectors(U),vectors(U),vectors(A),vectors(O)):
        # Only total weights (0,0) can contribute to the two scalar contractions.
        if any(sum(v[0][i]-2*v[1][i] for v in (u,t,w,a,b)) for i in (0,1)):continue
        ctr+=1
        S=0;R=0;K=0
        for h,vals in const.items():
            r=(1,h)
            for l,c in zip(L,vals):
                S+=c*metric(P(u,P(w,P(t,a,l),r),O),b)
            R+=vals[-1]*metric(P(u,P(br(w,t),a,r),O),b)
        for l,c in [(2,Q(3,2)),(4,Q(81,40))]:
            K+=c*metric(P(br(u,w),P(t,a,(2,l)),O),b)
        for c,scale1 in [(DD,1),(EE,Q(40,27))]:
            def f(i,j,k):return Dprod(i,j,k,a,b,c)
            assert -f(u,t,w)-f(w,t,u)-f(t,w,u)==scale1*S
            assert f(u,w,t)-f(u,t,w)==scale1*R
            assert f(t,u,w)-f(t,w,u)==scale1*K
    print('Scalar tensor identities verified on',ctr,'weight-zero monomials.')
    for a,u,w,b in product(vectors(M),vectors(U),vectors(U),vectors(O)):
        def f(i,j):return sum(c*metric(i,P(a,P(j,b,t),U)) for c,t in zip(JJ[-2:],T))
        assert f(u,w)+f(w,u)==0
    print('Old weight-six term cancels.')

def check():
    O5=solve(5,A)
    O6=solve(6,O)
    def hi(a):return ids[2,a,0]
    assert O5(hi('xx'),hi('xyy'))[2]==1
    betas={l:solve(6,l,cup([(theta,O5,Q(1))],l)) for l in L}
    def values(a,b):
        return tuple(coeff(f(hi(a),hi(b))) for f in (O6,betas[0,4],betas[2,4]))
    assert values('xxx','yyy')==(Q(-1,2),Q(1,24),0)
    assert values('xxy','xyy')==(0,Q(-1,3),0)
    assert values('xxx','xyy')==(0,0,Q(1,3))
    H=[]
    for h,coefs in [((1,2),[-6,0,3,-9,Q(-3,2)]),((1,4),[9,0,Q(9,2),0,Q(-81,40)])]:
        rows=[(theta,betas[l],coefs[i]) for i,l in enumerate(L)]
        rows.append((rho,O5,coefs[4]))
        H.append(solve(7,h,cup(rows,h)))
    rows=[(theta,m,Q(1)) for m in H]+[(rho,betas[2,2],Q(3,2)),(rho,betas[2,4],Q(81,40))]
    solve(8,O,cup(rows,O))
    print('Order-three correction exists over the rationals.')
def old_checks():
    from support import W,quotient,check_form
    check_form()
    for a,b,ans in ((3,2,1),(4,1,0),(3,3,1),(4,2,0),(7,5,0),(6,6,1)):
        assert quotient(a,b)==ans
    def power(r):
        for s in product('01',repeat=r):yield ''.join('xy' if x=='0' else 'yx' for x in s),(-1)**s.count('1')
    # W acts on symmetrized words w+w*, including a double palindrome.
    assert sum(i*j*W(u,v) for u,i in power(2) for v,j in power(4))==-288
    a,b='xyxy','xxyxxyyyy'
    assert sum(W(a[:i]+a[i+1:],b) for i,k in enumerate(a) if k=='y')+sum(W(a,b[:i]+b[i+1:]) for i,k in enumerate(b) if k=='y')==-12
    print('Weight-twelve test values verified: -72 and -12.')
if __name__=='__main__':
    old_checks()
    coefficient_test()
    check()
