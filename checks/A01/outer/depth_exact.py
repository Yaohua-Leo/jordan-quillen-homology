"""Exact witness for the third filtration layer.

The coefficient model is the 29-dimensional module in Appendix E.
All arithmetic is rational. Use alongside bridge_layer.py.
"""
from bridge_layer import (Q,U,Z,G,V,degree,wt,ids,theta,rho,vectors,combinations,product,cache,
                          change,bracket,pairs,triples,add,plus,scale,coeff,P,times,metric,show)
if not __debug__:raise SystemExit('Keep assertions enabled.')
class RowReduction:
    def __init__(self):self.piv={}
    def add(self,d):
        while d:
            j=max(d)
            t=d.pop(j)
            if j in self.piv:plus(d,self.piv[j],-t)
            else:
                self.piv[j]=scale(d,Q(1)/t)
                return
    def solve(self,value):
        v=dict(value)
        for j,d in sorted(self.piv.items()):
            x=-sum((v.get(i,0)*z for i,z in d.items()))
            if x:v[j]=x
        return v

def wtvec(x):return tuple(i-2*j for i,j in zip(x[0],x[1]))
def wtmatch(k,*args):return tuple(sum(r) for r in zip(*args))==k
gidx={n:[x for x,g in enumerate(degree) if g==n] for n in range(1,8)}
@cache
def ga(i):
    n=degree[i];c,w,j=V[i]
    if n==1:return {U:theta(i)}
    if n==2:return {G:rho(i)} if c else {Z:(Z,(0,0),Q(1))}
    if n==3:
        if c==0:return {(1,0):((1,0),(w.count('y')-1,0),Q(1))}
        out={(3,2):((3,2),(w.count('y'),j),Q(1 if w==w[::-1] else 2))}
        if w not in ('xxx','yyy'):
            v=Q(1 if w in ('xxy','yxy') else -1,3)
            out[U]=U,(w.count('y')-1,j),v
        return out
    return {}
X=(1,2)
# H_{12},H_{13},H_{14,0},H_{14,2},H_{15}
Rtypes=[(0,4),(1,2),(2,0),(2,2),(1,2)]
Rw=[12,13,14,14,15]
action={(0,1,U):1,(1,2,U):1,(1,3,U):-4,
        (2,4,U):6,(3,4,U):1,(0,3,G):1,
        (1,4,G):-1,(1,4,Z):-2,(0,4,U):1}
def vec(a):return vectors(Rtypes[a])
def ind(v):return v[1]
@cache
def act(i,a,u):
    vals=[]
    for (slot,b,g),k in action.items():
        if a!=slot or degree[i]+Rw[a]!=Rw[b]:continue
        m=ga(i).get(g)
        if not m:continue
        z=times(P(m,u,Rtypes[b]),k)
        if z:vals.append((b,z))
    return vals

def verify_module():
    checks=0;eq=0
    for a in range(4):
        for m in range(1,16-Rw[a]):
            for i,u,k,e in product(gidx[m],vec(a),range(2),(1,-1)):
                row={}
                def addact(b,s,c):
                    if s:add(row,(b,s[1]),c*s[2])
                for b,s in act(i,a,u):addact(b,adjust(s,k,e),1)
                for j,w in change(i,k,e).items():
                    for b,s in act(j,a,u):addact(b,s,-w)
                v=adjust(u,k,e)
                if v:
                    for b,s in act(i,a,v):addact(b,s,-1)
                eq+=1
                assert not row,(a,i,k,e,row)
    print('Module equivariance equations',eq)
    for a in (0,1):
        for u in vec(a):
            for n in range(2,16-Rw[a]):
                for i,j in pairs(n):
                    val={}
                    for k,scalar in bracket(i,j).items():
                        for b,y in act(k,a,u):add(val,(b,y[1]),scalar*y[2])
                    for x,y,e in ((i,j,-1),(j,i,1)):
                        for b,v in act(y,a,u):
                            for c,z in act(x,b,v):add(val,(c,z[1]),e*z[2])
                    checks+=1
                    assert not val,(a,u,i,j,val)
    show('Representation equations',checks)

class Provider:
    def __init__(self,E,shift):
        self.E=E;self.shift=shift
        self.idx={};self.outwt={}
        self.sol=RowReduction()
        self.values=None
    def triples_weight(self,k):return self.shift-Rw[k]
    def key(self,x,y,a,s):return (x,y,a,s[1])
    def term(self,d,x,y,a,s,v):
        if x>y:x,y,v=y,x,-v
        t=self.key(x,y,a,s)
        if t in self.idx:add(d,self.idx[t],v*s[2])
    def one_layer(self,a,up_from,inhom=False):
        n=self.triples_weight(a)
        D=self.E
        for x,y in pairs(n):
          for s in vec(a):
            w=tuple(wt[x][i]+wt[y][i]+wtvec(s)[i] for i in range(2))
            if any(abs(v)>c or (v-c)%2 for v,c in zip(w,D)):continue
            t=self.key(x,y,a,s)
            self.outwt[t]=tuple((c-v)//2 for c,v in zip(D,w));self.idx[t]=1+len(self.idx)
        for x,y in pairs(n):
          for s in vec(a):
            for i,u in product(range(2),(1,-1)):
                row={}
                t=self.key(x,y,a,s)
                if t in self.idx:
                    r=self.outwt[t][i];self.term(row,x,y,a,s,-(r if u==1 else D[i]-r))
                for z,w in change(x,i,u).items():self.term(row,z,y,a,s,w)
                for z,w in change(y,i,u).items():self.term(row,x,z,a,s,w)
                r=s[1][i];z=r if u==1 else s[0][i]-r
                if z:
                    h=list(s[1]);h[i]-=u
                    self.term(row,x,y,a,(s[0],tuple(h),s[2]),z)
                self.sol.add(row)
        show('intertwiner',n,a,len(self.idx),len(self.idx)-len(self.sol.piv))
        for x,y,z in triples(n):
          for s in vec(a):
            if not wtmatch(D,wt[x],wt[y],wt[z],wtvec(s)):continue
            row={}
            for i,j,k in ((x,y,z),(y,z,x),(z,x,y)):
                for h,w in bracket(i,j).items():self.term(row,h,k,a,s,w)
                for t,u in act(i,a,s):self.term(row,j,k,t,u,1)
                if inhom and degree[i]==1:
                    r=up_from.lookup(j,k,a,s)
                    if r:add(row,0,-metric(theta(i),r))
            self.sol.add(row)
        if n==4:
            j=self.idx[(ids[2,'xx',0],ids[2,'xy',0],4,(1,2))]
            self.sol.add({j:1,0:-1})
        show('cocycle',n,a,len(self.idx),len(self.idx)-len(self.sol.piv),'residual',0 in self.sol.piv)
    def solve(self):
        self.values=self.sol.solve({0:Q(1)})
    def lookup(self,x,y,a,s):
        e=1
        if x>y:x,y,e=y,x,-e
        t=self.key(x,y,a,s)
        if t not in self.idx:return None
        v=self.values.get(self.idx[t],0)
        if v:return self.E,self.outwt[t],s[2]*e*v



# An independent check on every coefficient of each cochain equation.
# The construction above needs only highest-coordinate triple equations.
def adjust(v,i,step):
    if not v:return None
    D,s,c=v
    r=s[i] if step==1 else D[i]-s[i]
    if r==0:return None
    h=list(s);h[i]-=step
    return D,tuple(h),r*c
def direct(f,source=None):
    E=f.E;prob=[];cntp=cntt=0
    for a in range(5):
        if a==0 and source:continue
        n=f.triples_weight(a)
        for i,j in pairs(n):
            for s in vec(a):
                cntp+=1
                z=f.lookup(i,j,a,s)
                for k,e in product(range(2),(1,-1)):
                    ans=coeff(adjust(z,k,e))
                    for h,t in change(i,k,e).items():ans-=t*coeff(f.lookup(h,j,a,s))
                    for h,t in change(j,k,e).items():ans-=t*coeff(f.lookup(i,h,a,s))
                    u=adjust(s,k,e)
                    if u:ans-=coeff(f.lookup(i,j,a,u))
                    assert ans==0
        for i,j,k in triples(n):
            for s in vec(a):
                v=residue(f,source,i,j,k,a,s)
                assert v==0,(i,j,k,a,s,v)
                cntt+=1
    print('Direct two-cochain checks, pair inputs',cntp,'triple inputs',cntt)
def residue(f,source,i,j,k,a,s):
    val=0
    for u,v,w in ((i,j,k),(j,k,i),(k,i,j)):
        for h,t in bracket(u,v).items():
            val-=t*coeff(f.lookup(h,w,a,s))
        for b,x in act(u,a,s):
            val-=coeff(f.lookup(v,w,b,x))
        if source and degree[u]==1:
            val+=metric(theta(u),source.lookup(v,w,a,s))
    return val

def check_cycle(p,q):
    # Entries are coefficient, then three orbit labels with prefixes
    # e or H = -h/2. A palindrome is counted once in an orbit sum.
    words=[
      (1,'ex','exx','Hxyyyy'),
      (1,'exx','Hxx','eyyyy'),
      (-1,'ex','Hx','exyyyyx'),
      (-1,'ex','Hxxx','eyyyy'),
      (2,'ex','Hx','exxyyyy'),
      (2,'exx','exxy','Hyyy'),
      (6,'exx','Hyy','eyxxy'),
      (4,'Hy','exx','exxyyy'),
      (2,'Hy','exxy','eyxxy'),
      (-2,'Hy','exxy','exxyy')]
    def key(z):return ids[2,z[1:],int(z[0]=='H')]
    d={};val=0
    for z,a,b,c in words:
        i,j,k=map(key,(a,b,c))
        assert degree[i]+degree[j]+degree[k]==8 and wtmatch((0,4),wt[i],wt[j],wt[k])
        for m,n,t in ((i,j,k),(j,k,i),(k,i,j)):
            for h,u in bracket(m,n).items():
                if h<t:add(d,(h,t),z*u)
                if h>t:add(d,(t,h),-z*u)
        val+=z*residue(q,p,i,j,k,0,vec(0)[-1])
    assert not d and val==Q(3,10)
    print('The ten-term cycle is closed. Residual pairing',val)

def main():
    verify_module()
    p=Provider(X,19)
    for i in reversed(range(5)):p.one_layer(i,None)
    assert 0 not in p.sol.piv
    p.solve()
    q=Provider(Z,20)
    for i in reversed(range(1,5)):q.one_layer(i,p,True)
    assert 0 not in q.sol.piv
    q.solve()
    assert p.lookup(ids[2,'xx',0],ids[2,'xy',0],4,vec(4)[-1])[2]==1
    print('Variables, ranks and support:',
      [(len(op.idx),len(op.sol.piv),len(op.values)-1) for op in (p,q)])
    direct(p);direct(q,p)
    check_cycle(p,q)
if __name__=='__main__':main()
