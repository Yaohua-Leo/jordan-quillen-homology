"""Rooted correction of the two-flag projection inside an arm of size 4..7.
The values are in the quotient by fourth powers on the remaining labels,
tensored with the oriented removed pair. On labelled trees use canonical
(non-plane) shapes and natural leaf order. All calculations are exact mod p.
"""
from collections import defaultdict
from functools import cache
import numpy as np
import scipy.sparse as sp
from signed_centroid import ce,p,D,shape,parts,kernel,rooted,marked,act,expand,width
from low_arms import P
from ten_flags import Specht,tableaux
from local_cycles import order

@cache
def canonical(t):
    if isinstance(t,int):return 's',(t,)
    x,y=map(canonical,t)
    if str(x[0])>str(y[0]):x,y=y,x
    return (x[0],y[0]),x[1]+y[1]

def assign(t,it):
    if t=='s':return next(it)
    return tuple(assign(a,it) for a in t)

def aut(t,off=0):
    if isinstance(t,str):return
    a,b=t
    if a==b:yield (off,width(a))
    yield from aut(a,off)
    yield from aut(b,off+width(a))

def locate(t):
    if isinstance(t,int):return None
    if len(t)==4:return t,[]
    a,b=t
    q=locate(a)
    if q is None:
        q=locate(b)
        if q is None:return None
        v,path=q
        return v,path+[a]
    v,path=q
    return v,path+[b]

def graft(t,path):
    for v in path:t=(t,v)
    return t

def relations(r):
    # One occurrence of J_d-J_out. All four pointings.
    for tree in marked(r):
        u,path=locate(assign(tree,iter(range(r))))
        for j,d in enumerate(u):
            x,y,z=tuple(t for i,t in enumerate(u) if i!=j)
            lhs=[]
            rhs=[]
            for a,b,c in ((x,y,z),(y,z,x),(z,x,y)):
                lhs.append((1,graft((((a,b),d),c),path)))
                lhs.append((-1,graft(((a,b),(c,d)),path)))
                if isinstance(d,int) and isinstance(c,int):
                    rhs.append(((-1)**len(path),graft((a,b),path),d,c))
            yield lhs,rhs

@cache
def solve(lam):
    r=sum(lam)
    V=Specht(lam)
    f=V.f
    I=np.eye(f,dtype=D)
    trees={t:k for k,t in enumerate(rooted(r,0))}
    n=f*len(trees)
    def fresh():
        return np.zeros((f,n+f),dtype=D)
    eq=[]
    for t,k in trees.items():
        for i,a in aut(t):
            g=tuple(range(a,2*a))+tuple(range(a))
            L=fresh()
            L[:,k*f:k*f+f]=I-act(V,I,g,i)
            eq.append(L)
    for lhs,rhs in relations(r):
        L=fresh()
        for c,t in lhs:
            b,g=canonical(t)
            k=trees[b]
            L[:,k*f:k*f+f]+=c*act(V,I,g)
        for c,t,a,b in rhs:
            pat,v=canonical(t)
            g=v+(a,b)
            L[:,n:]+=c*act(V,expand(V,pat,I),g)
        eq.append(L)
    E=np.vstack(eq)%p
    # Only columns of the right-hand sides on valid input vectors are used.
    # They alternate under the two last labels and kill the fourth-power ideal.
    S=act(V,I,(1,0),r-2)
    tests=[(I+S)%p]+[expand(V,z,I) for z in marked(r-2)]
    Z=kernel(np.vstack(tests))
    R,piv=ce.rref(E)
    piv=[j for j in piv if j<n]
    assert n-len(piv)==P[r].get(int(''.join(map(str,lam))),0)
    solution=np.zeros((n,f),D)
    if piv:solution[piv]=R[:len(piv),n:]
    Z1=((E[:,:n]@solution-E[:,n:])%p)@Z%p
    assert not Z1.any(),(lam,E.shape,len(piv),Z.shape)
    return {t:solution[j*f:j*f+f] for t,j in trees.items()}

class Pruning:
    def __init__(self,lam):
        self.lam=lam
        self.f=len(tableaux(lam))
    @cache
    def groups(self,r):
        data=defaultdict(lambda:defaultdict(list))
        for j,t in enumerate(tableaux(self.lam)):
            mu=tuple(sum(x[0]==i for x in t[:r]) for i in range(max(x[0] for x in t[:r])+1))
            data[mu][t[r:]].append(j)
        ret=[]
        for mu,u in data.items():
            vs=np.array(list(u.values()),dtype=np.int32)
            assert tuple(tableaux(self.lam)[j][:r] for j in vs[0])==tableaux(mu)
            assert vs.shape[1]==len(tableaux(mu))
            ret.append((mu,vs))
        return ret
    @cache
    def op(self,tree):
        # The first r labels consist of r-2 old inputs followed by the
        # oriented pair. The output is the value on the tree in leaf order.
        rows=[];cols=[];data=[]
        for mu,groups in self.groups(width(tree)):
            M=solve(mu)[tree]
            i,j=np.nonzero(M)
            rows.append(groups[:,i].ravel())
            cols.append(groups[:,j].ravel())
            data.append(np.tile(M[i,j],len(groups)))
        return sp.csr_matrix((np.concatenate(data),(np.concatenate(rows),np.concatenate(cols))),
                             shape=(self.f,self.f),dtype=D)
if __name__=='__main__':
    for r in range(4,8):
        for mu in parts(r):solve(mu)
        print('All rooted correction equations consistent',r,len(list(relations(r))),flush=True)
