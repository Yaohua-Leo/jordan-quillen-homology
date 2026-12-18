"""Build reduced tensors for the two commuting sl2 actions over a prime field."""
from collections import defaultdict, Counter
from functools import cache
from itertools import product,combinations
from math import comb
from pathlib import Path
import sys
import numpy as np
from flint import nmod_mat
if not __debug__: raise SystemExit("Assertions required")
p=101
def inv(n):return pow(int(n),-1,p)
def pairs(u,v):
    return product(range(abs(u[0]-v[0]),u[0]+v[0]+1,2),range(abs(u[1]-v[1]),u[1]+v[1]+1,2))
def shift(a,b,c):
    return tuple((x+y-z)//2 for x,y,z in zip(a,b,c))
def minus(a,j):return tuple(x-2*y for x,y in zip(a,j))
@cache
def lead1(a,b,c):
    # Highest coefficient of P_{ab}^c on v_0 tensor v_r.
    r=(a+b-c)//2
    u=sum(comb(r,i)**2*inv(comb(a,i)*comb(b,r-i)) for i in range(r+1))
    return inv(u*comb(b,r))
def lead(a,b,c):return lead1(a[0],b[0],c[0])*lead1(a[1],b[1],c[1])%p
class Decomp:
    def __init__(self,deg,change):
        # deg[label] is its pair of weights. change applies E or F.
        data=defaultdict(list)
        for t,w in deg.items():data[w].append(t)
        self.data=data
        mats={};nodes={}
        self.spins=[];self.high=[];self.proj={};self.where={}
        ids={w:{a:i for i,a in enumerate(L)} for w,L in data.items()}
        self.loc=ids
        def action(w,ax,up):
            k=list(w);k[ax]+=2*up;k=tuple(k)
            A=np.zeros((len(data.get(k,())),len(data[w])),np.int32)
            for j,v in enumerate(data[w]):
                for t,x in change(v,ax,up):
                    if x:A[ids[k][t],j]+=x
            return A%p
        for w in sorted(data,reverse=True):
            n=len(data[w])
            tags=[];cols=[]
            for ax in range(2):
                k=list(w);k[ax]+=2;k=tuple(k)
                if k not in mats:continue
                sel=[i for i,(a,j) in enumerate(nodes[k]) if self.spins[a][ax]>j[ax]
                     and (ax==0 or j[0]==0)]
                if not sel:continue
                scales=[]
                for i in sel:
                    a,j=nodes[k][i];v=list(j);v[ax]+=1
                    tags.append((a,tuple(v)))
                    scales.append(inv(self.spins[a][ax]-j[ax]))
                B=(action(k,ax,-1).astype(np.float64)@mats[k][:,sel].astype(np.float64)).astype(np.int64)%p
                cols.append(B*np.array(scales,np.int32)%p)
            if len(tags)<n:
                assert min(w)>=0
                R=np.vstack([action(w,ax,1) for ax in range(2)])
                if len(R):
                    A,d=nmod_mat(R.tolist(),p).nullspace()
                    assert d==n-len(tags)
                    Z=np.array(A.tolist(),np.int32)[:,:d]
                else:Z=np.eye(n,dtype=np.int32)
                for z in Z.T:
                    tags.append((len(self.spins),(0,0)))
                    self.spins.append(w)
                    self.high.append([(data[w][i],int(z[i])) for i in np.flatnonzero(z)])
                cols.append(Z)
            A=np.hstack(cols)
            assert A.shape==(n,n)
            B=np.array(nmod_mat(A.tolist(),p).inv().tolist(),np.int32)
            assert np.all((A.astype(np.float64)@B.astype(np.float64)).astype(np.int64)%p==np.eye(n))
            mats[w]=A;nodes[w]=tags;self.proj[w]=B
            for i,tag in enumerate(tags):self.where[tag]=(w,i)
        self.mats=mats;self.nodes=nodes
    def column(self,a,j):
        w,i=self.where[a,j]
        z=self.mats[w][:,i]
        return [(self.data[w][r],int(z[r])) for r in np.flatnonzero(z)]
    def row(self,a,j):
        w,i=self.where[a,j]
        return self.proj[w][i]

@cache
def exteriors(dim,q):
    A,B=dim
    letters=list(product(range(A+1),range(B+1)))
    w={t:(q*A-2*sum(letters[i][0] for i in t),q*B-2*sum(letters[i][1] for i in t))
       for t in combinations(range(len(letters)),q)}
    def change(t,ax,up):
        for j,l in enumerate(t):
            h=letters[l][ax]
            a=h if up==1 else dim[ax]-h
            z=l-up*([B+1,1][ax])
            if not a or z in t:continue
            y=t[:j]+t[j+1:]
            yield tuple(sorted(y+(z,))),a*(-1)**(j+sum(v<z for v in y))
    return Decomp(w,change)
@cache
def exterior_maps(dim,q):
    Z=exteriors(dim,q)
    Y=exteriors(dim,q-1)
    B=dim[1]+1
    for_drop=[];for_add=[]
    for a,A in enumerate(Z.spins):
        for b,D in enumerate(Y.spins):
            if A not in pairs(dim,D):continue
            r=shift(dim,D,A)
            y=Y.row(b,(0,0));w=Y.loc[D]
            k=r[0]*B+r[1];c=0
            for t,x in Z.high[a]:
                if k not in t:continue
                i=t.index(k)
                c+=(-1)**i*x*int(y[w[t[:i]+t[i+1:]]])
            if c%p:for_drop.append((a,b,c%p))
            v=Z.row(a,(0,0));w=Z.loc[A];c=0
            for t,x in Y.column(b,r):
                if 0 not in t:c+=int(v[w[(0,)+t]])*x
            if c%p:for_add.append((b,a,c*inv(lead(dim,D,A))%p))
    return for_drop,for_add
@cache
def word(n,k):
    def neck(v):return min(v[i:]+v[:i] for i in range(n))
    vals={};degs={}
    for seq in product('xy',repeat=n):
        v=''.join(seq);z=v[::-1]
        if k==2:
            if v>z:continue
            vals[v]=[(v,1)] if v==z else [(v,1),(z,1)]
        else:
            a=neck(v);b=neck(z)
            if a==b:
                if v>=z:continue
                vals[v]=[(v,1),(z,-1)]
            else:
                if a>b or v==a:continue
                vals[v]=[(v,1),(z,-1),(a,-1),(a[::-1],1)]
        degs[v]=(2*v.count('x')-n,0)
    def change(v,ax,up):
        if ax==1:return
        f,g='yx' if up==1 else 'xy'
        for t,z in vals[v]:
            for i,h in enumerate(t):
                if h==f:
                    u=t[:i]+g+t[i+1:]
                    if u in vals:yield u,z
    return Decomp(degs,change),vals
@cache
def expanded(n,k,a,r):
    W,Z=word(n,k);c=Counter()
    for t,b in W.column(a,(r,0)):
        for u,z in Z[t]:c[u]+=z*b
    return [(u,v%p) for u,v in c.items() if v%p]
def brackets(n,aa,off):
    for i,(m,A,a) in enumerate(aa):
        if m>=n:break
        for j,(r,B,b) in enumerate(aa):
            if m+r<n:continue
            if m+r>n:break
            for C in pairs(A,B):
                if C[1]>2:continue
                W,Z=word(n,C[1]);wt=(C[0],0)
                if wt not in W.loc:continue
                # Powers v0=e, v1=-h/2, v2=-f; the scalar vector is Id.
                if A[1]==B[1]==2:
                    sign,fac=(1,1) if C[1]==2 else (-1,-1)
                else:sign,fac=-1,2
                q=shift(A,B,C)
                y=np.zeros(len(W.loc[wt]),np.int32)
                for s,x in expanded(m,A[1],a,0):
                    for t,z in expanded(r,B[1],b,q[0]):
                        if s+t in W.loc[wt]:y[W.loc[wt][s+t]]+=fac*x*z
                        if t+s in W.loc[wt]:y[W.loc[wt][t+s]]+=sign*fac*x*z
                out=(W.proj[wt]@(y%p))%p
                for k,(l,idx) in enumerate(W.nodes[wt]):
                    if idx==(0,0) and out[k]:
                        yield i,j,off[n,C[1]]+l,int(out[k])*inv(lead(A,B,C))%p

def large_brackets(n,aa,off):
    # Project many products at once. Each multiplicand is an integer
    # residue. Dots contain at most 2^15 terms, below the FP64 limit.
    groups=defaultdict(list)
    for i,(m,A,a) in enumerate(aa):
        if 2*m>n:break
        for j,(r,B,b) in enumerate(aa):
            if m+r<n or i>j:continue
            if m+r>n:break
            for C in pairs(A,B):
                if C[1]>2 or C[0]>(20-n if n<15 else 3):continue
                W,Z=word(n,C[1])
                if (C[0],0) in W.loc:groups[C].append((i,j))
    for C,pairs0 in groups.items():
        W,Z=word(n,C[1]);wt=(C[0],0)
        loc=W.loc[wt]
        ids=[i for i,(a,q) in enumerate(W.nodes[wt]) if q==(0,0)]
        if not ids:continue
        cols=[off[n,C[1]]+W.nodes[wt][i][0] for i in ids]
        T=W.proj[wt][ids,:].astype(np.float64)
        assert T.shape[1]*10000<2**53
        for st in range(0,len(pairs0),512):
            L=pairs0[st:st+512]
            Y=np.zeros((len(L),len(loc)),np.int32)
            sgn=[]
            for z,(i,j) in enumerate(L):
                m,A,a=aa[i];r,B,b=aa[j];q=shift(A,B,C)
                # e against e, -h/2 or -f on the external side.
                if A[1]==B[1]==2:sign,fac=(1,1) if C[1]==2 else (-1,-1)
                else:sign,fac=-1,2
                sgn.append(-(-1)**sum(q))
                fac=fac*inv(lead(A,B,C))%p
                row=Y[z]
                for u,s in expanded(m,A[1],a,0):
                    for v,t in expanded(r,B[1],b,q[0]):
                        val=fac*s*t%p
                        if u+v in loc:row[loc[u+v]]+=val
                        if v+u in loc:row[loc[v+u]]+=sign*val
            Q=((Y%p).astype(np.float64)@T.T).astype(np.int32)%p
            for z,(i,j) in enumerate(L):
                for k in np.flatnonzero(Q[z]):
                    value=int(Q[z,k])
                    yield i,j,cols[k],value
                    if i!=j:yield j,i,cols[k],sgn[z]*value%p
def save_word_basis(n,k,ws):
    # Coordinate changes from the individual irreducible copies to
    # the reversal and scalar-word bases, in the order used by the C++ file.
    for wt,words in ws.data.items():
        a=(n-wt[0])//2
        assert wt[1]==0
        ids=[i for i,_ in ws.nodes[wt]]
        assert ids==sorted(ids)
        codes=[int('1'+s.replace('x','0').replace('y','1'),2) for s in words]
        np.save(f'm{n}-{k}-{a}',ws.mats[wt].astype(np.int8))
        np.save(f'words{n}-{k}-{a}',np.array(codes,np.int32))

def save_exterior(out,d,r):
    E=exteriors(d,r)
    for i,z in enumerate(E.spins):
        for j,k in product(range(z[0]+1),range(z[1]+1)):
            wt,ix=E.where[i,(j,k)]
            v=E.mats[wt][:,ix]
            ids=np.flatnonzero(v)
            print(d[0],d[1],r,i,j,k,len(ids),file=out)
            for s in ids:print(*E.data[wt][s],v[s],file=out)

def generate(path,maxn=15,total=20):
    atoms=[];off={}
    seen=set()
    with Path(path).open('w',encoding='ascii') as f, open('exterior.txt','w',encoding='ascii') as out:
        def emit(*x):print(*x,file=f)
        for n in range(1,maxn+1):
            for k in (2,0):
                off[n,k]=len(atoms)
                print('basis',n,k,flush=True)
                W,_=word(n,k)
                save_word_basis(n,k,W)
                for i,(a,_) in enumerate(W.spins):
                    d=(a,k)
                    cap=min(total//n,(a+1)*(k+1))
                    emit('A',n,a,k,cap)
                    for q in range(1,cap+1):
                        E=exteriors(d,q)
                        if 2<=q<=3 and (d,q) not in seen:
                            save_exterior(out,d,q)
                            seen.add((d,q))
                        for x,y in E.spins:emit('S',q,x,y)
                        rem,ins=exterior_maps(d,q)
                        for v in rem:emit('D',q,*v)
                        for v in ins:emit('I',q,*v)
                    atoms.append((n,d,i))

            count=0
            fn=large_brackets if n>=12 else brackets
            for row in fn(n,atoms,off):
                emit('B',*row);count+=1
            print(n,'atoms',len(atoms),'brackets',count,flush=True)

            f.flush()
            if n in (9,14,15):
                with open('upto'+str(n)+'.txt','w',encoding='ascii') as g:
                    print(f.tell(),file=g)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled.')
    generate('layers15')
