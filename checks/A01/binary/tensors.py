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
                B=(action(k,ax,-1)@mats[k][:,sel])%p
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
            assert np.all(A@B%p==np.eye(n))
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
    # residue. Dots contain at most 2^14 terms, below the FP64 limit.
    groups=defaultdict(list)
    for i,(m,A,a) in enumerate(aa):
        if 2*m>n:break
        for j,(r,B,b) in enumerate(aa):
            if m+r<n or i>j:continue
            if m+r>n:break
            for C in pairs(A,B):
                if C[1]>2 or C[0]>20-n:continue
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
def generate(maxn,path,total=19):
    atoms=[];off={}
    with Path(path).open('w',encoding='ascii') as f:
        def emit(*x):print(*x,file=f)
        for n in range(1,maxn+1):
            for k in (2,0):
                off[n,k]=len(atoms)
                W,_=word(n,k)
                for i,(a,_) in enumerate(W.spins):
                    d=(a,k)
                    cap=min(total//n,(a+1)*(k+1))
                    emit('A',n,a,k,cap)
                    for q in range(1,cap+1):
                        E=exteriors(d,q)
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
def top_patterns(s,count=36):
    # A contraction V^15 -> det^{(15-s)/2} Sym^s. Check independence
    # after restricting to the reversible words, over F_101.
    import random
    rng=random.Random(31953+s)
    r=(15-s)//2
    piv={}
    out=[]
    while len(out)<count:
        a=list(range(15));rng.shuffle(a)
        vals=[]
        row=Counter()
        for mask in range(2**r):
            k=sum(1<<a[2*j+((mask>>j)&1)] for j in range(r))
            val=(-1)**mask.bit_count()
            vals.append((k,val))
            rev=int(f'{k:015b}'[::-1],2)
            row[min(k,rev)]+=val
        row={j:c%p for j,c in row.items() if c%p}
        while row:
            j=min(row);c=row[j]
            if j not in piv:
                piv[j]={i:v*inv(c)%p for i,v in row.items()}
                out.append(vals)
                break
            for i,v in piv[j].items():
                d=(row.get(i,0)-c*v)%p
                if d:row[i]=d
                else:row.pop(i,None)
    return np.array(out,dtype=np.int32)

@cache
def words_at(n,A,r):
    W,T=word(n,A[1])
    ix=[i for i,b in enumerate(W.spins) if b==(A[0],0)]
    M=np.zeros((len(ix),2**n),np.int16)
    # Take the prescribed lowered vectors and expand to associative words.
    wt=(A[0]-2*r,0)
    ids=[W.where[i,(r,0)][1] for i in ix]
    Y=W.mats[wt][:,ids].T
    for j,t in enumerate(W.data[wt]):
        for v,x in T[t]:
            slot=int(v.replace('x','0').replace('y','1'),2)
            M[:,slot]+=x*Y[:,j].astype(np.int16)
    return (M%p).astype(np.int8)

def extended(path):
    off=0
    groups=defaultdict(list)
    for n in range(1,15):
        for k in (2,0):
            W,Z=word(n,k)
            for i,(a,_) in enumerate(W.spins):
                groups[n,(a,k)].append(off);off+=1
    print('Before top projection',off,flush=True)
    with Path(path).open('w',encoding='ascii') as f:
        for s in [1,3]:
            C=(s,2)
            probes=top_patterns(s)
            for z in probes:
                print('A',15,s,2,1,file=f)
                print('S',1,s,2,file=f)
                print('D 1 0 0 1',file=f)
                print('I 1 0 0 1',file=f)
            num=0
            for (m,A),ix in groups.items():
                if m>=8:continue
                r=15-m
                for (w,B),iy in groups.items():
                    if w!=r or C not in pairs(A,B):continue
                    q=shift(A,B,C);swap=-(-1)**sum(q)
                    sign,fac=(1,1) if A[1]==B[1]==2 else (-1,2)
                    scale=fac*inv(lead(A,B,C))%p
                    X=words_at(m,A,0);Y=words_at(r,B,q[0])
                    for u,arr in enumerate(probes):
                        k,v=arr.T
                        L=X[:,np.r_[k>>r,k%(2**m)]].astype(np.int32)
                        R=Y[:,np.r_[k%(2**r),k>>m]].astype(np.int32)
                        M=((L*np.r_[v,v*sign])@R.T)%p*scale%p
                        for a,b in zip(*np.nonzero(M)):
                            x=ix[a];y=iy[b];coeff=int(M[a,b])
                            print('B',x,y,off+u,coeff,file=f)
                            print('B',y,x,off+u,swap*coeff%p,file=f)
                            num+=2
            off+=len(probes)
            print('top',s,num,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='top':extended(sys.argv[2])
    else:generate(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 19)
