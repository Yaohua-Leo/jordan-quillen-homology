"""Rooted low boundaries in weight thirteen for A_N=F/F_{>N}, N=5 or 6.
Distinguish a fourteenth flag as output. Only corollas incident to it
contribute to the root quotient, and any input larger than N dies.
"""
from collections import Counter,defaultdict
from functools import cache
from itertools import product
import numpy as np
import scipy.sparse as sp
import os,sys,time,gc
import centroid as ce
from centroid_characters import shape,multiplicity,pleth,jordan,add,mul,parts
from local_cycles import qsplit,sextic,relab
from characters import corners,horizontal,lr

class Root(ce.Space):
    def __init__(self,lam,N):
        super().__init__(lam)
        self.cap=N
        self.layouts=[t for t in ce.ordered_patterns(13,4) if max(t)<=self.cap]
    def pointing(self,s,marked=False):
        if s in self.marksets:return self.marksets[s]
        # The distinguished output is a fixed fifth flag. Its value is the
        # common gauge, so only the four other flag positions are retained.
        n=len(self.ids(s))
        blocks=[]
        for i,r in enumerate(s):
            if i and s[i-1]==r:continue
            Q=self.sym(s,skip=i)
            F,I=ce.basisproj(Q)
            if not len(I):continue
            T=[sp.csr_matrix((n,len(I)),dtype=ce.D)]*4
            T[i]=F
            for j in range(i+1,i+s.count(r)):
                T[j]=ce.mod(self.transfer(s,j-1)@T[j-1])
            blocks.append(T)
        F=[sp.hstack(list(xs),format='csr',dtype=ce.D) for xs in zip(*blocks)] if blocks else [
            sp.csr_matrix((n,0),dtype=ce.D)]*4
        self.marksets[s]=(F,F[0].shape[1],None)
        return self.marksets[s]

@cache
def rooted_cycles(s,N):
    m=len(s)
    lists=[]
    groups=Counter(s)
    for a in product(*(range(k+1) for k in groups.values())):
        if sum(a) not in ((2,) if m==5 else (2,3)):continue
        subset=tuple(s.index(t)+j for t,r in zip(groups,a) for j in range(r))
        others=tuple(i for i in range(m) if i not in subset)
        order=((m,)+subset+others if len(subset)==2 else subset+(m,)+others)
        if m==5:z=qsplit(order[:3],order[3:])
        else:z={(relab(x,order),tuple(relab(y,order) for y in leaves)):c
                for (x,leaves),c in sextic().items()}
        terms=[]
        for (x,leaves),c in z.items():
            if x==m or m not in leaves:continue
            branches=(x,*(y for y in leaves if y!=m))
            if any(ce.weight(t,s)>N for t in branches):continue
            terms.append((x,branches,c))
        data=ce.compress_terms(s,terms,'Q' if m==5 else 'U',subset)
        if data:lists.append((subset,data))
    return lists

def strips(A,N):
    inds={s:A.pointing(s)[1] for s in A.layouts}
    for m in (5,6):
        for s in ce.ordered_patterns(13,m):
            if max(s)>N:continue
            for subset,terms in rooted_cycles(s,N):
                proj=A.sym(s,sign=subset if m==6 else None,colour=subset)
                _,rows=ce.basisproj(proj)
                if not len(rows):continue
                proj=proj[rows]
                blocks=defaultdict(list)
                for (src,i,t),a in terms.items():
                    if A.pointing(src)[0][i].nnz:blocks[src].append((a,i,t))
                out=[]
                for src,l in inds.items():
                    if src not in blocks or l==0:
                        out.append(sp.csr_matrix((len(rows),l),dtype=ce.D))
                        continue
                    B=ce.sparse_sum((a,ce.term_value(A,s,src,i,t)) for a,i,t in blocks[src])
                    out.append(ce.mod(proj@B))
                yield sp.hstack(out,format='csr',dtype=ce.D)

def dim(lam,N):
    B=add(*[(1,jordan(i)) for i in range(1,N+1)])
    return multiplicity(lam,mul(pleth(3,B),B))

def compute(lam,N):
    t=time.monotonic()
    A=Root(lam,N)
    d=sum(A.pointing(s)[1] for s in A.layouts)
    assert d==dim(lam,N)
    print(lam,N,"width",d,flush=True)
    M=sp.vstack(list(strips(A,N)),format='csr')
    del A
    gc.collect()
    print('Rows and nonzeros',M.shape,M.nnz,'time',round(time.monotonic()-t,1),flush=True)
    if os.environ.get('JQ_CUDA'):
        from gpu_rank import get_device
        assert ce.p==101
        r=len(get_device().profile(M.T.astype(np.int8).toarray(order='C')))
    elif os.environ.get('JQ_ACCEL'):
        import modrank
        assert ce.p==101
        r=len(modrank.rank_profile(M.T))
    else:r=ce.matrix(M.toarray()).rank()
    print(lam,N,"rank",r,"remaining upper",d-r,'time',round(time.monotonic()-t,1),flush=True)
    if N==5:assert r==d
    return [lam,N,d,r,d-r]

if __name__=='__main__':
    import argparse,csv
    parser=argparse.ArgumentParser()
    parser.add_argument('--output')
    parser.add_argument('--n',type=int,default=5)
    parser.add_argument('--shapes',nargs='+',default=['661','544','6511','643'])
    a=parser.parse_args()
    for label in a.shapes:
        row=compute(shape(label),a.n)
        if a.output:
            with open(a.output,'a',newline='') as f:
                T=csv.writer(f)
                if not f.tell():T.writerow(["rooted_shape","class","root_width","low_rank_mod101","homology_upper"])
                T.writerow([label]+row[1:])
