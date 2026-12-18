"""Interpolate the two special Pieri charts (161.62) from exact Albert data.
The tree and the projection operators are rebuilt from the printed formulas.
Input triples and insertion permutations are newly chosen.
"""
from collections import Counter,defaultdict
from functools import cache, lru_cache
from random import Random
from itertools import product,permutations
from math import factorial
from pieri import (Q,Mat,calibrations,initial,coordinates,op_columns,opened,swap_data,
                   shape,row,diagram,perm,sign,moves,combination)
from albert import C,norm as gram,orig
import numpy as np

@cache
def groups(lam,columns):
    runs=[]
    if columns:
        runs=[tuple(i for i,z in enumerate(row(lam)) if i-sum(lam[:z])==j) for j in range(lam[0])]
    else:
        runs=[tuple(i for i,z in enumerate(row(lam)) if z==j) for j in range(len(lam))]
    out=[]
    for permuted in product(*(permutations(t) for t in runs)):
        g=list(range(sum(lam)))
        for a,b in zip(runs,permuted):
            for u,v in zip(a,b):g[u]=v
        out.append((tuple(g),sign(g) if columns else 1))
    return out

def transposition(v,i):
    w=defaultdict(int)
    for tab,z in v.items():
        d=swap_data(tab,i)
        w[tab]+=z*d[0][1]
        if len(d)>1:w[d[1][0]]+=z*(1-d[0][1])
    return {r:x for r,x in w.items() if x}

def tperm(v,g):
    for i in reversed(moves(g)):v=transposition(v,i)
    return v

@cache
def column_dual(lam):
    # Write column positions consecutively, apply each antisymmetrizer,
    # then conjugate back to row positions.
    u=row(lam)
    order=tuple(i for j in range(lam[0]) for i,a in enumerate(u) if i-sum(lam[:a])==j)
    obj=tperm({u:1},order)
    for i in range(1,len(order)):
        get=lambda h:order[h]-sum(lam[:u[order[h]]])
        k=i-1
        prev=obj
        z=[(1,prev)]
        while k>=0 and get(k)==get(i):
            prev=transposition(prev,k)
            z.append(((-1)**(i-k),prev))
            k-=1
        obj=combination(z)
    return tperm(obj,tuple(order.index(i) for i in range(len(u))))

def samples(lam,cols,reduced=None):
    rng=Random(112001+int(''.join(map(str,lam))))
    start=shape(333)
    _,B=initial()
    y=column_dual(lam)
    assert y.get(row(lam),0)
    mat,ops=[],[]
    for k in range(4000):
        a,b,c=[tuple(rng.sample(range(i),i)) for i in (9,10,11)]
        points=opened(B,(start,0),perm({row(start):1},a))
        z=tperm(y,c)
        test={}
        for tag,v in points.items():
            for key,g in op_columns(lam,tag,perm(v,b)).items():
                test[key]=sum(q*z.get(t,0) for t,q in g.items())
        v=[test.get(c,0) for c in cols]
        testrow=v if reduced is None else (Mat([v])*reduced.transpose()).tolist()[0]
        if Mat(mat+[testrow]).rank()>len(mat):
            mat.append(testrow)
            ops.append((a,b,c))
            if len(mat)==len(testrow):break
    assert len(mat)==len(testrow),(lam,mat)
    return Mat(mat),ops

def counts(lam,ops):
    a,b,c=ops
    values=row(lam)
    def mul(x,y):
        return '(%s%s)'%tuple(sorted((x,y)))
    out=Counter()
    for g,sgn in groups(lam,True):
        q=[str(values[g[i]]) for i in c]
        q=q[:-2]+[mul(*q[-2:])]
        q=[q[i] for i in b]
        q=q[:-2]+[mul(*q[-2:])]
        q=[q[i] for i in a]
        canon=tuple(x for j in (0,3,6) for x in sorted(q[j:j+3]))
        out[canon]+=sgn
    return {w:x for w,x in out.items() if x}

def charts(lam):
    _,B=initial()
    cols=coordinates(lam,B)
    r=calibrations()[lam]
    expect=Mat([[v.get(c,0) for c in cols] for v in r])
    A,ops=samples(lam,cols)
    vals=[counts(lam,s) for s in ops]
    return A,expect,vals,ops

@lru_cache(maxsize=20000)
def polarized(w):
    # The seed has three alternating columns. Gather identical ordered
    # triples of exterior monomials after symmetrizing the three rows.
    result=Counter()
    for r,_ in groups((3,3,3),False):
        ts=tuple(tuple(w[r[j]] for j in range(i,9,3)) for i in range(3))
        if any(len(set(t))!=3 for t in ts):continue
        sign0=sign(ts[0])*sign(ts[1])*sign(ts[2])
        result[tuple(tuple(sorted(t)) for t in ts)]+=sign0
    return {k:c for k,c in result.items() if c}

def combined(vals):
    rows=[]
    for q in vals:
        row0=Counter()
        for w,x in q.items():
            for k,c in polarized(w).items():row0[k]+=c*x
        rows.append({k:c for k,c in row0.items() if c})
    return rows

def response(lam,columns,number=5):
    # Exact integer tensor contraction. At every node the input bound
    # is checked before dispatch to the signed int64 operations.
    atoms=sorted(set(q for item in columns for g in item for q in g))
    keys={a:i for i,a in enumerate(atoms)}
    rng=Random(8341)
    src=np.asarray([[[rng.choice((-1,0,1)) for _ in range(27)] for _ in range(number)]
                    for i in range(len(lam))],dtype=np.int64)
    ii,jj,oo=np.nonzero(C)
    cs=[(ii[oo==j],jj[oo==j],C[ii[oo==j],jj[oo==j],j]) for j in range(27)]
    bound=max(sum(map(abs,a.tolist())) for i,j,a in cs)
    memo={}
    def mul(a,b):
        assert int(np.max(np.abs(a)))*int(np.max(np.abs(b)))*bound<2**63-1
        return np.stack([(a[...,i]*b[...,j]*c).sum(axis=-1) for i,j,c in cs],axis=-1)
    def atom(s):
        if s in memo:return memo[s]
        if len(s)==1:z=src[int(s)]
        else:
            if s[1]!='(':i=2
            else:i=s.index(')')+1
            z=mul(atom(s[1:i]),atom(s[i:-1]))
        memo[s]=z
        return z
    data=np.stack([atom(q) for q in atoms])
    acts=list(product(permutations(range(3)),repeat=3))
    labels=np.array([u+tuple(i+3 for i in v)+tuple(i+6 for i in w) for u,v,w in acts])
    sgn=np.asarray([sign(u)*sign(v)*sign(w) for u,v,w in acts],dtype=np.int64)
    # Reuse an internal product for all equal pairs in a layer.
    def evalbatch(ids):
        values=np.array(ids)[:,labels].reshape(-1,9)
        def times(a,b):
            A,i=a
            B,j=b
            m=len(B)
            z,idx=np.unique(i*m+j,return_inverse=True)
            out=np.empty((len(z),number,27),np.int64)
            for k in range(0,len(z),4096):
                x=z[k:k+4096]
                out[k:k+4096]=mul(A[x//m],B[x%m])
            return out,idx
        slots=[(data,values[:,i]) for i in orig]
        U,I=times(times(*slots[:2]),times(*slots[2:4]))
        V,J=times(times(slots[4],times(slots[5],times(*slots[6:]))),(data,values[:,3]))
        assert int(abs(U).max())*int(abs(V).max())*51<2**63-1
        result=np.empty((len(I),number),dtype=np.int64)
        for i in range(0,len(I),4096):
            a=slice(i,i+4096)
            result[a]=(U[I[a]]*V[J[a]]*gram).sum(axis=-1)
        assert int(abs(result).max())*216<2**63-1
        return np.einsum("ijk,j->ik",result.reshape(len(ids),216,number),sgn)
    ans={}
    for k in range(0,len(columns),160):
        subset=columns[k:k+160]
        ids=[[keys[q] for g in item for q in g] for item in subset]
        y=evalbatch(ids)
        for i,item in enumerate(subset):ans[item]=y[i].tolist()
    return ans

def exact_check(lam,A,B,vals):
    R=combined(vals)
    keys=sorted(set().union(*R))
    numbers=5
    z=response(lam,keys,numbers)
    result=Mat([[sum(v*z[k][j] for k,v in q.items()) for j in range(numbers)] for q in R])
    assert result.rank()==B.nrows()
    recovered=(A.inv()*result).transpose().rref()[0]
    target=B.rref()[0]
    assert all(recovered[i,j]==target[i,j] for i in range(B.nrows()) for j in range(B.ncols()))
    print('Exact Albert response rank',result.rank(),'calibration row spaces agree.')

def generation(only=None):
    from pieri import eleven
    _,b=initial()
    for lam,w in eleven(False).items():
        if lam in calibrations():continue
        if only and lam not in only:continue
        cols=coordinates(lam,b)
        B=Mat([[r.get(c,0) for c in cols] for r in w])
        A,ops=samples(lam,cols,B)
        vals=[counts(lam,g) for g in ops]
        R=combined(vals)
        keys=sorted(set().union(*R))
        print('Testing',lam,len(keys),'exterior terms',flush=True)
        resp=response(lam,keys,4)
        Z=Mat([[sum(v*resp[k][j] for k,v in q.items()) for j in range(4)] for q in R])
        print(lam,"generated rank",Z.rank(),"required",len(w),flush=True)
        assert Z.rank()==len(w)

if __name__=="__main__":
    for lam in calibrations():
        A,B,vals,ops=charts(lam)
        print(lam,"det",A.det(),"input sizes",list(map(len,vals)),len(set().union(*vals)))
        print("Predictions",A*B.transpose())
        z=combined(vals)
        print('exterior terms',list(map(len,z)),len(set().union(*z)))
        exact_check(lam,A,B,vals)
    generation()
