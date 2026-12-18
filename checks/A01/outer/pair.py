"""Evaluate the two integral forms on the coupled double marking modulo 101.

The integer checker exact.py checks both cohomology classes separately.
This step links the coloured highest coordinate to the same word convention.
"""
from pathlib import Path
from functools import cache
from itertools import permutations
import sys
import numpy as np
if not __debug__:raise SystemExit("Keep assertions enabled.")
p=101
home=Path(__file__).resolve().parent

@cache
def basis(g):
    n,k,d=g//128,(2 if (g//32)%4!=3 else 0),g%32
    return np.load(f'm{n}-{k}-{d}.npy').astype(np.float64)
def groupids():
    group=np.zeros((2,65536),np.int32)
    index=np.full_like(group,-1)
    for name in Path('.').glob('words*.npy'):
        n,k,a=map(int,name.stem[5:].split('-'))
        ids=np.load(name)
        b=int(k==0)
        group[b,ids]=128*n+32*(3 if b else 0)+a
        index[b,ids]=np.arange(len(ids))
    return group,index

def offsets(t):
    key=(t[:,0].astype(np.int64)*4096+t[:,1])*4096+t[:,2]
    ids=np.argsort(key)
    ranges=np.r_[0,np.flatnonzero(np.diff(key[ids]))+1,len(t)]
    return {int(key[ids[i]]):ids[i:j] for i,j in zip(ranges,ranges[1:])}

def check():
    group,index=groupids()
    with np.load(home/'raw18.npz',allow_pickle=False) as record:
        words=record['triple'].copy()
        columns=record['values']%p
    s=words[:,2]//(1<<18)
    words[:,2]%=(1<<18)
    g=group[0,words]
    a=index[0,words]
    g[:,2]=group[s,words[:,2]]+(1-s)*32
    a[:,2]=index[s,words[:,2]]
    assert np.all(a>=0)
    mask=g[:,0]>g[:,1]
    columns[mask]*=-1
    g[mask,:2]=g[mask,1::-1]
    a[mask,:2]=a[mask,1::-1]
    orig=offsets(g)
    e=np.fromfile('expanded',np.int32).reshape(-1,7)
    bykey=offsets(e[:,:3])
    value=np.zeros(2,dtype=np.int64)
    for key,ix in bykey.items():
        t=orig[key]
        g1,g2,g3=map(int,g[t[0]])
        ops=[basis(h) for h in (g1,g2,g3)]
        form=np.zeros(tuple(len(h) for h in ops)+(2,),np.int32)
        i,j,k=a[t].T
        form[i,j,k]=columns[t]
        if g1==g2:form[j,i,k]=-columns[t]
        for q,B in enumerate(ops):
            x=np.moveaxis(form,q,0)
            z=B.T@x.reshape(len(B),-1)
            assert len(B)*100**2<2**53
            form=np.moveaxis((z.astype(np.int64)%p).reshape(x.shape),0,q)
        u,v,w,coeff=e[ix,3:].T
        value+=coeff.astype(np.int64)@form[u,v,w]
    result=(value%p).tolist()
    print('Integral cochains on the double mark modulo 101:',result)
    assert result==[60,33]
def check17():
    group,index=groupids()
    with np.load(home/'powers17.npz',allow_pickle=False) as record:
        words=record['triple']
        columns=record['values']%101
    g=group[0,words]
    a=index[0,words]
    assert np.all(a>=0)
    negative=((g[:,0]>g[:,1]).astype(np.int32)+(g[:,0]>g[:,2])+(g[:,1]>g[:,2]))%2
    columns[negative!=0]*=-1
    a=np.take_along_axis(a,np.argsort(g,kind='stable'),axis=1)
    g=np.sort(g,axis=1)
    orig=offsets(g)
    e=np.fromfile('expanded17',np.int32).reshape(-1,7)
    bykey=offsets(e[:,:3])
    value=np.zeros(8,dtype=np.int64)
    for key,ix in bykey.items():
        t=orig[key]
        blocks=g[t[0]].tolist()
        ops=[basis(h) for h in blocks]
        form=np.zeros(tuple(len(h) for h in ops)+(8,),np.int32)
        for perm in permutations(range(3)):
            if [blocks[i] for i in perm]!=blocks:continue
            sign=(-1)**sum(x>y for i,x in enumerate(perm) for y in perm[i+1:])
            form[tuple(a[t][:,perm].T)]=sign*columns[t]
        for q,B in enumerate(ops):
            x=np.moveaxis(form,q,0)
            z=B.T@x.reshape(len(B),-1)
            assert len(B)*100**2<2**53
            form=np.moveaxis((z.astype(np.int64)%p).reshape(x.shape),0,q)
        u,v,w,coeff=e[ix,3:].T
        value+=coeff.astype(np.int64)@form[u,v,w]
    result=(value%p).tolist()
    print('Integral weight-17 cochains on the cut modulo 101:',result)
    assert result==[50,93,49,47,3,72,95,86]

if __name__=='__main__':
    if '--six' in sys.argv:check17()
    else:check()
