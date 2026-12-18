"""Check the selected large minors in a reconstruction of the binary differentials.
This hook is optional. See README.md for use. Original pivot order is
restored after changing both the elimination backend and the panel size.
"""
from pathlib import Path
import gzip,hashlib,json,sys
import numpy as np
if not __debug__:raise SystemExit("Keep assertions enabled")
def sign(perm):
    seen=set()
    ans=1
    for i in range(len(perm)):
        if i in seen:continue
        j=i
        ans=-ans
        while j not in seen:
            seen.add(j)
            j=int(perm[j])
            ans=-ans
    return ans

def certify(a,name,filename='minors.json.gz'):
    import reduce as rd
    with gzip.open(Path(__file__).with_name(filename),'rt',encoding='ascii') as f:
        rec=json.load(f)[name]
    assert a.dtype==np.int8 and list(a.shape)==rec['shape']
    assert hashlib.sha256(memoryview(a)).hexdigest()==rec['matrix_hash'],(name,'ordering or entries changed')
    I,J=rec['rows'],rec['columns']
    assert len(set(I))==len(set(J))==len(I)==len(J)==rec['order']
    assert min(I+J)>=0
    M=a[np.ix_(I,J)]
    assert hashlib.sha256(memoryview(M)).hexdigest()==rec['minor_hash']
    i,j,d=rd.actual_minor(M,rd.Host(),block=256)
    assert len(i)==len(I)
    d=d*sign(i)*sign(j)%101
    assert d==rec['determinant']!=0
    print('CPU minor checked',name,'order',len(i),'determinant',d,flush=True)

def check(a,n):
    if n==4:
        certify(a,'d4-Q')
        certify(a[:13224,:],'d4-through14')
    if n==5:certify(a,'d5-L')
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('python minor_check.py 4|5 path-to-reduced-matrix.npy')
    assert sys.argv[1] in ('4','5')
    check(np.load(sys.argv[2],allow_pickle=False),int(sys.argv[1]))
