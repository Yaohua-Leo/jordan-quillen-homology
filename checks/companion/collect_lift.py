"""Assemble a compact rational recipe for the old [543] cochains.
Regeneration only. The verification tests are direct integer identities
on all ordinary trees and do not trust the modular solver or this file.
"""
import os,sys,json,subprocess
from pathlib import Path
from math import lcm
import numpy as np
from recover_projection import data,reconstruct
from characters import shape,parts
def small(folder):
    from local_prune import solve,p
    t={}
    for r in range(4,8):
        for mu in parts(r):
            if len(mu)>3:continue
            for j,(pat,v) in enumerate(solve(mu).items()):
                t['h'+''.join(map(str,mu))+'-'+str(j)]=v
    np.savez(folder/f'prune{p}.npz',**t)
def make(folder):
    from centroid import Space,p
    assert p==2097143
    full=data(folder)
    values=reconstruct(*full)
    assert len(values)==len(full[0])==13
    compact={}
    for tag,lam in [('t',644),('s',543)]:
        A=Space(shape(lam))
        for k,(d,U) in values.items():
            if k[0]!=tag:continue
            layout=shape(k[1:])
            I=A.ids(layout)
            assert len(I)==len(U)
            compact[k]=[d,[int(j) for j in I],U.tolist()]
    for f in sorted(folder.glob('norm*.npz'),reverse=True)[:8]:
        q=int(f.stem[4:])
        path=folder/f'prune{q}.npz'
        if not path.is_file():
            subprocess.run([sys.executable,__file__,str(folder),'--aux'],check=True,
                           env=dict(os.environ,JORDAN_PRIME=str(q)))
        if len(list(folder.glob('prune*.npz')))>=4:
            y=data(folder,'prune')
            lift=reconstruct(*y,report=False)
            if len(lift)==len(y[0]):break
    assert len(lift)==len(y[0])
    for k,(d,X) in lift.items():compact[k]=[d,X.tolist()]
    print('Rational vectors, maps and common denominator bits',len(values),len(lift),
          lcm(*(d for d,X in values.values())).bit_length(),lcm(*(d for d,X in lift.values())).bit_length())
    out=Path(__file__).with_name('spine-543-rational.json')
    out.write_text(json.dumps(compact,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':
    if '--aux' in sys.argv:small(Path(sys.argv[1]))
    else:make(Path(sys.argv[1]))
