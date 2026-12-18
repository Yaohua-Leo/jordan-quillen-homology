"""Generate a chosen subsequence of independent modular solutions."""
from pathlib import Path
import os,sys,subprocess
from sympy import prevprime
home=Path(sys.argv[1])
start,stop,step=map(int,sys.argv[2:5])
p=2**21
for j in range(stop):
    p=prevprime(p)
    if j<start or (j-start)%step:continue
    if (home/f'norm{p}.npz').is_file():continue
    print('Prime number',j,p,flush=True)
    sub=subprocess.run([sys.executable,'-u',str(Path(__file__).with_name('solve_projection.py')),
                        str(home)],env=dict(os.environ,JORDAN_PRIME=str(p)))
    if sub.returncode:raise SystemExit(sub.returncode)
