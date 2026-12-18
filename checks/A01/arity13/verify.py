"""Verify the auxiliary arguments, records and character calculations.

The default does not rebuild the large matrices. Use --exceptional for
both exceptional blocks or --full to rebuild every matrix and minor.
"""
from pathlib import Path
import argparse,hashlib,subprocess,sys,time

home=Path(__file__).resolve().parent
if not __debug__:raise SystemExit("Use Python without -O or PYTHONOPTIMIZE.")

def integrity():
    path=home/'SHA256SUMS'
    seen=set()
    for line in path.read_text(encoding='ascii').splitlines():
        expected,rel=line.split('  ',1)
        f=(home/rel).resolve()
        if home not in f.parents or rel in seen:raise ValueError(rel)
        seen.add(rel)
        actual=hashlib.sha256(f.read_bytes()).hexdigest()
        if actual!=expected:raise ValueError('Checksum mismatch for '+rel)
    required={p.relative_to(home).as_posix() for p in (home/'data').rglob('*') if p.is_file()}
    required.update(p.name for p in home.glob('*.py'))
    required.update(('panel.cpp','README.md','requirements.txt'))
    assert required==seen,(required-seen,seen-required)
    print('SHA-256 inventory verified for',len(seen),'files.',flush=True)

def run(*args):
    print('\nRunning',' '.join(args),flush=True)
    subprocess.run([sys.executable,'-B','-u',*args],check=True,cwd=home)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    choice=ap.add_mutually_exclusive_group()
    choice.add_argument('--exceptional',action='store_true',help='also rebuild the two exceptional blocks')
    choice.add_argument('--full',action='store_true',help='also rebuild all 496 blocks')
    ap.add_argument('--direct',action='store_true',help='also check unmixed maps through ten flags')
    opt=ap.parse_args()
    start=time.monotonic()
    integrity()
    for name in ('arms','cycles','low_ce','albert','witness','linear_letter','characters'):
        run(name+'.py')
    if opt.direct:run('direct.py')
    if opt.full:run('rank_blocks.py')
    elif opt.exceptional:run('rank_blocks.py','--shapes','6-6-1-1','6-4-4')
    print('\nChecks passed. Reconstructed published rank blocks:',
          496 if opt.full else (2 if opt.exceptional else 0),
          'of 496. Elapsed seconds:',round(time.monotonic()-start,2))
    if not opt.full:print('Use python rank_blocks.py for all large-matrix checks.')

if __name__=='__main__':main()
