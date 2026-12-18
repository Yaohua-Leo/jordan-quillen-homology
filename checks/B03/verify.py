"""Run the proof checks for Nilpotence and two-types. Execute with assertions enabled."""
import argparse, csv, os, pathlib, subprocess, sys, tempfile
if not __debug__: raise SystemExit("Run without -O.")
here=pathlib.Path(__file__).resolve().parent
args=argparse.ArgumentParser(description=__doc__)
args.add_argument('--full',action='store_true',help='Also rebuild all five- and six-step large matrices.')
args.add_argument('--witnesses',action='store_true',help='Only the integral relations and determinant witnesses.')
op=args.parse_args()
env=os.environ.copy()
env['JORDAN_PRIME']='101'
env.pop('PYTHONOPTIMIZE',None)
def run(file,*flags):
    print('\n>>>',file,*flags,flush=True)
    subprocess.run([sys.executable,'-B','-X','utf8',file,*flags],env=env,cwd=here,check=True)
if not op.witnesses:
    for script in ('low_adjoints','low_roots','operator_relations','shape_elimination','local_cycles','low_arms'):
        run(script+'.py')
run('beck_relations.py','--verify')
run('native661.py','--verify')
if not op.witnesses or op.full:
    run('cutoff_ledger.py',*(['--recompute'] if op.full else []))
if op.full:
    with tempfile.TemporaryDirectory() as tmp:
        results=pathlib.Path(tmp)/'five.csv'
        run('cutoff.py','--n','5','--output',str(results))
        def rows(path):
            with path.open(newline='') as f: return list(csv.reader(f))
        assert rows(results)==rows(here/'cutoff5.csv')
print('All requested checks passed.')
