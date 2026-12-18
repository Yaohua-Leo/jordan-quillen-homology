"""Replay the independent checks. Each calculation has its own interpreter.
This driver never regenerates saved data or compiles or loads an accelerator.
See README.md for the full per-partition reconstruction.
"""
import argparse,csv,sys,os,subprocess,time
from pathlib import Path
from characters import parts,corners,specht
from euler_comparison import predicted
root=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('Run Python without -O. The checks use assertions.')

def tables():
    def by_key(path,label):
        with (root/path).open(encoding='utf-8-sig',newline='') as f:
            entries={}
            for v in csv.DictReader(f):
                tag=int(v[label])
                mu=tuple(map(int,v['partition'].split('-')))
                assert sum(mu)==tag and (tag,mu) not in entries
                entries[tag,mu]=v
            return entries
    C=by_key('cyclic-characters.csv','flags')
    J=by_key('rooted-characters.csv','arity')
    assert len(C)==496 and len(J)==366
    reference=predicted(13)
    for n in range(5,15):
        total=0
        for w in parts(n):
            row=C[n,w]
            assert int(row['Specht_dimension'])==specht(w)
            d=int(row['low_relation_H1'])
            assert d==int(w in ((6,6,1,1),(6,4,4)))
            assert d==int(row['middle_width'])-int(row['first_rank'])-int(row['second_rank'])
            total+=d*specht(w)
        assert total==16016*(n==14)
        for u in parts(n-1):
            a=J[n-1,u]
            parents=[C[n,w] for w in parts(n) if u in corners(w)]
            actual=sum(int(r['Jordan_cyclic']) for r in parents)
            pred=reference[n-1][u]
            assert int(a['Jordan'])==actual and int(a['KM_prediction'])==pred
            assert int(a['Jordan_minus_KM'])==actual-pred==sum(int(r['low_relation_H1']) for r in parents)
    print('Rank arithmetic, rooting and predicted characters agree for all 496 flag blocks.',flush=True)
    print('This step reads saved ranks. It does not eliminate any large matrix.',flush=True)
def run(cmd,env):
    print('\n>>> python',cmd,flush=True)
    start=time.monotonic()
    subprocess.run([sys.executable,'-B','-X','utf8',*cmd.split()],cwd=root,check=True,env=env)
    print('PASS',cmd,'%.1fs'%(time.monotonic()-start),flush=True)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--level',choices=['basic','standard','certificates','supplementary'],default='standard')
    args=ap.parse_args()
    env=os.environ.copy()
    for key in ('JQ_CUDA','JQ_ACCEL','JQ_PANEL64','PYTHONOPTIMIZE'):
        env.pop(key,None)
    env['JORDAN_PRIME']='101'
    env['JORDAN_BLAS']='4'
    tables()
    basic=['linear_letter.py','characters.py','quartic.py','balanced.py']
    standard=['ledger.py','local_cycles.py','projection_boundaries.py','low_arms.py',
              'cherry.py','module_trees.py','monogenic.py','massey.py','fourth_fold.py',
              'mixed.py','albert.py','cubic_trace.py','beck_relations.py --verify',
              'cutoff_ledger.py','polynomial.py','tetrahedron.py --all --exchange',
              'marked.py --verify','native661.py --verify']
    certificates=['signed_centroid.py 651','local_prune.py','spine_witness.py --boundary','rational_spine.py']
    supplementary=['ten_flags.py','calibrate.py','pieri.py','exceptional.py','missing_faces.py']
    tests=basic.copy()
    if args.level!='basic':tests+=standard
    if args.level in ('certificates','supplementary'):tests+=certificates
    if args.level=='supplementary':tests+=supplementary
    for cmd in tests:run(cmd,env)
    print('\nPASS',args.level,len(tests),'programs and the independent table checks.')
    print('Run the separate full-rank commands in README.md to regenerate matrix ranks.')
if __name__=='__main__':main()
