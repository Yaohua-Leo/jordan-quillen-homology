"""Compare regenerated rank files with the accompanying evidence.
Use --complete to require every partition in the range 5..14.
The timings and number of redundant evaluations are not compared.
"""
import argparse,csv
from pathlib import Path
if not __debug__:raise SystemExit('Use without -O.')
home=Path(__file__).resolve().parent

def rows(files):
    out={}
    for name in files:
        with Path(name).open(newline='',encoding='utf-8-sig') as src:
            for row in csv.DictReader(src):
                key=(int(row['flags']),row['partition'])
                if key in out:raise ValueError(f'Repeated block {key}')
                out[key]=tuple(int(row[j]) for j in
                   'specht_dim prime zero_stars zero_edges one_stars rank_one rank_two H0_mod_p H1_upper'.split())
    return out

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('csv',nargs='+')
    ap.add_argument('--complete',action='store_true')
    args=ap.parse_args()
    ref=rows(sorted(home.glob('flags*.csv')))
    run=rows(args.csv)
    assert len(ref)==496
    assert run
    if args.complete:assert set(ref)==set(run),'Missing or additional partitions in the recomputation'
    for key,a in run.items():
        if key not in ref or ref[key]!=a:raise ValueError((key,ref.get(key),a))
    print('Matched',len(run),'of 496 supplied rank records.')
if __name__=='__main__':main()
