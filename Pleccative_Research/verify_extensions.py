"""Cross-check the integrated paper's new results from an extracted project."""
import argparse
import csv
from fractions import Fraction as Q
import os
from pathlib import Path
import subprocess
import sys
from statistics import median
from itertools import groupby

BASE = Path(__file__).resolve().parent
def check(folder, *command):
    print('\nChecking', folder, *command, flush=True)
    subprocess.run([sys.executable, '-B', '-X', 'utf8', *command],
                   cwd=BASE/folder, check=True,
                   env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'))

def rows(file):
    with (BASE/file).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))

def check_archives():
    src=(BASE/'manuscript/Positive_Negative_Pleccative_Integrated.tex').read_text(encoding='utf-8')
    assignments=rows('roots/dominance/weights.csv')
    assert len(assignments)==16
    for r in assignments:
        line=(r'\ttfamily '+r['case']+' & '+r['order'].replace(' ','')+' & '+
              r['labels']+' & $'+r['exponents_b_in_power_order'].replace(' ', ',')+r'$\\')
        assert line in src
    assert len(rows('roots/dominance/root_brackets.csv'))==1392
    assert len(rows('roots/dominance/critical_values.csv'))==345
    assert len(rows('roots/fiveterm/isolations.csv'))==337
    assert len(rows('roots/fiveterm/five_terms.csv'))==4200
    counts=rows('weighted/counts.csv')
    q=[Q(int(r['all_intervals_valid']),int(r['words'])) for r in counts if r['all_intervals_valid']]
    assert len(q)==49
    assert all(int(r['words'])==48**int(r['n']) for r in counts)
    lo,hi=(1-q[-1])/sum(q[1:]),1/sum(q[1:])
    assert Q('0.15087752')<lo<hi<Q('0.15087786')
    assert Q('6.62787') < 1/hi < 1/lo < Q('6.62790')
    for r in counts:
        if int(r['n']) in (4,8,16,24,32,48):
            n,denom=r['n'],int(r['words'])
            p,all_ok,h=[int(r[k])/denom for k in ['prefix_valid','all_intervals_valid','sum_optimal_blocks']]
            assert f'{n}&{p:.8f}&{all_ok:.8f}&{h:.6f}' in src
    assert len(rows('weighted/timings.csv'))==40
    assert len(rows('weighted/scan_timings.csv'))==20
    for file,is_batch in [('weighted/timings.csv',True),('weighted/scan_timings.csv',False)]:
        def key(row):
            return (row['word'],row['batch']) if is_batch else row['steps']
        for group,values in groupby(rows(file),key):
            data=list(values)
            if is_batch:
                build=[float(v['build_ms']) for v in data]
                lookup=[float(v['parallel_ms']) for v in data]
                direct=[float(v['parallel_replay_ms']) for v in data]
                ratios=[r/(b+i) for b,i,r in zip(build,lookup,direct)]
                if group[0]=='mixed':
                    assert round(median(build)/(median(direct)-median(lookup)),2)==5.35
                    assert [sum(b+m*i<m*r for b,i,r in zip(build,lookup,direct)) for m in (6,8)]==[6,8]
            else:
                ratios=[float(r['serial_ms'])/float(r['turn_p_ms']) for r in data]
            fragment=f'&{min(ratios):.4f}&{median(ratios):.4f}&{max(ratios):.4f}&{sum(r>1 for r in ratios)}/{len(ratios)}'
            assert fragment in src,(group,fragment)
    print('Exact bounds and integrated tables agree with the archived counts.',flush=True)

def main():
    if not __debug__:raise RuntimeError('Enable assertions to run the checks.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick',action='store_true',help='Use stored data and run a Python subset.')
    args=parser.parse_args()
    check_archives()
    if args.quick:
        check('roots/dominance','witnesses.py')
        check('roots/fiveterm','quick_check.py')
        check('roots/octics','verify_fold.py')
        check('weighted','plec_index.py')
        check('weighted','turn_check.py')
        check('weighted','summarize.py')
    else:
        check('roots/support','check.py')
        check('roots/dominance','verify.py')
        for name in ('quick_check.py','independent_count.py','quartic.py','five_terms.py','crosscheck.py'):
            check('roots/fiveterm',name)
        check('roots/octics','check.py')
        check('weighted','verify.py')
    print('All requested extension checks passed.',flush=True)

if __name__=='__main__':main()
