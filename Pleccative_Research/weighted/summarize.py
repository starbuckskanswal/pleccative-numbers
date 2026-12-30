"""Summarize benchmark output. Keep the original timings.csv for comparison."""
from collections import defaultdict
from pathlib import Path
from statistics import median
import sys,csv

def summary(path):
    rows=defaultdict(list)
    with path.open(newline='',encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):rows[(row['word'],row['batch'])].append(row)
    print("Times in milliseconds; all ratios compare the same number of query workers.")
    for (word,batch),G in rows.items():
        for key in ('n','queries','seed','letters','cells','payload_bytes','workers','checksum'):
            assert len(set(v[key]for v in G))==1
        def med(k):return median(float(v[k+'_ms'])for v in G)
        b,s,p,r,t=map(med,('build','index','parallel','replay','parallel_replay'))
        total=median(float(v['build_ms'])+float(v['parallel_ms'])for v in G)
        serial=median(float(v['build_ms'])+float(v['index_ms'])for v in G)
        first=G[0]
        print(f"{word:8} {batch:6} n={first['n']}, Q={first['queries']}, workers={first['workers']}, reps={len(G)}, cells={first['cells']}, "
              f"payload={int(first['payload_bytes'])/2**20:.2f} MiB")
        print(f"  build {b:.4f} | single replay {r:.4f}, index {s:.4f}, incl. build {serial:.4f} | "
              f"parallel replay {t:.4f}, index {p:.4f}, incl. build {total:.4f}")
        if total and serial and p:
            print(f"  replay / (build + index): single {r/serial:.3f}, parallel {t/total:.3f} | "
                  f"parallel replay / parallel lookup only {t/p:.3f} | single index / parallel index {s/p:.3f}")
def scan_summary(path):
    rows=defaultdict(list)
    with path.open(newline='',encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):rows[row['steps']].append(row)
    for n,G in rows.items():
        for key in ('workers','seed','runs'):
            assert len(set(v[key]for v in G))==1
        print(f"prefixes: n={n}, workers={G[0]['workers']}, reps={len(G)}")
        cols=('serial_ms','scan1_ms','scan_p_ms','turn1_ms','turn_p_ms')
        vals=[median(float(row[key]) for row in G) for key in cols]
        print('  '+' | '.join(f'{k} {v:.6f}' for k,v in zip(cols,vals)))
        if vals[-1]:print(f'  serial / checked parallel {vals[0]/vals[-1]:.3f}')
if __name__=='__main__':
    if len(sys.argv)>1:
        path=Path(sys.argv[1])
        head=path.read_text(encoding='utf-8-sig').splitlines()[0]
        (scan_summary if 'turn_p_ms' in head else summary)(path)
    else:
        summary(Path(__file__).with_name('timings.csv'))
        scan_summary(Path(__file__).with_name('scan_timings.csv'))
