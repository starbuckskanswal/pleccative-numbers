"""Verify the three C++ output files and summarize their timing medians.
Optional arguments are three new CSV files in acquisition order.
"""
import csv
import sys
from statistics import median
from pathlib import Path
from math import isclose
here = Path(__file__).resolve().parent
files = sys.argv[1:] or [here/f"times{i}.csv" for i in ('',2,3)]
if len(files)!=3 or not __debug__:
    raise ValueError("Supply three files and keep assertions enabled")
def parse(path):
    with open(path, newline='') as f:
        rows = list(csv.DictReader(f))
    out = {}
    sums = {}
    assert len(rows)==72
    for r in rows:
        key=(r['family'],int(r['unit_length']),int(r['threads']),r['method'])
        assert key not in out and int(r['queries'])==8192
        assert int(r['index_bytes'])==dict(replay=0,paths=1900588,doubling=5308564)[key[-1]]
        assert sums.setdefault(key[:2],r['checksum'])==r['checksum']
        assert isclose(median(float(r[f't{i}']) for i in range(1,6)),float(r['batch_ms']),abs_tol=0.000001)
        out[key]=r
    return out
runs = [parse(f) for f in files]
writer=csv.writer(sys.stdout,lineterminator='\n')
writer.writerow(['family','length','threads','method','bytes','build_ms','batch_ms','min_ms','max_ms','build_plus_batch_ms','checksum'])
for k in runs[0]:
    rows = [d[k] for d in runs]
    assert len({row['checksum'] for row in rows})==1
    t=[float(row['batch_ms']) for row in rows]
    b=[float(row['build_ms']) for row in rows]
    writer.writerow([*k,rows[0]['index_bytes'],median(b),median(t),min(t),max(t),round(median(x+y for x,y in zip(b,t)),6),rows[0]['checksum']])
