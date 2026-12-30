"""Run the cross-checks, build native testers in a temporary folder, and summarize."""
import argparse
import csv
from fractions import Fraction
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from count_words import density_bounds

HERE=Path(__file__).resolve().parent

def call(*args):
    subprocess.run(args,cwd=HERE,check=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--python-only',action='store_true',help='Skip C++17 and OpenMP tests.')
    ap.add_argument('--cxx',default=os.environ.get('CXX','g++'),help='Path to a g++ executable.')
    args=ap.parse_args()
    for test in ['check.py','turn_check.py']:
        call(sys.executable,'-B',test)
    for test,archived in [('frequency.py','frequency.csv'),('count_words.py','counts.csv')]:
        print('Checking',archived,flush=True)
        result=subprocess.check_output([sys.executable,'-B',test],cwd=HERE,text=True)
        if result.splitlines()!=(HERE/archived).read_text().splitlines():
            raise ValueError('Archive differs from regenerated results for '+test)
    valid=[int(r['all_intervals_valid']) for r in csv.DictReader(io.StringIO(result))
           if r['all_intervals_valid']]
    a,b=density_bounds(16,valid)
    if not(len(valid)==49 and Fraction('0.15087752')<a<=b<Fraction('0.15087786')):
        raise ValueError('Density bounds failed')
    print('Exact rational comparison of both density bounds passed.',flush=True)
    if not args.python_only:
        cxx=shutil.which(args.cxx)
        if not cxx:ap.error('Install g++ with OpenMP or use --python-only')
        with tempfile.TemporaryDirectory() as folder:
            for name in ['benchmark','scan_check','turn_native','scan_benchmark']:
                target=Path(folder)/(name+('.exe' if os.name=='nt' else ''))
                call(cxx,'-O3','-std=c++17','-fopenmp',name+'.cpp','-o',str(target))
                if name=='benchmark':call(str(target),'--check')
                elif name=='scan_benchmark':
                    # Exercise a complete pass on both fixed workloads without altering the data.
                    subprocess.run([str(target),'4','1'],cwd=HERE,check=True,stdout=subprocess.DEVNULL)
                else:call(str(target))
    print('All requested checks passed. Medians below use the archived measurements.',flush=True)
    call(sys.executable,'-B','summarize.py')

if __name__=='__main__':main()
