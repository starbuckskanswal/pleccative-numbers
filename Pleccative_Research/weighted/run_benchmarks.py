"""Build the two C++17 programs, check all outputs, and save a new data folder."""
import argparse
import datetime as dt
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
from summarize import summary, scan_summary

ROOT=Path(__file__).resolve().parent

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--threads',type=int,default=4)
    ap.add_argument('--queries',type=int,default=16384)
    ap.add_argument('--repetitions',type=int,default=8)
    ap.add_argument('--scan-repetitions',type=int,default=10)
    ap.add_argument('--cxx',default=os.environ.get('CXX','g++'))
    ap.add_argument('--out',type=Path)
    args=ap.parse_args()
    if not(1<=args.threads<=256 and 1<=args.queries<=100000000 and
           1<=args.repetitions<=1000 and 1<=args.scan_repetitions<=1000):
        ap.error('Invalid worker, repetition or query count.')
    compiler=shutil.which(args.cxx)
    if not compiler:ap.error('No g++ compiler found. Put g++ on PATH or specify --cxx.')
    out=args.out or Path('measurements_'+dt.datetime.now().strftime('%Y%m%d_%H%M%S'))
    out.mkdir(parents=True,exist_ok=False)
    cver=subprocess.check_output([compiler,'--version'],text=True).splitlines()[0]
    flags=['-O3','-std=c++17','-fopenmp']
    info=[platform.system()+' '+platform.release(),platform.machine(),platform.processor(),
          cver,' '.join(flags),f'requested workers = {args.threads}',f'queries = {args.queries}',
          'Python '+sys.version.split()[0]]
    (out/'environment.txt').write_text('\n'.join(info)+'\n',encoding='utf-8')
    print('Saving fresh measurements in',out.resolve(),flush=True)
    with tempfile.TemporaryDirectory() as temp:
        for name,cmd,filename,report in [
            ('benchmark',[args.threads,args.repetitions,args.queries],'timings.csv',summary),
            ('scan_benchmark',[args.threads,args.scan_repetitions],'scan_timings.csv',scan_summary)]:
            exe=Path(temp)/(name+('.exe' if os.name=='nt' else ''))
            subprocess.run([compiler,*flags,str(ROOT/(name+'.cpp')),'-o',str(exe)],check=True)
            with (out/filename).open('wb') as log:
                subprocess.run([str(exe),*map(str,cmd)],stdout=log,check=True)
            report(out/filename)
if __name__=='__main__':main()
