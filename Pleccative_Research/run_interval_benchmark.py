"""Run from anywhere with Python 3.10+ and an OpenMP-capable C++17 toolchain.
No Python dependencies. Use --check-only to omit the three benchmark launches.
"""
from datetime import datetime, timezone
from pathlib import Path
import argparse
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only",action="store_true")
    parser.add_argument("--cxx",default=os.environ.get('CXX') or shutil.which('g++') or shutil.which('clang++'))
    opt=parser.parse_args()
    if not opt.cxx:
        parser.error("Supply --cxx with the path to an OpenMP-enabled g++ or clang++ executable.")
    root=Path(__file__).resolve().parent
    src=root/"folds"
    stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
    out=root/"local_runs"/("interval_"+stamp)
    out.mkdir(exist_ok=False,parents=True)
    flags=['-O3','-fopenmp','-std=c++17']
    compiler=subprocess.check_output([opt.cxx,'--version'],text=True).splitlines()[0]
    cpu=platform.processor()
    if sys.platform.startswith('linux') and Path('/proc/cpuinfo').is_file():
        cpu=next((s.partition(':')[2].strip() for s in Path('/proc/cpuinfo').read_text().splitlines() if s.startswith('model name')),cpu)
    info=dict(utc=stamp,cpu=cpu,compiler=compiler,flags=flags,platform=platform.platform(),
              available=len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else os.cpu_count())
    (out/'host.json').write_text(json.dumps(info,indent=2),encoding='utf8')
    with tempfile.TemporaryDirectory() as tmp:
        for stem,ref in [('prefix','prefix.txt'),('range_fold','check.txt')]:
            exe=Path(tmp)/(stem+('.exe' if os.name=='nt' else ''))
            subprocess.run([opt.cxx,*flags,str(src/(stem+'.cpp')),'-o',str(exe)],check=True)
            msg=subprocess.check_output([str(exe)],text=True)
            (out/ref).write_text(msg,encoding='utf8')
            print(msg.strip(),flush=True)
            if msg.strip()!=(src/ref).read_text().strip():
                raise SystemExit("Reference counts or available OpenMP team size differ. Check host.json and the output files in "+str(out))
        if not opt.check_only:
            paths=[]
            for i in range(1,4):
                print('Timing launch',i,'of 3',flush=True)
                path=out/f'batch{i}.csv'
                with path.open('wb') as dest:
                    subprocess.run([str(exe),'--bench'],stdout=dest,check=True)
                paths.append(str(path))
            with (out/'summary.csv').open('wb') as dest:
                subprocess.run([sys.executable,str(src/'results.py'),*paths],stdout=dest,check=True)
    print('Results saved in',out)
if __name__=='__main__':
    main()
