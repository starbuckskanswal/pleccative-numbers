"""Run the supplied benchmark on the current computer. All results stay local.
Default: two strong-scaling runs. --native also builds and times C11 kernels.
"""
import argparse,sys,platform,json,subprocess,os
from datetime import datetime,timezone
from pathlib import Path
base=Path(__file__).resolve().parent
code=base/'arithmetic'/'code'
def cpu():
    if sys.platform=='win32':
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,r'HARDWARE\DESCRIPTION\System\CentralProcessor\0') as k:
            return winreg.QueryValueEx(k,'ProcessorNameString')[0].strip()
    if sys.platform.startswith('linux'):
        for s in Path('/proc/cpuinfo').read_text().splitlines():
            if s.startswith('model name'):return s.split(':',1)[1].strip()
    return platform.processor() or platform.machine()
def run(*cmd):
    subprocess.run([sys.executable,'-X','utf8',*map(str,cmd)],check=True,cwd=code)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--native',action='store_true')
    p.add_argument('--quick',action='store_true', help='one small smoke test, no C build')
    args=p.parse_args()
    if args.quick and args.native:p.error('use --native without --quick')
    if not __debug__:p.error('enable assertions')
    import numpy as np
    time=datetime.now(timezone.utc)
    out=base/'local_runs'/time.strftime('%Y%m%dT%H%M%S_%fZ')
    out.mkdir(parents=True)
    host=dict(cpu=cpu(),platform=platform.platform(),os_cpus=os.cpu_count(),python=sys.version,numpy=np.__version__,started=time.isoformat())
    print('Measuring',host['cpu'],'->',out,flush=True)
    (out/'host.json').write_text(json.dumps(host,indent=2),encoding='utf8')
    if args.native:
        run('build_native.py')
        for i in range(1,4):
            run('bench_native.py','--n',1000000,'--reps',9,'--workers',1,2,4,8,'--block',16384,'--out',out/f'native{i}.json')
    paths=[]
    for i in range(1,2 if args.quick else 3):
        folder=out/f'run{i}'
        config=['--quick','--n',10000,'--reps',3,'--procs-list','1,2'] if args.quick else ['--n',1000000,'--reps',5,'--procs-list','1,2,4,8']
        run('multicore_bench.py',*config,'--skip','size,block,startup','--out',folder)
        path,=folder.glob('*.json')
        record=json.loads(path.read_text(encoding='utf8'))
        if record['errors'] or not record['invariance'] or not all(r['identical_to_reference'] for r in record['invariance']):
            raise RuntimeError('Inspect failed run at '+str(path))
        paths.append(path)
    run('analyze_multicore.py',*paths)
    print("Logs retained at",out)
if __name__=='__main__':main()
