"""Measure whole-process execution and check the complete JSON result every time."""
import csv,os,platform,statistics,subprocess,sys,tempfile,time
from pathlib import Path
here=Path(__file__).resolve().parent
if __name__=='__main__':
    expected=(here/'octic.json').read_bytes().replace(b'\r\n',b'\n')
    samples={k:[] for k in (1,2,4,8)}
    print(platform.platform(),platform.python_version(),os.cpu_count(),flush=True)
    with tempfile.TemporaryDirectory() as tmp, open('benchmark.csv','w',newline='') as f:
        out=Path(tmp)/'replica.json'
        wr=csv.writer(f)
        wr.writerow(['trial','workers','elapsed_s','json_match'])
        for trial,order in enumerate([[1,2,4,8],[8,4,2,1],[4,1,8,2]],1):
            for k in order:
                out.unlink(missing_ok=True)
                t=time.perf_counter()
                subprocess.run([sys.executable,str(here/'census.py'),'--jobs',str(k),'--out',str(out)],stdout=subprocess.DEVNULL,check=True)
                seconds=time.perf_counter()-t
                if out.read_bytes().replace(b'\r\n',b'\n')!=expected:raise ValueError('Different census')
                samples[k].append(seconds)
                print(trial,k,seconds,flush=True)
                wr.writerow([trial,k,seconds,True])
                f.flush()
    for k,values in samples.items():
        print('workers',k,'median s',statistics.median(values),'speedup',statistics.median(samples[1])/statistics.median(values))
