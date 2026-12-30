"""Validate recorded inputs and outputs and regenerate the performance tables."""
import csv,json,statistics as stat
from pathlib import Path
base=Path(__file__).resolve().parent/'evidence'
def load(path):return json.loads(path.read_text(encoding='utf8'))
def main():
    if not __debug__:raise RuntimeError("enable assertions")
    groups={}
    for i in (1,2,3):
        d=load(base/f'native{i}.json')
        assert d['config']==dict(n=1000000,reps=9,workers=[1,2,4,8],block=16384,seed=2026)
        if i==1:meta=d['meta']
        assert d['meta']['cpu_model']==meta['cpu_model']
        refs={r['strategy']:r['result'] for r in d['sequential'] if r['backend']=='python'}
        if i==1: original=refs.copy()
        assert refs==original
        ts=refs['totals']
        z,y,x=sorted(ts)
        refs['balance']=0 if x==y else ((ts.index(x)<<30)|(x-y))
        for r in d['sequential']+d['parallel']:
            v=r['samples_ms']
            assert len(v)==9 and min(v)>0 and stat.median(v)==r['median_ms']
            assert r['result']==refs[r['strategy']]
            k=(r['strategy'],r['backend'],r.get('workers',0))
            groups.setdefault(k,[]).append((stat.median(v),r.get('baseline_ms')))
    print(meta['cpu_model'],meta['usable_cpus'],'usable CPUs')
    print('packed results',refs)
    print('Trials:',sum(len(group)*9 for group in groups.values()))
    with (base/'native_summary.csv').open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['task','backend','threads_zero_is_serial','run1_ms','run2_ms','run3_ms','median_ms','min_ms','max_ms','median_ratio','min_ratio','max_ratio'])
        for k,g in groups.items():
            assert len(g)==3
            v=[x for x,_ in g]
            q=[b/x for x,b in g if b is not None]
            if k[2]:assert len(q)==3
            values=v+[stat.median(v),min(v),max(v)]+([stat.median(q),min(q),max(q)] if q else [])
            out.writerow([*k,*values])
            print(*k,' '.join(f'{x:.3f}' for x in values[3:]))
    with (base/'scaling_summary.csv').open('w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['run','backend','executor','task','P','block','serial_ms','parallel_ms','ratio'])
        for j,path in enumerate(sorted((base/'scaling').glob('*.json')),1):
            x=load(path)
            assert not x['errors'] and all(t['identical_to_reference'] for t in x['invariance'])
            print('Scaling run',j,'passed invariance checks:',len(x['invariance']))
            for r in x['strong_scaling']['rows']:
                assert r['reps']==5 and r['n']==1000000
                if r['strategy']=='chunked_left':continue
                assert x['strong_scaling']['sequential'][r['strategy']+'/'+r['backend']]['reps']==3
                v=r['seq_same_backend_ms']/r['median_ms']
                out.writerow([j,r['backend'],r['executor'],r['strategy'],r['P'],r['block'],r['seq_same_backend_ms'],r['median_ms'],v])
                if r['strategy']=='canon_tree' and r['P']==8:print(r['backend'],r['executor'],r['block'],round(v,3))
if __name__=='__main__':main()
