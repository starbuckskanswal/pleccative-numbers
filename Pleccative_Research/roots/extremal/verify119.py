"""Run the final bound independently of the intermediate cutoffs, or from check.py."""
from pathlib import Path
from collections import Counter
import csv,io,json,sys,os,subprocess,tempfile
import screen119,finish119,crossing
here=Path(__file__).resolve().parent

def main():
    data=screen119.compute()
    assert json.loads(json.dumps(data))==json.loads((here/'screen119.json').read_text())
    summary=data['summary']
    counts=tuple(sum(r[k] for r in summary.values()) for k in 'trees selected orders first other joint extra'.split())
    assert counts==(1452,990,19896828,19381671,5025,509928,204)
    print("Verified all 19,896,828 orders above 119. Local tests leave 509,928 in five folds and 204 extra cases.")
    extra=data['extra']
    assert Counter(n for n,*_ in extra)=={21:48,28:36,31:120}
    assert {k:max(v for n,t,o,v in extra if n==k) for k in (21,28,31)}=={21:116,28:118,31:107}
    print('Verified the additional 48, 36 and 120 cases with respective bounds 116, 118 and 107.')
    result=(here/'screen119.txt').read_text()
    fresh='--cpp' in sys.argv
    if fresh:
        with tempfile.TemporaryDirectory() as d:
            exe=Path(d)/('screen119.exe' if os.name=='nt' else 'screen119')
            subprocess.run([os.environ.get('CXX','g++'),'-std=c++17','-O3',str(here/'screen119.cpp'),'-o',str(exe)],check=True)
            assert subprocess.check_output([str(exe)],text=True)==result
    lines=result.splitlines()
    keys=lines[0].split()[1:]
    seen={}
    hist={}
    for line in lines[1:]:
        k,*vals=line.split()
        if k.isdecimal():
            seen[int(k)]=dict(zip(keys,map(int,vals),strict=True))
        else:
            hist[k]=dict(tuple(map(int,p.split('='))) for p in vals)
    assert seen==summary
    assert hist=={code:crossing.comb_scores(code)['histogram'] for code in crossing.CODES.values()}
    assert {k:max(v) for k,v in hist.items()}=={'ABCABCABC':122,'ABCABCBAC':114,'ABCACBACB':115,'ABCABCACB':113,'ABCACBCAB':111}
    print(('Fresh C++ run' if fresh else 'Saved C++ output')+
          ' agrees on the screen and all five complete score distributions at 119.')
    text=finish119.csv_text()
    assert text==(here/'finish119.csv').read_text()
    rows=list(csv.DictReader(io.StringIO(text)))
    assert len(rows)==1223 and max(int(q['upper']) for q in rows)==119
    print('Verified 1,223 cyclic orders. Six final cases use Descartes and two use scaled derivatives.')
    print('Final upper bound 119.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    main()
