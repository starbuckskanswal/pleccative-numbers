"""Run from a fresh extraction with assertions enabled. See README.md."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os,sys,subprocess,platform,collections,csv
root=Path(__file__).resolve().parent

def main():
    if not __debug__:raise RuntimeError("Assertions must be enabled.")
    import numpy as np
    import outside,scalar,audit
    print("Python",platform.python_version(),"NumPy",np.__version__,flush=True)
    env=dict(os.environ)
    env.setdefault("OMP_NUM_THREADS","4")
    subprocess.run([sys.executable,'-B','verify_fold.py'],cwd=root,check=True)
    with TemporaryDirectory() as tmp:
        out=Path(tmp)/('screen.exe' if os.name=='nt' else 'screen')
        args=[env.get("CXX","g++"),"-O3","-std=c++17","trees.cpp","-o",str(out)]
        if '--serial' not in sys.argv:args.append("-fopenmp")
        subprocess.run(args,cwd=root,check=True)
        log=subprocess.check_output([str(out)],cwd=root,env=env,text=True)
    print('\n'.join(s for s in log.splitlines() if not s.startswith('CASE ')),flush=True)
    cases=outside.verify(log)
    assert len(cases)==120
    data=[['ordered_tree','powers','method']]+[[n,''.join(map(str,p)),outside.checkcase(n,p)] for n,p in sorted(cases)]
    dest=root/'outside.csv'
    reg='--regenerate' in sys.argv
    if reg:
        with dest.open('w',newline='')as f:csv.writer(f,lineterminator='\n').writerows(data)
    with dest.open(newline='')as f:assert list(csv.reader(f))==data
    audit.signs()
    audit.raw(log)
    import screen
    rows=screen.run()
    scalar.verify(rows,reg)
    audit.identities()
    print("All finite checks for the proposed upper bound 115 passed.")
if __name__=="__main__":main()
