"""Rebuild the tree checker in a temporary directory and verify all certificates."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os,sys,subprocess,platform

folder=Path(__file__).resolve().parent
def call(args):
    subprocess.run(args,check=True,cwd=folder,env=dict(os.environ,OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS','4')))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use the ordinary interpreter with assertions enabled')
    print('Python',platform.python_version(),flush=True)
    for name in ['verify_fold.py','sparse.py','folds.py']:
        print(name,flush=True)
        call([sys.executable,'-B',name])
    with TemporaryDirectory()as tmp:
        out=Path(tmp)/('trees.exe' if os.name=='nt' else 'trees')
        print('trees.cpp',flush=True)
        call([os.environ.get('CXX','g++'),'-O3','-std=c++17','trees.cpp','-o',str(out)]+([]if '--serial' in sys.argv else ['-fopenmp']))
        call([str(out)])
    print('Completed all finite checks for the proposed bound and example.')
