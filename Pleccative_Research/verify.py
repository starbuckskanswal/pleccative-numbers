"""Execute the self-contained checks on a clean copy of the supplement.
No dependencies are installed. Use --full to re-run expensive experiments.
"""
from pathlib import Path
import sys,subprocess,argparse
root=Path(__file__).resolve().parent
def call(folder,*args):
    print('\nChecking',folder,*args,flush=True)
    subprocess.run([sys.executable,'-X','utf8',*args],cwd=root/folder,check=True)
def main():
    opt=argparse.ArgumentParser(description=__doc__)
    opt.add_argument('--full',action='store_true')
    args=opt.parse_args()
    if not __debug__:opt.error('enable assertions')
    call('.','independent.py')
    call('folds','intervals.py')
    call('folds','results.py')
    call('.','benchmark_summary.py')
    call('arithmetic','review/check_catalan_certificate.py')
    call('arithmetic','code/round7.py','limit')
    call('crossings','audit.py')
    call('roots/extremal','check.py')
    if args.full:
        call('roots/extremal','check.py','--cpp')
        call('roots/census','-m','unittest','-v')
        call('roots/census','census.py','--jobs','4','--out','replica.json')
        assert (root/'roots/census/replica.json').read_text()==(root/'roots/census/octic.json').read_text()
        call('roots/census','audit.py','replica.json')
        call('roots/census','build_view.py')
        call('folds','native_check.py')
        call('.','check_workload.py')
        call('arithmetic/code','build_native.py')
        call('.','replay_tests.py')
        call('arithmetic','code/round7_experiments.py','--cutoff','1024')
        call('arithmetic','code/track1_compiler.py')
        call('arithmetic','code/track3_hashtable.py','--n-mags','2000')
        call('arithmetic','review/check_kompleccative.py')
        call('arithmetic','review/check_linear_equation_and_fusion.py')
        call('polynomials','verify.py')
        call('crossings','rebuild.py')
        call('crossings','-m','unittest','discover','-s','tests','-v')
        call('crossings','audit.py')
    print('Completed all requested checks.')
if __name__=='__main__':main()
