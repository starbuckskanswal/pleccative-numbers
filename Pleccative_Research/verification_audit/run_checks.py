"""Run the additional audit checks from any directory. Add --pdf for PDF inspection.
Use --compare-original path/to/saved.pdf to also verify the three-page difference.
No remeasurement or writes to the project.
"""
from pathlib import Path
import argparse,sys,subprocess,hashlib
def main():
    if not __debug__:raise SystemExit("Run with assertions enabled")
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('--pdf',action='store_true')
    args.add_argument('--compare-original',type=Path)
    opts=args.parse_args()
    here=Path(__file__).resolve().parent
    base=here.parent
    def run(name,*more):
        print('\nRunning',name,flush=True)
        subprocess.run([sys.executable,'-B','-X','utf8',str(here/name),*map(str,more)],check=True)
    samples=(here/'files.sha256').read_text(encoding='utf-8').splitlines()
    affected=[]
    for line in samples:
        digest,path=line.split('  ',1)
        obj=base/path
        if not obj.is_file() or hashlib.sha256(obj.read_bytes()).hexdigest()!=digest:
            affected.append(path)
    print('Files in the manifest',len(samples),'changed or absent',affected,flush=True)
    for check in ('check_reductions.py','check_roots.py','check_edges.py','check_tables.py','check_figures.py'):
        run(check,base)
    run('check_census.py',base,here/'logs'/'rerun.txt')
    if opts.pdf or opts.compare_original:run('inspect_paper.py',base)
    if opts.compare_original:run('compare_release.py',opts.compare_original,next((base/'manuscript').glob('*Integrated.pdf')))
    if affected:raise SystemExit("Files differ from the distributed version. Compare against a new extraction.")
    print('\nAll requested additional audit checks passed.')
if __name__=='__main__':main()
