"""Regenerate the mathematical audit in a fresh process for each calculation."""
from pathlib import Path
import subprocess,sys

if __name__=="__main__":
    if not __debug__:raise RuntimeError("Run with assertions enabled.")
    folder=Path(__file__).resolve().parent
    # compare.py first runs the fresh sign census and only then imports
    # the archived interval/rank solver for comparison.
    for name in ("tables","flat","words","small","counts","probability","screen","endpoints","compare","folds"):
        print("\n==",name,"==",flush=True)
        subprocess.run([sys.executable,"-B","-u","-X","utf8",str(folder/(name+".py"))],cwd=folder.parent,check=True)
    print("All mathematical audit programs passed.",flush=True)
