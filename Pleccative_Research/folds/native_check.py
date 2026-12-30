"""Build the interval test in an isolated directory with a C++17 compiler."""
import os, shutil, subprocess, tempfile, sys
from pathlib import Path
src = Path(__file__).resolve().parent
cxx = os.environ.get('CXX') or shutil.which('g++') or shutil.which('clang++')
if not cxx:
    raise SystemExit("Install a C++17 compiler or set CXX.")
with tempfile.TemporaryDirectory() as scratch:
    exe = Path(scratch) / ('folds.exe' if os.name=='nt' else 'folds')
    subprocess.run([cxx,'-std=c++17','-O3',str(src/'range_fold.cpp'),'-o',str(exe)],check=True)
    report = subprocess.check_output([str(exe)],text=True)
    print(report.strip())
    if report.strip()!=(src/'check.txt').read_text().strip():
        raise SystemExit('The native interval test did not match its reference count.')
    flags = ['-fopenmp'] if os.environ.get('FOLD_OPENMP')=='1' else []
    subprocess.run([cxx,'-std=c++17','-O3',*flags,str(src/'prefix.cpp'),'-o',str(exe)],check=True)
    result = subprocess.check_output([str(exe)],text=True)
    print(result.strip())
    if not result.startswith('words=95 prefix_configurations=3003135 ') or 'all matched' not in result:
        raise SystemExit('Prefix check failed')
