"""Build the optional C11 backend using GCC or Clang (including MinGW on Windows)."""
from pathlib import Path
import argparse
import os
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent / "native"
NAME = "pleccative_native.dll" if sys.platform == "win32" else ("libpleccative_native.dylib" if sys.platform == "darwin" else "libpleccative_native.so")


def build(cc=None):
    cc = cc or os.environ.get("CC") or shutil.which("gcc") or shutil.which("clang")
    if not cc:
        raise RuntimeError("Install GCC or Clang and put it on PATH")
    target = ROOT / NAME
    opts = ["-dynamiclib", "-fPIC"] if sys.platform == "darwin" else ["-shared"] + ([] if sys.platform == "win32" else ["-fPIC"])
    subprocess.run([cc, "-std=c11", "-O3", "-Wall", "-Wextra", "-Werror", *opts,
                    str(ROOT / "pleccative_native.c"), "-o", str(target)], check=True)
    return target


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cc", help="compiler executable")
    print(build(p.parse_args().cc))
