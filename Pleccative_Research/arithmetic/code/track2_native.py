"""Optional checked C11 kernels via ctypes (CDLL releases the GIL).

Array/memoryview uint32 inputs share storage where writable and contiguous;
other inputs are copied. Do not mutate input arrays during a reduction.
Build first: python build_native.py. No automatic compiler execution on import.
"""
from __future__ import annotations
from array import array
import ctypes as C
from functools import lru_cache
from build_native import ROOT, NAME
from packed_widths import PackedLayout

U32 = C.c_uint32
U64 = C.c_uint64
SZ = C.c_size_t
P32 = C.POINTER(U32)
P64 = C.POINTER(U64)


@lru_cache(maxsize=1)
def library():
    path = ROOT / NAME
    if not path.is_file():
        raise RuntimeError("native backend not built; run python build_native.py")
    lib = C.CDLL(str(path))
    for name, args in (
        ("plec_combine", [C.c_uint, U64, U64, P64]),
        ("plec_left", [P32, SZ, P32]),
        ("plec_totals", [P32, SZ, P64]),
        ("plec_blocks", [P32, SZ, SZ, P32]),
    ):
        f = getattr(lib, name)
        f.argtypes, f.restype = args, C.c_int
    return lib


def available():
    try:
        library()
        return True
    except (OSError, RuntimeError):
        return False


def _status(status):
    if status == 1:
        raise ValueError("native kernel rejected a noncanonical word or invalid argument")
    if status == 2:
        raise OverflowError("native arithmetic overflow")
    if status == 3:
        raise MemoryError("native scratch allocation failed")
    if status:
        raise RuntimeError(f"native failure {status}")


def combine_native(bits, a, b):
    layout = PackedLayout(bits)
    layout.validate(a)
    layout.validate(b)
    out = U64()
    _status(library().plec_combine(bits, a, b, C.byref(out)))
    return out.value


def _buffer(data, lo=0, hi=None):
    try:
        v = memoryview(data)
    except TypeError:
        v = memoryview(array("I", data))
    if v.ndim != 1 or v.format not in ("I", "@I", "=I") or v.itemsize != 4:
        raise TypeError("native kernel expects a one-dimensional native uint32 buffer")
    hi = len(v) if hi is None else hi
    if not 0 <= lo <= hi <= len(v):
        raise ValueError("invalid slice")
    v = v[lo:hi]
    if not v.c_contiguous:
        v = memoryview(array("I", v))
    typ = U32 * len(v)
    return typ.from_buffer_copy(v) if v.readonly else typ.from_buffer(v)


def left_reduce_native(data, lo=0, hi=None):
    a = _buffer(data, lo, hi)
    out = U32()
    _status(library().plec_left(a, len(a), C.byref(out)))
    return out.value


def totals_native(data, lo=0, hi=None):
    a = _buffer(data, lo, hi)
    out = (U64 * 3)()
    _status(library().plec_totals(a, len(a), out))
    return tuple(out)


def block_reduce_native(data, lo, hi, block):
    if type(block) is not int or block <= 0 or block & (block-1):
        raise ValueError("block must be a positive power of two")
    a = _buffer(data, lo, hi)
    if not len(a):
        return []
    block = min(block, 1 << (len(a)-1).bit_length())
    out = (U32 * ((len(a)+block-1)//block))()
    _status(library().plec_blocks(a, len(a), block, out))
    return list(out)


def tree_reduce_native(data):
    n = len(data)
    return block_reduce_native(data, 0, n, 1 << max(0, n-1).bit_length())[0] if n else 0
