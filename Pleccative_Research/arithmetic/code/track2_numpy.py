"""
track2_numpy.py -- vectorised kernels for the packed words of pleccative_core, bit-for-bit equal to the pure
Python reference kernels in track2_parallel (equivalence is tested, including overflow behaviour).

  totals_np      ray totals                       (strategy D / E / centre)
  combine_np     element-wise (.) on uint32 arrays, same OverflowError rule as combine_packed
  tree_reduce_np the canonical padded tree, one vectorised pass per level   (strategy C)
"""
from __future__ import annotations

import numpy as np

from pleccative_core import MAG_MASK, TAG_MASK, TAG_SHIFT

_MASK = np.uint32(MAG_MASK)
_TAGM = np.uint32(TAG_MASK)


def as_array(data) -> np.ndarray:
    return np.frombuffer(data, dtype=np.uint32) if not isinstance(data, np.ndarray) else data.astype(np.uint32, copy=False)


def totals_np(data, lo: int = 0, hi: int | None = None) -> tuple:
    a = as_array(data)[lo:hi]
    tags = a >> np.uint32(TAG_SHIFT)
    if tags.size and tags.max() > 2:
        raise ValueError("reserved tag 11 in input")
    mags = (a & _MASK).astype(np.uint64)
    return tuple(int(mags[tags == k].sum()) for k in range(3))


def combine_np(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Element-wise packed (.) of two equal-length uint32 arrays."""
    ma, mb = (a & _MASK).astype(np.int64), (b & _MASK).astype(np.int64)
    same = (a ^ b) < np.uint32(1 << TAG_SHIFT)
    ssum = ma + mb
    if np.any(same & (ma != 0) & (mb != 0) & (ssum > MAG_MASK)):
        raise OverflowError("same-ray overflow in combine_np")
    diff = np.abs(ma - mb).astype(np.uint32)
    tag_big = np.where(ma > mb, a & _TAGM, b & _TAGM)
    mixed = np.where(ma == mb, np.uint32(0), tag_big | diff)
    out = np.where(same, (a & _TAGM) | ssum.astype(np.uint32), mixed)
    out = np.where(mb == 0, a, out)
    out = np.where(ma == 0, b, out)
    return out.astype(np.uint32)


def tree_reduce_np(data) -> int:
    """Canonical padded tree, one vectorised pass per level.  An odd trailing element is carried up unchanged
    (combining with the padding 0 is the identity); each level writes into ONE half-size output array."""
    level = as_array(data)
    if level.size == 0:
        return 0
    while level.size > 1:
        n = level.size
        half = n // 2
        out = np.empty(half + (n & 1), dtype=np.uint32)
        out[:half] = combine_np(level[0:2 * half:2], level[1:2 * half:2])
        if n & 1:
            out[half] = level[n - 1]
        level = out
    return int(level[0])


def block_reduce_np(data, lo: int, hi: int, block: int) -> list[int]:
    """Canonical tree of every aligned block in data[lo:hi], ALL BLOCKS AT ONCE: zero-pad the tail to a whole
    number of blocks (equivalent to a partial block's own padded tree), view as (blocks, block) and combine
    column pairs level by level.  `block` must be a power of two."""
    if block < 1 or block & (block - 1):
        raise ValueError("block must be a power of two")
    a = as_array(data)[lo:hi]
    n = a.size
    if n == 0:
        return []
    nb = -(-n // block)
    if nb * block != n:
        padded = np.zeros(nb * block, dtype=np.uint32)
        padded[:n] = a
        a = padded
    m = a.reshape(nb, block)
    while m.shape[1] > 1:
        m = combine_np(m[:, 0::2], m[:, 1::2])
    return [int(x) for x in m[:, 0]]
