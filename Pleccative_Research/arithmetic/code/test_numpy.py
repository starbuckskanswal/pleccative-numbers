import random
from array import array

import numpy as np
import pytest

import track2_numpy as tn
import track2_parallel as t2
from pleccative_core import *

RNG = random.Random(4)


@pytest.mark.parametrize("kind", ["uniform", "runs"])
@pytest.mark.parametrize("n", [0, 1, 2, 3, 7, 64, 1000, 4097])
def test_numpy_equals_python_kernels(kind, n):
    d = t2.make_data(n, 255, n + 3, kind)
    assert tn.totals_np(d) == t2.totals_kernel(d, 0, len(d))
    assert tn.tree_reduce_np(d) == t2.tree_reduce(d)
    if n > 5:
        assert tn.totals_np(d, 2, n - 1) == t2.totals_kernel(d, 2, n - 1)


def test_combine_np_matches_scalar_elementwise():
    a = array("I", [pack(RNG.randrange(3), RNG.randint(0, 9)) for _ in range(20000)])
    b = array("I", [pack(RNG.randrange(3), RNG.randint(0, 9)) for _ in range(20000)])
    out = tn.combine_np(tn.as_array(a), tn.as_array(b))
    assert [int(x) for x in out] == [combine_packed(x, y) for x, y in zip(a, b)]


def test_numpy_overflow_and_reserved_tag():
    big = array("I", [pack(0, MAG_MASK // 2 + 1)] * 2)
    with pytest.raises(OverflowError):
        tn.combine_np(tn.as_array(big)[:1], tn.as_array(big)[1:])
    with pytest.raises(ValueError):
        tn.totals_np(array("I", [0xC0000001]))
