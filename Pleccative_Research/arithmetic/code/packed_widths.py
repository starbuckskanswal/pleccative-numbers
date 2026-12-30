"""Strict checked 8/16/32/64-bit layouts, independent of the legacy 32-bit hot loop."""
from dataclasses import dataclass
from pleccative_core import Pl, ZERO, _int_mag


@dataclass(frozen=True)
class PackedLayout:
    bits: int = 32

    def __post_init__(self):
        if type(self.bits) is not int or self.bits not in (8, 16, 32, 64):
            raise ValueError("width must be 8, 16, 32 or 64")

    @property
    def shift(self):
        return self.bits - 2

    @property
    def mask(self):
        return (1 << self.shift) - 1

    @property
    def empty(self):
        return (1 << self.bits) - 1

    @property
    def tomb(self):
        return self.empty - 1

    def valid(self, word):
        return (type(word) is int and 0 <= word <= self.empty
                and word >> self.shift < 3 and (word == 0 or word & self.mask != 0))

    def validate(self, word):
        if not self.valid(word):
            raise ValueError(f"not a canonical {self.bits}-bit word: {word!r}")
        return word

    def pack(self, x: Pl):
        m = _int_mag(x.mag)
        if m > self.mask:
            raise OverflowError(f"{m} exceeds {self.shift}-bit magnitude")
        return (x.ray << self.shift) | m

    def unpack(self, word):
        self.validate(word)
        return Pl(word >> self.shift, word & self.mask)

    def combine(self, a, b):
        self.validate(a)
        self.validate(b)
        if not a or not b:
            return a or b
        ma, mb = a & self.mask, b & self.mask
        ra, rb = a >> self.shift, b >> self.shift
        if ra == rb:
            if ma + mb > self.mask:
                raise OverflowError("packed combination overflow")
            return (ra << self.shift) | (ma + mb)
        if ma == mb:
            return 0
        return ((ra << self.shift) | (ma - mb)) if ma > mb else ((rb << self.shift) | (mb - ma))
