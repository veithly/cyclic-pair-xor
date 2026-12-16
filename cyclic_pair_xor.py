"""Binary colorings with consistent pair XOR on cyclic sites, in pure Python."""

from dataclasses import dataclass
from operator import index
from typing import Tuple


@dataclass(frozen=True)
class Kernel:
    """Solutions as a basis of bit masks, ordered by free coordinate."""

    sites: Tuple[int, ...]
    basis: Tuple[int, ...]

    @property
    def rank(self):
        """Dimension of the constraint space."""
        return len(self.sites) - len(self.basis)

    @property
    def count(self):
        """Number of distinct admissible colorings."""
        return 1 << len(self.basis)

    def contains(self, mask):
        """Test membership. Negative and out-of-domain bits are not colorings."""
        mask = index(mask)
        if mask < 0 or mask.bit_length() > len(self.sites):
            return False
        for vector in self.basis:
            if mask & (vector & -vector):
                mask ^= vector
        return mask == 0


def pair_xor_kernel(size, sites):
    """Compute every binary coloring whose pair XOR depends only on pair sum.

    The modulus must be a positive integer. Repeated sites are merged after
    normalization. Bit i of a mask refers to site i in the sorted output tuple.
    Pairs may use the same site twice. No third-party libraries are required.
    """
    size = index(size)
    if size <= 0:
        raise ValueError("expected a positive cycle size")
    labels = tuple(sorted({index(x) % size for x in sites}))
    width = len(labels)
    pivots = {}
    first = {}
    for i, x in enumerate(labels):
        for j in range(i + 1):
            residue = (x + labels[j]) % size
            pair = (1 << i) ^ (1 << j)
            row = pair ^ first.setdefault(residue, pair)
            while row:
                top = row.bit_length() - 1
                if top not in pivots:
                    pivots[top] = row
                    break
                row ^= pivots[top]

    # Every pivot equation expresses its top bit via smaller coordinates.
    # Turn on one free bit at a time and recover dependent bits in order.
    ordered = sorted(pivots.items())
    basis = []
    for j in range(width):
        if j in pivots:
            continue
        vector = 1 << j
        for i, row in ordered:
            if (vector & row).bit_count() & 1:
                vector |= 1 << i
        basis.append(vector)
    return Kernel(labels, tuple(basis))
