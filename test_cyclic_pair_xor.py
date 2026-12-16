"""Independent exhaustive oracle and edge cases."""

from itertools import product
from unittest import TestCase
from cyclic_pair_xor import pair_xor_kernel


def direct(size, sites, bits):
    colors = dict(zip(sites, bits))
    signatures = {}
    for a in sites:
        for b in sites:
            signatures.setdefault((a+b) % size, set()).add(colors[a] ^ colors[b])
    return all(len(s) == 1 for s in signatures.values())


def span(vectors):
    masks = {0}
    for v in vectors:
        masks = masks | {m ^ v for m in masks}
    return masks


class PairXorTests(TestCase):
    def test_all_small_cycles(self):
        checks = 0
        for size in range(1, 9):
            for subset in range(1 << size):
                sites = tuple(i for i in range(size) if subset & (1 << i))
                ans = pair_xor_kernel(size, sites)
                self.assertEqual(ans.sites, sites)
                expected = set()
                for bits in product((0, 1), repeat=len(sites)):
                    val = sum(bit << j for j, bit in enumerate(bits))
                    ok = direct(size, sites, bits)
                    if ok:
                        expected.add(val)
                    self.assertEqual(ans.contains(val), ok)
                    checks += 1
                self.assertEqual(expected, span(ans.basis))
                self.assertEqual(ans.count, len(expected))
                self.assertEqual(ans.rank + len(ans.basis), len(sites))
        self.assertEqual(checks, 9840)

    def test_normalization(self):
        self.assertEqual(pair_xor_kernel(9, [2, -1, -7, 17, 8, 11]),
                         pair_xor_kernel(9, iter([8, 2])))

    def test_diagonal_pairs_and_wrap(self):
        # On the nine-cycle, adding site 5 to itself matches sites 0 and 1.
        ans = pair_xor_kernel(6, [0, 1, 2, 3, 4, 5])
        self.assertFalse(ans.contains(1 << 2))
        self.assertEqual(ans.count, 4)
        self.assertEqual(pair_xor_kernel(9, [0, 1, 5]).count, 4)
        self.assertFalse(pair_xor_kernel(9, [0, 1, 5]).contains(1))

    def test_empty_and_single_site(self):
        empty = pair_xor_kernel(1, [])
        self.assertEqual(empty.basis, ())
        self.assertEqual(empty.count, 1)
        self.assertTrue(empty.contains(0))
        self.assertFalse(empty.contains(1))
        self.assertEqual(pair_xor_kernel(1, [0]).basis, (1,))

    def test_input_errors(self):
        for n in (0, -10):
            with self.assertRaises(ValueError):
                pair_xor_kernel(n, [0])
        with self.assertRaises(TypeError):
            pair_xor_kernel(5.2, [])
        with self.assertRaises(TypeError):
            pair_xor_kernel(5, [1.2])
        k = pair_xor_kernel(7, range(3))
        self.assertFalse(k.contains(-1))
        self.assertFalse(k.contains(8))
        with self.assertRaises(TypeError):
            k.contains("1")

    def test_multiword_masks(self):
        for size in (109, 120):
            k = pair_xor_kernel(size, range(size))
            self.assertEqual(k.count, 2 if size % 2 else 4)
            self.assertTrue(k.contains((1 << size) - 1))
            self.assertFalse(k.contains(1 << (size - 1)))
