# Cyclic pair XOR

Given sites on a ring, assign one bit to each site. If two pairs have the same sum modulo the ring size, their XOR values must agree. This Python module computes a **basis for all valid assignments** without enumerating them.

For instance, on a ring of size nine, sites 5 and 5 have the same sum as sites 0 and 1. The two copies of site 5 cancel under XOR, so sites 0 and 1 must have matching colors.

```pycon
>>> from cyclic_pair_xor import pair_xor_kernel
>>> k = pair_xor_kernel(9, [5, 1, 0, -4])
>>> k.sites
(0, 1, 5)
>>> k.basis
(3, 4)
>>> k.count, k.rank
(4, 1)
>>> k.contains(0b011), k.contains(0b001)
(True, False)

```

## Interface

Use Python 3.10 or later. There are no third-party dependencies.

- Pass a positive integer ring size and any iterable of integer sites. Sites are reduced modulo the size, deduplicated and sorted. Bit zero refers to the first site in the resulting tuple.
- Every subset XOR of the basis masks is a valid coloring, and each valid coloring is obtained exactly once. The empty set of sites has one coloring.
- The rank counts independent equations. The count gives the number of valid colorings, which may be very large. Membership is checked without generating the other colorings. A negative mask or a mask with bits outside the site's index range is rejected.

## Algorithm

Scan unordered pairs including repeated sites. Store the first pair mask for each sum. Comparing every subsequent pair against that one representative is enough by transitivity. Gaussian elimination uses Python integers as packed binary rows; back substitution recovers one basis vector per free coordinate.

For k sites this visits k(k+1)/2 pairs, with at most k pivot reductions each. The representative table holds at most min(ring size, k(k+1)/2) masks. Each mask has at most k bits. The solver is intended for small or moderate sets, even when the ring itself is huge.

## Tests

Run `python3 -B -m unittest -v` and `python3 -B -m doctest README.md`. An independent ordered-pair oracle checks all 9,840 combinations of occupied sites and colors on rings of sizes one through eight. Other tests cover multiword masks, wraparound, iterators, duplicate sites, and invalid inputs.

MIT license.
