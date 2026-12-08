"""Collision counting among primitive pairs (Section 7, structural validation).

For a defining polynomial and a length ell, enumerate all primitive pairs
(alpha primitive, beta != 0), pack their length-ell weight profiles exactly
(4 bits per weight), and report:
  - |P| = p * phi(p),
  - the number of distinct profiles,
  - the excess count  C_ell = |P| - #distinct  (the paper's collision counter,
    NOT the number of colliding pair-pairs),
  - the class-size histogram.

This confirms, in particular, C_18 = 27 (27 classes of size 2) and C_25 = 0
for m = 13, and C_18 = 0 for m = 12.

Usage:  python check_collisions.py        (m=12 at 18/24, m=13 at 18/25)

Author: Adya SARR
"""
from collections import Counter
from math import gcd
import numpy as np
from field_tools import setup

CASES = [
    ("mceliece348864 (m=12)", (1 << 12) | 0b1001, 12, [18, 24]),
    ("m=13 (shared pi)",      (1 << 13) | 0b11011, 13, [18, 25]),
]


def collisions(poly, m, L):
    p, f, _, _ = setup(poly, m)
    units = [a for a in range(1, p) if gcd(a, p) == 1]
    N = len(units) * p
    H1 = np.empty(N, np.uint64); H2 = np.empty(N, np.uint64)
    b = np.arange(p, dtype=np.int64); jj = np.arange(L, dtype=np.int64); pos = 0
    for a in units:
        W = f[(a * jj[None, :] + b[:, None]) % p]
        h1 = np.zeros(p, np.uint64); h2 = np.zeros(p, np.uint64)
        for j in range(L):
            (h1 if j < 16 else h2).__ior__(W[:, j] << np.uint64(4 * (j % 16)))
        H1[pos:pos + p] = h1; H2[pos:pos + p] = h2; pos += p
    o = np.lexsort((H2, H1)); H1, H2 = H1[o], H2[o]
    new = np.ones(N, bool); new[1:] = (H1[1:] != H1[:-1]) | (H2[1:] != H2[:-1])
    sizes = np.diff(np.append(np.flatnonzero(new), N))
    return N, int(new.sum()), int((sizes - 1).sum()), Counter(sizes.tolist())


if __name__ == "__main__":
    for name, poly, m, lengths in CASES:
        for L in lengths:
            N, distinct, excess, hist = collisions(poly, m, L)
            big = {s: c for s, c in sorted(hist.items()) if s > 1}
            print(f"{name}, ell={L}: |P|={N}, distinct={distinct}, "
                  f"C_ell={excess}, classes of size>1: {big or 'none'}")
