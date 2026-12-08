"""Sampled minimum profile distances (Section 7, profile separation).

An exhaustive search over the p*phi(p) primitive pairs is infeasible, so the
minima are estimated by sampling; a sampled minimum is an UPPER BOUND on the
true minimum. Profiles are integer vectors, so squared distances are integers.

Two competitor domains (as in the paper):
  d_prim      : both pairs have primitive alpha,
  d_prim2all  : primitive reference, any nonzero competitor.

Usage:  python check_profile_distance.py          (seed 12340, ~1-2 min)

Author: Adya SARR
"""
import numpy as np
from math import gcd
from field_tools import setup, is_unit

PARAMS = {
    "mceliece348864 (ell=128)": ((1 << 12) | 0b1001, 12, 128),
    "mceliece6688128 (ell=256)": ((1 << 13) | 0b11011, 13, 256),
}


def sampled_dmin(poly, m, ell, n_ref=3000, n_comp=20000, seed=12340):
    p, f, _, _ = setup(poly, m)
    f = f.astype(np.float64)
    units = np.array([a for a in range(1, p) if is_unit(a, p)], dtype=np.int64)
    rng = np.random.default_rng(seed)
    j = np.arange(ell, dtype=np.int64)
    prof = lambda a, b: f[(a[:, None] * j[None, :] + b[:, None]) % p]
    ra, rb = rng.choice(units, n_ref), rng.integers(0, p, n_ref)
    W = prof(ra, rb)
    cap, cbp = rng.choice(units, n_comp), rng.integers(0, p, n_comp)
    caa, cba = rng.integers(1, p, n_comp), rng.integers(0, p, n_comp)
    Wp, Wa = prof(cap, cbp), prof(caa, cba)
    bpp = bpa = np.inf
    for i in range(n_ref):
        d = ((Wp - W[i]) ** 2).sum(1)
        d[(cap == ra[i]) & (cbp == rb[i])] = np.inf
        bpp = min(bpp, d.min())
        d = ((Wa - W[i]) ** 2).sum(1)
        d[(caa == ra[i]) & (cba == rb[i])] = np.inf
        bpa = min(bpa, d.min())
    return int(bpp), int(bpa)   # squared distances (integers)


if __name__ == "__main__":
    for name, (poly, m, ell) in PARAMS.items():
        dpp, dpa = sampled_dmin(poly, m, ell)
        print(f"{name}: sampled d_prim^2 = {dpp} (d = {dpp**0.5:.3f}), "
              f"sampled d_prim->all^2 = {dpa} (d = {dpa**0.5:.3f})")
