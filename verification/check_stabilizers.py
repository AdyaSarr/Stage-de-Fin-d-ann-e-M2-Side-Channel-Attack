"""Affine stabilizers Stab_Aff(f) of Section 4 (Lemma 1, Proposition 2,
Examples 1 and 2, Corollaries 2 and 4).

Every multiplier c in Z/pZ is tested (not only the units); the translation e
is forced by the unique exponent of weight m. Lemma 1 predicts that only
units c appear.

Usage:  python check_stabilizers.py      (about 1 min)

Author: Adya SARR
"""
from math import gcd
from field_tools import setup, affine_stabilizer

FIELDS = {
    "Example 1: m=2, X^2+X+1":            (0b111, 2),
    "Example 2: m=6, X^6+X^4+X^2+X+1":    (0b1010111, 6),
    "mceliece348864: X^12+X^3+1":         ((1 << 12) | 0b1001, 12),
    "Section 4.3: Phi13":                 (sum(1 << i for i in range(13)), 12),
    "Prop. 2: m=13, X^13+X^4+X^3+X+1":    ((1 << 13) | 0b11011, 13),
}

for name, (poly, m) in FIELDS.items():
    p, f, gamma, ordX = setup(poly, m)
    S = affine_stabilizer(f, p, m)
    units = all(gcd(c, p) == 1 for c, _ in S)
    print(f"{name:36s} order of X = {ordX:5d} / p = {p:5d}: |Stab| = {len(S):2d}, "
          f"all multipliers invertible: {units}, first elements: {S[:3]}")
