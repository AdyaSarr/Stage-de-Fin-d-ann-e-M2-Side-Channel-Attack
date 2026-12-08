"""Shared tools for the identifiability checks (Section 4).

Field F_{2^m} = F_2[X]/(pi(X)); an element is an integer whose bit k is the
coefficient of X^k (polynomial basis), so its Hamming weight is its popcount.

Notation (as in the paper):
    p            = 2^m - 1
    gamma        = a primitive element (found by search)
    f(k)         = wt(gamma^k),  k in Z/pZ
    pair (a, b)  <->  (alpha, beta) = (gamma^a, gamma^b)
    profile      = (f(a*j + b))_{0 <= j < L}

Author: Adya SARR
"""
import numpy as np
from math import gcd

# Defining polynomials used in the paper (bit k = coefficient of X^k)
POLYS = {
    "mceliece348864 (X^12+X^3+1)":       ((1 << 12) | 0b1001, 12),
    "Phi13 (1+X+...+X^12)":              (sum(1 << i for i in range(13)), 12),
    "m=13 (X^13+X^4+X^3+X+1)":           ((1 << 13) | 0b11011, 13),
}


def gf_mul(a, b, poly, m):
    """Product of a and b in F_2[X]/(poly)."""
    r = 0
    while b:
        if b & 1:
            r ^= a
        b >>= 1
        a <<= 1
        if (a >> m) & 1:
            a ^= poly
    return r


def mult_order(x, poly, m):
    """Multiplicative order of x != 0."""
    v, k = x, 1
    while v != 1:
        v = gf_mul(v, x, poly, m)
        k += 1
    return k


def setup(poly, m):
    """Return p, the weight function f as an array, a primitive element gamma
    and the order of X."""
    p = (1 << m) - 1
    gamma = next(x for x in range(2, 1 << m) if mult_order(x, poly, m) == p)
    f = np.empty(p, dtype=np.uint64)
    v = 1
    for k in range(p):
        f[k] = bin(v).count("1")
        v = gf_mul(v, gamma, poly, m)
    return p, f, gamma, mult_order(2, poly, m)   # the integer 2 is X


def is_unit(a, p):
    return gcd(a, p) == 1


def profile_keys(f, p, a_values, L):
    """Exact 4-bit packing of the length-L profiles of all pairs (a, b),
    a in a_values, b in Z/pZ (weights are <= 13 < 16, so no information is
    lost). Returns an array of shape (len(a_values)*p, words) and the
    corresponding exponents a."""
    words = (4 * L + 63) // 64
    a_values = list(a_values)
    b = np.arange(p, dtype=np.int64)
    jj = np.arange(L, dtype=np.int64)
    keys = np.zeros((len(a_values) * p, words), dtype=np.uint64)
    avals = np.empty(len(a_values) * p, dtype=np.int64)
    for i, a in enumerate(a_values):
        W = f[(a * jj[None, :] + b[:, None]) % p]          # p x L
        K = keys[i * p:(i + 1) * p]
        for j in range(L):
            K[:, j // 16] |= W[:, j] << np.uint64(4 * (j % 16))
        avals[i * p:(i + 1) * p] = a
    return keys, avals


def group_starts(keys):
    """Sort the profiles; return the sort order and the start index of each
    class of identical profiles."""
    order = np.lexsort(keys.T[::-1])
    new = np.zeros(len(order), dtype=bool)
    new[0] = True
    for w in range(keys.shape[1]):          # compare word by word (low memory)
        col = keys[order, w]
        new[1:] |= col[1:] != col[:-1]
        del col
    return order, np.flatnonzero(new)


def affine_stabilizer(f, p, m):
    """All (c, e) in Z/pZ x Z/pZ with f(c*j + e) = f(j) for every j.
    Every c is tested; e is forced by the unique exponent of weight m
    (c * kmax + e = kmax), as in Lemma 1."""
    assert int((f == m).sum()) == 1
    kmax = int(np.argmax(f))
    ks = np.arange(p, dtype=np.int64)
    S = []
    for c in range(p):
        e = (kmax - c * kmax) % p
        if np.array_equal(f[(c * ks + e) % p], f):
            S.append((c, e))
    return S
