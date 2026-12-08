"""Numerical checks of Section 4.2: Lemma 4 (finite-prefix restriction),
Corollary 1 and Remark 5.

Part 1  Lemma 4, exhaustive on small fields (length 2m, all pairs alpha != 0):
        every class containing a pair with primitive alpha has at most m
        elements, all with primitive alpha', and every alpha' is a conjugate
        alpha^(2^s). Also shows that 2m cannot be replaced by 2m - 1.
Part 2  Lemma 4 at full size for m = 12 (mceliece348864 and Phi13), length 24.
Part 3  The parity sequence s_j = wt(beta alpha^j) mod 2 of a primitive pair
        has minimal polynomial mu_alpha (linear complexity m, and mu_alpha
        annihilates it).
Part 4  Remark 5 (p prime): no primitive parity sequence is constant on its
        first m + 1 terms, and none starts with m zeros.
Part 5  Corollary 1 (and Remark 5) on small fields: the exact value of l0(pi)
        is computed and compared with max{L, 2m} (resp. max{L, m+1}), where L
        is the first length at which pairs with primitive alpha are separated;
        the affine stabilizer is computed independently (Theorem 1).

Usage:  python check_lemma4_cor1.py small   (parts 1, 3, 4, 5: about 1 min)
        python check_lemma4_cor1.py big     (parts 2, 3, 4 at m = 12, 13:
                                             a few minutes, about 4 GB RAM)

Author: Adya SARR
"""
import sys
import random
import numpy as np
from field_tools import (POLYS, setup, is_unit, profile_keys, group_starts,
                         gf_mul, affine_stabilizer)

SMALL = {   # (poly, m); bit k = coefficient of X^k
    "m=2  X^2+X+1 (=Phi3)":         (0b111, 2),
    "m=4  X^4+X+1 (primitive)":     (0b10011, 4),
    "m=4  Phi5":                    (0b11111, 4),
    "m=5  X^5+X^2+1":               (0b100101, 5),
    "m=6  X^6+X+1 (primitive)":     (0b1000011, 6),
    "m=6  X^6+X^4+X^2+X+1":         (0b1010111, 6),
    "m=6  X^6+X^3+1":               (0b1001001, 6),
    "m=7  X^7+X+1":                 (0b10000011, 7),
    "m=8  X^8+X^4+X^3+X+1":         (0b100011011, 8),
}


# ---------------------------------------------------------------- helpers
def frobenius_orbit_id(p, m):
    """For each exponent a, the smallest element of {a * 2^s mod p}:
    alpha' = gamma^a' is a conjugate of alpha = gamma^a iff ids coincide."""
    return np.array([min((a * pow(2, s, p)) % p for s in range(m))
                     for a in range(p)], dtype=np.int64)


def class_table(f, p, L):
    """Group the length-L profiles of all pairs (a, b), a, b in Z/pZ.
    Returns, in sorted order: exponents a, class starts, class sizes."""
    keys, avals = profile_keys(f, p, range(p), L)
    order, starts = group_starts(keys)
    del keys
    A = avals[order]
    sizes = np.diff(np.append(starts, len(A)))
    return order, A, starts, sizes


def lemma4_stats(f, p, m, L):
    """Statistics on the classes containing a pair with primitive alpha."""
    _, A, starts, sizes = class_table(f, p, L)
    prim = np.array([is_unit(a, p) for a in range(p)], dtype=np.int64)
    orb = frobenius_orbit_id(p, m)
    P, O = prim[A], orb[A]
    nprim = np.add.reduceat(P, starts)
    omin = np.minimum.reduceat(O, starts)
    omax = np.maximum.reduceat(O, starts)
    w = nprim > 0
    return {"classes": int(w.sum()),
            "max_size": int(sizes[w].max()),
            "with_nonprimitive": int((w & (nprim < sizes)).sum()),
            "non_conjugate": int((w & (omin != omax)).sum())}


def berlekamp_massey(s):
    """Linear complexity of a binary sequence."""
    n = len(s)
    c, b = [1] + [0] * n, [1] + [0] * n
    L, mm = 0, -1
    for i in range(n):
        d = s[i]
        for j in range(1, L + 1):
            d ^= c[j] & s[i - j]
        if d:
            t = c[:]
            for j in range(n - i + mm + 1):
                if j + i - mm <= n:
                    c[j + i - mm] ^= b[j]
            if 2 * L <= i:
                L, mm, b = i + 1 - L, i, t
    return L


def minimal_polynomial(alpha, poly, m):
    """Coefficients (low degree first, in F_2) of prod_s (z - alpha^(2^s)),
    over the distinct conjugates of alpha."""
    conj, x = [], alpha
    while x not in conj:
        conj.append(x)
        x = gf_mul(x, x, poly, m)
    coeffs = [1]                           # product, coefficients in F_2^m
    for r in conj:
        new = [0] * (len(coeffs) + 1)
        for i, c in enumerate(coeffs):
            new[i + 1] ^= c                # c * z
            new[i] ^= gf_mul(c, r, poly, m)  # c * r  (char 2: -r = r)
        coeffs = new
    assert all(c in (0, 1) for c in coeffs)
    return coeffs


# ------------------------------------------------------------------ parts
def part1_and_2(fields, full_size=False):
    title = "Part 2 (full size, L = 2m)" if full_size else "Part 1 (L = 2m)"
    print(f"\n--- {title}: Lemma 4 ---")
    for name, (poly, m) in fields.items():
        p, f, _, ordX = setup(poly, m)
        r = lemma4_stats(f, p, m, 2 * m)
        ok = (r["max_size"] <= m and r["with_nonprimitive"] == 0
              and r["non_conjugate"] == 0)
        print(f"{name:32s} ord(X)={ordX:5d}: classes={r['classes']}, "
              f"max size={r['max_size']} (<= m={m}), with non-primitive "
              f"alpha'={r['with_nonprimitive']}, non-conjugate alpha'="
              f"{r['non_conjugate']}  -> {'OK' if ok else 'FAILS'}")
        if not full_size and m >= 3:
            r1 = lemma4_stats(f, p, m, 2 * m - 1)
            print(f"{'':32s} at L = 2m-1 = {2*m-1}: non-conjugate alpha' in "
                  f"{r1['non_conjugate']} classes, non-primitive in "
                  f"{r1['with_nonprimitive']}")


def part3(fields, samples=None):
    print("\n--- Part 3: minimal polynomial of the parity sequences ---")
    for name, (poly, m) in fields.items():
        p, f, gamma, _ = setup(poly, m)
        par = (f % 2).astype(int)
        units = [a for a in range(1, p) if is_unit(a, p)]
        if samples is None:
            pairs = [(a, b) for a in units for b in range(p)]
        else:
            random.seed(0)
            pairs = [(random.choice(units), random.randrange(p))
                     for _ in range(samples)]
        bad_lc = bad_ann = 0
        for a, b in pairs:
            s = [int(par[(a * j + b) % p]) for j in range(4 * m)]
            if berlekamp_massey(s) != m:
                bad_lc += 1
            alpha = 1
            for _ in range(a):
                alpha = gf_mul(alpha, gamma, poly, m)
            mu = minimal_polynomial(alpha, poly, m)
            if any(sum(mu[k] * s[j + k] for k in range(m + 1)) % 2
                   for j in range(3 * m)):
                bad_ann += 1
        print(f"{name:32s} {len(pairs)} pairs: linear complexity != m in "
              f"{bad_lc}, mu_alpha does not annihilate in {bad_ann}")


def part4(fields):
    print("\n--- Part 4: Remark 5 (p prime) ---")
    for name, (poly, m) in fields.items():
        p, f, _, _ = setup(poly, m)
        if any(p % d == 0 for d in range(2, int(p ** 0.5) + 1)):
            continue
        par = (f % 2).astype(np.uint8)
        jj = np.arange(m + 1, dtype=np.int64)
        b = np.arange(p, dtype=np.int64)
        const = zeros = total = 0
        for a in range(1, p):                 # p prime: every a != 0 is a unit
            S = par[(a * jj[None, :] + b[:, None]) % p]
            const += int(np.all(S == S[:, :1], axis=1).sum())
            zeros += int(np.all(S[:, :m] == 0, axis=1).sum())
            total += p
        print(f"{name:32s} {total} primitive pairs: constant on the first "
              f"m+1 terms: {const}, first m terms zero: {zeros}")


def sizes_per_pair(f, p, L):
    """Class size of every pair (a, b), indexed by a*p + b."""
    order, A, starts, sizes = class_table(f, p, L)
    out = np.empty(len(order), dtype=np.int64)
    out[order] = np.repeat(sizes, sizes)
    return out


def part5(fields):
    print("\n--- Part 5: Corollary 1 and Remark 5 (exact l0) ---")
    for name, (poly, m) in fields.items():
        p, f, _, ordX = setup(poly, m)
        prim_idx = np.array([a * p + b for a in range(p) if is_unit(a, p)
                             for b in range(p)])
        prim_a = [a for a in range(p) if is_unit(a, p)]
        # first length at which pairs with primitive alpha are separated
        L_sep = None
        for L in range(1, p + 1):
            keys, _ = profile_keys(f, p, prim_a, L)
            if len(np.unique(keys, axis=0)) == len(keys):
                L_sep = L
                break
        # exact l0: least L with |A_L| = |A_p| for every primitive reference
        size_p = sizes_per_pair(f, p, p)[prim_idx]
        l0 = next(L for L in range(1, p + 1)
                  if np.array_equal(sizes_per_pair(f, p, L)[prim_idx], size_p))
        stab = affine_stabilizer(f, p, m)
        line = (f"{name:32s} ord(X)={ordX:4d}: |Stab|={len(stab)}, "
                f"|A_p|={sorted(set(size_p.tolist()))}, exact l0={l0}, ")
        if L_sep is None:
            line += "primitive pairs never separated (hypothesis fails)"
            ok = len(stab) > 1
        else:
            bound = max(L_sep, 2 * m)
            line += f"L={L_sep}, Cor.1 bound={bound}"
            ok = (l0 <= bound and len(stab) == 1)
            if all(p % d for d in range(2, int(p ** 0.5) + 1)):
                b5 = max(L_sep, m + 1)
                line += f", Rem.5 bound={b5}"
                ok = ok and l0 <= b5
        print(line + f"  -> {'OK' if ok else 'FAILS'}")


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "big"
    if which == "small":
        part1_and_2(SMALL)
        part3({k: v for k, v in SMALL.items() if v[1] >= 2})
        part4(SMALL)
        part5(SMALL)
    elif which == "big":
        part1_and_2({k: POLYS[k] for k in list(POLYS)[:2]}, full_size=True)
        part3(POLYS, samples=3000)
        part4({k: POLYS[k] for k in list(POLYS)[2:]})
