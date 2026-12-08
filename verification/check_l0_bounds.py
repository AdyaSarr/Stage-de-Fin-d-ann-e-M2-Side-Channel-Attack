"""Check of the bounds l0(pi) <= 24 (m = 12, mceliece348864) and
l0(pi) <= 25 (m = 13, the four ISO parameter sets) used in Remark 4.

Two independent checks are made for each field.

(A) The argument of the paper:
    count the excess C_L = |P| - #{distinct length-L profiles of pairs in P},
    P = pairs with primitive alpha, and apply
      - Corollary 1 (bound max{L, 2m}),        for m = 12,
      - Remark 5    (bound max{L, m + 1}),     for m = 13 (p = 8191 is prime).

(B) A direct check that does not use Lemma 4:
    among ALL pairs with alpha != 0, every pair with primitive alpha is alone
    in its class of identical length-L profiles. Then A_L(a*, b*) is a
    singleton for every primitive reference; the sets A_l decrease with l
    (Lemma 2), so A_l = A_p = singleton for l >= L, hence l0(pi) <= L.

Usage:  python check_l0_bounds.py m12     (about 1 min, < 2 GB RAM)
        python check_l0_bounds.py m13     (several min, about 4 GB RAM)

Author: Adya SARR
"""
import sys
import time
import numpy as np
from field_tools import POLYS, setup, is_unit, profile_keys, group_starts


def classes_report(f, p, L, include_nonprimitive):
    """Group the length-L profiles and return statistics on the classes that
    contain a pair with primitive alpha."""
    a_values = range(p) if include_nonprimitive else \
        [a for a in range(p) if is_unit(a, p)]
    keys, avals = profile_keys(f, p, a_values, L)
    order, starts = group_starts(keys)
    del keys
    prim = np.array([is_unit(a, p) for a in range(p)], dtype=np.int64)
    P = prim[avals[order]]
    sizes = np.diff(np.append(starts, len(P)))
    nprim = np.add.reduceat(P, starts)
    with_prim = nprim > 0
    return {
        "pairs_primitive": int(P.sum()),
        "distinct_primitive_profiles": int(with_prim.sum()),
        "excess_C_L": int(P.sum() - with_prim.sum()),
        "classes_with_primitive_not_singleton":
            int((with_prim & (sizes > 1)).sum()),
    }


def run(name, L_sep, L_direct, rule):
    poly, m = POLYS[name]
    p, f, gamma, ordX = setup(poly, m)
    print(f"\n=== {name}: m={m}, p={p}, order of X = {ordX} ===")

    # (A) excess count among primitive pairs, then the lemma of the paper.
    # When L_sep == L_direct, one enumeration of all pairs serves both checks
    # (the classes containing a primitive pair give the primitive profiles).
    t = time.time()
    same = (L_sep == L_direct)
    r = classes_report(f, p, L_sep, include_nonprimitive=same)
    r_all = r if same else None
    print(f"(A) L={L_sep}: |P|={r['pairs_primitive']}, "
          f"distinct profiles={r['distinct_primitive_profiles']}, "
          f"C_L={r['excess_C_L']}   [{time.time()-t:.0f}s]")
    if r["excess_C_L"] == 0:
        bound = rule(L_sep, m, p)
        print(f"    => C_L = 0, so l0(pi) <= {bound} by the paper's argument")
    else:
        print("    => C_L > 0: the separation hypothesis fails at this length")

    # (B) direct check among all pairs with alpha != 0
    t = time.time()
    r = r_all if same else classes_report(f, p, L_direct,
                                          include_nonprimitive=True)
    bad = r["classes_with_primitive_not_singleton"]
    print(f"(B) L={L_direct}, all pairs with alpha != 0: primitive pairs not "
          f"alone in their class = {bad}   [{time.time()-t:.0f}s]")
    print(f"    => l0(pi) <= {L_direct} (direct)" if bad == 0
          else "    => direct bound NOT established at this length")


def cor1(L, m, p):          # Corollary 1
    return max(L, 2 * m)


def rem5(L, m, p):          # Remark 5 (requires p prime)
    assert all(p % d for d in range(2, int(p ** 0.5) + 1)), "p is not prime"
    return max(L, m + 1)


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "m13"
    if which in ("m12", "all"):
        run("mceliece348864 (X^12+X^3+1)", L_sep=18, L_direct=24, rule=cor1)
    if which in ("m13", "all"):
        run("m=13 (X^13+X^4+X^3+X+1)", L_sep=25, L_direct=25, rule=rem5)
