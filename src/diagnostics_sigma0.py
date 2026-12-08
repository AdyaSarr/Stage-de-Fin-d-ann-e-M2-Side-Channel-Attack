"""Diagnostic of the decoding errors at sigma = 0 (Section 7).

For each position i where the FFT decoder is wrong, it reports the true support
element alpha_i, its multiplicative order, whether it is primitive or lies in
{0, 1}, its Hamming weight, and whether the decoded pair is a valid pair at a
wrong index (beta_tilde = g(alpha_tilde)^{-2}). This explains the residual
sigma = 0 errors: by Theorem 1, only primitive alpha are guaranteed
identifiable, and alpha in {0, 1} is intrinsically ambiguous (Section 5.4).

Author: Adya SARR
"""
import numpy as np


def _order(x, GF2m, p):
    """Multiplicative order of a nonzero field element x (0 -> 0)."""
    if int(x) == 0:
        return 0
    v, k = x, 1
    one = GF2m(1)
    while v != one:
        v = v * x
        k += 1
    return k


def diagnose_sigma0(mc, decoded_alphas, decoded_betas, err_pos, verbose=True):
    """Classify the decoding errors at positions `err_pos`.

    Args:
        mc: ClassicMcEliece instance after key_generation().
        decoded_alphas, decoded_betas: FFT decoder output (int arrays).
        err_pos: indices i with (alpha_i_hat, beta_i_hat) != (alpha_i, beta_i).

    Returns:
        list of dicts, one per error position.
    """
    GF2m, G, L = mc.GF2m, mc.G, mc.L
    p = 2 ** mc.m - 1
    rows = []
    for i in err_pos:
        i = int(i)
        alpha_true = GF2m(int(L[i]))
        a_int = int(alpha_true)
        order = _order(alpha_true, GF2m, p)
        a_hat = GF2m(int(decoded_alphas[i]))
        b_hat = GF2m(int(decoded_betas[i]))
        # is the decoded pair a valid (alpha, g(alpha)^{-2}) pair, at a wrong index?
        valid_wrong_index = (int(a_hat) != 0 and G(a_hat) != GF2m(0)
                             and b_hat == G(a_hat) ** (-2))
        kind = ("alpha = 0" if a_int == 0 else
                "alpha = 1" if a_int == 1 else
                "primitive" if order == p else
                "non-primitive")
        row = dict(pos=i, alpha=a_int, order=order, kind=kind,
                   weight=int(bin(a_int).count("1")),
                   alpha_hat=int(a_hat), valid_wrong_index=bool(valid_wrong_index))
        rows.append(row)
    if verbose:
        print(f"  Decoding errors at sigma = 0: {len(rows)} "
              f"(p = {p}, field order of X-group)")
        for r in rows:
            print(f"    pos {r['pos']:5d}: alpha={r['alpha']:5d} "
                  f"order={r['order']:5d} [{r['kind']:13s}] wt={r['weight']:2d} "
                  f"alpha_hat={r['alpha_hat']:5d} "
                  f"valid-pair-wrong-index={r['valid_wrong_index']}")
        n_prim = sum(r['kind'] == 'primitive' for r in rows)
        print(f"  -> {len(rows)-n_prim} non-primitive or in {{0,1}}, "
              f"{n_prim} primitive (Theorem 1 guarantees only primitive).")
    return rows
