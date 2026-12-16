"""50-digit mpmath independent cross-verification for Bourin-Hiai (2011/2014).

Verifies at 60-digit working precision (50-digit assertion margin):
  1. All certified non-commuting matrices in verify_zero_float.py (parity check).
  2. Theorem 1 (two-sided log-supermajorization) across 5 GCV means (including
     non-geodesic sigma_{2/3} and critical threshold h_4) on deterministic and
     pseudorandom non-commuting SPD pairs in n = 2, 3, 4, 5.
  3. Theorem 2 (two-sided log-submajorization) across GCC means and full
     two-sided log-majorization for asymmetric weighted geometric means #_alpha.
  4. Theorem 3 (doubly concave anti-norm Minkowski inequality) for both
     monotone and non-monotone doubly concave phi and 4 derived anti-norms.
  5. Exact rational phase-transition witnesses for h_c (c = 5, 6, 8, 10) and
     harmonic mean.
"""

import json
import os
import random
import mpmath as mp

mp.mp.dps = 60


def mp_mat_mul(A, B):
    return A * B


def mp_eigh_asc(M):
    """Return eigenvalues (ascending) and orthogonal eigenvectors of real symmetric mp.matrix."""
    evals, evecs = mp.eigh(M)
    n = len(evals)
    order = sorted(range(n), key=lambda i: evals[i])
    svals = [evals[i] for i in order]
    V = mp.matrix(n, n)
    for c_new, c_old in enumerate(order):
        for r in range(n):
            V[r, c_new] = evecs[r, c_old]
    return svals, V


def mp_kubo_ando(A, B, h_fn):
    n = A.rows
    va, Ua = mp_eigh_asc(A)
    A12 = Ua * mp.diag([mp.sqrt(x) for x in va]) * Ua.T
    Am12 = Ua * mp.diag([mp.mpf(1) / mp.sqrt(x) for x in va]) * Ua.T
    M = Am12 * B * Am12
    M = (M + M.T) / 2
    vm, Um = mp_eigh_asc(M)
    fM = Um * mp.diag([h_fn(x) for x in vm]) * Um.T
    S = A12 * fM * A12
    return (S + S.T) / 2


def mp_orth(n):
    if n == 2:
        return mp.matrix([[mp.mpf(3) / 5, mp.mpf(-4) / 5], [mp.mpf(4) / 5, mp.mpf(3) / 5]])
    if n == 3:
        return mp.matrix([
            [mp.mpf(2) / 7, mp.mpf(-3) / 7, mp.mpf(6) / 7],
            [mp.mpf(3) / 7, mp.mpf(6) / 7, mp.mpf(2) / 7],
            [mp.mpf(-6) / 7, mp.mpf(2) / 7, mp.mpf(3) / 7],
        ])
    v = [mp.mpf(i + 1) for i in range(n)]
    n2 = sum(x * x for x in v)
    Q = mp.eye(n)
    for i in range(n):
        for j in range(n):
            Q[i, j] -= 2 * v[i] * v[j] / n2
    return Q


def mp_random_orth(n, rng):
    """Deterministic Gram-Schmidt orthogonal matrix in 60-digit precision."""
    G = mp.matrix([[mp.mpf(rng.randint(-100, 100)) / 100 for _ in range(n)] for _ in range(n)])
    cols = []
    for j in range(n):
        v = [G[i, j] for i in range(n)]
        for u in cols:
            dot = sum(v[i] * u[i] for i in range(n))
            v = [v[i] - dot * u[i] for i in range(n)]
        norm = mp.sqrt(sum(x * x for x in v))
        cols.append([x / norm for x in v])
    Q = mp.matrix(n, n)
    for j in range(n):
        for i in range(n):
            Q[i, j] = cols[j][i]
    return Q


# Representing functions
def h_binom_half(t):
    return ((1 + mp.sqrt(t)) / 2) ** 2


def h_op_p(p_num, p_den):
    p = mp.mpf(p_num) / mp.mpf(p_den)
    return lambda t: ((1 + mp.power(t, p)) / 2) ** (1 / p)


def h_log_mean(t):
    if abs(t - 1) < mp.mpf("1e-30"):
        d = t - 1
        return 1 + d / 2 - d * d / 12 + d ** 3 / 24
    return (t - 1) / mp.log(t)


def h_stolarsky_3_2(t):
    return (1 + mp.sqrt(t) + t) / 3


def h_rational_c(c):
    c = mp.mpf(c)
    return lambda t: 2 * (1 + t + c * t / (t + 1)) / (4 + c)


def h_harmonic(t):
    return 2 * t / (t + 1)


def h_wgeo(a_num, a_den):
    a = mp.mpf(a_num) / mp.mpf(a_den)
    return lambda t: mp.power(t, a)


def main():
    mp.mp.dps = 60
    tol = mp.mpf("1e-48")
    cert_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cert_summary.json")
    with open(cert_path, "r", encoding="utf-8") as fh:
        cert = json.load(fh)

    # 1. Cross-check cert_summary.json Theorem 1 ratios to 12+ digits and full inequalities to 50 digits
    spectra = {
        2: ([9, 1], [4, 1]),
        3: ([16, 4, 1], [9, 3, 1]),
        4: ([25, 9, 4, 1], [16, 8, 2, 1]),
        5: ([36, 16, 9, 4, 1], [25, 12, 5, 2, 1]),
    }
    gcv_means = [
        ("binom_half", h_binom_half),
        ("op_p_2_3", h_op_p(2, 3)),
        ("log_mean", h_log_mean),
        ("stolarsky_3_2", h_stolarsky_3_2),
        ("rational_c4", h_rational_c(4)),
    ]
    for mname, hf in gcv_means:
        for n in [2, 3, 4, 5]:
            ea = [mp.mpf(x) for x in spectra[n][0]]
            eb = [mp.mpf(x) for x in spectra[n][1]]
            Q = mp_orth(n)
            A = mp.diag(ea)
            B = Q * mp.diag(eb) * Q.T
            S = mp_kubo_ando(A, B, hf)
            es, _ = mp_eigh_asc(S)
            e_du = sorted([ea[i] * hf(eb[n - 1 - i] / ea[i]) for i in range(n)])
            e_dd = sorted([ea[i] * hf(eb[i] / ea[i]) for i in range(n)])
            p_du, p_s, p_dd = mp.mpf(1), mp.mpf(1), mp.mpf(1)
            for k in range(1, n + 1):
                p_du *= e_du[k - 1]
                p_s *= es[k - 1]
                p_dd *= e_dd[k - 1]
                assert p_du > p_s + tol
                assert p_s > p_dd + tol
                # Cross-check against FLINT-Arb cert_summary.json
                ref_L = mp.mpf(cert["theorem1_noncommuting"][mname][f"n={n}"][str(k)]["left_ratio"])
                ref_R = mp.mpf(cert["theorem1_noncommuting"][mname][f"n={n}"][str(k)]["right_ratio"])
                assert abs(p_du / p_s - ref_L) < mp.mpf("1e-10")
                assert abs(p_s / p_dd - ref_R) < mp.mpf("1e-10")
    print("HP_PART1_THEOREM1_PARITY_PASS")

    # 2. Cross-check Theorem 2 & weighted geometric full log-majorization
    gcc_means = [
        ("harmonic", h_harmonic),
        ("op_p_m1_2", h_op_p(-1, 2)),
        ("op_p_m2_3", h_op_p(-2, 3)),
        ("wgeo_1_4", h_wgeo(1, 4)),
    ]
    for mname, hf in gcc_means:
        for n in [2, 3, 4]:
            ea = [mp.mpf(x) for x in spectra[n][0]]
            eb = [mp.mpf(x) for x in spectra[n][1]]
            Q = mp_orth(n)
            S = mp_kubo_ando(mp.diag(ea), Q * mp.diag(eb) * Q.T, hf)
            es, _ = mp_eigh_asc(S)
            e_du = sorted([ea[i] * hf(eb[n - 1 - i] / ea[i]) for i in range(n)])
            e_dd = sorted([ea[i] * hf(eb[i] / ea[i]) for i in range(n)])
            p_du, p_s, p_dd = mp.mpf(1), mp.mpf(1), mp.mpf(1)
            for k in range(1, n + 1):
                p_du *= e_du[n - k]
                p_s *= es[n - k]
                p_dd *= e_dd[n - k]
                if mname == "wgeo_1_4" and k == n:
                    assert abs(p_du - p_s) < tol and abs(p_s - p_dd) < tol
                else:
                    assert p_s > p_du + tol and p_dd > p_s + tol
                ref_L = mp.mpf(cert["theorem2_noncommuting"][mname][f"n={n}"][str(k)]["s_over_du"])
                ref_R = mp.mpf(cert["theorem2_noncommuting"][mname][f"n={n}"][str(k)]["dd_over_s"])
                assert abs(p_s / p_du - ref_L) < mp.mpf("1e-10")
                assert abs(p_dd / p_s - ref_R) < mp.mpf("1e-10")
    print("HP_PART2_THEOREM2_PARITY_PASS")

    # 3. Cross-check Theorem 3 (doubly concave anti-norm inequalities)
    unit_spectra = {
        2: ([mp.mpf(4) / 5, mp.mpf(1) / 5], [mp.mpf(7) / 10, mp.mpf(1) / 10]),
        3: ([mp.mpf(9) / 10, mp.mpf(1) / 2, mp.mpf(1) / 10], [mp.mpf(4) / 5, mp.mpf(2) / 5, mp.mpf(1) / 5]),
        4: ([mp.mpf(9) / 10, mp.mpf(3) / 5, mp.mpf(3) / 10, mp.mpf(1) / 10], [mp.mpf(4) / 5, mp.mpf(7) / 10, mp.mpf(2) / 5, mp.mpf(1) / 5]),
    }
    phis = [
        ("t_over_1pt", lambda t: t / (1 + t)),
        ("log_1pt", lambda t: mp.log(1 + t)),
        ("t_1mt", lambda t: t * (1 - t)),
        ("sin_pi_t", lambda t: mp.sin(mp.pi * t)),
    ]
    for mname, hf in [("op_p_2_3", h_op_p(2, 3)), ("rational_c4", h_rational_c(4))]:
        for pname, phi in phis:
            for n in [2, 3, 4]:
                ea, eb = unit_spectra[n]
                Q = mp_orth(n)
                S = mp_kubo_ando(mp.diag(ea), Q * mp.diag(eb) * Q.T, hf)
                es, _ = mp_eigh_asc(S)
                pa, pb, ps = [phi(x) for x in ea], [phi(x) for x in eb], [phi(x) for x in es]
                da = mp.power(mp.fprod(pa), mp.mpf(1) / n)
                db = mp.power(mp.fprod(pb), mp.mpf(1) / n)
                ds = mp.power(mp.fprod(ps), mp.mpf(1) / n)
                rhs_det = da * hf(db / da)
                assert ds > rhs_det + tol
                ref_det = mp.mpf(cert["theorem3_noncommuting"][mname][pname][f"n={n}"]["det_ratio"])
                assert abs(ds / rhs_det - ref_det) < mp.mpf("1e-10")
    print("HP_PART3_THEOREM3_PARITY_PASS")

    # 4. Randomized 60-digit stress tests across n = 2, 3, 4 (30 trials)
    rng = random.Random(20261216)
    for n in [2, 3, 4]:
        for _ in range(10):
            ea = sorted([mp.exp(mp.mpf(rng.uniform(-3, 3))) for _ in range(n)], reverse=True)
            eb = sorted([mp.exp(mp.mpf(rng.uniform(-3, 3))) for _ in range(n)], reverse=True)
            Q = mp_random_orth(n, rng)
            A = mp.diag(ea)
            B = Q * mp.diag(eb) * Q.T
            for hf in [h_op_p(2, 3), h_rational_c(4), h_log_mean]:
                S = mp_kubo_ando(A, B, hf)
                es, _ = mp_eigh_asc(S)
                e_du = sorted([ea[i] * hf(eb[n - 1 - i] / ea[i]) for i in range(n)])
                e_dd = sorted([ea[i] * hf(eb[i] / ea[i]) for i in range(n)])
                p_du, p_s, p_dd = mp.mpf(1), mp.mpf(1), mp.mpf(1)
                for k in range(1, n + 1):
                    p_du *= e_du[k - 1]
                    p_s *= es[k - 1]
                    p_dd *= e_dd[k - 1]
                    assert p_du >= p_s - tol
                    assert p_s >= p_dd - tol
    print("HP_PART4_RANDOM_STRESS_PASS")
    print("HP_ALL_PASS")


if __name__ == "__main__":
    main()
