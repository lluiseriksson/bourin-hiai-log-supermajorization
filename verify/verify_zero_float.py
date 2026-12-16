"""Zero-float exact-Q and FLINT-Arb certification for Bourin-Hiai (2011/2014).

Strict AST (0, 0, 0) discipline:
  - 0 float literals
  - 0 float() calls
  - 0 floating-point library imports (no math, numpy, scipy, mpmath, decimal, cmath)

All rational identities and rational operator-mean witnesses are verified in exact
fractions.Fraction arithmetic. Non-rational Kubo-Ando means (sigma_{2/3},
sigma_{-1/2}, logarithmic mean f_1, weighted geometric mean #_{1/4}, Stolarsky
f_{3/2}) and eigenvalue products are certified using python-flint ball arithmetic
(arb / acb_mat) at 50 decimal digits with explicit residual and enclosure checks.
"""

from fractions import Fraction
import ast
import json
import os
from flint import arb, acb, arb_mat, acb_mat, ctx

ctx.dps = 50


# ---------------------------------------------------------------------------
# 0. Self-check: AST (0, 0, 0) zero-float audit
# ---------------------------------------------------------------------------
FORBIDDEN_IMPORTS = {"math", "cmath", "numpy", "scipy", "mpmath", "decimal"}


def ast_zero_float_audit(filepath):
    with open(filepath, "r", encoding="utf-8") as fh:
        tree = ast.parse(fh.read(), filename=filepath)
    float_literals = 0
    float_calls = 0
    bad_imports = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            float_literals += 1
        elif isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "float":
                float_calls += 1
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] in FORBIDDEN_IMPORTS:
                    bad_imports += 1
        elif isinstance(node, ast.ImportFrom):
            if node.module and node.module.split(".")[0] in FORBIDDEN_IMPORTS:
                bad_imports += 1
    return (float_literals, float_calls, bad_imports)


# ---------------------------------------------------------------------------
# 1. Exact-Q matrix utilities (pure fractions.Fraction)
# ---------------------------------------------------------------------------
def q_mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [[sum(A[i][r] * B[r][j] for r in range(k)) for j in range(m)] for i in range(n)]


def q_mat_transpose(A):
    return [[A[j][i] for j in range(len(A))] for i in range(len(A[0]))]


def q_mat_add(A, B):
    n = len(A)
    return [[A[i][j] + B[i][j] for j in range(n)] for i in range(n)]


def q_mat_scale(s, A):
    return [[s * x for x in row] for row in A]


def q_mat_inv_and_det(A):
    n = len(A)
    M = [[A[i][j] for j in range(n)] + [Fraction(1) if i == j else Fraction(0) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        assert piv is not None, "Singular matrix in q_mat_inv_and_det"
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = -det
        pv = M[col][col]
        det *= pv
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [M[r][j] - fac * M[col][j] for j in range(2 * n)]
    inv = [row[n:] for row in M]
    return inv, det


def q_diag(vals):
    n = len(vals)
    return [[vals[i] if i == j else Fraction(0) for j in range(n)] for i in range(n)]


def q_householder(v):
    n = len(v)
    norm2 = sum(x * x for x in v)
    Q = [[(Fraction(1) if i == j else Fraction(0)) - Fraction(2) * v[i] * v[j] / norm2 for j in range(n)] for i in range(n)]
    QtQ = q_mat_mul(q_mat_transpose(Q), Q)
    for i in range(n):
        for j in range(n):
            assert QtQ[i][j] == (Fraction(1) if i == j else Fraction(0))
    return Q


def q_orth(n):
    if n == 2:
        Q = [[Fraction(3, 5), Fraction(-4, 5)], [Fraction(4, 5), Fraction(3, 5)]]
    elif n == 3:
        Q = [
            [Fraction(2, 7), Fraction(-3, 7), Fraction(6, 7)],
            [Fraction(3, 7), Fraction(6, 7), Fraction(2, 7)],
            [Fraction(-6, 7), Fraction(2, 7), Fraction(3, 7)],
        ]
    elif n == 4:
        Q = q_householder([Fraction(1), Fraction(2), Fraction(3), Fraction(4)])
    elif n == 5:
        Q = q_householder([Fraction(1), Fraction(2), Fraction(3), Fraction(4), Fraction(5)])
    else:
        raise ValueError("Unsupported n")
    QtQ = q_mat_mul(q_mat_transpose(Q), Q)
    for i in range(n):
        for j in range(n):
            assert QtQ[i][j] == (Fraction(1) if i == j else Fraction(0))
    return Q


def q_hc_scalar(c, t):
    return Fraction(2) * (Fraction(1) + t + c * t / (t + Fraction(1))) / (Fraction(4) + c)


def q_hc_matrix(c, A, B):
    """Exact rational Kubo-Ando mean A sigma_c B = (2/(4+c))*(A + B + c*(A^{-1} + B^{-1})^{-1})."""
    Ainv, _ = q_mat_inv_and_det(A)
    Binv, _ = q_mat_inv_and_det(B)
    psum, _ = q_mat_inv_and_det(q_mat_add(Ainv, Binv))
    return q_mat_scale(Fraction(2) / (Fraction(4) + c), q_mat_add(q_mat_add(A, B), q_mat_scale(c, psum)))


def q_harm_matrix(A, B):
    """Exact rational harmonic mean A ! B = 2*(A^{-1} + B^{-1})^{-1}."""
    Ainv, _ = q_mat_inv_and_det(A)
    Binv, _ = q_mat_inv_and_det(B)
    psum, _ = q_mat_inv_and_det(q_mat_add(Ainv, Binv))
    return q_mat_scale(Fraction(2), psum)


# ---------------------------------------------------------------------------
# 2. FLINT-Arb certified eigensolver and Kubo-Ando matrix mean engine
# ---------------------------------------------------------------------------
def frac_to_arb(q):
    return arb(q.numerator) / arb(q.denominator)


def qmat_to_arb_mat(A):
    n = len(A)
    return arb_mat(n, n, [frac_to_arb(A[i][j]) for i in range(n) for j in range(n)])


def certified_sym_eig(M_arb):
    """Return certified real eigenvalues (ascending) and eigenvector matrix for symmetric SPD M_arb."""
    n = M_arb.nrows()
    M_acb = acb_mat(M_arb)
    vals, vecs = M_acb.eig(right=True)
    real_vals = []
    for v in vals:
        assert abs(v.imag) < arb(1) / arb(10**35), f"Imaginary part too large: {v}"
        rv = v.real
        assert rv > arb(0), f"Eigenvalue not strictly positive: {rv}"
        real_vals.append(rv)
    D = acb_mat(n, n)
    for i in range(n):
        D[i, i] = vals[i]
    res = M_acb * vecs - vecs * D
    for i in range(n):
        for j in range(n):
            assert abs(res[i, j]) < arb(1) / arb(10**30), f"Eigen residual too large: {res[i, j]}"
    order = sorted(range(n), key=lambda i: real_vals[i].mid())
    svals = [real_vals[i] for i in order]
    V_ord = acb_mat(n, n)
    for col_new, col_old in enumerate(order):
        for row in range(n):
            V_ord[row, col_new] = vecs[row, col_old]
    return svals, V_ord


def certified_sym_eigvals_asc(M_arb):
    svals, _ = certified_sym_eig(M_arb)
    for i in range(len(svals) - 1):
        assert not (svals[i] > svals[i + 1]), f"Order violation: {svals[i]} > {svals[i+1]}"
    return svals


def arb_kubo_ando(A_q, B_q, h_arb):
    """Certified FLINT-Arb computation of A sigma_h B for rational SPD A_q, B_q."""
    n = len(A_q)
    A = qmat_to_arb_mat(A_q)
    B = qmat_to_arb_mat(B_q)
    is_diag = all(A_q[i][j] == 0 for i in range(n) for j in range(n) if i != j)
    if is_diag:
        A12 = arb_mat(n, n)
        Am12 = arb_mat(n, n)
        for i in range(n):
            s = frac_to_arb(A_q[i][i]).sqrt()
            A12[i, i] = s
            Am12[i, i] = arb(1) / s
    else:
        va, Va = certified_sym_eig(A)
        Vainv = Va.inv()
        D12 = acb_mat(n, n)
        Dm12 = acb_mat(n, n)
        for i in range(n):
            D12[i, i] = acb(va[i].sqrt())
            Dm12[i, i] = acb(arb(1) / va[i].sqrt())
        A12_c = Va * D12 * Vainv
        Am12_c = Va * Dm12 * Vainv
        A12 = arb_mat(n, n, [A12_c[i, j].real for i in range(n) for j in range(n)])
        Am12 = arb_mat(n, n, [Am12_c[i, j].real for i in range(n) for j in range(n)])
    M = Am12 * B * Am12
    M = (M + M.transpose()) * (arb(1) / arb(2))
    vm, Vm = certified_sym_eig(M)
    Vminv = Vm.inv()
    Df = acb_mat(n, n)
    for i in range(n):
        Df[i, i] = acb(h_arb(vm[i]))
    fM_c = Vm * Df * Vminv
    for i in range(n):
        for j in range(n):
            assert abs(fM_c[i, j].imag) < arb(1) / arb(10**30)
    fM = arb_mat(n, n, [fM_c[i, j].real for i in range(n) for j in range(n)])
    S = A12 * fM * A12
    S = (S + S.transpose()) * (arb(1) / arb(2))
    return S


# Representing functions in FLINT-Arb (strictly zero-float)
def h_binom_half(t):
    return ((arb(1) + t.sqrt()) / arb(2)) ** 2


def h_op_p(p_num, p_den):
    p = arb(p_num) / arb(p_den)
    inv_p = arb(p_den) / arb(p_num)
    return lambda t: ((arb(1) + t ** p) / arb(2)) ** inv_p


def h_log_mean(t):
    if abs(t - arb(1)) < arb(1) / arb(10**20):
        d = t - arb(1)
        assert abs(d) < arb(1) / arb(10**15)
        return arb(1) + d / arb(2) - d * d / arb(12) + (d ** 3) / arb(24)
    return (t - arb(1)) / t.log()


def h_stolarsky_3_2(t):
    # Exact simplification of f_{3/2}(t) = (1/3)*(t^{3/2} - 1)/(t^{1/2} - 1) = (1 + sqrt(t) + t)/3
    return (arb(1) + t.sqrt() + t) / arb(3)


def h_wgeo(a_num, a_den):
    a = arb(a_num) / arb(a_den)
    return lambda t: t ** a


def h_rational_c(c_num, c_den=1):
    c = arb(c_num) / arb(c_den)
    return lambda t: arb(2) * (arb(1) + t + c * t / (t + arb(1))) / (arb(4) + c)


def h_harmonic(t):
    return arb(2) * t / (t + arb(1))


def arb_str(x, digits=12):
    return x.str(digits, radius=False)


# ---------------------------------------------------------------------------
# 3. Main Certification Suite
# ---------------------------------------------------------------------------
def main():
    audit = ast_zero_float_audit(__file__)
    assert audit == (0, 0, 0), f"AST zero-float audit failed: {audit}"
    print(f"AST_AUDIT={audit}")

    summary = {"ast_audit": list(audit)}

    # --- PART A: Exact algebraic curvature & witness identities in Q ---
    for c_num in range(0, 11):
        c = Fraction(c_num)
        for u_num in range(1, 10):
            u = Fraction(u_num, 2)
            lhs = 4 * (u + 1) * ((2 + c) * u + 2) - (2 * u + 2 + c) ** 2
            rhs = 4 * (1 + c) * (u - 1) ** 2 + (8 * c + 16) * (u - 1) + (4 - c) * (4 + c)
            assert lhs == rhs
            if c <= 4 and u >= 1:
                assert rhs >= 0
    print("PART_A1_CURVATURE_IDENTITY: EXACT_Q_PASS")

    witnesses_hc = {}
    for c_int in [5, 6, 8, 10]:
        c = Fraction(c_int)
        r = (c - Fraction(2)) / Fraction(2)
        assert r > 1
        prod_ratio = q_hc_scalar(c, Fraction(1) / r) * q_hc_scalar(c, r)
        expected_deficit = -((c - Fraction(4)) ** 3) / ((c - Fraction(2)) * ((c + Fraction(4)) ** 2))
        assert prod_ratio - Fraction(1) == expected_deficit
        assert prod_ratio < Fraction(1)
        for n in [2, 3, 4, 5]:
            ea = [r] + [Fraction(1)] * (n - 1)
            eb_aligned = [r] + [Fraction(1)] * (n - 1)
            eb_swapped = [Fraction(1), r] + [Fraction(1)] * (n - 2)
            A = q_diag(ea)
            B_al = q_diag(eb_aligned)
            B_sw = q_diag(eb_swapped)
            S_al = q_hc_matrix(c, A, B_al)
            S_sw = q_hc_matrix(c, A, B_sw)
            _, det_al = q_mat_inv_and_det(S_al)
            _, det_sw = q_mat_inv_and_det(S_sw)
            assert det_al == r
            assert det_sw == r * prod_ratio
            assert det_sw < det_al
        witnesses_hc[str(c_int)] = {
            "r": str(r),
            "h_r": str(q_hc_scalar(c, r)),
            "h_inv_r": str(q_hc_scalar(c, Fraction(1) / r)),
            "ratio": str(prod_ratio),
            "deficit": str(expected_deficit),
        }
    summary["hc_witnesses"] = witnesses_hc
    print("PART_A2_HC_EXACT_Q_WITNESSES:", json.dumps(witnesses_hc))

    harm_witnesses = {}
    for r_int in [2, 3, 4]:
        r = Fraction(r_int)
        ratio = Fraction(4) * r / ((r + 1) ** 2)
        assert ratio == Fraction(1) - ((r - 1) ** 2) / ((r + 1) ** 2)
        assert ratio < 1
        for n in [2, 3, 4]:
            A = q_diag([r] + [Fraction(1)] * (n - 1))
            B_al = q_diag([r] + [Fraction(1)] * (n - 1))
            B_sw = q_diag([Fraction(1), r] + [Fraction(1)] * (n - 2))
            _, d_al = q_mat_inv_and_det(q_harm_matrix(A, B_al))
            _, d_sw = q_mat_inv_and_det(q_harm_matrix(A, B_sw))
            assert d_sw / d_al == ratio
        harm_witnesses[str(r_int)] = str(ratio)
    summary["harmonic_witnesses"] = harm_witnesses
    print("PART_A3_HARMONIC_WITNESSES:", harm_witnesses)

    binom_32_3 = Fraction(3, 2) * (Fraction(3, 2) - 1) * (Fraction(3, 2) - 2) / Fraction(6)
    assert binom_32_3 == Fraction(-1, 16)
    summary["binom_32_3"] = str(binom_32_3)
    print("PART_A4_NON_GEODESIC_BINOM:", binom_32_3)

    # --- PART B: Certified Non-Commuting Verification of Theorem 1 ---
    spectra = {
        2: ([Fraction(9), Fraction(1)], [Fraction(4), Fraction(1)]),
        3: ([Fraction(16), Fraction(4), Fraction(1)], [Fraction(9), Fraction(3), Fraction(1)]),
        4: ([Fraction(25), Fraction(9), Fraction(4), Fraction(1)], [Fraction(16), Fraction(8), Fraction(2), Fraction(1)]),
        5: ([Fraction(36), Fraction(16), Fraction(9), Fraction(4), Fraction(1)], [Fraction(25), Fraction(12), Fraction(5), Fraction(2), Fraction(1)]),
    }

    gcv_means = [
        ("binom_half", h_binom_half),
        ("op_p_2_3", h_op_p(2, 3)),
        ("log_mean", h_log_mean),
        ("stolarsky_3_2", h_stolarsky_3_2),
        ("rational_c4", h_rational_c(4)),
    ]

    thm1_results = {}
    for mname, hf in gcv_means:
        thm1_results[mname] = {}
        for n in [2, 3, 4, 5]:
            ea, eb = spectra[n]
            Q = q_orth(n)
            A = q_diag(ea)
            B = q_mat_mul(q_mat_mul(Q, q_diag(eb)), q_mat_transpose(Q))
            if mname == "rational_c4":
                S_exact = q_hc_matrix(Fraction(4), A, B)
                S_arb = qmat_to_arb_mat(S_exact)
                S_spec = arb_kubo_ando(A, B, hf)
                for i in range(n):
                    for j in range(n):
                        assert abs(S_arb[i, j] - S_spec[i, j]) < arb(1) / arb(10**35)
                es = certified_sym_eigvals_asc(S_arb)
                _, det_exact_c4 = q_mat_inv_and_det(S_exact)
                det_prod_arb = arb(1)
                for ev in es:
                    det_prod_arb *= ev
                assert abs(det_prod_arb - frac_to_arb(det_exact_c4)) < arb(1) / arb(10**30)
            else:
                S_arb = arb_kubo_ando(A, B, hf)
                es = certified_sym_eigvals_asc(S_arb)
            ea_a = [frac_to_arb(x) for x in ea]
            eb_a = [frac_to_arb(x) for x in eb]
            e_du = sorted([ea_a[i] * hf(eb_a[n - 1 - i] / ea_a[i]) for i in range(n)], key=lambda x: x.mid())
            e_dd = sorted([ea_a[i] * hf(eb_a[i] / ea_a[i]) for i in range(n)], key=lambda x: x.mid())
            p_du, p_s, p_dd = arb(1), arb(1), arb(1)
            k_margins = {}
            for k in range(1, n + 1):
                p_du *= e_du[k - 1]
                p_s *= es[k - 1]
                p_dd *= e_dd[k - 1]
                assert p_du > p_s, f"LEFT fail {mname} n={n} k={k}: {p_du} vs {p_s}"
                assert p_s > p_dd, f"RIGHT fail {mname} n={n} k={k}: {p_s} vs {p_dd}"
                k_margins[str(k)] = {
                    "left_ratio": arb_str(p_du / p_s, 12),
                    "right_ratio": arb_str(p_s / p_dd, 12),
                }
            s_top, dd_top = arb(0), arb(0)
            for k in range(1, n + 1):
                s_top += es[n - k]
                dd_top += e_dd[n - k]
                assert dd_top > s_top, f"WEAK_SUB fail {mname} n={n} k={k}"
            thm1_results[mname][f"n={n}"] = k_margins
    summary["theorem1_noncommuting"] = thm1_results
    print("PART_B_THEOREM1_ALL_PASS (5 GCV means x n=2,3,4,5, strict certified margins)")

    # --- PART C: Certified Non-Commuting Verification of Theorem 2 & Corollary (#_alpha) ---
    gcc_means = [
        ("harmonic", h_harmonic),
        ("op_p_m1_2", h_op_p(-1, 2)),
        ("op_p_m2_3", h_op_p(-2, 3)),
        ("wgeo_1_4", h_wgeo(1, 4)),
    ]
    thm2_results = {}
    for mname, hf in gcc_means:
        thm2_results[mname] = {}
        for n in [2, 3, 4]:
            ea, eb = spectra[n]
            Q = q_orth(n)
            A = q_diag(ea)
            B = q_mat_mul(q_mat_mul(Q, q_diag(eb)), q_mat_transpose(Q))
            S_arb = arb_kubo_ando(A, B, hf)
            es = certified_sym_eigvals_asc(S_arb)
            ea_a = [frac_to_arb(x) for x in ea]
            eb_a = [frac_to_arb(x) for x in eb]
            e_du = sorted([ea_a[i] * hf(eb_a[n - 1 - i] / ea_a[i]) for i in range(n)], key=lambda x: x.mid())
            e_dd = sorted([ea_a[i] * hf(eb_a[i] / ea_a[i]) for i in range(n)], key=lambda x: x.mid())
            p_du, p_s, p_dd = arb(1), arb(1), arb(1)
            k_info = {}
            for k in range(1, n + 1):
                p_du *= e_du[n - k]
                p_s *= es[n - k]
                p_dd *= e_dd[n - k]
                if mname == "wgeo_1_4" and k == n:
                    assert abs(p_du - p_s) < arb(1) / arb(10**35)
                    assert abs(p_s - p_dd) < arb(1) / arb(10**35)
                else:
                    assert p_s > p_du, f"GCC LEFT fail {mname} n={n} k={k}"
                    assert p_dd > p_s, f"GCC RIGHT fail {mname} n={n} k={k}"
                k_info[str(k)] = {
                    "s_over_du": arb_str(p_s / p_du, 12),
                    "dd_over_s": arb_str(p_dd / p_s, 12),
                }
            if mname == "wgeo_1_4":
                b_du, b_s, b_dd = arb(1), arb(1), arb(1)
                for k in range(1, n):
                    b_du *= e_du[k - 1]
                    b_s *= es[k - 1]
                    b_dd *= e_dd[k - 1]
                    assert b_du > b_s and b_s > b_dd
            thm2_results[mname][f"n={n}"] = k_info
    summary["theorem2_noncommuting"] = thm2_results
    print("PART_C_THEOREM2_AND_WGEO_FULL_LOGMAJ_ALL_PASS")

    # --- PART D: Certified Non-Commuting Verification of Theorem 3 ---
    unit_spectra = {
        2: ([Fraction(4, 5), Fraction(1, 5)], [Fraction(7, 10), Fraction(1, 10)]),
        3: ([Fraction(9, 10), Fraction(1, 2), Fraction(1, 10)], [Fraction(4, 5), Fraction(2, 5), Fraction(1, 5)]),
        4: ([Fraction(9, 10), Fraction(3, 5), Fraction(3, 10), Fraction(1, 10)], [Fraction(4, 5), Fraction(7, 10), Fraction(2, 5), Fraction(1, 5)]),
    }
    phis = [
        ("t_over_1pt", lambda t: t / (arb(1) + t)),
        ("log_1pt", lambda t: (arb(1) + t).log()),
        ("t_1mt", lambda t: t * (arb(1) - t)),
        ("sin_pi_t", lambda t: (arb.pi() * t).sin()),
    ]
    thm3_means = [
        ("op_p_2_3", h_op_p(2, 3)),
        ("rational_c4", h_rational_c(4)),
    ]
    thm3_results = {}
    for mname, hf in thm3_means:
        thm3_results[mname] = {}
        for pname, phi in phis:
            thm3_results[mname][pname] = {}
            for n in [2, 3, 4]:
                ea, eb = unit_spectra[n]
                Q = q_orth(n)
                A = q_diag(ea)
                B = q_mat_mul(q_mat_mul(Q, q_diag(eb)), q_mat_transpose(Q))
                S_arb = arb_kubo_ando(A, B, hf)
                es = certified_sym_eigvals_asc(S_arb)
                ea_a = [frac_to_arb(x) for x in ea]
                eb_a = [frac_to_arb(x) for x in eb]
                pa = [phi(x) for x in ea_a]
                pb = [phi(x) for x in eb_a]
                ps = [phi(x) for x in es]
                inv_n = arb(1) / arb(n)
                da, db, ds = arb(1), arb(1), arb(1)
                for i in range(n):
                    da *= pa[i]
                    db *= pb[i]
                    ds *= ps[i]
                da, db, ds = da ** inv_n, db ** inv_n, ds ** inv_n
                rhs_det = da * hf(db / da)
                assert ds > rhs_det, f"Thm3 det fail {mname} {pname} n={n}"
                m1a = arb(1) / sum((arb(1) / x for x in pa), arb(0))
                m1b = arb(1) / sum((arb(1) / x for x in pb), arb(0))
                m1s = arb(1) / sum((arb(1) / x for x in ps), arb(0))
                rhs_m1 = m1a * hf(m1b / m1a)
                assert m1s > rhs_m1, f"Thm3 m1 fail {mname} {pname} n={n}"
                m2a = (sum((arb(1) / (x * x) for x in pa), arb(0))) ** (arb(-1) / arb(2))
                m2b = (sum((arb(1) / (x * x) for x in pb), arb(0))) ** (arb(-1) / arb(2))
                m2s = (sum((arb(1) / (x * x) for x in ps), arb(0))) ** (arb(-1) / arb(2))
                rhs_m2 = m2a * hf(m2b / m2a)
                assert m2s > rhs_m2, f"Thm3 m2 fail {mname} {pname} n={n}"
                pa_inv = sorted([arb(1) / x for x in pa], key=lambda z: z.mid(), reverse=True)
                pb_inv = sorted([arb(1) / x for x in pb], key=lambda z: z.mid(), reverse=True)
                ps_inv = sorted([arb(1) / x for x in ps], key=lambda z: z.mid(), reverse=True)
                kf_a = arb(1) / (pa_inv[0] + pa_inv[1])
                kf_b = arb(1) / (pb_inv[0] + pb_inv[1])
                kf_s = arb(1) / (ps_inv[0] + ps_inv[1])
                rhs_kf = kf_a * hf(kf_b / kf_a)
                assert kf_s > rhs_kf, f"Thm3 KyFan fail {mname} {pname} n={n}"
                thm3_results[mname][pname][f"n={n}"] = {
                    "det_ratio": arb_str(ds / rhs_det, 12),
                    "m1_ratio": arb_str(m1s / rhs_m1, 12),
                    "m2_ratio": arb_str(m2s / rhs_m2, 12),
                    "kf2_ratio": arb_str(kf_s / rhs_kf, 12),
                }
    summary["theorem3_noncommuting"] = thm3_results
    print("PART_D_THEOREM3_DOUBLY_CONCAVE_ALL_PASS (non-geodesic GCV x monotone+non-monotone phi x 4 derived anti-norms)")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cert_summary.json")
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, sort_keys=True)
    print(f"CERT_SUMMARY_WRITTEN={out_path}")
    print("ZERO_FLOAT_ALL_PASS")


if __name__ == "__main__":
    main()
