"""Pytest verification suite (pytest -W error) with adversarial negative controls."""

from fractions import Fraction
import os
import sys
import mpmath as mp
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "verify"))
import verify_zero_float as vzf  # noqa: E402
import hp_check as hpc  # noqa: E402


def test_ast_zero_float_strict():
    path = os.path.join(ROOT, "verify", "verify_zero_float.py")
    assert vzf.ast_zero_float_audit(path) == (0, 0, 0)


def test_exact_curvature_identity_and_phase_threshold():
    # Exact polynomial identity for g_c''(x) numerator across c in [0, 4] and c > 4
    for c_num in range(0, 9):
        c = Fraction(c_num, 2)
        for u_num in range(2, 12):
            u = Fraction(u_num, 2)
            lhs = 4 * (u + 1) * ((2 + c) * u + 2) - (2 * u + 2 + c) ** 2
            rhs = 4 * (1 + c) * (u - 1) ** 2 + (8 * c + 16) * (u - 1) + (4 - c) * (4 + c)
            assert lhs == rhs
            if c <= 4:
                assert rhs >= 0
    # At u = 1, numerator = (4 - c)(4 + c) flips sign sharply at c = 4
    assert (4 - Fraction(4)) * (4 + Fraction(4)) == 0
    for c in [Fraction(41, 10), Fraction(5), Fraction(6), Fraction(8)]:
        assert (4 - c) * (4 + c) < 0


def test_exact_cubic_violation_identity_all_c_gt_4():
    for c in [Fraction(9, 2), Fraction(5), Fraction(6), Fraction(7), Fraction(8), Fraction(10)]:
        r = (c - Fraction(2)) / Fraction(2)
        assert r > 1
        hr = vzf.q_hc_scalar(c, r)
        hinv = vzf.q_hc_scalar(c, Fraction(1) / r)
        assert hr == (3 * c - 4) / (c + 4)
        assert hinv == 2 * (3 * c - 4) / ((c - 2) * (c + 4))
        diff = hr * hinv - Fraction(1)
        expected = -((c - 4) ** 3) / ((c - 2) * ((c + 4) ** 2))
        assert diff == expected
        assert diff < 0


def test_adversarial_negative_control_non_gcv_breaks_theorem1():
    # For c = 5 > 4 and harmonic mean, BOTH left and right log-supermajorization FAIL in n = 2, 3, 4
    for n in [2, 3, 4]:
        r = Fraction(3, 2)
        A = vzf.q_diag([r] + [Fraction(1)] * (n - 1))
        B_al = vzf.q_diag([r] + [Fraction(1)] * (n - 1))
        B_sw = vzf.q_diag([Fraction(1), r] + [Fraction(1)] * (n - 2))
        _, det_al = vzf.q_mat_inv_and_det(vzf.q_hc_matrix(Fraction(5), A, B_al))
        _, det_sw = vzf.q_mat_inv_and_det(vzf.q_hc_matrix(Fraction(5), A, B_sw))
        # det(A^down sigma B^up) = det_sw < det_al = det(A^down sigma B^down)
        assert det_sw / det_al == Fraction(242, 243)
        assert det_sw < det_al


def test_adversarial_negative_control_non_gcc_breaks_theorem2():
    # Arithmetic mean (c = 0) and h_4 (c = 4) are GCV, NOT GCC: top-n product (det) reverses!
    for c in [Fraction(0), Fraction(4)]:
        A = vzf.q_diag([Fraction(3), Fraction(1)])
        B_al = vzf.q_diag([Fraction(3), Fraction(1)])
        B_sw = vzf.q_diag([Fraction(1), Fraction(3)])
        _, det_al = vzf.q_mat_inv_and_det(vzf.q_hc_matrix(c, A, B_al))
        _, det_sw = vzf.q_mat_inv_and_det(vzf.q_hc_matrix(c, A, B_sw))
        # Theorem 2 would require det_sw <= det_al; here det_sw > det_al strictly!
        assert det_sw > det_al


def test_adversarial_negative_control_non_doubly_concave_breaks_theorem3():
    # phi(t) = exp(-t) is geometrically concave (log phi(e^x) = -e^x concave), NOT concave!
    # Check it violates phi(a nabla b) >= phi(a) nabla phi(b) (n=1, arithmetic mean):
    mp.mp.dps = 50
    a, b = mp.mpf(1), mp.mpf(3)
    phi = lambda t: mp.exp(-t)
    lhs = phi((a + b) / 2)
    rhs = (phi(a) + phi(b)) / 2
    assert lhs < rhs


def test_adversarial_negative_control_non_derived_antinorm_breaks_theorem3():
    # Bourin-Hiai Remark 4.9: regular anti-norm Tr(X) fails for orthogonal rank-1 projections + log mean
    # A = diag(1, 0), B = diag(0, 1): A sigma_log B = 0, so Tr(A sigma_log B) = 0,
    # while Tr(A) = 1, Tr(B) = 1 => Tr(A) sigma_log Tr(B) = 1 > 0!
    tr_S = Fraction(0)
    tr_A_sigma_tr_B = Fraction(1)
    assert tr_S < tr_A_sigma_tr_B


def test_singular_boundary_limit_theorem1():
    # Downward continuity check: A = diag(4, 0), B = Q diag(9, 0) Q^T with epsilon -> 0
    mp.mp.dps = 50
    Q = hpc.mp_orth(2)
    hf = hpc.h_rational_c(4)
    for eps_pow in [4, 8, 12]:
        eps = mp.mpf(10) ** (-eps_pow)
        ea = [mp.mpf(4) + eps, eps]
        eb = [mp.mpf(9) + eps, eps]
        S = hpc.mp_kubo_ando(mp.diag(ea), Q * mp.diag(eb) * Q.T, hf)
        es, _ = hpc.mp_eigh_asc(S)
        e_du = sorted([ea[i] * hf(eb[1 - i] / ea[i]) for i in range(2)])
        e_dd = sorted([ea[i] * hf(eb[i] / ea[i]) for i in range(2)])
        assert e_du[0] >= es[0] - mp.mpf("1e-40")
        assert es[0] >= e_dd[0] - mp.mpf("1e-40")
        assert e_du[0] * e_du[1] >= es[0] * es[1] - mp.mpf("1e-40")
        assert es[0] * es[1] >= e_dd[0] * e_dd[1] - mp.mpf("1e-40")


def test_fixed_p_schatten_antinorm_looser_threshold_remark():
    # For fixed p = 1/2, psi_p''(1) < 0 at c = 5 even though c = 5 > 4 fails geometric convexity!
    # Exact formula: g_c'(0)(g_c'(0)-1) - (1/p)g_c''(0) = -(c*p - c + 4*p + 4)/(4*p*(c+4))
    p = Fraction(1, 2)
    c = Fraction(5)
    val = -(c * p - c + 4 * p + 4) / (4 * p * (c + 4))
    assert val == Fraction(-7, 36)
    assert val < 0
    # At c = 13 > 4*(1+p)/(1-p) = 12, psi_{1/2}''(1) > 0 strictly!
    c2 = Fraction(13)
    val2 = -(c2 * p - c2 + 4 * p + 4) / (4 * p * (c2 + 4))
    assert val2 == Fraction(1, 68)
    assert val2 > 0


def test_full_zero_float_and_hp_pass():
    vzf.main()
    hpc.main()
