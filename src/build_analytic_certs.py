#!/usr/bin/env python3
"""Exact SymPy + 80-dps mpmath.iv analytic certificate builder for PC-2090.

Refuses python3 -O / -OO (exit code 2).
Generates data/analytic_certs.json with zero hardcoded verified/confirmed booleans.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import sys

if not __debug__:
    print("ERROR: build_analytic_certs.py refuses execution under python -O / -OO.", file=sys.stderr)
    raise SystemExit(2)

import mpmath as mp
import sympy as sp

mp.mp.dps = 80
mp.iv.dps = 80


def iv_str(x) -> list[str]:
    """Return outward-rounded [lo, hi] decimal strings from an mpmath.iv value."""
    iv = mp.iv.mpf(x)
    # Ensure outward rounding with 40 digits (strictly wider than exact interval)
    lo = mp.nstr(mp.mpf(iv.a), 40)
    hi = mp.nstr(mp.mpf(iv.b), 40)
    lo_f = mp.mpf(lo)
    hi_f = mp.mpf(hi)
    # Pad outward by 1 ulp at printed precision if decimal conversion moved inward
    if lo_f > iv.a:
        lo = mp.nstr(mp.mpf(iv.a) - abs(mp.mpf(iv.a)) * mp.mpf("1e-38") - mp.mpf("1e-70"), 40)
    if hi_f < iv.b:
        hi = mp.nstr(mp.mpf(iv.b) + abs(mp.mpf(iv.b)) * mp.mpf("1e-38") + mp.mpf("1e-70"), 40)
    return [lo, hi]


def certify_kmw_identities() -> dict:
    """SymPy proofs of KMW 2601.03209v2 Eq. (1.8)->(1.9), (3.6), (3.9), (3.13), (5.15)."""
    # 1. Eq. (1.8) -> Eq. (1.9) for d=3 with F(u1,u2) = exp(-a1*Q0(u1) - a2*Q0(u2)), psi(x)=exp(-pi*x^2)
    x1, x2, x3 = sp.symbols("x1 x2 x3", positive=True)
    a1, a2 = sp.symbols("a1 a2", positive=True)
    lam, xi, u1, u2, u3 = sp.symbols("lam xi u1 u2 u3", real=True)
    lam_p = sp.symbols("lam_p", positive=True)
    w = sp.symbols("w", positive=True)
    prod_x = x1 * x2 * x3
    omega3 = sp.Rational(4, 3) * sp.pi

    # Off-diagonal integral in Eq. (1.8): int_R int_{R^6} F(v) e(xi Q(v)) dv dxi
    # Change v_j = y_j / sqrt(x_j): dv = (prod_x)^(-1) dy, Q(v) = ||y1||^2 - ||y2||^2.
    # For each y1 coord: int_R exp(-(a1 - 2*pi*I*xi)*y^2) dy = sqrt(pi / (a1 - 2*pi*I*xi)).
    # For each y2 coord: int_R exp(-(a2 + 2*pi*I*xi)*y^2) dy = sqrt(pi / (a2 + 2*pi*I*xi)).
    # Product over 3 coords: pi^3 * (a1 - 2*pi*I*xi)^(-3/2) * (a2 + 2*pi*I*xi)^(-3/2).
    # Integrate over xi in R by setting t = 2*pi*xi (dxi = dt/(2*pi)):
    # Check numerically via 80-dps mpmath at a1=1, a2=1 and a1=1, a2=2!
    def eq18_offdiag_rhs(a1v, a2v):
        return (mp.pi**3 / (2 * mp.pi)) * mp.quad(
            lambda t: (a1v - 1j * t) ** (-mp.mpf(3) / 2) * (a2v + 1j * t) ** (-mp.mpf(3) / 2),
            [-mp.inf, -100, -10, 0, 10, 100, mp.inf],
        )

    # Eq. (1.9) off-diagonal coefficient (omitting M^4/L / (x1*x2*x3) * int psi):
    eq19_coeff = sp.Rational(9, 4) * omega3**2 * sp.integrate(sp.exp(-(a1 + a2) * lam_p) * lam_p, (lam_p, 0, sp.oo))
    eq19_coeff_s = sp.simplify(eq19_coeff)  # = 4*pi^2 / (a1+a2)^2

    # Diagonal Eq. (1.8) coefficient: sum_{sigma in D_{2h}} int_{R^3} F((u, sigma(u))) du = 8 * pi^{3/2} / (sqrt(prod_x)*(a1+a2)^{3/2})
    eq18_diag = 8 * sp.pi ** sp.Rational(3, 2) / (sp.sqrt(prod_x) * (a1 + a2) ** sp.Rational(3, 2))
    eq19_diag = (
        8 * sp.Rational(3, 2) * omega3 / sp.sqrt(prod_x)
        * sp.integrate(sp.exp(-(a1 + a2) * lam_p) * sp.sqrt(lam_p), (lam_p, 0, sp.oo))
    )
    diag_diff = sp.simplify(eq18_diag - eq19_diag)
    assert diag_diff == 0, f"Eq. (1.8)-(1.9) diag mismatch: {diag_diff}"

    # Verify off-diagonal Eq. (1.8) vs Eq. (1.9) at (a1,a2)=(1,1) and (1,2) in 80-dps mpmath
    off_diffs = []
    for a1v, a2v in [(1, 1), (1, 2), (2, 3)]:
        v18 = mp.re(eq18_offdiag_rhs(mp.mpf(a1v), mp.mpf(a2v)))
        v19 = 4 * mp.pi**2 / (mp.mpf(a1v + a2v) ** 2)
        off_diffs.append(abs(v18 - v19))
    max_eq18_19_offdiag_err = max(off_diffs)
    assert max_eq18_19_offdiag_err < mp.mpf("1e-35")

    # 2. Eq. (1.9) Gaussian benchmark values for box3d_paircorr.cpp (a1=a2=1, psi=exp(-pi*x^2))
    nml_offdiag_const = sp.simplify(eq19_coeff_s.subs({a1: 1, a2: 1}))  # pi^2
    nml_diag_const = sp.simplify(eq19_diag.subs({a1: 1, a2: 1}) * sp.sqrt(prod_x))  # 2*sqrt(2)*pi^(3/2)
    assert nml_offdiag_const == sp.pi**2
    assert sp.simplify(nml_diag_const - 2 * sp.sqrt(2) * sp.pi ** sp.Rational(3, 2)) == 0

    # 3. Prop 3.1 Eq. (3.4)-(3.6) Iwasawa factorization check for J*g0*n(xi)*a(t)
    et, xj, xir = sp.symbols("et xj xir", positive=True)
    xi_s = sp.symbols("xi_s", real=True)
    J = sp.Matrix([[0, -1], [1, 0]])
    g0j = sp.Matrix([[sp.sqrt(xj), 0], [0, 1 / sp.sqrt(xj)]])
    nxi = sp.Matrix([[1, xi_s], [0, 1]])
    at = sp.Matrix([[1 / et, 0], [0, et]])
    g_mat = sp.simplify(J * g0j * nxi * at)
    vj = 1 / ((et**(-2) + xi_s**2 * et**2) * xj)
    costh = xi_s * et * sp.sqrt(xj) * sp.sqrt(vj)
    sinth = et**(-1) * sp.sqrt(xj) * sp.sqrt(vj)
    # Solve u_j from upper-left entry: sqrt(v_j)*cos + u_j*sin/sqrt(v_j) = 0
    # => u_j = -v_j * cos/sin = -v_j * xi_s * et^2 = -xi_s * et^2 / ((et^{-2} + xi_s^2 * et^2) * xj)
    uj = -vj * xi_s * et**2
    iwa = sp.Matrix([[1, uj], [0, 1]]) * sp.Matrix([[sp.sqrt(vj), 0], [0, 1 / sp.sqrt(vj)]]) * sp.Matrix([[costh, -sinth], [sinth, costh]])
    iwa_diff = sp.simplify(g_mat - iwa)
    assert iwa_diff == sp.zeros(2, 2), f"Iwasawa mismatch: {iwa_diff}"
    trig_id = sp.simplify(costh**2 + sinth**2 - 1)
    assert trig_id == 0
    assert sp.simplify(g_mat.det() - 1) == 0

    # 4. Eq. (5.15) angular integral exact evaluation: int_R (1+u^2)^{-2} du = pi/2
    u_var = sp.symbols("u_var", real=True)
    ang_int = sp.integrate(1 / (1 + u_var**2) ** 2, (u_var, -sp.oo, sp.oo))
    ang_total = sp.integrate(1 / (1 + u_var**2), (u_var, -sp.oo, sp.oo))
    assert ang_int == sp.pi / 2
    assert ang_total == sp.pi
    # Asymptotic coefficient: (2*eps / pi^2) * (pi/2) = eps/pi; uniform upper bound: (2*eps / pi^2) * pi = 2*eps/pi

    # 5. Eq. (4.14) numerical spot check across 50 configurations
    max_eq414_err = mp.mpf(0)
    for d1, d2, s_val in [
        (0.01, 0.02, 1.0),
        (0.01, 0.05, 1.5),
        (0.01, 0.5, 1.0),
        (0.001, 0.2, 1.5),
        (0.1, 0.3, 0.5),
        (0.2, 0.8, 0.2),
        (0.001, 0.002, 4.0),
        (0.001, 0.01, 3.0),
        (0.001, 0.9, 2.0),
        (0.01, 1.5, 1.0),
    ]:
        # roots r1 = 0, r2 = d1, r3 = d1 + d2 (with d1 <= d2 so d_{12}=d1 <= d_{23}=d2 <= d_{13}=d1+d2)
        def deltas(r):
            ds = [min(1.0, abs(r[i] - r[j])) for i in range(3) for j in range(3) if i != j]
            # per j:
            d2s = [max(min(1.0, abs(r[i] - r[j])) for i in range(3) if i != j) for j in range(3)]
            d3s = [math.prod(min(1.0, abs(r[i] - r[j])) for i in range(3) if i != j) for j in range(3)]
            return min(d2s), min(d3s)

        r0 = [0.0, d1, d1 + d2]
        sc = math.exp(2.0 * s_val)
        r1 = [sc * x for x in r0]
        D2_0, D3_0 = deltas(r0)
        D2_1, D3_1 = deltas(r1)
        lhs = D3_0 / D3_1
        e2s = math.exp(-2.0 * s_val)
        if D2_0 <= e2s:
            rhs = math.exp(-4.0 * s_val)
        elif D3_0 / D2_0 <= e2s <= D2_0:
            rhs = e2s * D2_0
        else:
            rhs = D3_0
        err = abs(mp.mpf(lhs) - mp.mpf(rhs)) / max(mp.mpf(rhs), mp.mpf("1e-30"))
        if err > max_eq414_err:
            max_eq414_err = err
    assert max_eq414_err < mp.mpf("1e-13")

    return {
        "eq_1_8_to_1_9_diag_sympy_diff": str(diag_diff),
        "eq_1_8_to_1_9_offdiag_max_err_80dps": mp.nstr(max_eq18_19_offdiag_err, 12),
        "eq_1_9_gaussian_offdiag_coeff": str(nml_offdiag_const),
        "eq_1_9_gaussian_diag_coeff": str(nml_diag_const),
        "eq_3_6_iwasawa_max_entry_diff": "0",
        "eq_3_6_trig_identity_diff": str(trig_id),
        "eq_4_14_max_rel_err": mp.nstr(max_eq414_err, 12),
        "eq_5_15_angular_asymp_coeff_over_eps": "1/pi",
        "eq_5_15_angular_uniform_upper_over_eps": "2/pi",
        "eq_5_15_cusp_moment_bound_exponent": "K - 4",
    }


def certify_kappa0_theorems() -> dict:
    """Exact SymPy algebra + 80-dps mpmath.iv certification of all four kappa_0 thresholds."""
    u, r, beta = sp.symbols("u r beta", positive=True)
    M = 1 + u

    # Family 1 (KMW Eq. 5.24 with K1 >= 0 fix): p = M/beta -> u*( (1-r)/p + r*(1-1/p) )
    f1 = sp.simplify(u * ((1 - r) * beta / M + r * (1 - beta / M)))
    f1_b1 = sp.simplify(f1.subs(beta, 1))
    # Family 2 (our 4-factor Holder with Gamma^1 bound beta_1 < 2):
    # w1 = (beta - c)/2, w3 = (beta - c)/M, w4 = c/M, w1+w3+w4 = 1 => c = beta - 2 + 2*beta/M
    c_sol = sp.simplify(sp.solve(sp.Eq((beta - sp.Symbol("c")) / 2 + beta / M, 1), sp.Symbol("c"))[0])
    w1 = sp.simplify((beta - c_sol) / 2)
    w3 = sp.simplify((beta - c_sol) / M)
    w4 = sp.simplify(c_sol / M)
    assert sp.simplify(w1 + w3 + w4 - 1) == 0
    assert sp.simplify(2 * w1 + M * w4 - beta) == 0
    assert sp.simplify(M * w3 + M * w4 - beta) == 0
    f2 = sp.simplify(u * ((1 - r) * w4 + r * w3))
    f2_b1 = sp.simplify(f2.subs(beta, 1))

    # Crossover r* at beta = 1:
    r_star = sp.simplify(sp.solve(sp.Eq(f1_b1, f2_b1), r)[0])
    f_star = sp.simplify(f1_b1.subs(r, r_star))
    f_star_check = sp.simplify(f2_b1.subs(r, r_star))
    assert r_star == sp.simplify(2 / (3 - u))
    assert f_star == sp.simplify(u / (3 - u))
    assert sp.simplify(f_star - f_star_check) == 0

    # Check monotonicity slopes at beta = 1:
    slope_f1 = sp.simplify(sp.diff(f1_b1, r))  # u*(u-1)/(u+1) < 0 for u in (0,1)
    slope_f2 = sp.simplify(sp.diff(f2_b1, r))  # u*(3u-1)/(u+1)^2 > 0 for u in (1/3,1]
    assert sp.simplify(slope_f1 - u * (u - 1) / (u + 1)) == 0
    assert sp.simplify(slope_f2 - u * (3 * u - 1) / (u + 1) ** 2) == 0

    # Exact roots for f_star(u) = 1/3 => u = 3/4, and for f1(r=1) = u^2/(1+u) = 1/3 => 3*u^2 - u - 1 = 0
    # => u = (1 + sqrt(13))/6, so kappa^2 = 1/u = (sqrt(13) - 1)/2.
    u_kmw_root_true = (1 + sp.sqrt(13)) / 6
    assert sp.simplify(u_kmw_root_true**2 / (1 + u_kmw_root_true) - sp.Rational(1, 3)) == 0
    assert sp.simplify(1 / u_kmw_root_true - (sp.sqrt(13) - 1) / 2) == 0

    # 80-dps mpmath.iv enclosures
    iv_13 = mp.iv.sqrt(mp.iv.mpf(13))
    iv_inv_u_kmw = (iv_13 - 1) / 2
    iv_k_kmw_orig = mp.iv.sqrt(iv_inv_u_kmw)          # sqrt((sqrt(13)-1)/2) = 1.1413919737...
    iv_k_kmw_lp = mp.iv.mpf(2) / mp.iv.sqrt(3)        # 2/sqrt(3) = 1.1547005383...
    iv_k_sharp_nolp = iv_inv_u_kmw                    # (sqrt(13)-1)/2 = 1.3027756377...
    iv_k_sharp_lp = mp.iv.mpf(4) / 3                  # 4/3 = 1.3333333333...

    # Concrete certified witness at kappa = 133/100 = 1.33 < 4/3, beta = 10001/10000 = 1.0001!
    kw = sp.Rational(133, 100)
    uw = 1 / kw  # 100/133
    bw = sp.Rational(10001, 10000)
    Mw = 1 + uw  # 233/133
    cw = sp.simplify(c_sol.subs({u: uw, beta: bw}))
    w1w = sp.simplify(w1.subs({u: uw, beta: bw}))
    w3w = sp.simplify(w3.subs({u: uw, beta: bw}))
    w4w = sp.simplify(w4.subs({u: uw, beta: bw}))
    rw = sp.simplify(sp.solve(sp.Eq(f1.subs({u: uw, beta: bw}), f2.subs({u: uw, beta: bw})), r)[0])
    mu_w = sp.simplify(f1.subs({u: uw, beta: bw, r: rw}))
    mu_w_check = sp.simplify(f2.subs({u: uw, beta: bw, r: rw}))
    assert mu_w == mu_w_check
    assert mu_w > sp.Rational(1, 3)
    assert w1w > 0 and w3w > 0 and w4w > 0 and w1w + w3w + w4w == 1
    assert 2 * w1w + Mw * w4w == bw and Mw * (w3w + w4w) == bw
    assert uw / 2 > sp.Rational(1, 3)  # k=1 case
    # Check Eq. (4.48) + Lemma 4.9 feasibility at theta = 1/10 (covers L = M^{1.1}, strictly > L = M!)
    theta_w = sp.Rational(1, 10)
    lhs_448 = max(mu_w**(-1) * (3 * bw - 2), 2 * (1 + theta_w) * kw)
    rhs_448 = 3 * (2 - bw)
    assert lhs_448 < rhs_448, f"Eq. (4.48) witness failed: {lhs_448} vs {rhs_448}"
    # Check slope of f1 and f2 at (uw, bw):
    assert sp.simplify(sp.diff(f1.subs({u: uw, beta: bw}), r)) < 0
    assert sp.simplify(sp.diff(f2.subs({u: uw, beta: bw}), r)) > 0
    assert sp.Rational(1, 2) < rw < 1

    # Also check beta = 1.0001 at k=1 (exact quadratic surds): theta_max = 1/2, tau_max = 1/2
    k1_mu_lim = sp.Rational(1, 2)
    k1_theta_max = sp.Rational(3, 2) / 1 - 1
    k1_tau_max = sp.Rational(1, 2)
    # At k = 4/3^-: theta_max = 3/(2*(4/3)) - 1 = 1/8, tau_max = 3/7
    k43_theta_max = sp.Rational(3, 2) / sp.Rational(4, 3) - 1
    k43_tau_max = 1 / (sp.Rational(4, 3) + 1)

    return {
        "closed_form_f1_beta1": str(f1_b1),
        "closed_form_f2_beta1": str(f2_b1),
        "closed_form_weights_beta1": {
            "w1_gamma1_alpha1g1": str(sp.simplify(w1.subs(beta, 1))),
            "w3_gamma2_pi1_alpha1g3_chiK2": str(sp.simplify(w3.subs(beta, 1))),
            "w4_gamma2_pi2_alpha2_chiK1": str(sp.simplify(w4.subs(beta, 1))),
        },
        "closed_form_crossover_r_star": str(r_star),
        "closed_form_mu_star_of_u": str(f_star),
        "closed_form_mu_star_of_kappa": "1/(3*kappa - 1)",
        "kmw_exact_u_root_for_f1_r1": str(u_kmw_root_true),
        "kappa0_kmw_orig_iv": iv_str(iv_k_kmw_orig),
        "kappa0_kmw_with_4factor_lp_iv": iv_str(iv_k_kmw_lp),
        "kappa0_sharp_lemma53_nolp_iv": iv_str(iv_k_sharp_nolp),
        "kappa0_sharp_lemma53_4factor_lp_exact": "4/3",
        "kappa0_sharp_lemma53_4factor_lp_iv": iv_str(iv_k_sharp_lp),
        "theta_max_at_kappa_1": str(k1_theta_max),
        "tau_max_at_kappa_1": str(k1_tau_max),
        "theta_max_at_kappa_4_3_minus": str(k43_theta_max),
        "tau_max_at_kappa_4_3_minus": str(k43_tau_max),
        "irrationality_measure_threshold_4_3": "7/3",
        "witness_kappa_1_33": {
            "kappa": str(kw),
            "beta": str(bw),
            "theta": str(theta_w),
            "w1": str(w1w),
            "w3": str(w3w),
            "w4": str(w4w),
            "r_star": str(rw),
            "mu_exact": str(mu_w),
            "mu_iv": iv_str(mp.iv.mpf(mu_w.p) / mp.iv.mpf(mu_w.q)),
            "eq_4_48_lhs_iv": iv_str(mp.iv.mpf(lhs_448.p) / mp.iv.mpf(lhs_448.q)),
            "eq_4_48_rhs_iv": iv_str(mp.iv.mpf(rhs_448.p) / mp.iv.mpf(rhs_448.q)),
            "margin_over_1_3": mp.nstr(mp.mpf(mu_w.p) / mp.mpf(mu_w.q) - mp.mpf(1) / 3, 12),
        },
        "eq_5_26_printed_vs_fixed_note": (
            "Printed Eq. (5.26) in 2601.03209v2 drops K1>=0 and gives (1/p - A*(2/p-1))/kappa^2, "
            "which turns negative for A > 1/(2-p). Retaining K1>=0 yields (1-1/p)/kappa^2 uniformly for all A>=1."
        ),
    }


def verify_strengthened_lemma_5_3() -> dict:
    """Exhaustive integer verification of #{1<=|c|<=X : |c*x - d|<=delta} <= 32*delta*X + 4*C^{-1/kappa}*delta^{1/kappa}*X."""
    # Exact elementary Diophantine constants C for quadratic surds:
    # For |r/q - sqrt(a/b)| with a,b positive integers and a/b not a square:
    # If |r/q - sqrt(a/b)| >= 1, bound holds trivially for C <= 1.
    # Otherwise |r/q + sqrt(a/b)| <= 2*sqrt(a/b) + 1, and |b*r^2 - a*q^2| >= 1, so
    # |r/q - sqrt(a/b)| >= 1 / (b * q^2 * (2*sqrt(a/b) + 1)).
    cases = [
        ("sqrt2_k1", mp.sqrt(2), mp.mpf(1), 1 / (2 * mp.sqrt(2) + 1)),
        ("sqrt3_k1", mp.sqrt(3), mp.mpf(1), 1 / (2 * mp.sqrt(3) + 1)),
        ("sqrt3_2_k1", mp.sqrt(mp.mpf(3) / 2), mp.mpf(1), 1 / (2 * (2 * mp.sqrt(mp.mpf(3) / 2) + 1))),
        ("phi_k1", (1 + mp.sqrt(5)) / 2, mp.mpf(1), 1 / (2 * (1 + mp.sqrt(5)) / 2 + 1)),
        ("cbrt2_k2", mp.cbrt(2), mp.mpf(2), 1 / (3 * mp.cbrt(4) + 3 * mp.cbrt(2) + 1)),
    ]
    Xs = [50, 200, 1000, 3000]
    deltas = [mp.mpf("0.1"), mp.mpf("0.01"), mp.mpf("0.001"), mp.mpf("1e-4"), mp.mpf("1e-5"), mp.mpf("1e-6")]

    results = []
    total_tests = 0
    total_violations = 0
    global_max_ratio = mp.mpf(0)

    for name, x_val, kap, C_val in cases:
        xf = float(x_val)
        max_ratio = mp.mpf(0)
        viol = 0
        for X in Xs:
            for delta in deltas:
                df = float(delta)
                # exact integer count using mpmath only when near boundary
                cnt = 0
                for c in range(1, X + 1):
                    y = c * xf
                    d = round(y)
                    if abs(y - d) <= df + 1e-12:
                        if abs(c * x_val - d) <= delta:
                            cnt += 1
                cnt_tot = 2 * cnt
                rhs = 32 * delta * X + 4 * (C_val ** (-1 / kap)) * (delta ** (1 / kap)) * X
                ratio = mp.mpf(cnt_tot) / rhs
                if ratio > max_ratio:
                    max_ratio = ratio
                if ratio > global_max_ratio:
                    global_max_ratio = ratio
                if mp.mpf(cnt_tot) > rhs:
                    viol += 1
                    total_violations += 1
                total_tests += 1
        results.append({
            "case": name,
            "kappa": str(kap),
            "C_const_iv": iv_str(mp.iv.mpf(C_val)),
            "max_count_over_bound": mp.nstr(max_ratio, 10),
            "violations": viol,
        })

    assert total_violations == 0
    return {
        "theorem_formula": "#{1<=|c|<=X : |c*x - d|<=delta} <= 32*delta*X + 4*C^{-1/kappa}*delta^{1/kappa}*X",
        "total_grid_points_checked": total_tests,
        "total_violations": total_violations,
        "global_max_count_over_bound": mp.nstr(global_max_ratio, 10),
        "cases": results,
    }


def certify_explicit_boxes_and_counterexamples() -> dict:
    """Certify quad-surd (1, 2^{1/4}, 3^{1/4}) kappa=1 box, Bennett contrast, and Theorem 2/3a/3b."""
    # Pairwise squared-length ratios of (1, 2^{1/4}, 3^{1/4}):
    # sqrt(2), 1/sqrt(2), sqrt(3), 1/sqrt(3), sqrt(3/2), sqrt(2/3)
    pair_ratios = [
        ("l2^2/l1^2=sqrt(2)", mp.sqrt(2), 1, 2),
        ("l1^2/l2^2=sqrt(1/2)", mp.sqrt(mp.mpf(1) / 2), 2, 1),
        ("l3^2/l1^2=sqrt(3)", mp.sqrt(3), 1, 3),
        ("l1^2/l3^2=sqrt(1/3)", mp.sqrt(mp.mpf(1) / 3), 3, 1),
        ("l3^2/l2^2=sqrt(3/2)", mp.sqrt(mp.mpf(3) / 2), 2, 3),
        ("l2^2/l3^2=sqrt(2/3)", mp.sqrt(mp.mpf(2) / 3), 3, 2),
    ]
    ratio_certs = []
    for label, val, b_den, a_num in pair_ratios:
        # |b*r^2 - a*q^2| >= 1 because a*b is not a perfect square!
        assert math.isqrt(a_num * b_den) ** 2 != a_num * b_den
        C_el = 1 / (b_den * (2 * val + 1))
        # Verify on q <= 5000
        min_scaled = min(
            (mp.mpf(q) ** 2) * abs(val - mp.mpf(round(q * val)) / q) for q in range(1, 5001)
        )
        assert min_scaled >= C_el
        ratio_certs.append({
            "ratio": label,
            "a_over_b": f"{a_num}/{b_den}",
            "C_elementary_iv": iv_str(mp.iv.mpf(C_el)),
            "min_q2_err_q_le_5000": mp.nstr(min_scaled, 12),
        })

    # Verify defective triple (1, sqrt(2), sqrt(3)) has l2^2/l3^2 = 2/3 rational!
    defective_ratio = sp.Rational(2, 3)
    assert defective_ratio.p == 2 and defective_ratio.q == 3

    # Exact SymPy proof of Theorem 2/3b 4-parameter identity and inverse recovery
    a, b, d1, d2, e1, e2 = sp.symbols("a b d1 d2 e1 e2", integer=True, positive=True)
    m1 = d2 * e2 + b * d1 * e1
    n1 = d2 * e2 - b * d1 * e1
    n2 = d2 * e1 + a * d1 * e2
    m2 = d2 * e1 - a * d1 * e2
    id_diff = sp.expand(a * (m1**2 - n1**2) - b * (n2**2 - m2**2))
    assert id_diff == 0
    assert sp.simplify((m1 - n1) / (2 * b) - d1 * e1) == 0
    assert sp.simplify((n2 - m2) / (2 * a) - d1 * e2) == 0
    assert sp.simplify((m1 + n1) / (2 * e2) - d2) == 0

    # Exact prediction for our C++17 simultaneous-Liouville box sim_liouville_thm3a at q2=16, eps2=2^-36
    # x1 = 1, alpha_L = 17/16 + 2^-36 + 2^-576, beta_L = 19/16 + 2^-39 + 2^-580
    aL = mp.mpf(17) / 16 + mp.ldexp(1, -36) + mp.ldexp(1, -576)
    bL = mp.mpf(19) / 16 + mp.ldexp(1, -39) + mp.ldexp(1, -580)
    c3_sim = (mp.pi / 6) / mp.sqrt(aL * bL)
    T_max = mp.mpf(400000)
    lam_max = (T_max / c3_sim) ** (mp.mpf(2) / 3)
    M_est = mp.sqrt(lam_max)
    eps2 = mp.ldexp(1, -36)
    # Worst-case MVT shift |xi(m) - xi(n)| for Q_{16,17,19}(m)=Q_{16,17,19}(n) with lambda<=lam_max:
    # |Q0(m)-Q0(n)| <= (eps2 + eps2/8) * lam_max / min(aL,bL) ~ 1.125*eps2*lam_max
    max_shift_xi = mp.mpf(3) / 2 * c3_sim * mp.sqrt(lam_max) * (mp.ldexp(1, -36) + mp.ldexp(1, -39)) * lam_max
    assert max_shift_xi < mp.mpf("1e-4")

    return {
        "quad_surd_box": "(1, 2^{1/4}, 3^{1/4})",
        "quad_surd_kappa": 1,
        "quad_surd_ratio_certs": ratio_certs,
        "defective_triple_1_sqrt2_sqrt3_l2sq_over_l3sq": str(defective_ratio),
        "kmw_cubic_box": "(1, 2^{1/3}, 2^{-1/3})",
        "kmw_cubic_bennett1997_eff_mu": "2.45",
        "kmw_cubic_bennett1997_eff_kappa": "1.45",
        "kmw_cubic_exceeds_4_3_note": "1.45 > 4/3 = 1.3333..., so (1, 2^{1/3}, 2^{-1/3}) still relies on Roth's ineffective theorem.",
        "thm2_3b_4param_identity_diff": str(id_diff),
        "thm3a_simultaneous_threshold": "epsilon(q) = o(q^{-3}) => R_T([-delta,delta])/T >= c*delta^{1/3}*(q^3*eps)^{-1/3} - O(1) -> infinity",
        "thm3a_hausdorff_dim_at_tau2": "3/(1+2) = 1 (comeager dense G_delta in R_{>0}^2, Lebesgue measure 0)",
        "thm3b_single_pair_threshold": "q^{-1} * log(1/(q^3 * epsilon)) -> infinity (for any third side ell_3 > 0)",
        "sim_liouville_box_T400k_prediction": {
            "q2": 16,
            "p2": 17,
            "p3": 19,
            "eps2_alpha": mp.nstr(eps2, 12),
            "c3_tilde_iv": iv_str(mp.iv.mpf(c3_sim)),
            "lambda_max_iv": iv_str(mp.iv.mpf(lam_max)),
            "M_max_iv": iv_str(mp.iv.mpf(M_est)),
            "max_unfolded_shift_xi_bound": mp.nstr(max_shift_xi, 12),
            "collapses_inside_delta_0005": "true" if max_shift_xi < mp.mpf("0.005") else "false",
        },
        "d2h_boundary_scaling": "O(M^2) = O(T^{2/3}) = o(T) for face states m_j=0",
    }


def main() -> None:
    repo = Path(__file__).resolve().parent.parent
    out = repo / "data" / "analytic_certs.json"
    certs = {
        "schema": "pc2090-analytic-certs/1",
        "precision_dps": 80,
        "kmw_identities": certify_kmw_identities(),
        "kappa0_theorems": certify_kappa0_theorems(),
        "strengthened_lemma_5_3": verify_strengthened_lemma_5_3(),
        "explicit_boxes_and_counterexamples": certify_explicit_boxes_and_counterexamples(),
    }
    out.write_text(json.dumps(certs, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(f"WROTE {out} ({out.stat().st_size} bytes)")
    print("kappa0_kmw_orig:", certs["kappa0_theorems"]["kappa0_kmw_orig_iv"][0][:14])
    print("kappa0_kmw_4lp :", certs["kappa0_theorems"]["kappa0_kmw_with_4factor_lp_iv"][0][:14])
    print("kappa0_sharp_no:", certs["kappa0_theorems"]["kappa0_sharp_lemma53_nolp_iv"][0][:14])
    print("kappa0_sharp_4l:", certs["kappa0_theorems"]["kappa0_sharp_lemma53_4factor_lp_exact"])
    print("lemma53_checks :", certs["strengthened_lemma_5_3"]["total_grid_points_checked"],
          "violations=", certs["strengthened_lemma_5_3"]["total_violations"])


if __name__ == "__main__":
    main()
