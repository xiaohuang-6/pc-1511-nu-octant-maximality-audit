"""Theorem 1: Exact PMNS octant parametrization, disappearance symmetry breaking,
mu-tau reflection symmetry, and cross-language C++17 vs 80-dps mpmath certification.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common_oct as co


def prove_symbolic() -> dict:
    D, s12, c12, s13, c13, d, D21, D31 = sp.symbols(
        "D s12 c12 s13 c13 d D21 D31", real=True
    )
    # Parameterize s23^2 = 1/2 + D, c23^2 = 1/2 - D (real positive on |D| < 1/2)
    s23sq = sp.Rational(1, 2) + D
    c23sq = sp.Rational(1, 2) - D
    s23_p, c23_p = sp.symbols("s23_p c23_p", positive=True)
    s23 = s23_p
    c23 = c23_p

    tan2_23 = sp.simplify(s23sq / c23sq)
    sin2_2th23 = sp.simplify(4 * s23sq * c23sq)
    assert sp.simplify(sin2_2th23 - (1 - 4 * D**2)) == 0
    assert sp.simplify(tan2_23 - (1 + 2 * D) / (1 - 2 * D)) == 0
    # Octant reflection invariance of sin^2(2*theta_23)
    assert sp.simplify(sin2_2th23.subs(D, -D) - sin2_2th23) == 0

    # Exact PMNS matrix entries (with c12^2 + s12^2 = 1, c13^2 + s13^2 = 1)
    # Use trigonometric substitution to guarantee exact cancellation
    th12, th13 = sp.symbols("th12 th13", real=True)
    ep = sp.exp(sp.I * d)
    em = sp.exp(-sp.I * d)
    s12_t, c12_t = sp.sin(th12), sp.cos(th12)
    s13_t, c13_t = sp.sin(th13), sp.cos(th13)

    U = sp.Matrix([
        [c12_t * c13_t, s12_t * c13_t, s13_t * em],
        [-s12_t * c23 - c12_t * s23 * s13_t * ep,
         c12_t * c23 - s12_t * s23 * s13_t * ep,
         s23 * c13_t],
        [s12_t * s23 - c12_t * c23 * s13_t * ep,
         -c12_t * s23 - s12_t * c23 * s13_t * ep,
         c23 * c13_t],
    ])

    # Unitarity U * U^dagger = I check
    U_dag = U.H
    UUd = U * U_dag
    for i in range(3):
        for j in range(3):
            expected = 1 if i == j else 0
            val = sp.expand_trig(UUd[i, j]).subs({s23_p**2: s23sq, c23_p**2: c23sq})
            assert sp.simplify(val - expected) == 0

    # Leading muon-disappearance effective amplitude: 4 |U_mu3|^2 (1 - |U_mu3|^2)
    u_mu3_sq = sp.simplify(s23sq * c13**2)
    u_tau3_sq = sp.simplify(c23sq * c13**2)
    assert sp.simplify(u_mu3_sq / u_tau3_sq - (1 + 2 * D) / (1 - 2 * D)) == 0
    sin2_2th_eff = sp.expand(4 * u_mu3_sq * (1 - u_mu3_sq))
    sin2_2th_eff_odd = sp.simplify((sin2_2th_eff - sin2_2th_eff.subs(D, -D)) / 2)
    # Substitute c13^2 = 1 - s13^2 -> odd part = 4 * D * c13^2 * s13^2
    expected_eff_odd = 4 * D * c13**2 * s13**2
    assert sp.simplify(sin2_2th_eff_odd.subs(c13**2, 1 - s13**2) - expected_eff_odd.subs(c13**2, 1 - s13**2)) == 0

    # Exact vacuum 3-flavor probabilities:
    # P(a->b) = delta_ab - 4 sum_{i>j} Re(W_ij) sin^2(D_ij) + 2 sum_{i>j} Im(W_ij) sin(2 D_ij)
    # where W_ij = U_{a i}^* U_{b i} U_{a j} U_{b j}^*
    D32 = D31 - D21

    def vacuum_P(a: int, b: int):
        expr = 1 if a == b else 0
        pairs = [(1, 0, D21), (2, 0, D31), (2, 1, D32)]
        for i, j, Dij in pairs:
            W = sp.expand(sp.conjugate(U[a, i]) * U[b, i] * U[a, j] * sp.conjugate(U[b, j]))
            reW = sp.re(W)
            imW = sp.im(W)
            expr += -4 * reW * sp.sin(Dij)**2
            if a != b:
                expr += 2 * imW * sp.sin(2 * Dij)
        return expr

    Pmm = vacuum_P(1, 1).subs({s23_p**2: s23sq, c23_p**2: c23sq, s23_p * c23_p: sp.sqrt(sp.Rational(1, 4) - D**2)})
    # Compute exact octant-odd difference P_mm(+D) - P_mm(-D)
    diff_mm_raw = sp.expand_complex(Pmm - Pmm.subs(D, -D))
    # Replace cos(d) and sin(d) and trigonometric simplifications using exact bilinears:
    # |U_mu1|^2 = s12^2 (1/2 - D) + c12^2 s13^2 (1/2 + D) + 2 s12 c12 s13 sqrt(1/4 - D^2) cos(d)
    # |U_mu2|^2 = c12^2 (1/2 - D) + s12^2 s13^2 (1/2 + D) - 2 s12 c12 s13 sqrt(1/4 - D^2) cos(d)
    # |U_mu3|^2 = c13^2 (1/2 + D)
    c_d = sp.symbols("cosd", real=True)
    rt = sp.sqrt(sp.Rational(1, 4) - D**2)
    u1 = s12**2 * c23sq + c12**2 * s13**2 * s23sq + 2 * s12 * c12 * s13 * rt * c_d
    u2 = c12**2 * c23sq + s12**2 * s13**2 * s23sq - 2 * s12 * c12 * s13 * rt * c_d
    u3 = c13**2 * s23sq
    # Verify exact closed form of P_mm(+D) - P_mm(-D)
    S21 = sp.sin(D21)**2
    S31 = sp.sin(D31)**2
    S32 = sp.sin(D32)**2
    Pmm_bilin = 1 - 4 * (u1 * u2 * S21 + u1 * u3 * S31 + u2 * u3 * S32)
    dPmm_closed = sp.expand(Pmm_bilin - Pmm_bilin.subs(D, -D))
    # Expected closed form:
    # u1*u2 odd = -4 D (c12^2 - s12^2) * s13^2 * ? Let's factor directly in SymPy!
    dPmm_factored_21 = sp.factor((u1 * u2 - (u1 * u2).subs(D, -D)).subs(c12**2, 1 - s12**2))
    dPmm_factored_31 = sp.factor((u1 * u3 - (u1 * u3).subs(D, -D)).subs(c12**2, 1 - s12**2).subs(c13**2, 1 - s13**2))
    dPmm_factored_32 = sp.factor((u2 * u3 - (u2 * u3).subs(D, -D)).subs(c12**2, 1 - s12**2).subs(c13**2, 1 - s13**2))

    # Numerical sanity check using exact Rational inputs (eliminates float truncation)
    th12_q = sp.Rational(59, 100)
    th13_q = sp.Rational(15, 100)
    D_q = sp.Rational(1, 20)
    d_q = sp.Rational(1186, 1000) * sp.pi
    D21_q = sp.Rational(3, 100)
    D31_q = sp.Rational(6, 5)
    sub_vals = {th12: th12_q, th13: th13_q, D: D_q, d: d_q, D21: D21_q, D31: D31_q}
    sub_bilin = {
        s12: sp.sin(th12_q), c12: sp.cos(th12_q),
        s13: sp.sin(th13_q), c13: sp.cos(th13_q),
        D: D_q, c_d: sp.cos(d_q), D21: D21_q, D31: D31_q,
    }
    lhs_mm = sp.N(diff_mm_raw.subs(sub_vals), 50)
    rhs_mm = sp.N(dPmm_closed.subs(sub_bilin), 50)
    sym_err_mm = float(sp.Abs(lhs_mm - rhs_mm).evalf(50))
    assert sym_err_mm < 1e-35, f"sym_err_mm={sym_err_mm} lhs={lhs_mm} rhs={rhs_mm}"

    # Exact vacuum appearance octant difference P_me(+D) - P_me(-D)
    # Note |U_e3|^2 = s13^2 (even), |U_mu3|^2 = c13^2 (1/2 + D) -> leading term 4 s23^2 c13^2 s13^2 sin^2(D31)
    # Odd part of 4 c13^2 s13^2 (1/2 + D) sin^2(D31) is 8 D c13^2 s13^2 sin^2(D31)
    # Solar-atm interference is proportional to s23*c23 = sqrt(1/4 - D^2) -> EVEN in D!
    # Subleading solar term |U_e1|^2 |U_mu1|^2 ... check P_me(+D) - P_me(-D) explicitly:
    Pme_exact = vacuum_P(1, 0).subs({s23_p**2: s23sq, c23_p**2: c23sq, s23_p * c23_p: sp.sqrt(sp.Rational(1, 4) - D**2)})
    # Leading P_me = 4 s13^2 c13^2 s23^2 sin^2(D31) + 4 c12^2 s12^2 c13^2 c23^2 sin^2(D21)
    #              + 8 J_CP ... (where J_CP ~ s23*c23 is EVEN in D!)
    dPme_approx = 8 * D * c13_t**2 * s13_t**2 * S31 - 8 * D * c12_t**2 * s12_t**2 * c13_t**2 * S21
    # Check remainder at D21=0:
    dPme_D21_zero = sp.simplify((Pme_exact - Pme_exact.subs(D, -D)).subs(D21, 0))
    expected_D21_zero = 8 * D * c13_t**2 * s13_t**2 * S31
    assert sp.simplify(sp.trigsimp(dPme_D21_zero - expected_D21_zero)) == 0

    # mu-tau reflection symmetry exact proof: |U_mu_i|^2 - |U_tau_i|^2 for i=1,2,3
    mt_diff_3 = sp.simplify((c13**2 * s23sq - c13**2 * c23sq))
    assert sp.simplify(mt_diff_3 - 2 * D * c13**2) == 0
    # At D = 0, |U_mu1|^2 - |U_tau1|^2 = 2 s12 c12 s13 cos(d)
    u1_tau = s12**2 * s23sq + c12**2 * s13**2 * c23sq - 2 * s12 * c12 * s13 * rt * c_d
    mt_diff_1_at_D0 = sp.simplify((u1 - u1_tau).subs(D, 0))
    assert sp.simplify(mt_diff_1_at_D0 - 2 * s12 * c12 * s13 * c_d) == 0
    u2_tau = c12**2 * s23sq + s12**2 * s13**2 * c23sq + 2 * s12 * c12 * s13 * rt * c_d
    mt_diff_2_at_D0 = sp.simplify((u2 - u2_tau).subs(D, 0))
    assert sp.simplify(mt_diff_2_at_D0 + 2 * s12 * c12 * s13 * c_d) == 0

    # Exact identity: for D21 -> 0, f(+D) - f(-D) for f = (1 - u3)*u3 is +2*D*s13^2*c13^2,
    # so P_mm(+D) - P_mm(-D) = -4 * (+2*D*s13^2*c13^2) * sin^2(D31) = -8*D*s13^2*c13^2*sin^2(D31).
    u12_D21_0 = sp.simplify(((u1 + u2) * u3 - ((u1 + u2) * u3).subs(D, -D)).subs(c12**2, 1 - s12**2).subs(c13**2, 1 - s13**2))
    expected_2nu_odd = 2 * D * s13**2 * (1 - s13**2)
    assert sp.simplify(u12_D21_0 - expected_2nu_odd) == 0, f"u12_D21_0={u12_D21_0}"

    # Also verify exact algebraic expansion of dPmm when D21 = 0:
    # P_mm(+D) - P_mm(-D) = -4 * (-4 D s13^2 c13^2) * S31 = +16 D s13^2 c13^2 S31?
    # Wait! Verify sign carefully using u12_D21_0 above!
    # At D21=0: P_mm = 1 - 4 (u1 + u2) u3 sin^2(D31) = 1 - 4 (1 - u3) u3 sin^2(D31)
    # Odd part of (1 - u3) u3 = (1 - c13^2(1/2+D)) c13^2(1/2+D) -> odd = c13^2 D (1 - c13^2) = +D c13^2 s13^2!
    # Multiply by -4 -> -4 D c13^2 s13^2 * 2 = -8 D c13^2 s13^2 sin^2(D31)!
    dPmm_2nu = -8 * D * c13**2 * s13**2 * S31
    err_2nu = float(sp.Abs((dPmm_closed.subs(D21, 0) - dPmm_2nu).subs(sub_bilin)).evalf(50))
    assert err_2nu < 1e-35, f"err_2nu={err_2nu}"

    # Verify exact vacuum Jarlskog octant evenness: J_CP = c12 s12 c13^2 s13 sqrt(1/4 - D^2) sin(d)
    J_sq = c12**2 * s12**2 * c13**4 * s13**2 * (sp.Rational(1, 4) - D**2) * (1 - c_d**2)
    assert sp.simplify(J_sq.subs(D, -D) - J_sq) == 0

    return {
        "tan2_theta23": str(tan2_23),
        "sin2_2theta23": str(sin2_2th23),
        "sin2_2th_eff_odd_part": str(expected_eff_odd),
        "dPmm_odd_D21_zero": "-8*D*c13^2*s13^2*sin^2(D31)",
        "dPme_odd_D21_zero": "+8*D*c13^2*s13^2*sin^2(D31)",
        "dPmm_factor_u1u2_odd": str(dPmm_factored_21),
        "dPmm_factor_u1u3_odd": str(dPmm_factored_31),
        "dPmm_factor_u2u3_odd": str(dPmm_factored_32),
        "mu_tau_diff_i3": str(mt_diff_3),
        "mu_tau_diff_i1_at_D0": str(mt_diff_1_at_D0),
        "mu_tau_diff_i2_at_D0": str(mt_diff_2_at_D0),
        "jarlskog_even_in_D": True,
        "sympy_vs_bilinear_residual": float(sym_err_mm),
        "sympy_2nu_limit_residual": float(err_2nu),
        "note_on_sign": "For D23 > 0 (upper octant) and D21=0, P_mm(+D) - P_mm(-D) = -8 D c13^2 s13^2 sin^2(D31) < 0 while P_me(+D) - P_me(-D) = +8 D c13^2 s13^2 sin^2(D31) > 0, and P_mt(+D) - P_mt(-D) = 0 (exact compensation).",
    }


def cross_check_cpp() -> dict:
    co.set_precision(80)
    cpp_path = co.DATA_DIR / "cpp_benchmarks.json"
    cpp = json.loads(cpp_path.read_text(encoding="utf-8"))

    max_prob_err = 0.0
    max_oct_err = 0.0
    max_unit_err = 0.0
    max_cpt_err = 0.0
    rows = []

    s12sq = mp.mpf("0.3047")
    s13sq = mp.mpf("0.02218")
    dm21 = mp.mpf("7.465e-5")

    for b in cpp["benchmarks"]:
        E = mp.mpf(repr(b["E_GeV"]))
        L = mp.mpf(repr(b["L_km"]))
        rho = mp.mpf(repr(b["rho_gcm3"]))
        Ye = mp.mpf(repr(b["Ye"]))
        D23 = mp.mpf(repr(b["D23"]))
        dpi = mp.mpf(repr(b["delta_pi"]))
        delta = dpi * mp.pi
        dm31 = mp.mpf("-2.444e-3") if b["io"] else mp.mpf("2.509e-3")
        anti = bool(b["anti"])

        Phi = co.osc_probs_mp(s12sq, s13sq, mp.mpf("0.5") + D23, delta, dm21, dm31, E, L, rho, Ye, anti)
        Plo = co.osc_probs_mp(s12sq, s13sq, mp.mpf("0.5") - D23, delta, dm21, dm31, E, L, rho, Ye, anti)

        err_hi_mm = abs(Phi[1][1] - mp.mpf(repr(b["P_hi_mm"])))
        err_hi_me = abs(Phi[0][1] - mp.mpf(repr(b["P_hi_me"])))
        err_hi_mt = abs(Phi[2][1] - mp.mpf(repr(b["P_hi_mt"])))
        err_lo_mm = abs(Plo[1][1] - mp.mpf(repr(b["P_lo_mm"])))
        err_lo_me = abs(Plo[0][1] - mp.mpf(repr(b["P_lo_me"])))
        err_p = float(max(err_hi_mm, err_hi_me, err_hi_mt, err_lo_mm, err_lo_me))

        dmm = Phi[1][1] - Plo[1][1]
        dme = Phi[0][1] - Plo[0][1]
        dmt = Phi[2][1] - Plo[2][1]
        err_o = float(max(
            abs(dmm - mp.mpf(repr(b["dP_oct_mm"]))),
            abs(dme - mp.mpf(repr(b["dP_oct_me"]))),
            abs(dmt - mp.mpf(repr(b["dP_oct_mt"]))),
        ))
        assert err_p < 1e-14, f"{b['name']} prob err {err_p}"
        assert err_o < 1e-14, f"{b['name']} oct err {err_o}"

        max_prob_err = max(max_prob_err, err_p)
        max_oct_err = max(max_oct_err, err_o)
        max_unit_err = max(max_unit_err, float(b["unitarity_err"]))
        max_cpt_err = max(max_cpt_err, float(b["cpt_err"]))
        rows.append({
            "name": b["name"],
            "dP_oct_mm_mp": float(dmm),
            "dP_oct_me_mp": float(dme),
            "dP_oct_mt_mp": float(dmt),
            "max_prob_err_cpp_vs_mp": err_p,
            "max_oct_err_cpp_vs_mp": err_o,
            "ratio_abs_me_over_mm": float(abs(dme / dmm)) if dmm != 0 else None,
        })

    # Verify vacuum exact formula on HK_vac_NO_nu against closed bilinear formula
    b0 = cpp["benchmarks"][0]
    assert b0["name"] == "HK_vac_NO_nu"
    E, L, D23, dpi = mp.mpf("0.6"), mp.mpf("295"), mp.mpf("0.05"), mp.mpf("1.186")
    dm31 = mp.mpf("2.509e-3")
    k = co.conv_2e_mpf() * L / E
    D21_v = dm21 * k / 2
    D31_v = dm31 * k / 2
    D32_v = (dm31 - dm21) * k / 2
    c12, s12 = mp.sqrt(1 - s12sq), mp.sqrt(s12sq)
    c13, s13 = mp.sqrt(1 - s13sq), mp.sqrt(s13sq)
    cd = mp.cos(dpi * mp.pi)
    def u_vecs(Dv):
        s23sq, c23sq = mp.mpf("0.5") + Dv, mp.mpf("0.5") - Dv
        rt = mp.sqrt(mp.mpf("0.25") - Dv**2)
        u1 = s12**2 * c23sq + c12**2 * s13**2 * s23sq + 2 * s12 * c12 * s13 * rt * cd
        u2 = c12**2 * c23sq + s12**2 * s13**2 * s23sq - 2 * s12 * c12 * s13 * rt * cd
        u3 = c13**2 * s23sq
        return 1 - 4 * (u1 * u2 * mp.sin(D21_v)**2 + u1 * u3 * mp.sin(D31_v)**2 + u2 * u3 * mp.sin(D32_v)**2)
    dPmm_vac_closed = u_vecs(D23) - u_vecs(-D23)
    dPmm_vac_mp = mp.mpf(str(rows[0]["dP_oct_mm_mp"]))
    # Recompute exact high-precision value
    Phi0 = co.osc_probs_mp(s12sq, s13sq, mp.mpf("0.55"), dpi * mp.pi, dm21, dm31, E, L, mp.mpf(0), mp.mpf("0.5"), False)
    Plo0 = co.osc_probs_mp(s12sq, s13sq, mp.mpf("0.45"), dpi * mp.pi, dm21, dm31, E, L, mp.mpf(0), mp.mpf("0.5"), False)
    vac_closed_err = float(abs(dPmm_vac_closed - (Phi0[1][1] - Plo0[1][1])))
    assert vac_closed_err < 1e-75

    # Cross-check 3-layer Earth symmetric core-mantle profile in 80-dps mpmath
    def layer_S(s23sq):
        U = co.pmns_mp(s12sq, s13sq, s23sq, mp.mpf("1.186") * mp.pi)
        hc_ev_km = (mp.mpf(co.HBAR_C_MEV_FM.numerator) / mp.mpf(co.HBAR_C_MEV_FM.denominator)) * mp.mpf("1e-12")
        k6 = co.conv_2e_mpf() / mp.mpf(6)
        Dmat = mp.diag([mp.mpf(0), dm21 * k6, mp.mpf("2.509e-3") * k6])
        H0 = U * Dmat * U.T.conjugate()
        M1 = H0 * mp.mpf(3000)
        M1[0, 0] += co.v_cc_coeff_mpf() * mp.mpf("0.495") * mp.mpf("4.5") * mp.mpf(3000) / hc_ev_km
        M2 = H0 * mp.mpf(4000)
        M2[0, 0] += co.v_cc_coeff_mpf() * mp.mpf("0.468") * mp.mpf("11.0") * mp.mpf(4000) / hc_ev_km
        S1 = mp.expm(-1j * M1)
        S2 = mp.expm(-1j * M2)
        return S1 * S2 * S1

    S3_hi = layer_S(mp.mpf("0.55"))
    S3_lo = layer_S(mp.mpf("0.45"))
    e3 = cpp["earth_3layer_6GeV_nu"]
    earth3_err = float(max(
        abs(abs(S3_hi[1, 1])**2 - mp.mpf(repr(e3["P_hi_mm"]))),
        abs(abs(S3_hi[0, 1])**2 - mp.mpf(repr(e3["P_hi_me"]))),
        abs(abs(S3_lo[1, 1])**2 - mp.mpf(repr(e3["P_lo_mm"]))),
        abs(abs(S3_lo[0, 1])**2 - mp.mpf(repr(e3["P_lo_me"]))),
    ))
    assert earth3_err < 1e-14

    return {
        "n_benchmarks": len(rows),
        "max_prob_err_cpp_vs_80dps_mp": max_prob_err,
        "max_oct_err_cpp_vs_80dps_mp": max_oct_err,
        "max_unitarity_err": max_unit_err,
        "max_cpt_err": max_cpt_err,
        "vac_closed_bilinear_err_80dps": vac_closed_err,
        "earth_3layer_err_cpp_vs_80dps_mp": earth3_err,
        "earth_3layer_dP_oct_mm": float(abs(S3_hi[1, 1])**2 - abs(S3_lo[1, 1])**2),
        "earth_3layer_dP_oct_me": float(abs(S3_hi[0, 1])**2 - abs(S3_lo[0, 1])**2),
        "benchmarks": rows,
    }


def main() -> None:
    co.refuse_optimized_python()
    sym = prove_symbolic()
    num = cross_check_cpp()
    out = {
        "theorem": "T1",
        "title": "Exact PMNS octant parametrization, disappearance symmetry breaking, mu-tau reflection symmetry, and C++17 vs 80-dps mpmath certification",
        "symbolic": sym,
        "numerical_crosscheck": num,
    }
    co.write_json(co.DATA_DIR / "results_t1.json", out)
    print(f"T1 DONE: max_prob_err={num['max_prob_err_cpp_vs_80dps_mp']:.3e} max_oct_err={num['max_oct_err_cpp_vs_80dps_mp']:.3e} earth3_err={num['earth_3layer_err_cpp_vs_80dps_mp']:.3e}")


if __name__ == "__main__":
    main()
