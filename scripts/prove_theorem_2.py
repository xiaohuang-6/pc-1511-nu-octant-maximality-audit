"""Theorem 2: Boundary-regularized Chernoff test for maximal mixing,
two-octant wrong-octant profile-likelihood calibration (deterministic MC),
and 80-dps Arb outward-rounded conversions of 2024-2026 sin^2(theta_23) intervals.
"""

from __future__ import annotations

import math
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
from flint import arb

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common_oct as co


def convert_s23_arb(s23_str: str) -> dict:
    """Exact rational -> 80-dps Arb outward-rounded conversions."""
    s = co.str_to_arb(s23_str)
    half = arb(1) / arb(2)
    one = arb(1)
    D = s - half
    c23sq = one - s
    tan2 = s / c23sq
    sin2_2 = arb(4) * s * c23sq
    # Confirm exact identity 1 - 4*D^2 overlaps sin2_2
    assert (one - arb(4) * D * D).overlaps(sin2_2)
    rad_to_deg = arb(180) / arb.pi()
    th_deg = s.sqrt().asin() * rad_to_deg
    dep_deg = th_deg - arb(45)
    # Also verify tan^2(theta_23) == (1+2D)/(1-2D)
    assert ((one + arb(2) * D) / (one - arb(2) * D)).overlaps(tan2)
    return {
        "s23sq_input": s23_str,
        "D23": co.arb_bounds(D, 16),
        "theta23_deg": co.arb_bounds(th_deg, 12),
        "theta23_minus_45_deg": co.arb_bounds(dep_deg, 12),
        "sin2_2theta23": co.arb_bounds(sin2_2, 16),
        "deficit_1_minus_sin2_2theta23": co.arb_bounds(one - sin2_2, 16),
        "ratio_Umu3sq_over_Utau3sq": co.arb_bounds(tan2, 14),
    }


def chernoff_and_octant_calibration() -> dict:
    co.set_precision(80)
    # 1. Exact analytical Chernoff half-chi2_1 vs naive Wilks chi2_1 ONLY for the
    #    one-parameter two-flavor disappearance toy with boundary H0: y = sin^2(2*theta_23) = 1 (y <= 1).
    #    It does NOT apply to tests of theta_23 = 45 deg that include appearance data, where
    #    sin^2(theta_23) = 0.5 is an interior point and halving understates p by ~2x.
    #    In three-flavor disappearance (Theorem 1), the boundary also shifts to 1/(2*c13^2) ~ 0.51134.
    s13_bari = co.str_to_arb("0.02218")
    s23_dis_boundary_arb = arb(1) / (arb(2) * (arb(1) - s13_bari))
    s23_dis_boundary = float(s23_dis_boundary_arb.mid())
    toy_note = (
        "One-parameter two-flavor disappearance toy ONLY: boundary null H0: y=sin^2(2*theta_23)=1 "
        "(physical constraint y<=1). Does NOT apply to theta_23=45 deg tests with appearance data "
        "(sin^2 theta_23=0.5 is an interior point; halving understates p by ~2x), and in 3-flavor "
        "disappearance the boundary shifts to 1/(2*c13^2) ~ 0.51134 (Theorem 1)."
    )
    thresholds = [1.0, 2.70554345, 4.0, 6.63489660, 9.0, 16.0, 25.0]
    boundary_rows = []
    for t in thresholds:
        ta = arb(t)
        p_wilks = (ta / 2).sqrt().erfc()
        p_chernoff = p_wilks / 2  # P(0.5*delta_0 + 0.5*chi2_1 >= t) for t > 0
        boundary_rows.append({
            "delta_chi2": t,
            "p_naive_wilks_chi2_1": float(p_wilks.mid()),
            "p_chernoff_half_chi2_1": float(p_chernoff.mid()),
            "ratio_wilks_over_chernoff": float((p_wilks / p_chernoff).mid()),
            "note": toy_note,
        })

    # 2. Deterministic seeded MC verifying:
    #    (a) Chernoff boundary statistic for the 1-param 2-flavor disappearance toy y_hat ~ N(1, sigma_y^2), y <= 1
    rng = np.random.default_rng(15112026)
    n_mc = 200000
    z = rng.standard_normal(n_mc)
    # Physical MLE y_hat_phys = min(1, y_obs) -> LRT statistic t = ((1 - y_obs)/sigma)^2 if y_obs < 1 else 0
    t_boundary = np.where(z < 0.0, z * z, 0.0)
    frac_zero = float(np.mean(t_boundary == 0.0))
    emp_p_t4 = float(np.mean(t_boundary >= 4.0))
    emp_p_t9 = float(np.mean(t_boundary >= 9.0))
    exact_chernoff_t4 = float((arb(4) / 2).sqrt().erfc().mid() / 2)
    exact_chernoff_t9 = float((arb(9) / 2).sqrt().erfc().mid() / 2)
    wilks_t4 = float((arb(4) / 2).sqrt().erfc().mid())
    wilks_t9 = float((arb(9) / 2).sqrt().erfc().mid())

    # 3. Wrong-octant composite test H0: D <= 0 vs H1: D > 0 under Gaussian estimator D_hat ~ N(D0, sigma_D^2)
    # Least-favorable boundary point in H0 is D = 0!
    # Under D = 0, profile LRT q_oct = chi2_min(D <= 0) - chi2_min(D > 0) (signed: >0 favors upper octant, <0 favors lower)
    # For D_hat ~ N(0, 1): q_oct = D_hat^2 * sign(D_hat) -> one-sided p = P(D_hat >= sqrt(t)) = 0.5 * erfc(sqrt(t/2))!
    # Wait: if someone instead reports |D_hat|^2 (two-sided) when selecting whichever octant won (data-dependent octant),
    # then under D = 0, P(q_oct_won >= t) = P(|D_hat| >= sqrt(t)) = erfc(sqrt(t/2)) = 2 * one-sided!
    z_oct = rng.standard_normal(n_mc)
    # Profile LRT for winning octant chosen by data: max(D_hat^2) = z_oct^2 -> chi2_1 (TWO-sided)!
    q_won_oct = z_oct * z_oct
    # Fixed-alternative test (pre-specified H0: D <= 0, reject iff D_hat > 0 and z^2 >= t): half-chi2_1!
    q_prespec_uo = np.where(z_oct > 0.0, z_oct * z_oct, 0.0)

    #    (b) Interior-point null H0: D23 = 0 (theta_23 = 45 deg) when appearance data breaks the
    #        reflection degeneracy linearly in D23: D_hat ~ N(0, sigma_D^2) on interior (-0.5, 0.5).
    #        Drawn after z_oct to preserve exact prior seeded draws for q_won_oct / q_prespec_uo.
    #        Here t = z^2 ~ chi2_1 (two-sided), NOT half-chi2_1; halving understates p by ~2x.
    z_int = rng.standard_normal(n_mc)
    t_interior = z_int * z_int
    interior_frac_zero = float(np.mean(t_interior == 0.0))
    interior_emp_p_t4 = float(np.mean(t_interior >= 4.0))
    interior_emp_p_t9 = float(np.mean(t_interior >= 9.0))

    # 4. Bimodal disappearance-only + weak appearance pull: V(D) = (D^2 - D0^2)^2 / s_d^4 + linear pull -2*beta*D
    # Compute exact extrema for Bari-like D0 = 0.055, showing why small |D0| yields non-quadratic chi2
    def quartic_barrier(D0: float, sig_y: float) -> dict:
        # y = 1 - 4*D^2, minimum at y = 1 - 4*D0^2 -> barrier at D = 0 is (4*D0^2 / sig_y)^2
        b = (4.0 * D0 * D0 / sig_y) ** 2
        return {"D0": D0, "sig_y": sig_y, "barrier_dchi2_at_maximal": b}

    # Exact Bari 2026.a comparison table: published global-fit sin^2(theta_23) values
    # Converted in 80-dps outward-rounded Arb from EXACT decimal printed inputs!
    published_entries = [
        {"label": "Bari_2026a_ALL_NO", "source": "arXiv:2612.34662 Tab. II / global-nu.org", "bfp": "0.4908", "lo1": "0.470312", "hi1": "0.538298", "lo3": "0.443861", "hi3": "0.573494"},
        {"label": "Bari_2026a_ALL_IO", "source": "arXiv:2612.34662 Tab. II / global-nu.org", "bfp": "0.5446", "lo1": "0.518782", "hi1": "0.559154", "lo3": "0.440765", "hi3": "0.581856"},
        {"label": "NuFIT_7.0_IC23_NO", "source": "arXiv:2612.27390 Tab. 2 (TM-IC23)", "bfp": "0.480", "lo1": "0.465", "hi1": "0.556", "lo3": "0.441", "hi3": "0.581"},
        {"label": "NuFIT_7.0_IC23_IO", "source": "arXiv:2612.27390 Tab. 2 (TM-IC23)", "bfp": "0.553", "lo1": "0.538", "hi1": "0.566", "lo3": "0.443", "hi3": "0.587"},
        {"label": "NuFIT_7.0_Tables_NO", "source": "arXiv:2612.27390 Tab. 2 (TM-tables)", "bfp": "0.480", "lo1": "0.465", "hi1": "0.505", "lo3": "0.442", "hi3": "0.579"},
        {"label": "NuFIT_7.0_Tables_IO", "source": "arXiv:2612.27390 Tab. 2 (TM-tables)", "bfp": "0.548", "lo1": "0.532", "hi1": "0.560", "lo3": "0.446", "hi3": "0.581"},
        {"label": "Valencia_2026_NO", "source": "arXiv:2612.18488 Tab. I", "bfp": "0.546", "lo1": "0.522", "hi1": "0.563", "lo3": "0.440", "hi3": "0.587"},
        {"label": "Valencia_2026_IO", "source": "arXiv:2612.18488 Tab. I", "bfp": "0.557", "lo1": "0.540", "hi1": "0.569", "lo3": "0.440", "hi3": "0.589"},
        {"label": "NuFIT_6.0_IC24SK_NO", "source": "arXiv:2410.05380 Tab. 1 (with IC24+SK)", "bfp": "0.470", "lo1": "0.457", "hi1": "0.487", "lo3": "0.435", "hi3": "0.585"},
        {"label": "NuFIT_6.0_IC24SK_IO", "source": "arXiv:2410.05380 Tab. 1 (with IC24+SK)", "bfp": "0.550", "lo1": "0.535", "hi1": "0.562", "lo3": "0.440", "hi3": "0.584"},
        {"label": "Bari_2025_NO", "source": "arXiv:2503.07752 Tab. I (pre-JUNO)", "bfp": "0.473", "lo1": "0.460", "hi1": "0.496", "lo3": "0.437", "hi3": "0.581"},
        {"label": "Bari_2025_IO", "source": "arXiv:2503.07752 Tab. I (pre-JUNO)", "bfp": "0.545", "lo1": "0.528", "hi1": "0.560", "lo3": "0.443", "hi3": "0.583"},
        {"label": "SK_DC_ORCA6_NO", "source": "arXiv:2610.12208 Tab. I (s13sq=0.022 fixed)", "bfp": "0.52", "lo1": "0.48", "hi1": "0.55", "lo3": None, "hi3": None},
        {"label": "SK_DC_ORCA6_IO", "source": "arXiv:2610.12208 Tab. I (s13sq=0.022 fixed)", "bfp": "0.52", "lo1": "0.48", "hi1": "0.55", "lo3": None, "hi3": None},
        {"label": "T2K_Gd_Bayes_NO", "source": "arXiv:2611.32106 Tab. 4 (Bayesian C.I.)", "bfp": "0.536", "lo1": "0.485", "hi1": "0.560", "lo3": "0.435", "hi3": "0.6"},
        {"label": "T2K_Gd_FC_NO", "source": "arXiv:2611.32106 Tab. 5 (FC; 1s disjoint)", "bfp": "0.568", "lo1": "0.464", "hi1": "0.582", "lo3": "0.420", "hi3": "0.612"},
        {"label": "T2K_NOvA_Joint_BothMO", "source": "arXiv:2510.19888 (Nature 2025, upper mode)", "bfp": "0.561", "lo1": "0.522", "hi1": "0.582", "lo3": None, "hi3": None},
    ]

    conversions = []
    for e in published_entries:
        rec = {
            "label": e["label"],
            "source": e["source"],
            "bfp": convert_s23_arb(e["bfp"]),
            "lo1": convert_s23_arb(e["lo1"]),
            "hi1": convert_s23_arb(e["hi1"]),
        }
        if e["lo3"] is not None:
            rec["lo3"] = convert_s23_arb(e["lo3"])
            rec["hi3"] = convert_s23_arb(e["hi3"])
        conversions.append(rec)

    # Note: verify exact 3-sigma quadratic compression at |D23| = 0.06
    c06 = convert_s23_arb("0.56")
    # Also exact printed Bari 2026.a NO and IO best-fit |U_mu3|^2 / |U_tau3|^2 rational check:
    # 0.4908 / 0.5092 = 4908 / 5092 = 1227 / 1273 (exact!)
    q_bari_no = Fraction("0.4908") / Fraction("0.5092")
    q_bari_io = Fraction("0.5446") / Fraction("0.4554")
    assert q_bari_no == Fraction(1227, 1273)
    assert q_bari_io == Fraction(2723, 2277)

    return {
        "theorem": "T2",
        "title": "One-parameter two-flavor disappearance Chernoff toy calibration, appearance interior-point restriction, two-octant calibration, and 80-dps Arb conversions of published atmospheric-mixing intervals",
        "applicability_scope": {
            "chernoff_rule": "p_Chernoff(t) = 0.5 * p_Wilks(t) holds ONLY for the one-parameter two-flavor disappearance toy testing the physical boundary H0: y = sin^2(2*theta_23) = 1 constrained to y <= 1.",
            "does_not_apply_to_appearance_fits": True,
            "interior_point_explanation": (
                "Does NOT apply to tests of theta_23 = 45 deg (D23 = 0, sin^2(theta_23) = 0.5) that include "
                "appearance data (or matter/atmospheric channels breaking the D23 <-> -D23 degeneracy). "
                "In those fits, sin^2(theta_23) = 0.5 is an interior point of (0, 1); under regular Wilks "
                "asymptotics t ~ chi2_1 (two-sided, p = p_Wilks(t)), so using p_Chernoff = p_Wilks/2 "
                "would understate the p-value by about a factor of two (ignoring discrete MO/delta_CP modes)."
            ),
            "three_flavor_disappearance_boundary_s23sq": s23_dis_boundary,
            "three_flavor_disappearance_boundary_arb80": co.arb_bounds(s23_dis_boundary_arb, 14),
            "three_flavor_disappearance_boundary_note": (
                "Even in pure disappearance extended to three flavors (Theorem 1), the leading effective "
                "amplitude 4|U_mu3|^2(1 - |U_mu3|^2) reaches its boundary 1 at |U_mu3|^2 = 1/2, i.e. "
                "sin^2(theta_23) = 1/(2*c13^2) = 0.51134156 (for s13^2 = 0.02218), rather than 0.5000."
            ),
        },
        "boundary_table": boundary_rows,
        "mc_validation": {
            "seed": 15112026,
            "n_samples": n_mc,
            "chernoff_frac_zero": frac_zero,
            "chernoff_emp_p_t4": emp_p_t4,
            "chernoff_exact_p_t4": exact_chernoff_t4,
            "wilks_p_t4": wilks_t4,
            "chernoff_emp_p_t9": emp_p_t9,
            "chernoff_exact_p_t9": exact_chernoff_t9,
            "wilks_p_t9": wilks_t9,
            "interior_frac_zero": interior_frac_zero,
            "interior_emp_p_t4": interior_emp_p_t4,
            "interior_emp_p_t9": interior_emp_p_t9,
            "interior_over_chernoff_ratio_t4": interior_emp_p_t4 / exact_chernoff_t4,
            "data_selected_octant_emp_p_t4": float(np.mean(q_won_oct >= 4.0)),
            "prespecified_uo_emp_p_t4": float(np.mean(q_prespec_uo >= 4.0)),
            "data_selected_octant_emp_p_t9": float(np.mean(q_won_oct >= 9.0)),
            "prespecified_uo_emp_p_t9": float(np.mean(q_prespec_uo >= 9.0)),
        },
        "quartic_barrier_examples": [
            quartic_barrier(0.0092, 0.015),
            quartic_barrier(0.020, 0.015),
            quartic_barrier(0.045, 0.015),
            quartic_barrier(0.055, 0.015),
            quartic_barrier(0.068, 0.015),
        ],
        "exact_rational_ratios": {
            "bari_2026a_ALL_NO_tan2": f"{q_bari_no.numerator}/{q_bari_no.denominator}",
            "bari_2026a_ALL_IO_tan2": f"{q_bari_io.numerator}/{q_bari_io.denominator}",
        },
        "compression_example_s23_056": c06,
        "published_conversions_arb80": conversions,
    }


def main() -> None:
    co.refuse_optimized_python()
    out = chernoff_and_octant_calibration()
    co.write_json(co.DATA_DIR / "results_t2.json", out)
    mc = out["mc_validation"]
    print(
        f"T2 DONE: n_mc={mc['n_samples']} frac0={mc['chernoff_frac_zero']:.4f} "
        f"p_ch(4)={mc['chernoff_emp_p_t4']:.5f} vs exact {mc['chernoff_exact_p_t4']:.5f} "
        f"(wilks {mc['wilks_p_t4']:.5f}, interior_emp {mc['interior_emp_p_t4']:.5f}); "
        f"entries={len(out['published_conversions_arb80'])}"
    )


if __name__ == "__main__":
    main()
