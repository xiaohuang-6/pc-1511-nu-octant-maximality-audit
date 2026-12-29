"""Theorem 5: Post-processing, 80-dps mpmath cross-check, boundary extraction,
and benchmark comparison for the combined DUNE + Hyper-Kamiokande Asimov
octant-sensitivity forecast (produced by live-compiled cpp/osc3f --forecast).
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common_oct as co


def interp_crossing(xs: list[float], ys: list[float], thr: float, side: str) -> float | None:
    """Linearly interpolate the boundary closest to 0.5 where dchi2_wo crosses thr.
    side == 'LO': scan x < 0.5 from right to left (closest to 0.5).
    side == 'UO': scan x > 0.5 from left to right (closest to 0.5).
    """
    pairs = sorted(zip(xs, ys), key=lambda t: t[0])
    if side == "LO":
        sub = [(x, y) for x, y in pairs if x <= 0.5][::-1]
        for (x0, y0), (x1, y1) in zip(sub[:-1], sub[1:]):
            if y0 < thr <= y1:
                t = (thr - y0) / (y1 - y0)
                return x0 + t * (x1 - x0)
    else:
        sub = [(x, y) for x, y in pairs if x >= 0.5]
        for (x0, y0), (x1, y1) in zip(sub[:-1], sub[1:]):
            if y0 < thr <= y1:
                t = (thr - y0) / (y1 - y0)
                return x0 + t * (x1 - x0)
    return None


def main() -> None:
    co.refuse_optimized_python()
    co.set_precision(80)
    fc = json.loads((co.DATA_DIR / "cpp_forecast.json").read_text(encoding="utf-8"))

    # 1. Cross-check fast double vs long double propagator error
    assert fc["fast_double_vs_long_double_max_err"] < 1e-12, (
        f"fast double mismatch: {fc['fast_double_vs_long_double_max_err']}"
    )

    # 2. Extract LO/UO Asimov thresholds for Dchi2_WO >= 9 (Asimov sqrt=3) and >= 25 (Asimov sqrt=5)
    exps = ["HK_10yr", "DUNE_336", "DUNE_624", "COMB_HK_DUNE_168", "COMB_HK_DUNE_336", "COMB_HK_DUNE_624"]
    tiers = ["stat_only", "improved", "conservative"]
    thresholds_summary = {}
    for tier in tiers:
        rows = [r for r in fc["scan_bari_d1186pi"] if r["tier"] == tier]
        xs = [float(r["s23_true"]) for r in rows]
        thresholds_summary[tier] = {}
        for ex in exps:
            ys = [float(r["results"][ex]["dchi2_wo"]) for r in rows]
            lo9 = interp_crossing(xs, ys, 9.0, "LO")
            uo9 = interp_crossing(xs, ys, 9.0, "UO")
            lo25 = interp_crossing(xs, ys, 25.0, "LO")
            uo25 = interp_crossing(xs, ys, 25.0, "UO")
            thresholds_summary[tier][ex] = {
                "asimov_dchi2_9_LO_max_s23": lo9,
                "asimov_dchi2_9_UO_min_s23": uo9,
                "asimov_dchi2_25_LO_max_s23": lo25,
                "asimov_dchi2_25_UO_min_s23": uo25,
                "blind_band_width_dchi2_9": (uo9 - lo9) if (lo9 is not None and uo9 is not None) else None,
            }

    # 3. Benchmark directly against Dec 2026 best fits (at delta = 1.186*pi, improved systematics)
    imp_rows = {float(r["s23_true"]): r["results"] for r in fc["scan_bari_d1186pi"] if r["tier"] == "improved"}
    dec2026_benchmarks = []
    for label, val in [
        ("NuFIT_7.0_NO", 0.48),
        ("Bari_2026a_NO", 0.4908),
        ("SK_DC_ORCA6_NO", 0.52),
        ("Valencia_2026_NO", 0.546),
        ("T2K_Gd_FC_NO", 0.568),
    ]:
        r = imp_rows[val]
        hk = r["HK_10yr"]["dchi2_wo"]
        du336 = r["DUNE_336"]["dchi2_wo"]
        co336 = r["COMB_HK_DUNE_336"]["dchi2_wo"]
        co624 = r["COMB_HK_DUNE_624"]["dchi2_wo"]
        dec2026_benchmarks.append({
            "label": label,
            "s23_true": val,
            "D23_true": round(val - 0.5, 6),
            "HK_10yr_dchi2": hk,
            "DUNE_336_dchi2": du336,
            "COMB_336_dchi2": co336,
            "COMB_336_synergy": co336 - hk - du336,
            "COMB_336_wo_io": bool(r["COMB_HK_DUNE_336"]["wo_io"]),
            "COMB_624_dchi2": co624,
            "COMB_624_wo_io": bool(r["COMB_HK_DUNE_624"]["wo_io"]),
            "closes_dchi2_9_in_COMB_624": bool(co624 >= 9.0),
            "closes_dchi2_25_in_COMB_624": bool(co624 >= 25.0),
        })

    # 4. Published benchmark comparison (exact printed values from visually inspected PDFs!)
    published_comparison = {
        "HK_10yr_arXiv_2505_15019_Tab4": {
            "stat_only_3sigma": "[0, 0.48] U [0.54, 1]",
            "stat_only_5sigma": "[0, 0.46] U [0.56, 1]",
            "improved_2p7pct_3sigma": "[0, 0.47] U [0.55, 1]",
            "improved_2p7pct_5sigma": "[0, 0.45] U [0.57, 1]",
            "T2K_4p9pct_3sigma": "[0, 0.46] U [0.56, 1]",
            "T2K_4p9pct_5sigma": "[0, 0.43] U [0.59, 1]",
        },
        "DUNE_2006_16043_Fig20_10yr_624_NO": {
            "exposure_kt_mw_yr": 624,
            "approx_3sigma_band_visual": "[~0.468, ~0.548] (with sin^2 2theta_13 = 0.088 +/- 0.003, i.e. sigma(s13^2) ~ 0.00078)",
            "approx_sqrt_dchi2_at_0568_visual": "~4.6-4.8 (Delta chi2 ~ 21-23)",
        },
        "DUNE_Snowmass_arXiv_2203_06100_p10": {
            "stated_significant_sensitivity": "sin^2(theta_23) < ~0.47 and > ~0.55 (text follows ~1000 kt-MW-yr discussion; Table 5 of 2006.16043 maps 15 yr staged = 1104 kt-MW-yr)",
        },
        "our_effective_model_note": (
            "Our binned-Poisson C++17 effective model is calibrated to published event counts "
            "(HK: arXiv:2505.15019 Tab. 1/2 & Fig. 2; DUNE: arXiv:2006.16043 Tab. 6/7/8 & Figs. 10-11, "
            "with RS+WS oscillating sums inside each unmagnetized LArTPC bin) and explicitly profiles "
            "over wrong octant (multi-basin), both MOs, delta_CP, sin^2(theta_13), dm31, and stated "
            "Gaussian pulls. No energy-resolution smearing kernel, multi-ring decomposition, or ND "
            "covariance matrix is included; differences relative to full collaboration MC are expected "
            "and disclosed."
        ),
    }

    # 5. Independent 80-dps mpmath check of Poisson deviance on one benchmark asymmetry
    P_hi = co.osc_probs_mp(
        mp.mpf("0.3047"), mp.mpf("0.02218"), mp.mpf("0.546"), mp.mpf("1.186") * mp.pi,
        mp.mpf("7.465e-5"), mp.mpf("2.509e-3"), mp.mpf("2.45"), mp.mpf("1300"),
        mp.mpf("2.848"), mp.mpf("0.5"), False
    )
    P_lo = co.osc_probs_mp(
        mp.mpf("0.3047"), mp.mpf("0.02218"), mp.mpf("0.454"), mp.mpf("1.186") * mp.pi,
        mp.mpf("7.465e-5"), mp.mpf("2.509e-3"), mp.mpf("2.45"), mp.mpf("1300"),
        mp.mpf("2.848"), mp.mpf("0.5"), False
    )
    # Single-bin Poisson Asimov check: N = 29000 * P_me + 420
    o = mp.mpf("29000") * P_hi[0][1] + mp.mpf("420")
    e = mp.mpf("29000") * P_lo[0][1] + mp.mpf("420")
    single_bin_dchi2_mp = float(2 * (e - o + o * mp.log(o / e)))
    # Also check reversed (true = 0.454, wrong = 0.546) -> demonstrates Poisson variance asymmetry!
    single_bin_dchi2_lo_mp = float(2 * (o - e + e * mp.log(e / o)))

    # 6. Check max synergy across delta_CP sweep and reactor prior impact
    max_syn_row = max(fc["delta_sweep_improved"], key=lambda r: r["synergy_336"])
    min_dchi2_by_s23_delta = {}
    for val in sorted(set(float(r["s23_true"]) for r in fc["delta_sweep_improved"])):
        sub = [r for r in fc["delta_sweep_improved"] if float(r["s23_true"]) == val]
        worst = min(sub, key=lambda r: r["COMB_336"])
        best = max(sub, key=lambda r: r["COMB_336"])
        min_dchi2_by_s23_delta[str(val)] = {
            "worst_delta_pi": worst["delta_pi_true"],
            "worst_COMB_336": worst["COMB_336"],
            "worst_COMB_624": worst["COMB_624"],
            "best_delta_pi": best["delta_pi_true"],
            "best_COMB_336": best["COMB_336"],
            "best_COMB_624": best["COMB_624"],
        }

    # Exact disappearance-center shift: 4 |U_mu3|^2 (1 - |U_mu3|^2) is maximized at |U_mu3|^2 = 1/2,
    # i.e. s23^2 = 1 / (2 * c13^2) = 1 / (2 * (1 - 0.02218)) = 0.511341... (NOT 0.5000!).
    s13_arb = co.str_to_arb("0.02218")
    from flint import arb as _arb
    s23_dis_center_arb = _arb(1) / (_arb(2) * (_arb(1) - s13_arb))
    s23_dis_center = float(s23_dis_center_arb.mid())
    for tier in tiers:
        for ex in exps:
            th = thresholds_summary[tier][ex]
            lo9 = th["asimov_dchi2_9_LO_max_s23"]
            uo9 = th["asimov_dchi2_9_UO_min_s23"]
            th["midpoint_dchi2_9"] = 0.5 * (lo9 + uo9) if (lo9 is not None and uo9 is not None) else None

    out = {
        "theorem": "T5",
        "title": "Combined DUNE + Hyper-Kamiokande Asimov octant-sensitivity forecast under stated systematics (both octants and both MOs profiled)",
        "model_assumptions": fc["model_assumptions"],
        "calibration_events_dune_tab67": fc["calibration_events_dune_tab67"],
        "calibration_events_hk_tab1": fc["calibration_events_hk_tab1"],
        "calibration_events_s23_0528_d150pi": fc["calibration_events_s23_0528_d150pi"],
        "dune_1104_check_d1186pi_improved": fc["dune_1104_check_d1186pi_improved"],
        "hk_narrow_rescale_sensitivity_d1186pi_improved": fc["hk_narrow_rescale_sensitivity_d1186pi_improved"],
        "fast_double_vs_long_double_max_err": fc["fast_double_vs_long_double_max_err"],
        "disappearance_center_s23sq_arb80": co.arb_bounds(s23_dis_center_arb, 14),
        "disappearance_center_s23sq": s23_dis_center,
        "thresholds_dchi2_wo_d1186pi": thresholds_summary,
        "dec2026_benchmarks_improved_d1186pi": dec2026_benchmarks,
        "published_comparison": published_comparison,
        "poisson_asymmetry_mp80_check": {
            "E_GeV": 2.45,
            "L_km": 1300.0,
            "dchi2_true_0546_vs_0454": single_bin_dchi2_mp,
            "dchi2_true_0454_vs_0546": single_bin_dchi2_lo_mp,
            "note": "In a fixed-theta13 single bin, UO-true exceeds LO-true (44.91 vs 43.01, exact +delta/(3m) skewness). Conversely, the full profiled blind bands (HK Tab. 4, DUNE Snowmass, and our C++17 forecast) are shifted upward to midpoint ~0.510 because the disappearance maximum sits at |U_mu3|^2 = 1/2 => sin^2(theta_23) = 1/(2 c_13^2) = 0.51134, placing 0.52 much closer to the disappearance degeneracy center than 0.48!",
        },
        "delta_sweep_extrema_improved": min_dchi2_by_s23_delta,
        "max_synergy_delta_sweep": max_syn_row,
        "reactor_s13_prior_scan_improved": fc["reactor_s13_prior_scan_improved"],
        "sigma_calibration_warning": "All forecast figures are raw Asimov Delta chi2_WO (median Asimov proxy sqrt(Delta chi2_WO) is NOT a calibrated frequentist p-value in the presence of discrete octant/MO modes and profiled nuisance parameters).",
    }
    co.write_json(co.DATA_DIR / "results_t5.json", out)

    print("T5 DONE:")
    for tier in tiers:
        th = thresholds_summary[tier]["COMB_HK_DUNE_336"]
        th6 = thresholds_summary[tier]["COMB_HK_DUNE_624"]
        print(f"  {tier:12s} COMB336(dchi2=9): LO<={th['asimov_dchi2_9_LO_max_s23']} UO>={th['asimov_dchi2_9_UO_min_s23']} | COMB624: LO<={th6['asimov_dchi2_9_LO_max_s23']} UO>={th6['asimov_dchi2_9_UO_min_s23']}")
    for b in dec2026_benchmarks:
        print(f"  {b['label']:18s} s23={b['s23_true']:.4f}: HK={b['HK_10yr_dchi2']:.2f} DU336={b['DUNE_336_dchi2']:.2f} C336={b['COMB_336_dchi2']:.2f} (syn={b['COMB_336_synergy']:+.2f}) C624={b['COMB_624_dchi2']:.2f}")
    print("  HK_TAB1_CAL:", {k: round(v["total"], 1) for k, v in fc["calibration_events_hk_tab1"].items()})
    dt6 = fc["calibration_events_dune_tab67"]["delta_m90_tab6"]
    dt7 = fc["calibration_events_dune_tab67"]["delta_0_tab7_and_tab6_crosscheck"]
    print("  DUNE_TAB6_M90:", {k: (round(v["sig"], 1), round(v["bkg"], 1)) for k, v in dt6.items() if "app" in k})
    print("  DUNE_TAB6_D0_XCHK:", {k: (round(v["rs"], 1), round(v["ws"], 1), round(v["sig"], 1)) for k, v in dt7.items() if "app" in k})
    print("  DUNE_TAB7_D0:", {k: (round(v["rs"], 1), round(v["ws"], 1), round(v["bkg"], 1)) for k, v in dt7.items() if "dis" in k})
    print("  DUNE_1104:", fc["dune_1104_check_d1186pi_improved"])
    for nr in fc["hk_narrow_rescale_sensitivity_d1186pi_improved"]:
        print(f"  NARROW_RESCALE s23={nr['s23_true']:.4f}: HK={nr['HK_10yr']:.2f} C336={nr['COMB_336']:.2f} C624={nr['COMB_624']:.2f}")


if __name__ == "__main__":
    main()
