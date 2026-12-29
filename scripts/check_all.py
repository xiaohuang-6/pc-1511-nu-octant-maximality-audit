"""Independent verifier for PC-1511 (recompiles C++17 live, checks Arb outward
enclosures, Bari SHA-256 slices, T1-T5 invariants, literature audit, and manifest).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import mpmath as mp
import numpy as np
from flint import arb

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common_oct as co
import prove_theorem_3 as pt3
import prove_theorem_4 as pt4


def check_arb_interval(name: str, exact_val: arb, box: dict) -> None:
    lo = co.str_to_arb(box["lo"])
    hi = co.str_to_arb(box["hi"])
    if not (lo <= exact_val and exact_val <= hi):
        raise ValueError(
            f"Arb enclosure failure for {name}: exact={exact_val} not in [{box['lo']}, {box['hi']}]"
        )
    if lo > hi:
        raise ValueError(f"Inverted Arb interval for {name}")


def verify_manifest(repo: Path) -> int:
    mpath = repo / "manifest.json"
    if not mpath.is_file():
        raise ValueError("manifest.json missing")
    man = json.loads(mpath.read_text(encoding="utf-8"))
    if man.get("problem") != "PC-001511" or man.get("schema") != "pc-manifest/1":
        raise ValueError("manifest schema/problem mismatch")
    files = man["files"]
    actual = set()
    for p in sorted(repo.rglob("*")):
        if (
            not p.is_file()
            or ".git" in p.parts
            or p.name == "manifest.json"
            or p.suffix in (".pyc", ".pyo")
            or "__pycache__" in p.parts
        ):
            continue
        rel = str(p.relative_to(repo))
        actual.add(rel)
        if rel not in files:
            raise ValueError(f"Unlisted file not in manifest.json: {rel}")
        raw = p.read_bytes()
        exp = files[rel]
        if len(raw) != exp["bytes"]:
            raise ValueError(f"Byte count mismatch for {rel}: {len(raw)} != {exp['bytes']}")
        sha = hashlib.sha256(raw).hexdigest()
        if sha != exp["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {rel}: {sha} != {exp['sha256']}")
    missing = set(files.keys()) - actual
    if missing:
        raise ValueError(f"Manifest references missing files: {sorted(missing)}")
    return len(files)


def run_verification(repo: Path, check_manifest: bool = True, run_cpp_live: bool = True) -> dict:
    co.refuse_optimized_python()
    co.set_precision(80)
    data = repo / "data"
    slices = data / "bari2026_slices"

    # 1. Live C++17 compilation & deterministic replay
    cpp_bench = json.loads((data / "cpp_benchmarks.json").read_text(encoding="utf-8"))
    cpp_fc = json.loads((data / "cpp_forecast.json").read_text(encoding="utf-8"))
    if run_cpp_live:
        with tempfile.TemporaryDirectory(prefix="pc1511_cpp_") as td:
            exe = Path(td) / "osc3f"
            cmd = ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-Werror", str(repo / "cpp/osc3f.cpp"), "-o", str(exe)]
            subprocess.run(cmd, check=True)
            b_out = subprocess.check_output([str(exe), "--benchmarks"], text=True)
            f_out = subprocess.check_output([str(exe), "--forecast"], text=True)
            if b_out != (data / "cpp_benchmarks.json").read_text(encoding="utf-8"):
                raise ValueError("Live C++17 --benchmarks output differs from data/cpp_benchmarks.json")
            if f_out != (data / "cpp_forecast.json").read_text(encoding="utf-8"):
                raise ValueError("Live C++17 --forecast output differs from data/cpp_forecast.json")

    # 2. Verify Theorem 1
    t1 = json.loads((data / "results_t1.json").read_text(encoding="utf-8"))
    if t1["symbolic"]["sin2_2theta23"] != "1 - 4*D**2":
        raise ValueError("T1 sin2_2theta23 mismatch")
    if t1["symbolic"]["dPmm_odd_D21_zero"] != "-8*D*c13^2*s13^2*sin^2(D31)":
        raise ValueError("T1 dPmm_odd_D21_zero mismatch")
    if t1["symbolic"]["dPme_odd_D21_zero"] != "+8*D*c13^2*s13^2*sin^2(D31)":
        raise ValueError("T1 dPme_odd_D21_zero mismatch")
    if not t1["symbolic"]["jarlskog_even_in_D"]:
        raise ValueError("T1 jarlskog_even_in_D must be True")
    if t1["symbolic"]["sympy_vs_bilinear_residual"] >= 1e-35:
        raise ValueError("T1 sympy_vs_bilinear_residual too large")

    # Independent live 80-dps mpmath cross-check of ALL 16 C++ benchmark points + sign check
    if len(cpp_bench["benchmarks"]) != 16:
        raise ValueError(f"Expected 16 C++ benchmarks, got {len(cpp_bench['benchmarks'])}")
    max_live_err = 0.0
    for b in cpp_bench["benchmarks"]:
        E = mp.mpf(repr(b["E_GeV"]))
        L = mp.mpf(repr(b["L_km"]))
        rho = mp.mpf(repr(b["rho_gcm3"]))
        Ye = mp.mpf(repr(b["Ye"]))
        D23 = mp.mpf(repr(b["D23"]))
        delta = mp.mpf(repr(b["delta_pi"])) * mp.pi
        dm31 = mp.mpf("-2.444e-3") if b["io"] else mp.mpf("2.509e-3")
        Phi = co.osc_probs_mp(mp.mpf("0.3047"), mp.mpf("0.02218"), mp.mpf("0.5") + D23, delta, mp.mpf("7.465e-5"), dm31, E, L, rho, Ye, bool(b["anti"]))
        Plo = co.osc_probs_mp(mp.mpf("0.3047"), mp.mpf("0.02218"), mp.mpf("0.5") - D23, delta, mp.mpf("7.465e-5"), dm31, E, L, rho, Ye, bool(b["anti"]))
        err = float(max(
            abs(Phi[1][1] - mp.mpf(repr(b["P_hi_mm"]))),
            abs(Phi[0][1] - mp.mpf(repr(b["P_hi_me"]))),
            abs((Phi[1][1] - Plo[1][1]) - mp.mpf(repr(b["dP_oct_mm"]))),
            abs((Phi[0][1] - Plo[0][1]) - mp.mpf(repr(b["dP_oct_me"]))),
        ))
        if err >= 1e-14:
            raise ValueError(f"T1 live mp80 mismatch at {b['name']}: {err}")
        if float(b["unitarity_err"]) >= 1e-14 or float(b["cpt_err"]) >= 1e-14:
            raise ValueError(f"T1 unitarity/CPT violation at {b['name']}")
        max_live_err = max(max_live_err, err)
    if t1["numerical_crosscheck"]["max_prob_err_cpp_vs_80dps_mp"] >= 1e-14:
        raise ValueError("T1 max_prob_err_cpp_vs_80dps_mp too large")
    if t1["numerical_crosscheck"]["earth_3layer_err_cpp_vs_80dps_mp"] >= 1e-14:
        raise ValueError("T1 earth_3layer_err too large")

    # 3. Verify Theorem 2 (live Arb outward-rounded containment + appearance interior-point restriction!)
    t2 = json.loads((data / "results_t2.json").read_text(encoding="utf-8"))
    scope = t2.get("applicability_scope", {})
    if scope.get("does_not_apply_to_appearance_fits") is not True:
        raise ValueError("T2 missing does_not_apply_to_appearance_fits=True restriction")
    if "one-parameter two-flavor disappearance toy" not in scope.get("chernoff_rule", "").lower():
        raise ValueError("T2 Chernoff rule missing one-parameter disappearance toy restriction")
    if "interior point" not in scope.get("interior_point_explanation", "").lower():
        raise ValueError("T2 missing interior-point explanation for appearance fits")
    s23_b_exact = arb(1) / (arb(2) * (arb(1) - co.str_to_arb("0.02218")))
    check_arb_interval("T2.three_flavor_disappearance_boundary", s23_b_exact, scope["three_flavor_disappearance_boundary_arb80"])
    for row in t2["boundary_table"]:
        ta = arb(row["delta_chi2"])
        pw = (ta / 2).sqrt().erfc()
        pc = pw / 2
        if abs(row["p_naive_wilks_chi2_1"] - float(pw.mid())) > 1e-12:
            raise ValueError("T2 Wilks p mismatch")
        if abs(row["p_chernoff_half_chi2_1"] - float(pc.mid())) > 1e-12:
            raise ValueError("T2 Chernoff p mismatch")
        if abs(row["ratio_wilks_over_chernoff"] - 2.0) > 1e-12:
            raise ValueError("T2 Wilks/Chernoff ratio != 2")
        if "one-parameter two-flavor disappearance toy" not in row["note"].lower():
            raise ValueError("T2 boundary_table note missing toy restriction")
    mc = t2["mc_validation"]
    if not (0.49 <= mc["chernoff_frac_zero"] <= 0.51):
        raise ValueError("T2 Chernoff frac_zero out of tolerance")
    if abs(mc["chernoff_emp_p_t4"] - mc["chernoff_exact_p_t4"]) > 0.003:
        raise ValueError("T2 Chernoff MC mismatch at t=4")
    if mc["interior_frac_zero"] != 0.0:
        raise ValueError("T2 interior-point null must have frac_zero == 0.0")
    if abs(mc["interior_emp_p_t4"] - mc["wilks_p_t4"]) > 0.003:
        raise ValueError("T2 interior-point MC mismatch vs Wilks chi2_1 at t=4")
    if mc["interior_emp_p_t4"] <= 1.7 * mc["chernoff_exact_p_t4"]:
        raise ValueError("T2 interior-point MC must exceed halved Chernoff p by ~2x")
    if t2["exact_rational_ratios"]["bari_2026a_ALL_NO_tan2"] != "1227/1273":
        raise ValueError("T2 Bari NO rational tan2 mismatch")
    if t2["exact_rational_ratios"]["bari_2026a_ALL_IO_tan2"] != "2723/2277":
        raise ValueError("T2 Bari IO rational tan2 mismatch")

    n_arb_checked = 0
    rad2deg = arb(180) / arb.pi()
    for entry in t2["published_conversions_arb80"]:
        for key in ("bfp", "lo1", "hi1", "lo3", "hi3"):
            if key not in entry:
                continue
            item = entry[key]
            s = co.str_to_arb(item["s23sq_input"])
            check_arb_interval(f"{entry['label']}.{key}.D23", s - arb(1) / arb(2), item["D23"])
            check_arb_interval(f"{entry['label']}.{key}.sin2_2", arb(4) * s * (arb(1) - s), item["sin2_2theta23"])
            check_arb_interval(f"{entry['label']}.{key}.tan2", s / (arb(1) - s), item["ratio_Umu3sq_over_Utau3sq"])
            check_arb_interval(f"{entry['label']}.{key}.th_deg", s.sqrt().asin() * rad2deg, item["theta23_deg"])
            n_arb_checked += 1
    if n_arb_checked < 60:
        raise ValueError(f"Expected >= 60 Arb conversion records, got {n_arb_checked}")

    # 4. Verify Theorem 3
    t3 = json.loads((data / "results_t3.json").read_text(encoding="utf-8"))
    for ex in t3["analytic_shift_arb80"]["examples"]:
        s23 = co.str_to_arb(ex["s23sq_true"])
        s13 = co.str_to_arb("0.02218")
        r = s23 / (arb(1) - s23)
        s13p = (arb(1) - (arb(1) - arb(4) * r * s13 * (arb(1) - s13)).sqrt()) / arb(2)
        check_arb_interval(f"T3.shift.{ex['s23sq_true']}", s13p, ex["s13sq_match_exact_leading"])
    if len(t3["clone_scans"]) != 5:
        raise ValueError("Expected 5 T3 clone scans")
    total_sols_found = 0
    for sc in t3["clone_scans"]:
        if "no completeness" not in sc["completeness_note"].lower() and "not claimed" not in sc["completeness_note"].lower():
            raise ValueError(f"T3 {sc['experiment']} missing non-completeness disclosure")
        n_gen = sum(1 for s in sc["solutions_found"] if s["is_generating_point"])
        if n_gen != 1:
            raise ValueError(f"T3 {sc['experiment']} gen count != 1: {n_gen}")
        if sc["n_solutions_found_incl_gen"] != len(sc["solutions_found"]):
            raise ValueError(f"T3 {sc['experiment']} count mismatch")
        if sc["n_nongenerating_clones_found"] != len(sc["solutions_found"]) - 1:
            raise ValueError(f"T3 {sc['experiment']} non-gen count mismatch")
        mwo = sc["min_flip_oct_prob_residual_2sigma_s13"]
        if mwo["mo_branch"] not in ("NO", "IO") or mwo["residual"] < 0.0:
            raise ValueError(f"T3 {sc['experiment']} invalid flip-oct residual")
        for s in sc["solutions_found"]:
            dm_c = pt3.DM31_NO if s["mo_branch"] == "NO" else -(pt3.DM31_NO - pt3.DM21)
            xd = math.radians(s["delta_deg"])
            r1 = float(pt3.p_me_vec(s["s13sq"], xd, s["s23sq"], dm_c, sc["E_GeV"], sc["L_km"], sc["rho_gcm3"], False)) - sc["p_nu_target"]
            r2 = float(pt3.p_me_vec(s["s13sq"], xd, s["s23sq"], dm_c, sc["E_GeV"], sc["L_km"], sc["rho_gcm3"], True)) - sc["p_anu_target"]
            if math.hypot(r1, r2) >= 1e-10:
                raise ValueError(f"T3 live residual check failed at {sc['experiment']}: {math.hypot(r1, r2)}")
            total_sols_found += 1

    # 5. Verify Theorem 4 (live Bari slice checksums + recomputation)
    t4 = json.loads((data / "results_t4.json").read_text(encoding="utf-8"))
    checksums = json.loads((slices / "source_checksums.json").read_text(encoding="utf-8"))
    for ds in ("SolRea_JUNO_ACdis", "SolRea_JUNO_AC", "ALL"):
        obj = json.loads((slices / f"1d_s23_{ds}.json").read_text(encoding="utf-8"))
        if obj["source_sha256"] != checksums[obj["source_file"]]:
            raise ValueError(f"T4 Bari SHA mismatch on {ds}")
        if obj["source_sha256"] != t4["profiles_1d"][ds]["source_sha256"]:
            raise ValueError(f"T4 stored SHA mismatch on {ds}")
        x = np.array([float(r[0]) for r in obj["rows"]])
        yno = np.array([float(r[1]) for r in obj["rows"]])
        yio = np.array([float(r[2]) for r in obj["rows"]])
        lin_no = float(np.interp(0.5, x, yno))
        if abs(lin_no - t4["profiles_1d"][ds]["NO"]["dchi2_at_0p5_linear"]) > 1e-9:
            raise ValueError(f"T4 live linear interp mismatch on {ds} NO")
        lin_io = float(np.interp(0.5, x, yio))
        if abs(lin_io - t4["profiles_1d"][ds]["IO"]["dchi2_at_0p5_linear"]) > 1e-9:
            raise ValueError(f"T4 live linear interp mismatch on {ds} IO")
    if abs(t4["profiles_1d"]["ALL"]["offset_io_minus_no"] - 15.339022) > 1e-6:
        raise ValueError("T4 ALL offset mismatch")
    if t4["profiles_1d"]["ALL"]["NO"]["preferred_octant"] != "lower":
        raise ValueError("T4 ALL NO preferred octant must be lower")
    if t4["profiles_1d"]["ALL"]["IO"]["preferred_octant"] != "upper":
        raise ValueError("T4 ALL IO preferred octant must be upper")
    if not t4["profiles_1d"]["ALL"]["NO"]["uo_grid_monotone_increasing"]:
        raise ValueError("T4 ALL NO upper octant should be monotone increasing")
    if t4["profiles_1d"]["ALL"]["IO"]["n_local_minima_spline"] < 2:
        raise ValueError("T4 ALL IO should have double-well (>=2 local minima)")
    # Check empirical negative slope in s23_s13 ALL NO (larger s23 -> smaller s13)
    if t4["ridges_2d"]["ALL"]["s23_s13"]["NO"]["secant_slope_048_to_055"] >= 0.0:
        raise ValueError("T4 expected negative s23-s13 degeneracy slope in ALL NO")

    # 6. Verify Theorem 5 (forecast consistency + live mp80 Poisson asymmetry + synergy)
    t5 = json.loads((data / "results_t5.json").read_text(encoding="utf-8"))
    if t5["fast_double_vs_long_double_max_err"] >= 1e-12:
        raise ValueError("T5 fast double vs long double error too large")
    if "NOT a calibrated frequentist p-value" not in t5["sigma_calibration_warning"]:
        raise ValueError("T5 missing sigma calibration warning")
    for bm in t5["dec2026_benchmarks_improved_d1186pi"]:
        syn = bm["COMB_336_dchi2"] - bm["HK_10yr_dchi2"] - bm["DUNE_336_dchi2"]
        if abs(syn - bm["COMB_336_synergy"]) > 1e-8:
            raise ValueError(f"T5 synergy arithmetic mismatch at {bm['label']}")
    # Live 80-dps mpmath check of Poisson variance asymmetry (LO > UO at equal |D23|)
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
    o = mp.mpf("29000") * P_hi[0][1] + mp.mpf("420")
    e = mp.mpf("29000") * P_lo[0][1] + mp.mpf("420")
    d_hi = float(2 * (e - o + o * mp.log(o / e)))
    d_lo = float(2 * (o - e + e * mp.log(e / o)))
    if abs(d_hi - t5["poisson_asymmetry_mp80_check"]["dchi2_true_0546_vs_0454"]) > 1e-11:
        raise ValueError("T5 mp80 Poisson check mismatch (hi)")
    if abs(d_lo - t5["poisson_asymmetry_mp80_check"]["dchi2_true_0454_vs_0546"]) > 1e-11:
        raise ValueError("T5 mp80 Poisson check mismatch (lo)")
    if not (d_hi > d_lo):
        raise ValueError("T5 single-bin Poisson deviance skewness violated (expected UO-true > LO-true)")
    s23_ctr_exact = arb(1) / (arb(2) * (arb(1) - co.str_to_arb("0.02218")))
    check_arb_interval("T5.disappearance_center_s23sq", s23_ctr_exact, t5["disappearance_center_s23sq_arb80"])
    # Verify HK Table 2 calibration at exact arXiv:2505.15019 Tab. 1 parameters (survival oscillation included!)
    hkt1 = t5["calibration_events_hk_tab1"]
    if abs(hkt1["HK_FHC_dis"]["total"] - 8845.1) > 10.0:
        raise ValueError(f"T5 HK_FHC_dis Tab. 2 calibration mismatch: {hkt1['HK_FHC_dis']['total']} vs 8845.1")
    if abs(hkt1["HK_RHC_dis"]["total"] - 12027.2) > 10.0:
        raise ValueError(f"T5 HK_RHC_dis Tab. 2 calibration mismatch: {hkt1['HK_RHC_dis']['total']} vs 12027.2")
    if abs(hkt1["HK_FHC_app"]["total"] - 2785.3) > 20.0:
        raise ValueError(f"T5 HK_FHC_app Tab. 2 calibration mismatch: {hkt1['HK_FHC_app']['total']} vs 2785.3")
    if abs(hkt1["HK_RHC_app"]["total"] - 1542.7) > 20.0:
        raise ValueError(f"T5 HK_RHC_app Tab. 2 calibration mismatch: {hkt1['HK_RHC_app']['total']} vs 1542.7")
    if len(t5["hk_narrow_rescale_sensitivity_d1186pi_improved"]) != 2:
        raise ValueError("T5 missing narrow-rescale sensitivity check")
    # Verify DUNE Table 6/7 calibration at exact arXiv:2006.16043 Table 8 NO parameters (336 kt-MW-yr)
    dt6 = t5["calibration_events_dune_tab67"]["delta_m90_tab6"]
    dt7 = t5["calibration_events_dune_tab67"]["delta_0_tab7_and_tab6_crosscheck"]
    if abs(dt6["DUNE_FHC_app"]["sig"] - 1409.0) > 5.0 or abs(dt6["DUNE_FHC_app"]["bkg"] - 362.0) > 1.0:
        raise ValueError(f"T5 DUNE_FHC_app Tab. 6 calibration mismatch: {dt6['DUNE_FHC_app']}")
    if abs(dt6["DUNE_RHC_app"]["sig"] - 259.0) > 5.0 or abs(dt6["DUNE_RHC_app"]["bkg"] - 216.0) > 1.0:
        raise ValueError(f"T5 DUNE_RHC_app Tab. 6 calibration mismatch: {dt6['DUNE_RHC_app']}")
    if abs(dt7["DUNE_FHC_dis"]["rs"] - 7235.0) > 15.0 or abs(dt7["DUNE_FHC_dis"]["ws"] - 542.0) > 5.0 or abs(dt7["DUNE_FHC_dis"]["bkg"] - 275.0) > 1.0:
        raise ValueError(f"T5 DUNE_FHC_dis Tab. 7 calibration mismatch: {dt7['DUNE_FHC_dis']}")
    if abs(dt7["DUNE_RHC_dis"]["rs"] - 2656.0) > 15.0 or abs(dt7["DUNE_RHC_dis"]["ws"] - 1590.0) > 5.0 or abs(dt7["DUNE_RHC_dis"]["bkg"] - 142.0) > 1.0:
        raise ValueError(f"T5 DUNE_RHC_dis Tab. 7 calibration mismatch: {dt7['DUNE_RHC_dis']}")
    # Independent Table 6 delta=0 cross-check (FHC 1174, RHC 317)
    if abs(dt7["DUNE_FHC_app"]["sig"] - 1174.0) > 50.0 or abs(dt7["DUNE_RHC_app"]["sig"] - 317.0) > 15.0:
        raise ValueError(f"T5 DUNE Tab. 6 delta=0 cross-check mismatch: {dt7['DUNE_FHC_app']['sig']}, {dt7['DUNE_RHC_app']['sig']}")
    # Global monotonicity sanity guards across all forecast rows (catches local-minimum traps!)
    by_ts = {(r["tier"], float(r["s23_true"])): r["results"] for r in cpp_fc["scan_bari_d1186pi"]}
    all_s23 = sorted(set(float(r["s23_true"]) for r in cpp_fc["scan_bari_d1186pi"]))
    for sv in all_s23:
        for ex in ("HK_10yr", "DUNE_336", "DUNE_624", "COMB_HK_DUNE_168", "COMB_HK_DUNE_336", "COMB_HK_DUNE_624"):
            vst = by_ts[("stat_only", sv)][ex]["dchi2_wo"]
            vim = by_ts[("improved", sv)][ex]["dchi2_wo"]
            vco = by_ts[("conservative", sv)][ex]["dchi2_wo"]
            if not (vst + 1e-3 >= vim and vim + 1e-3 >= vco):
                raise ValueError(f"T5 syst monotonicity violated at s23={sv} {ex}: st={vst} imp={vim} con={vco}")
        for tr in ("stat_only", "improved", "conservative"):
            rr = by_ts[(tr, sv)]
            if not (rr["COMB_HK_DUNE_624"]["dchi2_wo"] + 1e-3 >= rr["COMB_HK_DUNE_336"]["dchi2_wo"] >= rr["COMB_HK_DUNE_168"]["dchi2_wo"] - 1e-3):
                raise ValueError(f"T5 exposure monotonicity violated at {tr} s23={sv}")
            if not (rr["DUNE_624"]["dchi2_wo"] + 1e-3 >= rr["DUNE_336"]["dchi2_wo"]):
                raise ValueError(f"T5 DUNE exposure monotonicity violated at {tr} s23={sv}")
    # Also ensure cpp_forecast scan has nonzero rows and valid MO flags
    if len(cpp_fc["scan_bari_d1186pi"]) != 48:
        raise ValueError(f"Expected 48 forecast rows, got {len(cpp_fc['scan_bari_d1186pi'])}")
    # Confirm Bari 2026.a NO (0.4908) threshold check matches live json
    b_row = [r for r in cpp_fc["scan_bari_d1186pi"] if r["tier"] == "improved" and abs(r["s23_true"] - 0.4908) < 1e-9]
    if len(b_row) != 1:
        raise ValueError("T5 missing improved s23=0.4908 row")
    b_t5 = [b for b in t5["dec2026_benchmarks_improved_d1186pi"] if b["label"] == "Bari_2026a_NO"][0]
    if abs(b_row[0]["results"]["COMB_HK_DUNE_624"]["dchi2_wo"] - b_t5["COMB_624_dchi2"]) > 1e-9:
        raise ValueError("T5 Bari 0.4908 COMB_624 mismatch vs cpp_forecast.json")

    # 7. Verify Primary-Source Audit
    aud = json.loads((data / "literature_audit.json").read_text(encoding="utf-8"))
    if aud["n_checks"] != len(aud["checks"]) or aud["n_checks"] < 13:
        raise ValueError("Audit check count mismatch")
    div = aud["dec2026_no_octant_divergence"]
    if abs(div["span_global_fits_only_s23sq"] - (0.546 - 0.480)) > 1e-12:
        raise ValueError("Audit global-fit span arithmetic mismatch")
    if abs(div["span_NO_best_fit_s23sq"] - (0.568 - 0.480)) > 1e-12:
        raise ValueError("Audit total NO span arithmetic mismatch")

    # 8. Manifest SHA-256 check
    n_manifest = verify_manifest(repo) if check_manifest else 0

    return {
        "problem": "PC-001511",
        "t1_benchmarks": len(cpp_bench["benchmarks"]),
        "t1_live_mp80_max_err": float(f"{max_live_err:.3e}"),
        "t2_arb_conversions_checked": n_arb_checked,
        "t2_interior_point_mc_ok": True,
        "t3_clone_scans": len(t3["clone_scans"]),
        "t3_solutions_found_total": total_sols_found,
        "t4_datasets_verified": 3,
        "t4_all_offset_io_minus_no": t4["profiles_1d"]["ALL"]["offset_io_minus_no"],
        "t5_dune_tab67_calibrated": True,
        "t5_forecast_rows": len(cpp_fc["scan_bari_d1186pi"]),
        "t5_hk_tab2_dis_calibrated": True,
        "t5_monotonicity_ok": True,
        "t5_mp80_asym_hi_gt_lo": bool(d_hi > d_lo),
        "audit_checks": aud["n_checks"],
        "audit_discrepancies_flagged": aud["n_discrepancies_flagged"],
        "manifest_sha256_verified": n_manifest,
        "cpp_live_recompiled": bool(run_cpp_live),
    }


def main() -> None:
    co.refuse_optimized_python()
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-manifest", action="store_true")
    ap.add_argument("--skip-cpp-live", action="store_true")
    args = ap.parse_args()
    repo = Path(__file__).resolve().parent.parent
    summary = run_verification(
        repo,
        check_manifest=not args.skip_manifest,
        run_cpp_live=not args.skip_cpp_live,
    )
    print("PC-1511 VERIFICATION PASSED")
    for k in sorted(summary):
        print(f"  {k}: {summary[k]}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
