"""Adversarial tamper test suite (35 independent mutations) for PC-1511."""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common_oct as co


def mutate_json(path: Path, fn) -> None:
    obj = json.loads(path.read_text(encoding="utf-8"))
    fn(obj)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main() -> None:
    co.refuse_optimized_python()
    repo = Path(__file__).resolve().parent.parent
    tests = []

    def add(tid: str, desc: str, mutator, check_manifest: bool = False, skip_cpp_live: bool = True):
        tests.append((tid, desc, mutator, check_manifest, skip_cpp_live))

    # T01-T05: Theorem 1 & C++ benchmarks
    add("T01", "T1 corrupt sin2_2theta23 identity", lambda r: mutate_json(r / "data/results_t1.json", lambda o: o["symbolic"].__setitem__("sin2_2theta23", "1 - 2*D**2")))
    add("T02", "T1 flip sign of dPmm_odd_D21_zero", lambda r: mutate_json(r / "data/results_t1.json", lambda o: o["symbolic"].__setitem__("dPmm_odd_D21_zero", "+8*D*c13^2*s13^2*sin^2(D31)")))
    add("T03", "T1 perturb C++ benchmark P_hi_mm", lambda r: mutate_json(r / "data/cpp_benchmarks.json", lambda o: o["benchmarks"][0].__setitem__("P_hi_mm", o["benchmarks"][0]["P_hi_mm"] + 1e-6)))
    add("T04", "T1 corrupt C++ unitarity_err", lambda r: mutate_json(r / "data/cpp_benchmarks.json", lambda o: o["benchmarks"][1].__setitem__("unitarity_err", 1e-6)))
    add("T05", "T1 corrupt C++ cpt_err", lambda r: mutate_json(r / "data/cpp_benchmarks.json", lambda o: o["benchmarks"][2].__setitem__("cpt_err", 1e-6)))
    add("T06", "T1 mark jarlskog_even_in_D False", lambda r: mutate_json(r / "data/results_t1.json", lambda o: o["symbolic"].__setitem__("jarlskog_even_in_D", False)))

    # T07-T11: Theorem 2 (Chernoff + Arb outward-rounded enclosures)
    add("T07", "T2 corrupt Wilks/Chernoff ratio", lambda r: mutate_json(r / "data/results_t2.json", lambda o: o["boundary_table"][0].__setitem__("ratio_wilks_over_chernoff", 1.5)))
    add("T08", "T2 corrupt MC Chernoff frac_zero", lambda r: mutate_json(r / "data/results_t2.json", lambda o: o["mc_validation"].__setitem__("chernoff_frac_zero", 0.25)))
    add("T09", "T2 corrupt exact rational Bari NO tan2", lambda r: mutate_json(r / "data/results_t2.json", lambda o: o["exact_rational_ratios"].__setitem__("bari_2026a_ALL_NO_tan2", "1227/1274")))
    add("T10", "T2 shrink Arb D23 upper bound to exclude exact", lambda r: mutate_json(r / "data/results_t2.json", lambda o: o["published_conversions_arb80"][0]["bfp"]["D23"].__setitem__("hi", "-0.0095")))
    add("T11", "T2 invert Arb sin2_2theta23 lo/hi", lambda r: mutate_json(r / "data/results_t2.json", lambda o: o["published_conversions_arb80"][0]["bfp"]["sin2_2theta23"].update({"lo": "0.99999", "hi": "0.99900"})))
    add("T12", "T2 shift Arb theta23_deg enclosure", lambda r: mutate_json(r / "data/results_t2.json", lambda o: o["published_conversions_arb80"][1]["bfp"]["theta23_deg"].update({"lo": "48.0", "hi": "49.0"})))

    # T13-T17: Theorem 3 (clone scan & both-MO check)
    add("T13", "T3 shift analytic octant shift bound", lambda r: mutate_json(r / "data/results_t3.json", lambda o: o["analytic_shift_arb80"]["examples"][0]["s13sq_match_exact_leading"].update({"lo": "0.030", "hi": "0.031"})))
    add("T14", "T3 erase non-completeness disclaimer", lambda r: mutate_json(r / "data/results_t3.json", lambda o: o["clone_scans"][0].__setitem__("completeness_note", "All clones found.")))
    add("T15", "T3 corrupt generating-point flag", lambda r: mutate_json(r / "data/results_t3.json", lambda o: [s.__setitem__("is_generating_point", False) for s in o["clone_scans"][0]["solutions_found"]]))
    add("T16", "T3 perturb clone solution s13sq", lambda r: mutate_json(r / "data/results_t3.json", lambda o: o["clone_scans"][0]["solutions_found"][0].__setitem__("s13sq", o["clone_scans"][0]["solutions_found"][0]["s13sq"] + 1e-4)))
    add("T17", "T3 invalid MO branch label", lambda r: mutate_json(r / "data/results_t3.json", lambda o: o["clone_scans"][0]["min_flip_oct_prob_residual_2sigma_s13"].__setitem__("mo_branch", "BOTH")))

    # T18-T22: Theorem 4 (Bari CC BY 4.0 slices)
    add("T18", "T4 corrupt Bari source_sha256", lambda r: mutate_json(r / "data/bari2026_slices/1d_s23_ALL.json", lambda o: o.__setitem__("source_sha256", "0" * 64)))
    add("T19", "T4 perturb ALL NO Dchi2(0.5)", lambda r: mutate_json(r / "data/results_t4.json", lambda o: o["profiles_1d"]["ALL"]["NO"].__setitem__("dchi2_at_0p5_linear", 0.50)))
    add("T20", "T4 flip ALL NO preferred octant", lambda r: mutate_json(r / "data/results_t4.json", lambda o: o["profiles_1d"]["ALL"]["NO"].__setitem__("preferred_octant", "upper")))
    add("T21", "T4 mark ALL IO single-well", lambda r: mutate_json(r / "data/results_t4.json", lambda o: o["profiles_1d"]["ALL"]["IO"].__setitem__("n_local_minima_spline", 1)))
    add("T22", "T4 flip s23-s13 ridge slope sign", lambda r: mutate_json(r / "data/results_t4.json", lambda o: o["ridges_2d"]["ALL"]["s23_s13"]["NO"].__setitem__("secant_slope_048_to_055", +0.05)))

    # T23-T26: Theorem 5 (HK+DUNE forecast)
    add("T23", "T5 delete sigma calibration warning", lambda r: mutate_json(r / "data/results_t5.json", lambda o: o.__setitem__("sigma_calibration_warning", "Exact Gaussian sigma.")))
    add("T24", "T5 corrupt COMB_336 synergy arithmetic", lambda r: mutate_json(r / "data/results_t5.json", lambda o: o["dec2026_benchmarks_improved_d1186pi"][0].__setitem__("COMB_336_synergy", 99.9)))
    add("T25", "T5 corrupt mp80 Poisson asymmetry check", lambda r: mutate_json(r / "data/results_t5.json", lambda o: o["poisson_asymmetry_mp80_check"].__setitem__("dchi2_true_0454_vs_0546", 0.1)))
    add("T26", "T5 perturb Bari 0.4908 COMB_624 vs cpp_forecast", lambda r: mutate_json(r / "data/results_t5.json", lambda o: [b.__setitem__("COMB_624_dchi2", b["COMB_624_dchi2"] + 5.0) for b in o["dec2026_benchmarks_improved_d1186pi"] if b["label"] == "Bari_2026a_NO"]))

    # T27-T32: T5 disappearance center + Audit + Manifest SHA-256 + T2 interior restriction + T5 HK Tab. 2 cal
    add("T27", "Audit corrupt global-fit NO span arithmetic", lambda r: mutate_json(r / "data/literature_audit.json", lambda o: o["dec2026_no_octant_divergence"].__setitem__("span_global_fits_only_s23sq", 0.123)))
    add("T28", "T5 shift disappearance_center_s23sq to naive 0.5000", lambda r: mutate_json(r / "data/results_t5.json", lambda o: o["disappearance_center_s23sq_arb80"].update({"lo": "0.499", "hi": "0.501"})))
    add("T29", "Manifest byte tamper on LICENSE", lambda r: (r / "LICENSE").write_text((r / "LICENSE").read_text(encoding="utf-8") + " ", encoding="utf-8"), check_manifest=True)
    add("T30", "T2 drop appearance-fit Chernoff restriction flag", lambda r: mutate_json(r / "data/results_t2.json", lambda o: o["applicability_scope"].__setitem__("does_not_apply_to_appearance_fits", False)))
    add("T31", "T2 replace interior-point MC p(t>=4) with halved Chernoff value", lambda r: mutate_json(r / "data/results_t2.json", lambda o: o["mc_validation"].__setitem__("interior_emp_p_t4", 0.02275)))
    add("T32", "T5 revert HK_FHC_dis Tab. 1 calibration to buggy 2212.2", lambda r: mutate_json(r / "data/results_t5.json", lambda o: o["calibration_events_hk_tab1"]["HK_FHC_dis"].__setitem__("total", 2212.2)))
    add("T33", "T5 revert DUNE_FHC_app Tab. 6 calibration to uncalibrated 1985 sig", lambda r: mutate_json(r / "data/results_t5.json", lambda o: o["calibration_events_dune_tab67"]["delta_m90_tab6"]["DUNE_FHC_app"].__setitem__("sig", 1985.0)))
    add("T34", "T5 revert DUNE_RHC_dis Tab. 7 calibration to uncalibrated 3301 rs", lambda r: mutate_json(r / "data/results_t5.json", lambda o: o["calibration_events_dune_tab67"]["delta_0_tab7_and_tab6_crosscheck"]["DUNE_RHC_dis"].__setitem__("rs", 3301.0)))
    add("T35", "T5 inject improved > stat_only local-min violation at s23=0.480", lambda r: mutate_json(r / "data/cpp_forecast.json", lambda o: [row["results"]["DUNE_336"].__setitem__("dchi2_wo", 99.0) for row in o["scan_bari_d1186pi"] if row["tier"] == "improved" and abs(row["s23_true"] - 0.48) < 1e-9]))

    rejected = 0
    for tid, desc, mutator, check_man, skip_cpp in tests:
        with tempfile.TemporaryDirectory(prefix=f"pc1511_{tid}_") as td:
            copy = Path(td) / "repo"
            shutil.copytree(repo, copy, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
            mutator(copy)
            cmd = [sys.executable, "-B", "scripts/check_all.py"]
            if not check_man:
                cmd.append("--skip-manifest")
            if skip_cpp:
                cmd.append("--skip-cpp-live")
            proc = subprocess.run(cmd, cwd=str(copy), capture_output=True, text=True)
            if proc.returncode != 0:
                rejected += 1
                print(f"  PASS {tid}: rejected ({desc})")
            else:
                print(f"  FAIL {tid}: NOT rejected ({desc})")
                raise SystemExit(1)

    print(f"TAMPER_TESTS_REJECTED={rejected}/{len(tests)}")
    if rejected != len(tests):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
