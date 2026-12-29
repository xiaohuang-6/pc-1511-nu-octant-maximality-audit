"""Primary-source literature and arithmetic consistency audit for PC-1511.

Covers all 5 PC-1511 card sources plus 7 key supporting sources (12 total),
recording exact PDF-printed checks and real discrepancies discovered during
direct inspection. No third-party PDFs or TeX files are redistributed.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common_oct as co


def check_deg_from_s23(s23sq: float) -> float:
    return math.degrees(math.asin(math.sqrt(s23sq)))


def main() -> None:
    co.refuse_optimized_python()

    # Load Bari checksums
    checksums = json.loads((co.SLICES_DIR / "source_checksums.json").read_text(encoding="utf-8"))
    # Verify slices match recorded Bari archive checksums
    for ds in ["SolRea_JUNO_ACdis", "SolRea_JUNO_AC", "ALL"]:
        obj = json.loads((co.SLICES_DIR / f"1d_s23_{ds}.json").read_text(encoding="utf-8"))
        assert obj["source_sha256"] == checksums[obj["source_file"]]

    checks = []

    def add_check(cid: str, source: str, claim: str, status: str, detail: str, numeric_diff: float | None = None):
        checks.append({
            "id": cid,
            "source": source,
            "claim": claim,
            "status": status,
            "detail": detail,
            "numeric_diff": numeric_diff,
        })

    # 1. Card source: Snowmass 2021 Neutrino Frontier Report (arXiv:2211.08641v2)
    add_check(
        "A01", "arXiv:2211.08641v2 (card: posed)",
        "States theta_23 octant and proximity to 45 deg as one of three primary oscillation unknowns.",
        "verified",
        "PDF lines ~704-722 explicitly enumerate mass ordering, theta_23 octant (>/<45 deg), and delta_CP.",
    )

    # 2. Card source: Bari release 2026.a (global-nu.org/results.html) & arXiv:2612.34662
    add_check(
        "A02", "global-nu.org/results.html (card: progress, CC BY 4.0)",
        "Preliminary ALL NO minimum at sin^2(theta_23)=0.4908, offset(IO-NO)=+15.339022.",
        "verified",
        "Verified against SHA-256-locked bari2026_1D_ALL.txt.gz (header generated 2026-11-15); grid min 0.491514 (Dchi2_NO=0.00049).",
        numeric_diff=abs(0.491514 - 0.4908),
    )
    add_check(
        "A03", "arXiv:2612.34662v1 Tab. II (post-card-check: 21 Dec 2026)",
        "Accompanying paper prints delta/pi 2sigma lower bound 0.920 vs bari2026_summary.csv 0.920501.",
        "discrepancy_minor_rounding",
        "0.920501 rounds to 0.921 (half-up) or 0.920 (half-to-even/truncate). Also prints nominal N_sigma^alpha = sqrt(15.339) = 3.9 without non-Wilks/discrete-mode calibration.",
        numeric_diff=abs(0.920501 - 0.920),
    )
    add_check(
        "A04", "arXiv:2612.34662v1 Tab. II vs CSV",
        "sin^2(theta_23) ALL NO=0.4908 (1s 0.4703-0.5383, 2s 0.4557-0.5594, 3s 0.4439-0.5735); IO=0.5446.",
        "verified",
        "Matches bari2026_summary.csv to all printed digits (Tab. II reports '1sigma' = (3s_hi - 3s_lo)/(6*bfp): (0.573494-0.443861)/(6*0.4908) = 4.40%).",
        numeric_diff=abs(((0.573494 - 0.443861) / (6 * 0.4908)) * 100 - 4.4),
    )

    # 3. Card source: NuFIT 6.0 (arXiv:2410.05380v2)
    th_nf6_no = check_deg_from_s23(0.470)
    add_check(
        "A05", "arXiv:2410.05380v2 Tab. 1 (card: restated)",
        "With IC24+SK: NO sin^2(theta_23)=0.470 (+0.017/-0.013), theta_23=43.3 deg; IO=0.550 (+0.012/-0.015), 47.9 deg.",
        "verified",
        f"Exact arcsin(sqrt(0.470)) = {th_nf6_no:.3f} deg (prints 43.3 deg); arcsin(sqrt(0.550)) = {check_deg_from_s23(0.550):.3f} deg (prints 47.9 deg).",
        numeric_diff=abs(th_nf6_no - 43.3),
    )

    # 4. Card source: Jin et al. SK+DeepCore+ORCA6(+JUNO 207d) (arXiv:2610.12208v2)
    chi2_sum = 991.4 + 207.7 + 507.8
    chi2_comb = 1736.8
    add_check(
        "A06", "arXiv:2610.12208v2 Tab. I (card: restated)",
        "Combined chi2/ndof = 1736.8/1580 (NO) vs 1747.8/1580 (IO); sum of individual fits is 1706.9/1580.",
        "verified_with_caveat",
        f"991.4+207.7+507.8 = {chi2_sum:.1f} (+{chi2_comb - chi2_sum:.1f} combination penalty from shared nuisance pulls and parameter shifts); 930+200+450 = 1580; 1747.8-1736.8 = 11.0 (Fig. caption gives T = -11.03).",
        numeric_diff=abs(chi2_comb - chi2_sum),
    )
    add_check(
        "A07", "arXiv:2610.12208v2 Tab. I (card: restated)",
        "sin^2(theta_13) fixed at 0.022; sin^2(theta_23) = 0.52 (+0.03/-0.04) with octant Dchi2 = 0.3.",
        "verified_with_caveat",
        "Note fixed sin^2(theta_13) = 0.022 (not profiled over reactor prior) and rounded 2-digit reporting (0.52 vs 0.009-0.02 shifts matter in global fits). Tab. II adds JUNO 207d -> Dchi2(IO-NO) = 15.1.",
    )

    # 5. Card source: T2K-Gd (arXiv:2611.32106v2)
    add_check(
        "A08", "arXiv:2611.32106v2 Tab. 4 & Tab. 5 (card: restated; visually inspected p. 16)",
        "Table 5 column header typo 'Delta m^2_{13} IO' and blank 1sigma C.L. cells for IO delta_CP and sin^2(theta_23).",
        "discrepancy_typo_and_blank",
        "PDF page 16 visually verified: Tab. 5 rightmost column header prints 'Delta m^2_{13} IO' (value 2.486 x 10^-3 eV^2 is |Delta m^2_{31}| IO, as text above says 'Delta m^2_{32}(NO)/|Delta m^2_{31}|(IO)'). Also both IO 1sigma C.L. cells (delta_CP and sin^2(theta_23)) are blank (consistent with global FC excluding IO at >1sigma), while NO sin^2(theta_23)=0.568 has disjoint 1sigma [0.464,0.482] U [0.532,0.582].",
    )

    # 6. Supporting Dec 2026: NuFIT 7.0 (arXiv:2612.27390v1)
    th_nf7_ic = check_deg_from_s23(0.480)
    th_nf7_tb_io = check_deg_from_s23(0.548)
    add_check(
        "A09", "arXiv:2612.27390v1 Tab. 2 (post-card-check: 16 Dec 2026)",
        "TM-IC23 NO sin^2(theta_23)=0.480 (+0.076/-0.015), theta_23=43.86 deg; TM-tables NO=0.480 (+0.025/-0.015), 43.83 deg.",
        "verified",
        f"Exact arcsin(sqrt(0.480)) = {th_nf7_ic:.3f} deg (0.4796 -> 43.83 deg, 0.4801 -> 43.86 deg; rounding below 3rd decimal). IO lower octant disfavored by 3 (TM-IC23) / 2.5 (TM-tables) units of chi2; IO theta_23=47.77 deg matches {th_nf7_tb_io:.2f} deg.",
        numeric_diff=abs(th_nf7_ic - 43.86),
    )

    # 7. Supporting Dec 2026: Valencia 2026 (arXiv:2612.18488v1)
    th_val_no = check_deg_from_s23(0.546)
    th_val_lo1 = check_deg_from_s23(0.546 - 0.024)
    th_val_io = check_deg_from_s23(0.557)
    add_check(
        "A10", "arXiv:2612.18488v1 Tab. I (post-card-check: 11 Dec 2026)",
        "Global NO sin^2(theta_23)=0.546 (+0.017/-0.024), theta_23=47.64 (+0.98/-1.35) deg; IO=0.557, 48.24 deg.",
        "verified_with_rounding_note",
        f"Exact arcsin(sqrt(0.546))={th_val_no:.3f} deg; lower 1s endpoint 0.522 gives {th_val_lo1:.2f} deg vs printed 47.64-1.35=46.29 deg; IO 0.557 gives {th_val_io:.2f} deg vs 48.24 deg (consistent with unrounded grid values ~0.5225 and ~0.5565). Notably prefers UPPER octant in NO (>1sigma), OPPOSITE to NuFIT 7.0 (0.480) and Bari 2026.a (0.4908)!",
        numeric_diff=abs(th_val_lo1 - (47.64 - 1.35)),
    )

    # 8. Supporting: Bari 2025 pre-JUNO (arXiv:2503.07752)
    add_check(
        "A11", "arXiv:2503.07752 Tab. I (pre-JUNO baseline)",
        "Pre-JUNO NO sin^2(theta_23)=0.473 (1s 0.460-0.496, 3s 0.437-0.581), IO=0.545, Dchi2(IO-NO)=+5.0.",
        "verified",
        "Shows post-JUNO shift in Bari from 0.473 (2025, 1.1sigma lower octant) to 0.4908 (2026.a, 0.3sigma nominal) while Dchi2(IO-NO) moved from +5.0 to +15.339.",
    )

    # 9. Supporting: T2K+NOvA Joint Nature 2025 (arXiv:2510.19888v2; card settled[2] via PMC12545204)
    add_check(
        "A12", "arXiv:2510.19888v2 (Nature 646, 818-824, 2025; card settled[2])",
        "Joint T2K+NOvA: upper-octant BF=3.5 with reactor prior vs lower-octant BF=1.2 without reactor prior; sin^2(theta_23)=0.561 (LO min 0.470).",
        "verified",
        "Directly illustrates reactor theta_13 prior role proved in Theorem 3! Removing the reactor constraint flips the Bayes-factor octant preference.",
    )

    # 10. Supporting: Hyper-K (arXiv:2505.15019 Tab. 2, Tab. 4, Fig. 2 & Fig. 6L visually verified) & DUNE Snowmass (arXiv:2203.06100 p. 10)
    add_check(
        "A13", "arXiv:2505.15019 Tab. 2/4 & Fig. 2/6L (PDF pp. 9, 13-14) & arXiv:2203.06100 p. 10",
        "HK 10 yr (27e21 POT, 1:3): Tab. 2 (with survival osc) FHC 1Rmu=8845.1, RHC 1Rmu=12027.2, FHC 1Re=2785.3, RHC 1Re=1542.7; Tab. 4 3sigma [0,0.48]U[0.54,1] (stat), [0,0.47]U[0.55,1] (improved 2.7%), [0,0.46]U[0.56,1] (T2K 4.9%). DUNE: ~<0.47 and ~>0.55.",
        "verified",
        "Visually confirmed HK Tab. 2 & Fig. 2 (PDF p. 9, 0.25-3.0 GeV 1Rmu spectrum), Tab. 4 (PDF p. 13), Fig. 6L (PDF p. 14), and DUNE p. 10 text. Both HK Tab. 4 ([0.48,0.54], [0.47,0.55], [0.46,0.56]) and DUNE (~0.47, ~0.55) blind bands have midpoint 0.510, matching the exact disappearance maximum |U_mu3|^2 = 1/2 => sin^2(theta_23) = 1/(2 c_13^2) = 0.51134 proved in Theorems 1 and 5.",
    )

    # 11. Supporting: DUNE Long-Baseline Sensitivity (arXiv:2006.16043, PDF pp. 20-21, 29 visually inspected)
    add_check(
        "A14", "arXiv:2006.16043 Tab. 5-8 & Figs. 10, 11, 20 (PDF pp. 20-21, 29)",
        "DUNE 7 yr staged (336 kt-MW-yr, Tab. 8 NO, 0.5-10.0 GeV): Tab. 6 (delta=-pi/2) FHC 1409 sig + 362 bkg, RHC 259 sig + 216 bkg (cols sum 213); Tab. 7 (delta=0) FHC 7235 RS + 542 WS + 275 bkg, RHC 2656 RS + 1590 WS + 142 bkg. Fig. 20 (10 yr = 624 kt-MW-yr) 3sigma ~[0.468, 0.548].",
        "verified_with_caveat",
        "Visually confirmed Tables 6-8 (p. 21), Figs. 10-11 (p. 20), and Fig. 20 (p. 29). Minor 3-event rounding caveat in Table 6 RHC background: 145+40+22+6 = 213 vs printed total 216 (both delta=0 and delta=-pi/2 columns). Also note Snowmass p. 10 quotes ~[0.47, 0.55] following ~1000 kt-MW-yr text (15 yr staged = 1104 kt-MW-yr in Table 5), not 336 kt-MW-yr.",
        numeric_diff=3.0,
    )

    # Summary of Dec 2026 NO octant divergence
    dec2026_split = {
        "lower_octant_NO": [
            {"analysis": "NuFIT 7.0 (TM-IC23)", "arxiv": "2612.27390", "sin2_th23_NO": 0.480, "D23_NO": -0.020},
            {"analysis": "NuFIT 7.0 (TM-tables)", "arxiv": "2612.27390", "sin2_th23_NO": 0.480, "D23_NO": -0.020},
            {"analysis": "Bari 2026.a (ALL)", "arxiv": "2612.34662", "sin2_th23_NO": 0.4908, "D23_NO": -0.0092},
        ],
        "upper_octant_NO": [
            {"analysis": "SK+DeepCore+ORCA6", "arxiv": "2610.12208", "sin2_th23_NO": 0.52, "D23_NO": +0.02},
            {"analysis": "Valencia 2026", "arxiv": "2612.18488", "sin2_th23_NO": 0.546, "D23_NO": +0.046},
            {"analysis": "T2K-Gd (Bayesian)", "arxiv": "2611.32106", "sin2_th23_NO": 0.536, "D23_NO": +0.036},
            {"analysis": "T2K-Gd (FC)", "arxiv": "2611.32106", "sin2_th23_NO": 0.568, "D23_NO": +0.068},
            {"analysis": "T2K+NOvA Nature 2025", "arxiv": "2510.19888", "sin2_th23_NO": 0.561, "D23_NO": +0.061},
        ],
        "span_NO_best_fit_s23sq": 0.568 - 0.480,
        "span_global_fits_only_s23sq": 0.546 - 0.480,
        "note": "All 3 Dec 2026 global fits (post-JUNO-207.2d) remain consistent with maximal mixing within ~1-1.5sigma nominal, and disagree on the sign of D23 in NO (0.480/0.4908 vs 0.546), while ALL agree on the upper octant in IO (0.545-0.557).",
    }

    out = {
        "audit_id": "PC-1511-primary-source-audit",
        "n_checks": len(checks),
        "n_discrepancies_flagged": sum(1 for c in checks if "discrepancy" in c["status"] or "caveat" in c["status"]),
        "bari_source_checksums": checksums,
        "dec2026_no_octant_divergence": dec2026_split,
        "checks": checks,
    }
    co.write_json(co.DATA_DIR / "literature_audit.json", out)
    print(f"AUDIT DONE: {len(checks)} checks, {out['n_discrepancies_flagged']} discrepancies/caveats flagged")


if __name__ == "__main__":
    main()
