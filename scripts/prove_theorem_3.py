"""Theorem 3: Exact appearance octant-theta13-delta-MO degeneracy manifold,
96x144 global sign-change clone scanner (solutions found numerically, no completeness claimed),
and wrong-octant residuals minimized over BOTH octants and BOTH mass orderings.
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np
from flint import arb
from scipy.optimize import minimize, root

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common_oct as co

# Fast vectorized constant-matter 3-flavor nu_mu -> nu_e / nubar_mu -> nubar_e
# Cross-checked against 80-dps mpmath.expm inside this script!
HBAR_C_GEV_KM = 1.973269804e-19
CONV_2E = 1.0e-18 / (2.0 * HBAR_C_GEV_KM)
V_CC_COEFF = (
    math.sqrt(2.0)
    * 1.1663787e-23
    * 6.02214076e23
    * (1.973269804e-5 ** 3)
)

S12SQ = 0.3047
DM21 = 7.465e-5
DM31_NO = 2.509e-3
S13SQ_BARI = 0.02218
S13SQ_SIG = 0.00055


def p_me_vec(s13sq, delta, s23sq, dm31, E_gev, L_km, rho_gcm3, anti=False):
    """Exact 3-flavor constant-matter P(nu_mu -> nu_e) vectorized over (s13sq, delta)."""
    s13sq = np.asarray(s13sq, dtype=np.float64)
    delta = np.asarray(delta, dtype=np.float64)
    s12 = math.sqrt(S12SQ)
    c12 = math.sqrt(1.0 - S12SQ)
    s23 = math.sqrt(s23sq)
    c23 = math.sqrt(1.0 - s23sq)
    s13 = np.sqrt(np.clip(s13sq, 0.0, 1.0))
    c13 = np.sqrt(np.clip(1.0 - s13sq, 0.0, 1.0))
    dsign = -1.0 if anti else 1.0
    emid = np.exp(-1j * dsign * delta)
    epid = np.exp(1j * dsign * delta)

    u01 = s12 * c13
    u02 = s13 * emid
    u11 = c12 * c23 - s12 * s23 * s13 * epid
    u12 = s23 * c13
    u21 = -c12 * s23 - s12 * c23 * s13 * epid
    u22 = c23 * c13

    k = CONV_2E * L_km / E_gev
    l1 = DM21 * k
    l2 = dm31 * k
    VL = (V_CC_COEFF * 0.5 * rho_gcm3 * L_km) / (HBAR_C_GEV_KM * 1.0e9)
    if anti:
        VL = -VL

    m00 = (np.abs(u01) ** 2) * l1 + (np.abs(u02) ** 2) * l2 + VL
    m11 = (np.abs(u11) ** 2) * l1 + (np.abs(u12) ** 2) * l2
    m22 = (np.abs(u21) ** 2) * l1 + (np.abs(u22) ** 2) * l2
    m01 = u01 * l1 * np.conj(u11) + u02 * l2 * np.conj(u12)
    m02 = u01 * l1 * np.conj(u21) + u02 * l2 * np.conj(u22)
    m12 = u11 * l1 * np.conj(u21) + u12 * l2 * np.conj(u22)

    tr = (m00 + m11 + m22) / 3.0
    b00, b11, b22 = m00 - tr, m11 - tr, m22 - tr
    p2 = (b00 * b00 + b11 * b11 + b22 * b22 + 2.0 * (np.abs(m01) ** 2 + np.abs(m02) ** 2 + np.abs(m12) ** 2)) / 6.0
    pv = np.sqrt(np.maximum(p2, 1e-30))
    detB = (
        b00 * (b11 * b22 - np.abs(m12) ** 2)
        - b11 * np.abs(m02) ** 2
        - b22 * np.abs(m01) ** 2
        + 2.0 * np.real(m01 * m12 * np.conj(m02))
    )
    r = np.clip(detB / (2.0 * pv ** 3), -1.0, 1.0)
    phi = np.arccos(r) / 3.0
    e0 = 2.0 * pv * np.cos(phi)
    e2 = 2.0 * pv * np.cos(phi + 2.0 * math.pi / 3.0)
    e1 = -e0 - e2

    f0 = np.exp(-1j * e0)
    f1 = np.exp(-1j * e1)
    f2 = np.exp(-1j * e2)
    c1 = (f1 - f0) / (e1 - e0)
    c12_dd = (f2 - f1) / (e2 - e1)
    c2 = (c12_dd - c1) / (e2 - e0)
    b01_01 = (b00 - e0) * m01 + m01 * (b11 - e1) + m02 * np.conj(m12)
    S01 = c1 * m01 + c2 * b01_01
    return np.abs(S01) ** 2


def analytic_octant_shift_arb() -> dict:
    """Certify leading-order octant shift ds13sq/s13sq in 80-dps Arb."""
    co.set_precision(80)
    s13sq = co.str_to_arb("0.02218")
    # Leading P_me ~ 4 * s23sq * s13sq * (1 - s13sq) * sin^2(D_31) / (1 - A)^2
    # Matching s23sq * sin^2(2*th13) = (1 - s23sq) * sin^2(2*th13') exactly:
    # Let x = s13sq, y = s13sq', r = s23sq / (1 - s23sq) = (1+2D)/(1-2D)
    # x'(1 - x') = r * x * (1 - x) => x' = [1 - sqrt(1 - 4 r x (1-x))] / 2
    examples = []
    for s23_str in ["0.45", "0.47", "0.48", "0.4908", "0.52", "0.546", "0.568"]:
        s23 = co.str_to_arb(s23_str)
        r = s23 / (arb(1) - s23)
        c = r * s13sq * (arb(1) - s13sq)
        s13_prime = (arb(1) - (arb(1) - arb(4) * c).sqrt()) / arb(2)
        shift = s13_prime - s13sq
        examples.append({
            "s23sq_true": s23_str,
            "s23sq_mirror": str(1.0 - float(s23_str)),
            "s13sq_match_exact_leading": co.arb_bounds(s13_prime, 14),
            "delta_s13sq": co.arb_bounds(shift, 12),
            "delta_s13sq_in_bari_sigma": float((shift / co.str_to_arb("0.00055")).mid()),
        })
    return {
        "formula": "s13sq_mirror = [1 - sqrt(1 - 4*(s23sq/(1-s23sq))*s13sq*(1-s13sq))] / 2",
        "s13sq_true": "0.02218",
        "s13sq_sigma_bari2026": "0.00055",
        "examples": examples,
    }


def scan_clones(name: str, E: float, L: float, rho: float, s23_true: float, delta_true_pi: float, dm31_true: float) -> dict:
    """96 x 144 sign-change cell scanner on s13sq in [0.005, 0.08], delta in [-pi, pi).
    Checks generating octant + flipped octant, and BOTH mass orderings (NO and IO).
    Explicitly reports solutions FOUND NUMERICALLY (no algebraic completeness claimed).
    """
    d_true = delta_true_pi * math.pi
    p_nu_t = float(p_me_vec(S13SQ_BARI, d_true, s23_true, dm31_true, E, L, rho, anti=False))
    p_an_t = float(p_me_vec(S13SQ_BARI, d_true, s23_true, dm31_true, E, L, rho, anti=True))

    # Cross-check target against 80-dps mpmath
    co.set_precision(80)
    Pmp_nu = co.osc_probs_mp(mp.mpf(str(S12SQ)), mp.mpf(str(S13SQ_BARI)), mp.mpf(str(s23_true)), mp.mpf(str(delta_true_pi)) * mp.pi, mp.mpf(str(DM21)), mp.mpf(str(dm31_true)), mp.mpf(str(E)), mp.mpf(str(L)), mp.mpf(str(rho)), mp.mpf("0.5"), False)
    assert abs(float(Pmp_nu[0][1]) - p_nu_t) < 1e-13

    s13_grid = np.linspace(0.005, 0.08, 96)
    del_grid = np.linspace(-math.pi, math.pi, 144, endpoint=False)
    SS, DD = np.meshgrid(s13_grid, del_grid, indexing="ij")

    found_solutions = []
    min_wo_residual = {"residual": 1e9}

    for s23_c, oct_label in [(s23_true, "same_oct"), (1.0 - s23_true, "flip_oct")]:
        for dm_c, mo_label in [(DM31_NO, "NO"), (-(DM31_NO - DM21), "IO")]:
            f1 = p_me_vec(SS, DD, s23_c, dm_c, E, L, rho, anti=False) - p_nu_t
            f2 = p_me_vec(SS, DD, s23_c, dm_c, E, L, rho, anti=True) - p_an_t

            # Detect cells where both f1 and f2 cross zero (sign change among 4 corners)
            def sign_change(Z):
                z00, z10, z01, z11 = Z[:-1, :-1], Z[1:, :-1], Z[:-1, 1:], Z[1:, 1:]
                return (np.minimum(np.minimum(z00, z10), np.minimum(z01, z11)) <= 0.0) & (
                    np.maximum(np.maximum(z00, z10), np.maximum(z01, z11)) >= 0.0
                )

            seeds = []
            mask = sign_change(f1) & sign_change(f2)
            ii, jj = np.where(mask)
            for i, j in zip(ii.tolist(), jj.tolist()):
                seeds.append((0.5 * (s13_grid[i] + s13_grid[i + 1]), 0.5 * (del_grid[j] + del_grid[(j + 1) % 144])))
            # Always seed the generating point itself
            if oct_label == "same_oct" and mo_label == ("NO" if dm31_true > 0 else "IO"):
                seeds.append((S13SQ_BARI, d_true))

            local_sols = []
            for s0, d0 in seeds:
                def F(x):
                    xs = float(np.clip(x[0], 1e-5, 0.25))
                    xd = float(x[1])
                    return np.array([
                        float(p_me_vec(xs, xd, s23_c, dm_c, E, L, rho, False)) - p_nu_t,
                        float(p_me_vec(xs, xd, s23_c, dm_c, E, L, rho, True)) - p_an_t,
                    ])
                sol = root(F, np.array([s0, d0]), method="hybr", tol=1e-13)
                xs = float(sol.x[0])
                xd = (float(sol.x[1]) + math.pi) % (2.0 * math.pi) - math.pi
                if not (0.005 <= xs <= 0.08):
                    continue
                res_val = float(np.linalg.norm(F([xs, xd])))
                if res_val > 1e-10:
                    continue
                # Deduplicate
                dup = False
                for ex in local_sols:
                    ddiff = abs((xd - ex["delta_rad"] + math.pi) % (2.0 * math.pi) - math.pi)
                    if abs(xs - ex["s13sq"]) < 1e-5 and ddiff < 1e-3:
                        dup = True
                        break
                if not dup:
                    is_gen = (
                        oct_label == "same_oct"
                        and mo_label == ("NO" if dm31_true > 0 else "IO")
                        and abs(xs - S13SQ_BARI) < 1e-6
                        and abs((xd - d_true + math.pi) % (2.0 * math.pi) - math.pi) < 1e-4
                    )
                    entry = {
                        "oct_branch": oct_label,
                        "mo_branch": mo_label,
                        "s23sq": s23_c,
                        "s13sq": xs,
                        "delta_rad": xd,
                        "delta_deg": math.degrees(xd),
                        "residual": res_val,
                        "is_generating_point": is_gen,
                        "s13_pull_bari_sigma": abs(xs - S13SQ_BARI) / S13SQ_SIG,
                    }
                    local_sols.append(entry)
                    found_solutions.append(entry)

            # Reactor-constrained wrong-octant minimum residual (minimized over delta & s13 within pull)
            if oct_label == "flip_oct":
                # Combined metric: sqrt(((P_nu - t_nu)/0.005)^2 + ((P_an - t_an)/0.005)^2 + ((s13-0.02218)/0.00055)^2)
                # Plus pure probability residual at reactor-constrained s13 in [0.02218 +/- 3*0.00055]
                def obj_prob(x):
                    xs = x[0]
                    xd = x[1]
                    r1 = float(p_me_vec(xs, xd, s23_c, dm_c, E, L, rho, False)) - p_nu_t
                    r2 = float(p_me_vec(xs, xd, s23_c, dm_c, E, L, rho, True)) - p_an_t
                    return math.sqrt(r1 * r1 + r2 * r2)
                # Seed on 3x24 grid
                best_loc = (1e9, S13SQ_BARI, 0.0)
                for xs0 in [S13SQ_BARI - S13SQ_SIG, S13SQ_BARI, S13SQ_BARI + S13SQ_SIG]:
                    for xd0 in np.linspace(-math.pi, math.pi, 24, endpoint=False):
                        v = obj_prob([xs0, float(xd0)])
                        if v < best_loc[0]:
                            best_loc = (v, xs0, float(xd0))
                res_m = minimize(
                    obj_prob,
                    [best_loc[1], best_loc[2]],
                    bounds=[(S13SQ_BARI - 2 * S13SQ_SIG, S13SQ_BARI + 2 * S13SQ_SIG), (-math.pi, math.pi)],
                    method="L-BFGS-B",
                )
                if float(res_m.fun) < min_wo_residual["residual"]:
                    min_wo_residual = {
                        "residual": float(res_m.fun),
                        "mo_branch": mo_label,
                        "s23sq": s23_c,
                        "s13sq": float(res_m.x[0]),
                        "delta_deg": math.degrees(float(res_m.x[1])),
                        "note": "Minimized over flip_oct, both MOs, delta in [-pi,pi), and s13sq within +-2*sigma_Bari.",
                    }

    # Verify generating point was recovered
    n_gen = sum(1 for s in found_solutions if s["is_generating_point"])
    assert n_gen == 1, f"{name}: expected 1 generating point, got {n_gen}"

    # Sort deterministically
    found_solutions.sort(key=lambda x: (x["oct_branch"], x["mo_branch"], x["s13sq"], x["delta_rad"]))
    for s in found_solutions:
        s.pop("delta_rad", None)

    return {
        "experiment": name,
        "E_GeV": E,
        "L_km": L,
        "rho_gcm3": rho,
        "s23sq_true": s23_true,
        "delta_true_pi": delta_true_pi,
        "p_nu_target": p_nu_t,
        "p_anu_target": p_an_t,
        "n_solutions_found_incl_gen": len(found_solutions),
        "n_nongenerating_clones_found": len(found_solutions) - n_gen,
        "n_flip_oct_clones_found": sum(1 for s in found_solutions if s["oct_branch"] == "flip_oct"),
        "solutions_found": found_solutions,
        "min_flip_oct_prob_residual_2sigma_s13": min_wo_residual,
        "completeness_note": "Counts denote distinct solutions found numerically by the 96x144 sign-change cell scan on s13sq in [0.005,0.08], delta in [-pi,pi) plus generating-point seeding; algebraic completeness is not claimed.",
    }


def main() -> None:
    co.refuse_optimized_python()
    analytic = analytic_octant_shift_arb()
    cases = [
        ("HK_295_06_s23_0546",   0.60,  295.0, 2.600, 0.546,  1.186, DM31_NO),
        ("HK_295_06_s23_0480",   0.60,  295.0, 2.600, 0.480,  1.186, DM31_NO),
        ("NOvA_810_20_s23_0546", 2.00,  810.0, 2.840, 0.546,  1.186, DM31_NO),
        ("DUNE_1300_25_s23_0546",2.50, 1300.0, 2.848, 0.546,  1.186, DM31_NO),
        ("DUNE_1300_25_s23_0491",2.50, 1300.0, 2.848, 0.4908, 1.186, DM31_NO),
    ]
    scans = [scan_clones(*c) for c in cases]
    out = {
        "theorem": "T3",
        "title": "Appearance octant-theta13-delta-MO degeneracy manifold, 96x144 clone search, and both-MO wrong-octant residuals",
        "analytic_shift_arb80": analytic,
        "clone_scans": scans,
    }
    co.write_json(co.DATA_DIR / "results_t3.json", out)
    for sc in scans:
        print(
            f"  {sc['experiment']}: found={sc['n_solutions_found_incl_gen']} "
            f"flip_oct={sc['n_flip_oct_clones_found']} "
            f"min_wo_res={sc['min_flip_oct_prob_residual_2sigma_s13']['residual']:.5e} "
            f"({sc['min_flip_oct_prob_residual_2sigma_s13']['mo_branch']})"
        )
    print("T3 DONE")


if __name__ == "__main__":
    main()
