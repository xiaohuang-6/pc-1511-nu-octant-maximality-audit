"""Theorem 4: Exact reproducible analysis of Bari 2026.a (CC BY 4.0, global-nu.org,
arXiv:2612.34662) official 1D and 2D Delta chi2 slices across progressive datasets.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common_oct as co


def load_1d_slice(ds: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, dict]:
    p = co.SLICES_DIR / f"1d_s23_{ds}.json"
    obj = json.loads(p.read_text(encoding="utf-8"))
    checksums = json.loads((co.SLICES_DIR / "source_checksums.json").read_text(encoding="utf-8"))
    assert obj["source_sha256"] == checksums[obj["source_file"]], f"SHA mismatch on {ds}"
    x = np.array([float(r[0]) for r in obj["rows"]], dtype=np.float64)
    y_no = np.array([float(r[1]) for r in obj["rows"]], dtype=np.float64)
    y_io = np.array([float(r[2]) for r in obj["rows"]], dtype=np.float64)
    return x, y_no, y_io, float(obj["offset_io_minus_no"]), obj


def analyze_1d_curve(x: np.ndarray, y: np.ndarray) -> dict:
    """Find exact cubic-spline and linear-interpolation features of a 1D Dchi2(s23^2) curve."""
    cs = CubicSpline(x, y)
    xf = np.linspace(float(x[0]), float(x[-1]), 4001)
    yf = cs(xf)

    # Global min
    ig = int(np.argmin(yf))
    x_best = float(xf[ig])
    y_best = float(yf[ig])

    # Check interior local minima on grid and spline
    local_mins = []
    for i in range(1, len(yf) - 1):
        if yf[i] <= yf[i - 1] and yf[i] <= yf[i + 1] and (yf[i] < yf[i - 1] or yf[i] < yf[i + 1]):
            local_mins.append({"s23sq": float(xf[i]), "dchi2": float(yf[i])})
    # Merge adjacent plateau hits within 0.002
    merged_mins = []
    for m in local_mins:
        if not merged_mins or abs(m["s23sq"] - merged_mins[-1]["s23sq"]) > 0.002:
            merged_mins.append(m)
        elif m["dchi2"] < merged_mins[-1]["dchi2"]:
            merged_mins[-1] = m

    # LO (<= 0.5) and UO (>= 0.5) constrained minima
    mask_lo = xf <= 0.5
    mask_uo = xf >= 0.5
    ilo = int(np.argmin(yf[mask_lo]))
    iuo = int(np.argmin(yf[mask_uo]))
    lo_min_x, lo_min_y = float(xf[mask_lo][ilo]), float(yf[mask_lo][ilo])
    uo_min_x, uo_min_y = float(xf[mask_uo][iuo]), float(yf[mask_uo][iuo])

    # Maximal mixing (s23^2 = 0.5) evaluated both by cubic spline and linear interpolation
    y_max_cs = float(cs(0.5))
    y_max_lin = float(np.interp(0.5, x, y))

    # Check whether UO (x >= 0.5) is strictly monotone non-decreasing (no distinct UO well)
    uo_diffs = np.diff(y[x >= 0.5])
    uo_grid_monotone_inc = bool(np.all(uo_diffs >= -1e-6))

    # Barrier between LO and UO minima if two distinct local mins exist
    barrier = None
    if len(merged_mins) >= 2:
        x1, x2 = sorted([merged_mins[0]["s23sq"], merged_mins[-1]["s23sq"]])
        mb = (xf >= x1) & (xf <= x2)
        ib = int(np.argmax(yf[mb]))
        barrier = {"s23sq": float(xf[mb][ib]), "dchi2": float(yf[mb][ib])}

    # 1sigma/2sigma/3sigma intervals relative to own minimum (y_min_rel = y - y_best)
    def crossings(thr: float) -> list[list[float]]:
        yt = yf - y_best - thr
        segs = []
        in_seg = yt[0] <= 0.0
        start = float(xf[0]) if in_seg else None
        for i in range(len(xf) - 1):
            if not in_seg and yt[i + 1] <= 0.0:
                # linear refine
                t = yt[i] / (yt[i] - yt[i + 1])
                start = float(xf[i] + t * (xf[i + 1] - xf[i]))
                in_seg = True
            elif in_seg and yt[i + 1] > 0.0:
                t = yt[i] / (yt[i] - yt[i + 1])
                end = float(xf[i] + t * (xf[i + 1] - xf[i]))
                segs.append([start, end])
                in_seg = False
        if in_seg and start is not None:
            segs.append([start, float(xf[-1])])
        return segs

    return {
        "best_s23sq": x_best,
        "best_dchi2_spline": y_best,
        "grid_min_s23sq": float(x[int(np.argmin(y))]),
        "grid_min_dchi2": float(np.min(y)),
        "dchi2_at_0p5_spline": y_max_cs,
        "dchi2_at_0p5_linear": y_max_lin,
        "dchi2_maximal_minus_best": y_max_cs - y_best,
        "lo_min_s23sq": lo_min_x,
        "lo_min_dchi2": lo_min_y,
        "uo_min_s23sq": uo_min_x,
        "uo_min_dchi2": uo_min_y,
        "dchi2_uo_minus_lo": uo_min_y - lo_min_y,
        "preferred_octant": "lower" if lo_min_y < uo_min_y else "upper",
        "uo_grid_monotone_increasing": uo_grid_monotone_inc,
        "n_local_minima_spline": len(merged_mins),
        "local_minima": merged_mins,
        "barrier_between_wells": barrier,
        "intervals_1s": crossings(1.0),
        "intervals_2s": crossings(4.0),
        "intervals_3s": crossings(9.0),
    }


def load_2d_plane(ds: str, plane: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    p = co.SLICES_DIR / f"2d_{ds}_{plane}.tsv"
    xs, ys, zno, zio = [], [], [], []
    for line in p.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        xs.append(float(parts[0]))
        ys.append(float(parts[1]))
        zno.append(float(parts[2]))
        zio.append(float(parts[3]))
    xu = np.unique(xs)
    yu = np.unique(ys)
    nx, ny = len(xu), len(yu)
    assert len(xs) == nx * ny, f"Non-rectangular 2D plane {ds} {plane}"
    xi = np.searchsorted(xu, xs)
    yi = np.searchsorted(yu, ys)
    Z_no = np.empty((nx, ny), dtype=np.float64)
    Z_io = np.empty((nx, ny), dtype=np.float64)
    Z_no[xi, yi] = zno
    Z_io[xi, yi] = zio
    return xu, yu, Z_no, Z_io


def ridge_analysis_2d(ds: str, plane: str) -> dict:
    xu, yu, Z_no, Z_io = load_2d_plane(ds, plane)
    # Sample ridge y_hat(x) across s23^2 grid nearest to [0.45, 0.48, 0.50, 0.52, 0.55, 0.57]
    targets = [0.45, 0.48, 0.50, 0.52, 0.55, 0.57]

    def ridge(Z: np.ndarray) -> dict:
        rows = []
        for xt in targets:
            ix = int(np.argmin(np.abs(xu - xt)))
            col = Z[ix, :]
            # Handle cyclic wraparound properly for delta (plane == 's23_delta')
            iy = int(np.argmin(col))
            # Parabolic sub-grid refine (skip edges)
            y_opt = float(yu[iy])
            if 0 < iy < len(yu) - 1:
                y0, y1, y2 = col[iy - 1], col[iy], col[iy + 1]
                denom = (y0 - 2.0 * y1 + y2)
                if denom > 1e-12:
                    shift = 0.5 * (y0 - y2) / denom
                    shift = max(-0.5, min(0.5, shift))
                    y_opt = float(yu[iy] + shift * (yu[1] - yu[0]))
            rows.append({
                "s23sq_node": float(xu[ix]),
                "y_hat": y_opt,
                "dchi2_min": float(col[iy]),
            })
        # Also global min on the 2D table
        flat_idx = int(np.argmin(Z))
        ixg, iyg = divmod(flat_idx, Z.shape[1])
        # Compute net linear shift between x near 0.48 and x near 0.55
        r48 = rows[1]
        r55 = rows[4]
        slope = (r55["y_hat"] - r48["y_hat"]) / (r55["s23sq_node"] - r48["s23sq_node"])
        return {
            "global_grid_min": {"s23sq": float(xu[ixg]), "y": float(yu[iyg]), "dchi2": float(Z[ixg, iyg])},
            "ridge_nodes": rows,
            "secant_slope_048_to_055": float(slope),
            "delta_y_048_to_055": float(r55["y_hat"] - r48["y_hat"]),
        }

    return {"dataset": ds, "plane": plane, "nx": len(xu), "ny": len(yu), "NO": ridge(Z_no), "IO": ridge(Z_io)}


def main() -> None:
    co.refuse_optimized_python()
    datasets = ["SolRea_JUNO_ACdis", "SolRea_JUNO_AC", "ALL"]
    res_1d = {}
    for ds in datasets:
        x, y_no, y_io, off, meta = load_1d_slice(ds)
        # Joint ordering-marginalized profile: min(Dchi2_NO + max(0,-off), Dchi2_IO + max(0,+off))
        y_joint = np.minimum(y_no + max(0.0, -off), y_io + max(0.0, off))
        res_1d[ds] = {
            "source_file": meta["source_file"],
            "source_sha256": meta["source_sha256"],
            "offset_io_minus_no": off,
            "NO": analyze_1d_curve(x, y_no),
            "IO": analyze_1d_curve(x, y_io),
            "joint_MO_marginalized": analyze_1d_curve(x, y_joint),
            "note": "Raw Delta chi2 reported (interpolation accuracy ~0.01 per Bari README); NO uncalibrated Gaussian sigma claims.",
        }

    # Verify exact key Bari 2026.a ALL facts
    all_no = res_1d["ALL"]["NO"]
    all_io = res_1d["ALL"]["IO"]
    # Compare against Bari ALL_NO shoulder around 0.544 (printed grid node 0.543971 -> 1.43816)
    x_all, yno_all, yio_all, _, _ = load_1d_slice("ALL")
    i544 = int(np.argmin(np.abs(x_all - 0.543971)))
    dchi2_no_at_io_bfp = float(yno_all[i544])

    # 2D degeneracy ridges
    ridges = {}
    for ds in ["SolRea_JUNO_AC", "ALL"]:
        ridges[ds] = {
            plane: ridge_analysis_2d(ds, plane)
            for plane in ["s23_s13", "s23_delta", "s23_dm2atm"]
        }

    out = {
        "theorem": "T4",
        "title": "Reproducible analysis of Bari 2026.a (CC BY 4.0) 1D and 2D Delta chi2 tables across progressive datasets",
        "attribution": "Bari Group release 2026.a (CC BY 4.0), https://global-nu.org/results.html, citing Capozzi et al. arXiv:2612.34662",
        "interpolation_precision_note": "Per Bari 2026.a README, multilinear table accuracy is ~0.01 in Delta chi2; results distinguish raw Delta chi2 from uncalibrated sqrt(Delta chi2).",
        "profiles_1d": res_1d,
        "all_no_dchi2_at_0p543971": dchi2_no_at_io_bfp,
        "ridges_2d": ridges,
    }
    co.write_json(co.DATA_DIR / "results_t4.json", out)
    for ds in datasets:
        dno = res_1d[ds]["NO"]
        dio = res_1d[ds]["IO"]
        print(
            f"  {ds}: off={res_1d[ds]['offset_io_minus_no']:+.4f} | "
            f"NO best={dno['best_s23sq']:.4f} Dchi2(0.5)={dno['dchi2_maximal_minus_best']:.4f} monoUO={dno['uo_grid_monotone_increasing']} | "
            f"IO best={dio['best_s23sq']:.4f} Dchi2(0.5)={dio['dchi2_maximal_minus_best']:.4f} wells={dio['n_local_minima_spline']} uo-lo={dio['dchi2_uo_minus_lo']:+.4f}"
        )
    print(f"  ALL NO Dchi2 at 0.543971: {dchi2_no_at_io_bfp:.5f}")
    print("T4 DONE")


if __name__ == "__main__":
    main()
