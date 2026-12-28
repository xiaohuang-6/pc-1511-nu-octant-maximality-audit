"""Shared exact constants, Arb/mpmath helpers, and runtime guards for PC-1511."""

from __future__ import annotations

import json
import os
import sys
from fractions import Fraction
from pathlib import Path

import mpmath as mp
from flint import arb, ctx as flint_ctx

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
SLICES_DIR = DATA_DIR / "bari2026_slices"

# Exact CODATA/PDG rational constants for reproducible Arb certification
HBAR_C_MEV_FM = Fraction("197.3269804")
G_F_GEV_M2 = Fraction("1.1663787e-5")
N_A_MOL = Fraction("6.02214076e23")

# Bari 2026.a (arXiv:2612.34662, global-nu.org) NO nominal exact decimal inputs
NOMINAL_BARI_2026_NO = {
    "s12sq": Fraction("0.3047"),
    "s13sq": Fraction("0.02218"),
    "s13sq_sigma": Fraction("0.00055"),
    "s23sq": Fraction("0.4908"),
    "delta_pi": Fraction("1.186"),
    "dm21_eV2": Fraction("7.465e-5"),
    "dm31_eV2": Fraction("2.509e-3"),
    "dm2_bari_eV2": Fraction("2.472e-3"),
}

NOMINAL_BARI_2026_IO = {
    "s12sq": Fraction("0.3036"),
    "s13sq": Fraction("0.02228"),
    "s13sq_sigma": Fraction("0.00055"),
    "s23sq": Fraction("0.5446"),
    "delta_pi": Fraction("1.517"),
    "dm21_eV2": Fraction("7.439e-5"),
    "dm31_eV2": Fraction("-2.444e-3"),
    "dm2_bari_eV2": Fraction("2.481e-3"),
}


def refuse_optimized_python() -> None:
    """Refuse python3 -O / -OO or non-empty PYTHONOPTIMIZE."""
    opt_env = os.environ.get("PYTHONOPTIMIZE", "")
    if sys.flags.optimize != 0 or opt_env != "":
        sys.stderr.write(
            "ERROR: Optimized Python (-O / -OO) is refused for PC-1511 verification.\n"
        )
        raise SystemExit(1)


def set_precision(dps: int = 80) -> None:
    mp.mp.dps = dps
    flint_ctx.dps = dps


def frac_to_arb(q: Fraction) -> arb:
    """Convert an exact Fraction to an outward-rounded Arb ball."""
    return arb(q.numerator) / arb(q.denominator)


def str_to_arb(s: str) -> arb:
    """Parse an exact decimal string via Fraction to outward-rounded Arb."""
    return frac_to_arb(Fraction(s.strip()))


def arb_bounds(x: arb, digits: int = 24) -> dict[str, str]:
    """Return outward-rounded decimal lower/upper enclosure strings of an Arb ball."""
    lo_f = x.lower()
    hi_f = x.upper()
    # Format safely with outward rounding via str / Arf -> mpf rounding directions
    # Verify exact containment numerically at digits precision using flint str(lower/upper)
    s_lo = format_arb_bound(lo_f, digits, down=True)
    s_hi = format_arb_bound(hi_f, digits, down=False)
    # Double-check enclosure against x itself
    assert arb(s_lo).lower() <= x.lower() or s_lo == s_hi or arb(s_lo) <= x, (
        f"Lower bound failed containment: {s_lo} vs {x}"
    )
    assert arb(s_hi) >= x or arb(s_hi).upper() >= x.upper(), (
        f"Upper bound failed containment: {s_hi} vs {x}"
    )
    return {
        "lo": s_lo,
        "hi": s_hi,
        "mid": x.mid().str(digits, radius=False),
        "rad": x.rad().str(6, radius=False),
    }


def format_arb_bound(val: arb, digits: int, down: bool) -> str:
    """Format an Arb point/ball endpoint outward so decimal lo <= val <= decimal hi."""
    with mp.workdps(max(80, digits + 30)):
        m = mp.mpf(val.str(digits + 20, radius=False))
        # Step by 1 ULP in scientific decimal notation of `digits` significant digits
        if m == 0:
            return "0"
        exp10 = int(mp.floor(mp.log10(abs(m))))
        scale = mp.mpf(10) ** (exp10 - digits + 1)
        q = m / scale
        k = int(mp.floor(q) - 1) if down else int(mp.ceil(q) + 1)
        out = mp.mpf(k) * scale
        s = mp.nstr(out, digits + 2)
        # Guarantee outwardness in Arb
        check = str_to_arb(s)
        if down:
            while not (check <= val):
                k -= 1
                s = mp.nstr(mp.mpf(k) * scale, digits + 2)
                check = str_to_arb(s)
        else:
            while not (check >= val):
                k += 1
                s = mp.nstr(mp.mpf(k) * scale, digits + 2)
                check = str_to_arb(s)
        return s


def conv_2e_mpf() -> mp.mpf:
    """Exact 1e-18 / (2 * hbar*c [GeV km]) in current mpmath precision."""
    hc = mp.mpf(HBAR_C_MEV_FM.numerator) / mp.mpf(HBAR_C_MEV_FM.denominator)
    hbar_c_gev_km = hc * mp.mpf("1e-21")
    return mp.mpf("1e-18") / (mp.mpf(2) * hbar_c_gev_km)


def v_cc_coeff_mpf() -> mp.mpf:
    """Exact sqrt(2)*G_F*N_A*(hbar*c [eV cm])^3 in eV / (g/cm^3 * Ye)."""
    gf = mp.mpf(G_F_GEV_M2.numerator) / mp.mpf(G_F_GEV_M2.denominator) * mp.mpf("1e-18")
    na = mp.mpf(N_A_MOL.numerator) / mp.mpf(N_A_MOL.denominator)
    hc_ev_cm = (mp.mpf(HBAR_C_MEV_FM.numerator) / mp.mpf(HBAR_C_MEV_FM.denominator)) * mp.mpf("1e-7")
    return mp.sqrt(2) * gf * na * (hc_ev_cm ** 3)


def pmns_mp(s12sq: mp.mpf, s13sq: mp.mpf, s23sq: mp.mpf, delta: mp.mpf) -> mp.matrix:
    s12, c12 = mp.sqrt(s12sq), mp.sqrt(1 - s12sq)
    s13, c13 = mp.sqrt(s13sq), mp.sqrt(1 - s13sq)
    s23, c23 = mp.sqrt(s23sq), mp.sqrt(1 - s23sq)
    em = mp.exp(-1j * delta)
    ep = mp.exp(1j * delta)
    return mp.matrix([
        [c12 * c13, s12 * c13, s13 * em],
        [-s12 * c23 - c12 * s23 * s13 * ep, c12 * c23 - s12 * s23 * s13 * ep, s23 * c13],
        [s12 * s23 - c12 * c23 * s13 * ep, -c12 * s23 - s12 * c23 * s13 * ep, c23 * c13],
    ])


def osc_probs_mp(
    s12sq: mp.mpf,
    s13sq: mp.mpf,
    s23sq: mp.mpf,
    delta: mp.mpf,
    dm21: mp.mpf,
    dm31: mp.mpf,
    E_gev: mp.mpf,
    L_km: mp.mpf,
    rho_gcm3: mp.mpf,
    Ye: mp.mpf,
    anti: bool = False,
) -> list[list[mp.mpf]]:
    """Exact 80-dps mpmath.expm 3-flavor oscillation probability P[final][initial]."""
    U = pmns_mp(s12sq, s13sq, s23sq, delta)
    if anti:
        U = mp.matrix([[mp.conj(U[i, j]) for j in range(3)] for i in range(3)])
    k = conv_2e_mpf() * L_km / E_gev
    D = mp.diag([mp.mpf(0), dm21 * k, dm31 * k])
    M = U * D * U.T.conjugate()
    hc_ev_km = (mp.mpf(HBAR_C_MEV_FM.numerator) / mp.mpf(HBAR_C_MEV_FM.denominator)) * mp.mpf("1e-12")
    VL = v_cc_coeff_mpf() * Ye * rho_gcm3 * L_km / hc_ev_km
    M[0, 0] += -VL if anti else VL
    S = mp.expm(-1j * M)
    return [[abs(S[b, a]) ** 2 for a in range(3)] for b in range(3)]


def write_json(path: Path, obj: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n", encoding="utf-8")
