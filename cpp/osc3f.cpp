// Zero-dependency ISO C++17 exact 3-flavor neutrino oscillation propagator
// (Cayley-Hamilton exp(-i H L) in long double precision) and multi-bin
// DUNE + Hyper-Kamiokande Asimov octant-sensitivity engine for PC-1511.
//
// Units:
//   dm2_*   in eV^2
//   E       in GeV
//   L       in km
//   rho     in g/cm^3
//   V_CC    = sqrt(2) * G_F * N_A * Y_e * rho
//           = 7.63247e-14 * Y_e * rho [eV]   (with G_F = 1.1663787e-5 GeV^-2)
//   Phase conversion factor:
//   (1 eV^2 * 1 km) / (2 * 1 GeV * hbar*c)
//           = 1e-9 / (2 * 1.973269804e-10) = 2.53386535813... [rad]
//   (equivalently, dm2 * L / (4 * E * hbar*c) = 1.26693267907 * dm2 * L / E).

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace {

using ld = long double;
using cld = std::complex<ld>;
using Mat3 = std::array<std::array<cld, 3>, 3>;

constexpr ld PI = 3.141592653589793238462643383279502884L;
// hbar*c = 197.3269804 MeV fm = 1.973269804e-10 eV km * GeV/eV? Check:
// 197.3269804e-3 GeV * 1e-15 m = 1.973269804e-16 GeV m = 1.973269804e-19 GeV km.
// 1 eV^2 * 1 km / (2 GeV * hbar*c) = (1e-18 GeV^2 km) / (2 * 1.973269804e-19 GeV^2 km)
//                                  = 10 / (2 * 1.973269804) = 2.53386535813...
constexpr ld HBAR_C_GEV_KM = 1.973269804e-19L;
constexpr ld CONV_2E = 1.0e-18L / (2.0L * HBAR_C_GEV_KM);  // 2.533865358...
// sqrt(2) * G_F * N_A * (1 g/cm^3):
// G_F = 1.1663787e-5 GeV^-2 = 1.1663787e-23 eV^-2
// N_A = 6.02214076e23 mol^-1 -> 1 g/cm^3 = 6.02214076e23 nucleons/cm^3
// (hbar*c)^3 = (1.973269804e-5 eV cm)^3 = 7.683509e-15 eV^3 cm^3
// V_CC = sqrt(2) * 1.1663787e-23 * 6.02214076e23 * 7.683509e-15 * Y_e * rho [eV]
constexpr ld V_CC_COEFF = 1.4142135623730950488016887242097L * 1.1663787e-23L *
                          6.02214076e23L *
                          (1.973269804e-5L * 1.973269804e-5L * 1.973269804e-5L);

struct Params {
    ld s12sq = 0.3047L;
    ld s13sq = 0.02218L;
    ld s23sq = 0.4908L;
    ld delta = 1.186L * PI;
    ld dm21 = 7.465e-5L;     // eV^2
    ld dm31 = 2.509e-3L;     // eV^2 (+NO, -IO: note dm32 = dm31 - dm21)
};

Mat3 mat_zero() {
    Mat3 M{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) M[i][j] = cld(0, 0);
    return M;
}

Mat3 mat_eye() {
    Mat3 M = mat_zero();
    for (int i = 0; i < 3; ++i) M[i][i] = cld(1, 0);
    return M;
}

Mat3 mat_mul(const Mat3& A, const Mat3& B) {
    Mat3 C = mat_zero();
    for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k)
            for (int j = 0; j < 3; ++j) C[i][j] += A[i][k] * B[k][j];
    return C;
}

Mat3 build_pmns(const Params& p) {
    ld s12 = std::sqrt(std::clamp(p.s12sq, 0.0L, 1.0L));
    ld c12 = std::sqrt(std::clamp(1.0L - p.s12sq, 0.0L, 1.0L));
    ld s13 = std::sqrt(std::clamp(p.s13sq, 0.0L, 1.0L));
    ld c13 = std::sqrt(std::clamp(1.0L - p.s13sq, 0.0L, 1.0L));
    ld s23 = std::sqrt(std::clamp(p.s23sq, 0.0L, 1.0L));
    ld c23 = std::sqrt(std::clamp(1.0L - p.s23sq, 0.0L, 1.0L));
    cld emid(std::cos(-p.delta), std::sin(-p.delta));
    cld epid(std::cos(p.delta), std::sin(p.delta));

    Mat3 U{};
    U[0][0] = c12 * c13;
    U[0][1] = s12 * c13;
    U[0][2] = s13 * emid;
    U[1][0] = -s12 * c23 - c12 * s23 * s13 * epid;
    U[1][1] = c12 * c23 - s12 * s23 * s13 * epid;
    U[1][2] = s23 * c13;
    U[2][0] = s12 * s23 - c12 * c23 * s13 * epid;
    U[2][1] = -c12 * s23 - s12 * c23 * s13 * epid;
    U[2][2] = c23 * c13;
    return U;
}

// Returns dimensionless Hermitian matrix M = H * L (so S = exp(-i M))
// where H = (1/2E) U diag(0, dm21, dm31) U^\dagger + diag(+-V_CC, 0, 0)
Mat3 build_hamiltonian_L(const Params& p, ld E_gev, ld L_km, ld rho_gcm3,
                         ld Ye, bool is_antineu) {
    Mat3 U = build_pmns(p);
    if (is_antineu) {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) U[i][j] = std::conj(U[i][j]);
    }
    ld k = CONV_2E * L_km / E_gev;  // multiplies dm2 [eV^2] to give phase [rad]
    std::array<ld, 3> lam{0.0L, p.dm21 * k, p.dm31 * k};

    Mat3 M = mat_zero();
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
            cld s(0, 0);
            for (int i = 0; i < 3; ++i)
                s += U[a][i] * lam[i] * std::conj(U[b][i]);
            M[a][b] = s;
        }

    // Matter term: V_CC [eV] * L [km] / (hbar*c [eV km])
    // Note: HBAR_C_GEV_KM = 1.973269804e-19 GeV km = 1.973269804e-10 eV km
    ld V_ev = V_CC_COEFF * Ye * rho_gcm3;
    ld VL = (V_ev * L_km) / (HBAR_C_GEV_KM * 1.0e9L);
    M[0][0] += is_antineu ? -VL : VL;
    return M;
}

// Closed-form eigenvalues of a 3x3 Hermitian matrix (traceless shift)
std::array<ld, 3> eigvals_herm3(const Mat3& A) {
    ld tr = (A[0][0].real() + A[1][1].real() + A[2][2].real()) / 3.0L;
    Mat3 B = A;
    for (int i = 0; i < 3; ++i) {
        B[i][i] -= tr;
        B[i][i] = cld(B[i][i].real(), 0.0L);
    }
    // Enforce exact Hermiticity
    ld b00 = B[0][0].real(), b11 = B[1][1].real(), b22 = B[2][2].real();
    cld b01 = B[0][1], b02 = B[0][2], b12 = B[1][2];

    // p2 = tr(B^2) / 6
    ld sumsq = b00 * b00 + b11 * b11 + b22 * b22 +
               2.0L * (std::norm(b01) + std::norm(b02) + std::norm(b12));
    ld p2 = sumsq / 6.0L;
    if (p2 <= 0.0L) return {tr, tr, tr};
    ld p = std::sqrt(p2);

    // det(B) / (2 p^3)
    ld detB = b00 * (b11 * b22 - std::norm(b12))
            - b11 * std::norm(b02)
            - b22 * std::norm(b01)
            + 2.0L * (b01 * b12 * std::conj(b02)).real();
    ld r = std::clamp(detB / (2.0L * p * p * p), -1.0L, 1.0L);
    ld phi = std::acos(r) / 3.0L;

    ld e0 = tr + 2.0L * p * std::cos(phi);
    ld e2 = tr + 2.0L * p * std::cos(phi + 2.0L * PI / 3.0L);
    ld e1 = 3.0L * tr - e0 - e2;
    std::array<ld, 3> ev{e0, e1, e2};
    std::sort(ev.begin(), ev.end());
    return ev;
}

// Exact Cayley-Hamilton S = exp(-i M) for Hermitian 3x3 M using Lagrange/divided
// differences (safe for near-degenerate eigenvalues via Taylor fallback).
Mat3 exp_minus_i_herm3(const Mat3& M) {
    ld tr = (M[0][0].real() + M[1][1].real() + M[2][2].real()) / 3.0L;
    Mat3 B = M;
    for (int i = 0; i < 3; ++i) B[i][i] -= tr;
    auto ev = eigvals_herm3(B);
    cld gphase(std::cos(-tr), std::sin(-tr));

    ld l0 = ev[0], l1 = ev[1], l2 = ev[2];
    ld d10 = l1 - l0, d20 = l2 - l0, d21 = l2 - l1;
    cld f0(std::cos(-l0), std::sin(-l0));
    cld f1(std::cos(-l1), std::sin(-l1));
    cld f2(std::cos(-l2), std::sin(-l2));

    auto divdiff1 = [](ld a, ld b, cld fa, cld fb) -> cld {
        ld d = b - a;
        if (std::fabsl(d) > 1.0e-5L) return (fb - fa) / d;
        // exp(-i(a + t d)) -> exact sinc expansion
        ld mid = 0.5L * (a + b);
        cld em(std::cos(-mid), std::sin(-mid));
        ld h = 0.5L * d;
        ld s = (std::fabsl(h) < 1.0e-12L) ? 1.0L : (std::sin(h) / h);
        return cld(0, -1) * em * s;
    };

    cld c0 = f0;
    cld c1 = divdiff1(l0, l1, f0, f1);
    cld c2;
    if (std::fabsl(d10) > 1.0e-4L && std::fabsl(d20) > 1.0e-4L &&
        std::fabsl(d21) > 1.0e-4L) {
        cld f12 = (f2 - f1) / d21;
        c2 = (f12 - c1) / d20;
    } else {
        // High-accuracy Taylor expansion of second divided difference around mean
        ld mu = (l0 + l1 + l2) / 3.0L;
        ld u0 = l0 - mu, u1 = l1 - mu, u2 = l2 - mu;
        cld emu(std::cos(-mu), std::sin(-mu));
        cld sum(0, 0);
        cld term(-0.5L, 0.0L);  // (-i)^2 / 2!
        // Compute divided difference [u0,u1,u2] of exp(-i u) = sum_{n>=2} (-i)^n/n! h_{n-2}(u0,u1,u2)
        // using elementary recursion for complete homogeneous symmetric polynomials h_k.
        ld h_prev2 = 0.0L, h_prev1 = 0.0L, h_curr = 1.0L;
        sum = term * h_curr;
        for (int n = 3; n <= 16; ++n) {
            term *= cld(0, -1) / static_cast<ld>(n);
            ld h_next = 0.0L;
            // For k = n - 2: h_k = (e1) h_{k-1} - (e2) h_{k-2} + (e3) h_{k-3}
            ld e1 = u0 + u1 + u2;
            ld e2 = u0 * u1 + u0 * u2 + u1 * u2;
            ld e3 = u0 * u1 * u2;
            h_next = e1 * h_curr - e2 * h_prev1 + e3 * h_prev2;
            sum += term * h_next;
            h_prev2 = h_prev1;
            h_prev1 = h_curr;
            h_curr = h_next;
        }
        c2 = emu * sum;
    }

    // S = gphase * [ c0 I + c1 (B - l0 I) + c2 (B - l0 I)(B - l1 I) ]
    Mat3 I = mat_eye();
    Mat3 B0 = B, B1 = B;
    for (int i = 0; i < 3; ++i) {
        B0[i][i] -= l0;
        B1[i][i] -= l1;
    }
    Mat3 B01 = mat_mul(B0, B1);
    Mat3 S = mat_zero();
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            S[i][j] = gphase * (c0 * I[i][j] + c1 * B0[i][j] + c2 * B01[i][j]);
    return S;
}

std::array<std::array<ld, 3>, 3> probs_from_S(const Mat3& S) {
    std::array<std::array<ld, 3>, 3> P{};
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) P[b][a] = std::norm(S[b][a]);
    // P[final][initial]
    return P;
}

std::array<std::array<ld, 3>, 3> osc_probs(const Params& p, ld E_gev, ld L_km,
                                           ld rho_gcm3, ld Ye, bool is_antineu) {
    Mat3 M = build_hamiltonian_L(p, E_gev, L_km, rho_gcm3, Ye, is_antineu);
    Mat3 S = exp_minus_i_herm3(M);
    return probs_from_S(S);
}

// Fast double version for inner forecast grid search (cross-checked against long double).
// Exact same Cayley-Hamilton formula in double precision.
using cd = std::complex<double>;

struct FastParams {
    double s12sq, s13sq, s23sq, delta, dm21, dm31;
};

struct OscResult {
    double p_mm;  // nu_mu -> nu_mu
    double p_me;  // nu_mu -> nu_e
};

OscResult osc_probs_fast(const FastParams& p, double E_gev, double L_km,
                         double rho_gcm3, double Ye, bool is_antineu) {
    double s12 = std::sqrt(p.s12sq), c12 = std::sqrt(1.0 - p.s12sq);
    double s13 = std::sqrt(p.s13sq), c13 = std::sqrt(1.0 - p.s13sq);
    double s23 = std::sqrt(p.s23sq), c23 = std::sqrt(1.0 - p.s23sq);
    double dsign = is_antineu ? -1.0 : 1.0;
    cd emid(std::cos(-dsign * p.delta), std::sin(-dsign * p.delta));
    cd epid(std::cos(dsign * p.delta), std::sin(dsign * p.delta));

    cd U[3][3];
    U[0][0] = c12 * c13;
    U[0][1] = s12 * c13;
    U[0][2] = s13 * emid;
    U[1][0] = -s12 * c23 - c12 * s23 * s13 * epid;
    U[1][1] = c12 * c23 - s12 * s23 * s13 * epid;
    U[1][2] = s23 * c13;
    U[2][0] = s12 * s23 - c12 * c23 * s13 * epid;
    U[2][1] = -c12 * s23 - s12 * c23 * s13 * epid;
    U[2][2] = c23 * c13;

    double k = static_cast<double>(CONV_2E) * L_km / E_gev;
    double l1 = p.dm21 * k, l2 = p.dm31 * k;

    double m00 = (std::norm(U[0][1]) * l1 + std::norm(U[0][2]) * l2);
    double m11 = (std::norm(U[1][1]) * l1 + std::norm(U[1][2]) * l2);
    double m22 = (std::norm(U[2][1]) * l1 + std::norm(U[2][2]) * l2);
    cd m01 = U[0][1] * l1 * std::conj(U[1][1]) + U[0][2] * l2 * std::conj(U[1][2]);
    cd m02 = U[0][1] * l1 * std::conj(U[2][1]) + U[0][2] * l2 * std::conj(U[2][2]);
    cd m12 = U[1][1] * l1 * std::conj(U[2][1]) + U[1][2] * l2 * std::conj(U[2][2]);

    double VL = static_cast<double>((V_CC_COEFF * Ye * rho_gcm3) * L_km / (HBAR_C_GEV_KM * 1.0e9L));
    m00 += is_antineu ? -VL : VL;

    double tr = (m00 + m11 + m22) / 3.0;
    double b00 = m00 - tr, b11 = m11 - tr, b22 = m22 - tr;
    double sumsq = b00 * b00 + b11 * b11 + b22 * b22 +
                   2.0 * (std::norm(m01) + std::norm(m02) + std::norm(m12));
    double p2 = sumsq / 6.0;
    if (p2 <= 0.0) return {1.0, 0.0};
    double pv = std::sqrt(p2);
    double detB = b00 * (b11 * b22 - std::norm(m12)) - b11 * std::norm(m02) -
                  b22 * std::norm(m01) + 2.0 * (m01 * m12 * std::conj(m02)).real();
    double r = std::clamp(detB / (2.0 * pv * pv * pv), -1.0, 1.0);
    double phi = std::acos(r) / 3.0;
    double e0 = 2.0 * pv * std::cos(phi);
    double e2 = 2.0 * pv * std::cos(phi + 2.0 * static_cast<double>(PI) / 3.0);
    double e1 = -e0 - e2;

    cd f0(std::cos(-e0), std::sin(-e0));
    cd f1(std::cos(-e1), std::sin(-e1));
    cd f2(std::cos(-e2), std::sin(-e2));
    auto dd1 = [](double a, double b, cd fa, cd fb) -> cd {
        double d = b - a;
        if (std::fabs(d) > 1e-5) return (fb - fa) / d;
        double mid = 0.5 * (a + b);
        double h = 0.5 * d;
        double s = (std::fabs(h) < 1e-12) ? 1.0 : std::sin(h) / h;
        return cd(0, -1) * cd(std::cos(-mid), std::sin(-mid)) * s;
    };
    cd c1 = dd1(e0, e1, f0, f1);
    cd c2;
    if (std::fabs(e1 - e0) > 1e-4 && std::fabs(e2 - e0) > 1e-4 && std::fabs(e2 - e1) > 1e-4) {
        c2 = (dd1(e1, e2, f1, f2) - c1) / (e2 - e0);
    } else {
        // Fallback to long double exact routine
        Params pl{p.s12sq, p.s13sq, p.s23sq, p.delta, p.dm21, p.dm31};
        auto Pr = osc_probs(pl, E_gev, L_km, rho_gcm3, Ye, is_antineu);
        return {static_cast<double>(Pr[1][1]), static_cast<double>(Pr[0][1])};
    }

    // Only need column 1 (initial nu_mu) rows 0 (nu_e) and 1 (nu_mu) of B0 and B0*B1
    // B0 = B - e0 I, B1 = B - e1 I
    // (B0*B1)_{0,1} = B0_{0,0}*B1_{0,1} + B0_{0,1}*B1_{1,1} + B0_{0,2}*B1_{2,1}
    // (B0*B1)_{1,1} = B0_{1,0}*B1_{0,1} + B0_{1,1}*B1_{1,1} + B0_{1,2}*B1_{2,1}
    cd b01_01 = (b00 - e0) * m01 + m01 * (b11 - e1) + m02 * std::conj(m12);
    cd b01_11 = std::conj(m01) * m01 + (b11 - e0) * (b11 - e1) + m12 * std::conj(m12);
    cd S01 = c1 * m01 + c2 * b01_01;
    cd S11 = f0 + c1 * (b11 - e0) + c2 * b01_11;
    return {std::norm(S11), std::norm(S01)};
}

// =========================================================================
// Mode 1: Benchmarks JSON (cross-checked against 80-dps mpmath.expm)
// =========================================================================
void run_benchmarks() {
    struct Bench {
        const char* name;
        ld E;
        ld L;
        ld rho;
        ld Ye;
        bool anti;
        bool io;
        ld D23;
        ld delta_pi;
    };
    std::vector<Bench> benches = {
        {"HK_vac_NO_nu",      0.60L,  295.0L, 0.0L, 0.5L, false, false, 0.05L,  1.186L},
        {"HK_mat_NO_nu",      0.60L,  295.0L, 2.6L, 0.5L, false, false, 0.05L,  1.186L},
        {"HK_mat_NO_anu",     0.60L,  295.0L, 2.6L, 0.5L, true,  false, 0.05L,  1.186L},
        {"HK_mat_IO_nu",      0.60L,  295.0L, 2.6L, 0.5L, false, true,  0.05L,  1.517L},
        {"HK_mat_NO_cpc0",    0.60L,  295.0L, 2.6L, 0.5L, false, false, 0.04L,  0.0L},
        {"NOvA_mat_NO_nu",    2.00L,  810.0L, 2.84L,0.5L, false, false, 0.05L,  1.186L},
        {"NOvA_mat_NO_anu",   2.00L,  810.0L, 2.84L,0.5L, true,  false, 0.05L,  1.186L},
        {"NOvA_mat_IO_nu",    2.00L,  810.0L, 2.84L,0.5L, false, true,  0.05L,  1.517L},
        {"DUNE_1st_NO_nu",    2.50L, 1300.0L, 2.848L,0.5L,false, false, 0.05L,  1.186L},
        {"DUNE_1st_NO_anu",   2.50L, 1300.0L, 2.848L,0.5L,true,  false, 0.05L,  1.186L},
        {"DUNE_2nd_NO_nu",    0.85L, 1300.0L, 2.848L,0.5L,false, false, 0.05L,  1.186L},
        {"DUNE_1st_IO_nu",    2.50L, 1300.0L, 2.848L,0.5L,false, true,  0.05L,  1.517L},
        {"ATM_3000_NO_nu",    4.00L, 3000.0L, 4.5L, 0.495L,false,false, 0.05L,  1.186L},
        {"ATM_6000_NO_nu",    6.00L, 6000.0L, 4.5L, 0.495L,false,false, 0.05L,  1.186L},
        {"ATM_6000_IO_anu",   6.00L, 6000.0L, 4.5L, 0.495L,true, true,  0.05L,  1.517L},
        {"ATM_res_NO_nu",     2.40L, 1300.0L, 2.848L,0.5L,false, false, 0.0092L,1.186L},
    };

    std::cout << std::setprecision(18);
    std::cout << "{\n";
    std::cout << "  \"constants\": {\n"
              << "    \"conv_2E\": " << CONV_2E << ",\n"
              << "    \"v_cc_coeff_eV_per_gcm3_Ye\": " << V_CC_COEFF << "\n"
              << "  },\n";
    std::cout << "  \"benchmarks\": [\n";
    for (size_t idx = 0; idx < benches.size(); ++idx) {
        const auto& b = benches[idx];
        Params p_hi;
        p_hi.s12sq = 0.3047L;
        p_hi.s13sq = 0.02218L;
        p_hi.s23sq = 0.5L + b.D23;
        p_hi.delta = b.delta_pi * PI;
        p_hi.dm21 = 7.465e-5L;
        // Bari 2026.a NO: |dm31|=2.509e-3, IO: |dm31|=2.444e-3 (dm31=-2.444e-3)
        p_hi.dm31 = b.io ? -2.444e-3L : 2.509e-3L;

        Params p_lo = p_hi;
        p_lo.s23sq = 0.5L - b.D23;

        Params p_max = p_hi;
        p_max.s23sq = 0.5L;

        auto Phi = osc_probs(p_hi, b.E, b.L, b.rho, b.Ye, b.anti);
        auto Plo = osc_probs(p_lo, b.E, b.L, b.rho, b.Ye, b.anti);
        auto Pmx = osc_probs(p_max, b.E, b.L, b.rho, b.Ye, b.anti);

        ld unit_err = 0.0L;
        for (int a = 0; a < 3; ++a) {
            ld sr = Phi[0][a] + Phi[1][a] + Phi[2][a];
            ld sc = Phi[a][0] + Phi[a][1] + Phi[a][2];
            unit_err = std::max(unit_err, std::max(std::fabsl(sr - 1.0L), std::fabsl(sc - 1.0L)));
        }
        // CPT check in vacuum or same-sign matter? CPT relates P(nu_a->nu_b, V) = P(nubar_b->nubar_a, -V),
        // which in our build_hamiltonian_L corresponds to conj(U) and -V -> exact!
        auto P_cpt = osc_probs(p_hi, b.E, b.L, -b.rho, b.Ye, !b.anti);
        ld cpt_err = 0.0L;
        for (int a = 0; a < 3; ++a)
            for (int c = 0; c < 3; ++c)
                cpt_err = std::max(cpt_err, std::fabsl(Phi[c][a] - P_cpt[a][c]));

        std::cout << "    {\n"
                  << "      \"name\": \"" << b.name << "\",\n"
                  << "      \"E_GeV\": " << b.E << ", \"L_km\": " << b.L
                  << ", \"rho_gcm3\": " << b.rho << ", \"Ye\": " << b.Ye
                  << ", \"anti\": " << (b.anti ? "true" : "false")
                  << ", \"io\": " << (b.io ? "true" : "false")
                  << ", \"D23\": " << b.D23 << ", \"delta_pi\": " << b.delta_pi << ",\n"
                  << "      \"P_hi_mm\": " << Phi[1][1] << ", \"P_hi_me\": " << Phi[0][1] << ", \"P_hi_mt\": " << Phi[2][1] << ",\n"
                  << "      \"P_lo_mm\": " << Plo[1][1] << ", \"P_lo_me\": " << Plo[0][1] << ", \"P_lo_mt\": " << Plo[2][1] << ",\n"
                  << "      \"P_max_mm\": " << Pmx[1][1] << ", \"P_max_me\": " << Pmx[0][1] << ",\n"
                  << "      \"dP_oct_mm\": " << (Phi[1][1] - Plo[1][1]) << ",\n"
                  << "      \"dP_oct_me\": " << (Phi[0][1] - Plo[0][1]) << ",\n"
                  << "      \"dP_oct_mt\": " << (Phi[2][1] - Plo[2][1]) << ",\n"
                  << "      \"unitarity_err\": " << unit_err << ",\n"
                  << "      \"cpt_err\": " << cpt_err << "\n"
                  << "    }" << (idx + 1 < benches.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";

    // Symmetric 3-layer core-mantle atmospheric profile (3000 - 4000 - 3000 km)
    Params p_hi;
    p_hi.s23sq = 0.55L;
    p_hi.delta = 1.186L * PI;
    Params p_lo = p_hi;
    p_lo.s23sq = 0.45L;
    auto multi_layer = [&](const Params& p, ld E, bool anti) -> std::array<std::array<ld, 3>, 3> {
        Mat3 M1 = build_hamiltonian_L(p, E, 3000.0L, 4.5L, 0.495L, anti);
        Mat3 M2 = build_hamiltonian_L(p, E, 4000.0L, 11.0L, 0.468L, anti);
        Mat3 S1 = exp_minus_i_herm3(M1);
        Mat3 S2 = exp_minus_i_herm3(M2);
        Mat3 S = mat_mul(S1, mat_mul(S2, S1));
        return probs_from_S(S);
    };
    auto P3_hi = multi_layer(p_hi, 6.0L, false);
    auto P3_lo = multi_layer(p_lo, 6.0L, false);
    ld unit3 = std::max({std::fabsl(P3_hi[0][1] + P3_hi[1][1] + P3_hi[2][1] - 1.0L),
                         std::fabsl(P3_lo[0][1] + P3_lo[1][1] + P3_lo[2][1] - 1.0L)});
    std::cout << "  \"earth_3layer_6GeV_nu\": {\n"
              << "    \"layers_km\": [3000, 4000, 3000],\n"
              << "    \"rho_gcm3\": [4.5, 11.0, 4.5],\n"
              << "    \"Ye\": [0.495, 0.468, 0.495],\n"
              << "    \"P_hi_mm\": " << P3_hi[1][1] << ", \"P_hi_me\": " << P3_hi[0][1] << ",\n"
              << "    \"P_lo_mm\": " << P3_lo[1][1] << ", \"P_lo_me\": " << P3_lo[0][1] << ",\n"
              << "    \"dP_oct_mm\": " << (P3_hi[1][1] - P3_lo[1][1]) << ",\n"
              << "    \"dP_oct_me\": " << (P3_hi[0][1] - P3_lo[0][1]) << ",\n"
              << "    \"unitarity_err\": " << unit3 << "\n"
              << "  }\n";
    std::cout << "}\n";
}

// =========================================================================
// Mode 2: Multi-bin Exact-3f Asimov Forecast: Hyper-K + DUNE Phase I / II
// =========================================================================
struct ChannelSpec {
    std::string name;
    bool is_app;       // true: nu_mu -> nu_e, false: nu_mu -> nu_mu
    bool is_anti;
    double L_km;
    double rho_gcm3;
    double Ye;
    std::vector<double> E_centers;
    std::vector<double> sig_unosc;
    std::vector<double> ws_unosc;   // optional wrong-sign oscillating component (empty if N/A)
    std::vector<double> bkg;
    int norm_idx;      // nuisance index for signal normalization
    int xsec_e_idx;    // nuisance index for nu_e/nubar_e xsec ratio (-1 if N/A)
    double xsec_e_sign;// +1 for nu_e app, -1 for nubar_e app
    int bkg_idx;       // nuisance index for bkg normalization
    int escale_idx;    // nuisance index for energy-scale tilt
};

// Build Hyper-K 10 yr (27e21 POT, 1:3 FHC:RHC, 187 kt fiducial, 295 km off-axis).
// Calibrated to visually inspected arXiv:2505.15019 Table 2 (PDF p. 9, at Tab. 1 params:
// s12^2=0.307, dm21=7.53e-5, s23^2=0.528, dm32=2.509e-3 [dm31=2.5843e-3], s13^2=0.0218,
// delta=-1.601 rad, NO), WITH survival oscillations INCLUDED:
//   FHC (6.75e21 POT): 1Re (0De+1De) = 2274.7 app sig (2007.5+11.7+255.3+0.2) + 510.6 bkg = 2785.3 total;
//                      1Rmu = 8355.4 RS nu_mu + 478.0 WS nubar_mu + 11.7 other = 8845.1 total.
//   RHC (20.25e21 POT): 1Re (0De) = 793.2 RS nubar_mu->nubar_e + 229.2 WS nu_mu->nu_e + 520.3 bkg = 1542.7 total;
//                       1Rmu = 7759.9 RS nubar_mu + 4255.9 WS nu_mu + 11.3 other = 12027.2 (col sum 12027.1).
// Note: 1Rmu uses 28 bins across 0.25-2.95 GeV matching Fig. 2 (PDF p. 9) so the unoscillated
// right-sign yields (~23.9k FHC, ~25.1k RHC) are physically realistic rather than piled into 0.6 GeV.
// Wrong-sign and minor non-RS components (489.7 FHC 1Rmu, 4267.2 RHC 1Rmu, 749.5 RHC 1Re) are
// placed in each channel's bkg template rather than separately oscillated (disclosed limitation).
std::vector<ChannelSpec> build_hk(double years_frac = 1.0, bool narrow_dis_sensitivity = false) {
    std::vector<ChannelSpec> chs;
    std::vector<double> E;
    for (int i = 0; i < 16; ++i) E.push_back(0.25 + 0.06 * i);  // 0.25 to 1.15 GeV (1Re)

    std::vector<double> Edis;
    for (int i = 0; i < 28; ++i) Edis.push_back(0.25 + 0.10 * i);  // 0.25 to 2.95 GeV (1Rmu, Fig. 2)

    auto make_flux = [&](const std::vector<double>& Eg, double E0, double sig_lo, double sig_hi, double total) {
        std::vector<double> v(Eg.size(), 0.0);
        double s = 0.0;
        for (size_t i = 0; i < Eg.size(); ++i) {
            double sg = (Eg[i] < E0) ? sig_lo : sig_hi;
            v[i] = std::exp(-0.5 * std::pow((Eg[i] - E0) / sg, 2.0));
            s += v[i];
        }
        for (auto& x : v) x *= total / s;
        return v;
    };

    auto make_dis_flux = [&](double E0, double sig_lo, double sig_hi, double tail_amp, double tail_scale, double total) {
        std::vector<double> v(Edis.size(), 0.0);
        double s = 0.0;
        for (size_t i = 0; i < Edis.size(); ++i) {
            double sg = (Edis[i] < E0) ? sig_lo : sig_hi;
            double peak = std::exp(-0.5 * std::pow((Edis[i] - E0) / sg, 2.0));
            double tail = (Edis[i] > 0.35) ? tail_amp * std::pow(Edis[i] / 0.8, 0.7) * std::exp(-(Edis[i] - 0.35) / tail_scale) : 0.0;
            v[i] = peak + tail;
            s += v[i];
        }
        for (auto& x : v) x *= total / s;
        return v;
    };

    // FHC (1/4 of 10 yr = 6.75e21 POT) & RHC (3/4 of 10 yr = 20.25e21 POT) 1Re appearance
    auto hk_fhc_app_u = make_flux(E, 0.60, 0.14, 0.22, 43136.0 * years_frac);
    auto hk_fhc_app_b = make_flux(E, 0.65, 0.20, 0.30, 510.6 * years_frac);
    auto hk_rhc_app_u = make_flux(E, 0.60, 0.14, 0.22, 30433.0 * years_frac);
    auto hk_rhc_app_b = make_flux(E, 0.66, 0.20, 0.32, 749.5 * years_frac);

    chs.push_back({"HK_FHC_app", true,  false, 295.0, 2.6, 0.5, E, hk_fhc_app_u, {}, hk_fhc_app_b, 0, 1, +0.5, 2, 3});
    chs.push_back({"HK_RHC_app", true,  true,  295.0, 2.6, 0.5, E, hk_rhc_app_u, {}, hk_rhc_app_b, 0, 1, -0.5, 2, 3});

    if (narrow_dis_sensitivity) {
        // Sensitivity check only: narrow 0.25-1.15 GeV template rescaled to Table 2 oscillated totals
        // (8845.1 FHC, 12027.2 RHC; requires unphysically high 54464.8 / 73673.9 unoscillated yields).
        auto hk_fhc_unosc_n = make_flux(E, 0.60, 0.14, 0.22, 54464.8 * years_frac);
        auto hk_fhc_dis_b_n = make_flux(E, 0.70, 0.22, 0.32, 320.0 * years_frac);
        auto hk_rhc_unosc_n = make_flux(E, 0.60, 0.14, 0.22, 73673.9 * years_frac);
        auto hk_rhc_dis_b_n = make_flux(E, 0.72, 0.22, 0.32, 480.0 * years_frac);
        chs.push_back({"HK_FHC_dis", false, false, 295.0, 2.6, 0.5, E, hk_fhc_unosc_n, {}, hk_fhc_dis_b_n, 4, -1, 0.0, 5, 3});
        chs.push_back({"HK_RHC_dis", false, true,  295.0, 2.6, 0.5, E, hk_rhc_unosc_n, {}, hk_rhc_dis_b_n, 4, -1, 0.0, 5, 3});
    } else {
        auto hk_fhc_unosc = make_dis_flux(0.60, 0.16, 0.26, 0.70, 0.85, 23898.3 * years_frac);
        auto hk_fhc_dis_b = make_dis_flux(0.95, 0.30, 0.70, 0.40, 0.90, 489.7 * years_frac);
        auto hk_rhc_unosc = make_dis_flux(0.60, 0.16, 0.26, 0.55, 0.75, 25137.4 * years_frac);
        auto hk_rhc_dis_b = make_dis_flux(1.00, 0.35, 0.75, 0.50, 0.95, 4267.2 * years_frac);
        chs.push_back({"HK_FHC_dis", false, false, 295.0, 2.6, 0.5, Edis, hk_fhc_unosc, {}, hk_fhc_dis_b, 4, -1, 0.0, 5, 3});
        chs.push_back({"HK_RHC_dis", false, true,  295.0, 2.6, 0.5, Edis, hk_rhc_unosc, {}, hk_rhc_dis_b, 4, -1, 0.0, 5, 3});
    }
    return chs;
}

// Build DUNE broadband (1300 km, rho=2.848 g/cm^3, 1:1 FHC:RHC, 25 bins spanning 0.5-10.0 GeV).
// Nominal 336 kt-MW-yr = 7 yr staged (Table 5 of arXiv:2006.16043: 3.5 FHC + 3.5 RHC);
// Phase I (168 kt-MW-yr) uses 0.5; 10 yr staged (624 kt-MW-yr) uses 624.0/336.0;
// 15 yr staged (1104 kt-MW-yr) uses 1104.0/336.0.
// Calibrated at exact arXiv:2006.16043 Table 8 NO params (theta12=0.5903, theta23=0.866,
// theta13=0.150, dm21=7.39e-5, dm32=2.451e-3 [dm31=2.5249e-3], rho=2.848) to:
//   Table 6 (0.5-10.0 GeV, delta=-pi/2, NO):
//     FHC app: 1395 RS nu_e + 14 WS nubar_e = 1409 sig; 362 bkg (228+84+35+15)
//     RHC app:  164 RS nubar_e + 95 WS nu_e = 259 sig; 216 bkg (printed total; cols sum 213)
//   Table 7 (0.5-10.0 GeV, delta=0, NO):
//     FHC dis: 7235 RS nu_mu + 542 WS nubar_mu; 275 non-mu bkg (213+53+9)
//     RHC dis: 2656 RS nubar_mu + 1590 WS nu_mu; 142 non-mu bkg (109+31+2)
// Wrong-sign oscillating components sit in ws_unosc (exact unmagnetized LArTPC bin sum RS+WS+bkg).
// No energy-resolution smearing kernel is applied (disclosed effective-model limitation).
std::vector<ChannelSpec> build_dune(double kt_mw_yr = 336.0) {
    double sc = kt_mw_yr / 336.0;
    std::vector<ChannelSpec> chs;
    std::vector<double> E;
    for (int i = 0; i < 22; ++i) E.push_back(0.625 + 0.25 * i);  // 0.625..5.875 (0.5-6.0 GeV)
    E.push_back(6.5); E.push_back(7.5); E.push_back(9.0);         // 6.0-10.0 GeV tail

    auto make_app = [&](double E0, double sig_lo, double sig_hi, double tail_amp, double tail_sc, double total) {
        std::vector<double> v(E.size(), 0.0);
        double s = 0.0;
        for (size_t i = 0; i < E.size(); ++i) {
            double sg = (E[i] < E0) ? sig_lo : sig_hi;
            double pk = std::pow(E[i] / E0, 0.7) * std::exp(-0.5 * std::pow((E[i] - E0) / sg, 2.0));
            double tl = (E[i] > 2.5) ? tail_amp * std::exp(-(E[i] - 2.5) / tail_sc) : 0.0;
            v[i] = pk + tl;
            s += v[i];
        }
        for (auto& x : v) x *= total / s;
        return v;
    };

    auto make_dis = [&](double E0, double sig_lo, double sig_hi, double tail_amp, double tail_sc, double total) {
        std::vector<double> v(E.size(), 0.0);
        double s = 0.0;
        for (size_t i = 0; i < E.size(); ++i) {
            double sg = (E[i] < E0) ? sig_lo : sig_hi;
            double pk = std::pow(E[i] / E0, 0.9) * std::exp(-0.5 * std::pow((E[i] - E0) / sg, 2.0));
            double tl = (E[i] > 2.0) ? tail_amp * std::exp(-(E[i] - 2.0) / tail_sc) : 0.0;
            v[i] = pk + tl;
            s += v[i];
        }
        for (auto& x : v) x *= total / s;
        return v;
    };

    auto d_fhc_app_u  = make_app(2.60, 0.95, 1.25, 0.08, 2.2, 21102.8 * sc);
    auto d_fhc_app_ws = make_app(2.60, 0.95, 1.25, 0.10, 2.5,   719.4 * sc);
    auto d_fhc_app_b  = make_app(2.60, 1.20, 2.00, 0.30, 3.8,   362.0 * sc);

    auto d_rhc_app_u  = make_app(2.60, 0.95, 1.25, 0.08, 2.2,  8436.0 * sc);
    auto d_rhc_app_ws = make_app(3.20, 1.20, 1.90, 0.30, 3.2,  1730.5 * sc);
    auto d_rhc_app_b  = make_app(2.60, 1.20, 2.00, 0.30, 3.8,   216.0 * sc);

    auto d_fhc_dis_u  = make_dis(2.05, 0.85, 1.35, 0.32, 3.0, 28758.5 * sc);
    auto d_fhc_dis_ws = make_dis(2.60, 1.15, 1.90, 0.45, 3.8,  1830.0 * sc);
    auto d_fhc_dis_b  = make_dis(2.40, 1.10, 2.00, 0.35, 3.5,   275.0 * sc);

    auto d_rhc_dis_u  = make_dis(2.05, 0.85, 1.35, 0.25, 2.8, 10455.7 * sc);
    auto d_rhc_dis_ws = make_dis(3.20, 1.30, 2.20, 0.55, 4.2,  4908.1 * sc);
    auto d_rhc_dis_b  = make_dis(2.40, 1.10, 2.00, 0.35, 3.5,   142.0 * sc);

    chs.push_back({"DUNE_FHC_app", true,  false, 1300.0, 2.848, 0.5, E, d_fhc_app_u, d_fhc_app_ws, d_fhc_app_b, 6, 7, +0.5, 8, 9});
    chs.push_back({"DUNE_RHC_app", true,  true,  1300.0, 2.848, 0.5, E, d_rhc_app_u, d_rhc_app_ws, d_rhc_app_b, 6, 7, -0.5, 8, 9});
    chs.push_back({"DUNE_FHC_dis", false, false, 1300.0, 2.848, 0.5, E, d_fhc_dis_u, d_fhc_dis_ws, d_fhc_dis_b, 10, -1, 0.0, 11, 9});
    chs.push_back({"DUNE_RHC_dis", false, true,  1300.0, 2.848, 0.5, E, d_rhc_dis_u, d_rhc_dis_ws, d_rhc_dis_b, 10, -1, 0.0, 11, 9});
    return chs;
}

struct SystTier {
    std::string name;
    // Indices 0..5: HK (app_norm, xsec_e_ratio, app_bkg, escale_tilt, dis_norm, dis_bkg)
    // Indices 6..11: DUNE (app_norm, xsec_e_ratio, app_bkg, escale_tilt, dis_norm, dis_bkg)
    std::array<double, 12> sig;
};

std::vector<double> predict_channel(const ChannelSpec& c, const FastParams& p,
                                    const std::array<double, 12>& eta) {
    int n = static_cast<int>(c.E_centers.size());
    std::vector<double> pred(n, 0.0);
    double sig_scale = (1.0 + eta[c.norm_idx]);
    if (c.xsec_e_idx >= 0) sig_scale *= (1.0 + c.xsec_e_sign * eta[c.xsec_e_idx]);
    sig_scale = std::max(0.1, sig_scale);
    double bkg_scale = std::max(0.1, 1.0 + eta[c.bkg_idx]);
    double es = eta[c.escale_idx];

    for (int i = 0; i < n; ++i) {
        double Eeff = c.E_centers[i] * std::max(0.5, 1.0 + es);
        OscResult r = osc_probs_fast(p, Eeff, c.L_km, c.rho_gcm3, c.Ye, c.is_anti);
        double sig = c.sig_unosc[i] * (c.is_app ? r.p_me : r.p_mm);
        if (!c.ws_unosc.empty() && c.ws_unosc[i] > 0.0) {
            OscResult rw = osc_probs_fast(p, Eeff, c.L_km, c.rho_gcm3, c.Ye, !c.is_anti);
            sig += c.ws_unosc[i] * (c.is_app ? rw.p_me : rw.p_mm);
        }
        pred[i] = std::max(1e-9, sig_scale * sig + bkg_scale * c.bkg[i]);
    }
    return pred;
}

// Helper: compute predicted spectrum for a channel at given nuisance vector (used for calibration).
// with oscillation-probability caching (only escale_idx requires re-evaluating osc_probs_fast!).
double profiled_chi2(const std::vector<ChannelSpec>& chs,
                     const std::vector<std::vector<double>>& obs,
                     const FastParams& p,
                     const SystTier& syst,
                     double s13_true, double s13_sigma,
                     double dm31_true, double dm31_sigma) {
    double pull_pen = 0.0;
    if (s13_sigma > 0.0) {
        double z = (p.s13sq - s13_true) / s13_sigma;
        pull_pen += z * z;
    }
    if (dm31_sigma > 0.0) {
        double z = (std::fabs(p.dm31) - std::fabs(dm31_true)) / dm31_sigma;
        pull_pen += z * z;
    }

    // Flatten channels and precompute nominal oscillation signal S0[i] = sig_unosc * P(E)
    // and energy-scale derivative dS_des[i] = sig_unosc * (P(E*(1+h)) - P(E))/h once!
    int nb = 0;
    for (const auto& c : chs) nb += static_cast<int>(c.E_centers.size());
    std::vector<double> S0(nb), B0(nb), y0(nb);
    std::vector<int> ch_of(nb);
    int off = 0;
    for (size_t ic = 0; ic < chs.size(); ++ic) {
        const auto& c = chs[ic];
        for (size_t i = 0; i < c.E_centers.size(); ++i) {
            OscResult r0 = osc_probs_fast(p, c.E_centers[i], c.L_km, c.rho_gcm3, c.Ye, c.is_anti);
            double s_val = c.sig_unosc[i] * (c.is_app ? r0.p_me : r0.p_mm);
            if (!c.ws_unosc.empty() && c.ws_unosc[i] > 0.0) {
                OscResult rw0 = osc_probs_fast(p, c.E_centers[i], c.L_km, c.rho_gcm3, c.Ye, !c.is_anti);
                s_val += c.ws_unosc[i] * (c.is_app ? rw0.p_me : rw0.p_mm);
            }
            S0[off] = s_val;
            B0[off] = c.bkg[i];
            y0[off] = obs[ic][i];
            ch_of[off] = static_cast<int>(ic);
            ++off;
        }
    }

    // Collect active nuisance indices
    std::vector<int> act;
    for (int k = 0; k < 12; ++k) {
        if (syst.sig[k] <= 0.0) continue;
        bool used = false;
        for (const auto& c : chs)
            if (c.norm_idx == k || c.xsec_e_idx == k || c.bkg_idx == k || c.escale_idx == k)
                used = true;
        if (used) act.push_back(k);
    }

    auto poisson_sum = [&](const std::vector<double>& mu) {
        double tot = pull_pen;
        for (int i = 0; i < nb; ++i) {
            double o = y0[i], e = std::max(1e-12, mu[i]);
            tot += (o > 0.0) ? 2.0 * (e - o + o * std::log(o / e)) : 2.0 * e;
        }
        return tot;
    };

    if (act.empty()) {
        std::vector<double> mu(nb);
        for (int i = 0; i < nb; ++i) mu[i] = std::max(1e-9, S0[i] + B0[i]);
        return poisson_sum(mu);
    }

    int m = static_cast<int>(act.size());
    std::array<double, 12> eta{};
    eta.fill(0.0);

    // Cache S(es) per active escale nuisance so only escale updates touch osc_probs_fast
    auto eval_S_for_eta = [&](const std::array<double, 12>& ev, std::vector<double>& S_out) {
        S_out.resize(nb);
        int idx = 0;
        for (const auto& c : chs) {
            double es = ev[c.escale_idx];
            if (std::fabs(es) < 1e-14) {
                for (size_t i = 0; i < c.E_centers.size(); ++i, ++idx) S_out[idx] = S0[idx];
            } else {
                for (size_t i = 0; i < c.E_centers.size(); ++i, ++idx) {
                    double Eeff = c.E_centers[i] * std::max(0.5, 1.0 + es);
                    OscResult r = osc_probs_fast(p, Eeff, c.L_km, c.rho_gcm3, c.Ye, c.is_anti);
                    double s_val = c.sig_unosc[i] * (c.is_app ? r.p_me : r.p_mm);
                    if (!c.ws_unosc.empty() && c.ws_unosc[i] > 0.0) {
                        OscResult rw = osc_probs_fast(p, Eeff, c.L_km, c.rho_gcm3, c.Ye, !c.is_anti);
                        s_val += c.ws_unosc[i] * (c.is_app ? rw.p_me : rw.p_mm);
                    }
                    S_out[idx] = s_val;
                }
            }
        }
    };

    auto eval_mu = [&](const std::array<double, 12>& ev, const std::vector<double>& S_cur,
                       std::vector<double>& mu_out) {
        mu_out.resize(nb);
        for (int i = 0; i < nb; ++i) {
            const auto& c = chs[ch_of[i]];
            double sc = 1.0 + ev[c.norm_idx];
            if (c.xsec_e_idx >= 0) sc *= (1.0 + c.xsec_e_sign * ev[c.xsec_e_idx]);
            sc = std::max(0.1, sc);
            double bs = std::max(0.1, 1.0 + ev[c.bkg_idx]);
            mu_out[i] = std::max(1e-9, sc * S_cur[i] + bs * B0[i]);
        }
    };

    auto eval_obj = [&](const std::array<double, 12>& ev, const std::vector<double>& S_cur) {
        std::vector<double> mu;
        eval_mu(ev, S_cur, mu);
        double tot = poisson_sum(mu);
        for (int k : act) {
            double z = ev[k] / syst.sig[k];
            tot += z * z;
        }
        return tot;
    };

    std::vector<double> S_cur = S0;
    double cur = eval_obj(eta, S_cur);

    std::vector<double> mu0(nb), S_tmp(nb);
    std::vector<std::vector<double>> J(m, std::vector<double>(nb, 0.0));
    std::vector<std::vector<double>> H(m, std::vector<double>(m, 0.0));
    std::vector<double> g(m, 0.0), rhs(m, 0.0), step(m, 0.0);

    for (int it = 0; it < 5; ++it) {
        eval_mu(eta, S_cur, mu0);
        // Analytic Jacobian for norm/xsec/bkg; single finite diff only for escale_idx!
        for (int a = 0; a < m; ++a) {
            int k = act[a];
            bool is_escale = false;
            for (const auto& c : chs) if (c.escale_idx == k) is_escale = true;
            if (is_escale) {
                double h = std::max(1e-4, 0.05 * syst.sig[k]);
                int idx = 0;
                for (const auto& c : chs) {
                    if (c.escale_idx == k) {
                        double sc = 1.0 + eta[c.norm_idx];
                        if (c.xsec_e_idx >= 0) sc *= (1.0 + c.xsec_e_sign * eta[c.xsec_e_idx]);
                        sc = std::max(0.1, sc);
                        for (size_t i = 0; i < c.E_centers.size(); ++i, ++idx) {
                            double Eeff = c.E_centers[i] * std::max(0.5, 1.0 + eta[k] + h);
                            OscResult r = osc_probs_fast(p, Eeff, c.L_km, c.rho_gcm3, c.Ye, c.is_anti);
                            double sp_val = c.sig_unosc[i] * (c.is_app ? r.p_me : r.p_mm);
                            if (!c.ws_unosc.empty() && c.ws_unosc[i] > 0.0) {
                                OscResult rw = osc_probs_fast(p, Eeff, c.L_km, c.rho_gcm3, c.Ye, !c.is_anti);
                                sp_val += c.ws_unosc[i] * (c.is_app ? rw.p_me : rw.p_mm);
                            }
                            J[a][idx] = sc * (sp_val - S_cur[idx]) / h;
                        }
                    } else {
                        for (size_t i = 0; i < c.E_centers.size(); ++i, ++idx) J[a][idx] = 0.0;
                    }
                }
            } else {
                for (int i = 0; i < nb; ++i) {
                    const auto& c = chs[ch_of[i]];
                    double d = 0.0;
                    if (c.norm_idx == k) {
                        double xf = (c.xsec_e_idx >= 0) ? (1.0 + c.xsec_e_sign * eta[c.xsec_e_idx]) : 1.0;
                        d = xf * S_cur[i];
                    } else if (c.xsec_e_idx == k) {
                        d = (1.0 + eta[c.norm_idx]) * c.xsec_e_sign * S_cur[i];
                    } else if (c.bkg_idx == k) {
                        d = B0[i];
                    }
                    J[a][i] = d;
                }
            }
        }
        // Build H * step = -g
        for (int a = 0; a < m; ++a) {
            int ka = act[a];
            double iv2 = 1.0 / (syst.sig[ka] * syst.sig[ka]);
            g[a] = 2.0 * eta[ka] * iv2;
            H[a][a] = 2.0 * iv2 + 1e-6;
            for (int i = 0; i < nb; ++i) {
                g[a] += 2.0 * (1.0 - y0[i] / mu0[i]) * J[a][i];
            }
            for (int b = a; b < m; ++b) {
                double hab = (a == b) ? H[a][a] : 0.0;
                for (int i = 0; i < nb; ++i) {
                    hab += (2.0 * y0[i] / (mu0[i] * mu0[i])) * J[a][i] * J[b][i];
                }
                H[a][b] = hab;
                H[b][a] = hab;
            }
        }
        for (int a = 0; a < m; ++a) rhs[a] = -g[a];
        for (int a = 0; a < m; ++a) {
            int piv = a;
            for (int r = a + 1; r < m; ++r)
                if (std::fabs(H[r][a]) > std::fabs(H[piv][a])) piv = r;
            std::swap(H[a], H[piv]);
            std::swap(rhs[a], rhs[piv]);
            if (std::fabs(H[a][a]) < 1e-15) continue;
            for (int r = a + 1; r < m; ++r) {
                double f = H[r][a] / H[a][a];
                for (int c = a; c < m; ++c) H[r][c] -= f * H[a][c];
                rhs[r] -= f * rhs[a];
            }
        }
        for (int a = m - 1; a >= 0; --a) {
            double s = rhs[a];
            for (int c = a + 1; c < m; ++c) s -= H[a][c] * step[c];
            step[a] = (std::fabs(H[a][a]) > 1e-15) ? s / H[a][a] : 0.0;
        }
        double max_abs = 0.0;
        for (int a = 0; a < m; ++a) max_abs = std::max(max_abs, std::fabs(step[a]));
        if (max_abs < 1e-6) break;
        bool accepted = false;
        double alpha = 1.0;
        for (int ls = 0; ls < 5; ++ls) {
            auto en = eta;
            for (int a = 0; a < m; ++a) {
                int k = act[a];
                en[k] = std::clamp(eta[k] + alpha * step[a], -5.0 * syst.sig[k], 5.0 * syst.sig[k]);
            }
            bool esc_changed = false;
            for (const auto& c : chs)
                if (std::fabs(en[c.escale_idx] - eta[c.escale_idx]) > 1e-14) esc_changed = true;
            if (esc_changed) eval_S_for_eta(en, S_tmp);
            else S_tmp = S_cur;
            double v = eval_obj(en, S_tmp);
            if (v <= cur) {
                eta = en;
                S_cur.swap(S_tmp);
                bool small = (cur - v) < 1e-4;
                cur = v;
                accepted = true;
                if (small) it = 99;
                break;
            }
            alpha *= 0.5;
        }
        if (!accepted) break;
    }
    return cur;
}

struct MinResult {
    double chi2;
    double s23sq;
    double delta_pi;
    double s13sq;
    double dm31;
    bool io;
};

// Minimize wrong-octant chi2 over:
//   - s23sq in wrong octant (including boundary 0.5!)
//   - delta in [0, 2*pi)
//   - s13sq around true value (within reactor prior or free)
//   - BOTH mass orderings (NO and IO!)
//   - dm31 sign/magnitude adjustment for disappearance matching
MinResult minimize_wrong_octant(const std::vector<ChannelSpec>& chs,
                                const std::vector<std::vector<double>>& obs,
                                const FastParams& pt,
                                const SystTier& syst,
                                double s13_sigma,
                                double dm31_sigma) {
    bool true_upper = (pt.s23sq > 0.5);
    double s23_mirror = 1.0 - pt.s23sq;
    double s23_lo = true_upper ? std::max(0.35, s23_mirror - 0.03) : 0.50;
    double s23_hi = true_upper ? 0.50 : std::min(0.65, s23_mirror + 0.03);

    // Coarse scan over s23 (5 pts incl. mirror & 0.5), delta (12 pts), s13 (3 pts), both MOs
    // Note: in IO, matching disappearance requires dm31_IO ~ -(dm31_NO - dm21) or -(dm31_NO - 2*dm21)
    double abs_dm31_true = std::fabs(pt.dm31);

    // Include boundary 0.50, naive mirror 1-s23, and 3-flavor disappearance mirror 1.02268-s23
    std::vector<double> s23_grid;
    for (int i = 0; i < 5; ++i) s23_grid.push_back(s23_lo + (s23_hi - s23_lo) * i / 4.0);
    double s23_dis_mir = std::clamp(2.0 * (0.5 / (1.0 - pt.s13sq)) - pt.s23sq, s23_lo, s23_hi);
    s23_grid.push_back(s23_dis_mir);
    std::vector<double> s13_grid;
    if (s13_sigma > 0.0 && s13_sigma < 0.005) {
        s13_grid = {std::max(0.012, pt.s13sq - 4.0 * s13_sigma),
                    std::max(0.012, pt.s13sq - 2.0 * s13_sigma),
                    pt.s13sq,
                    std::min(0.035, pt.s13sq + 2.0 * s13_sigma),
                    std::min(0.035, pt.s13sq + 4.0 * s13_sigma)};
    } else {
        s13_grid = {0.017, 0.020, 0.02218, 0.025, 0.028};
    }

    auto eval_pt = [&](double s23, double d_pi, double s13, double dm31_val) {
        FastParams q{pt.s12sq, s13, s23, d_pi * static_cast<double>(PI), pt.dm21, dm31_val};
        return profiled_chi2(chs, obs, q, syst, pt.s13sq, s13_sigma, pt.dm31, dm31_sigma);
    };

    auto polish = [&](MinResult ob) {
        double ds23 = 0.012, dd = 0.12;
        double ds13 = (s13_sigma > 0.0 && s13_sigma < 0.005) ? 1.2 * s13_sigma : 0.0015;
        double ddm = 1.5e-5;
        for (int pass = 0; pass < 9; ++pass) {
            for (int dir : {-1, 1}) {
                double ns23 = std::clamp(ob.s23sq + dir * ds23, s23_lo, s23_hi);
                double v = eval_pt(ns23, ob.delta_pi, ob.s13sq, ob.dm31);
                if (v < ob.chi2) { ob.chi2 = v; ob.s23sq = ns23; }
            }
            for (int dir : {-1, 1}) {
                double nd = std::fmod(ob.delta_pi + dir * dd + 2.0, 2.0);
                double v = eval_pt(ob.s23sq, nd, ob.s13sq, ob.dm31);
                if (v < ob.chi2) { ob.chi2 = v; ob.delta_pi = nd; }
            }
            for (int dir : {-1, 1}) {
                double ns13 = std::clamp(ob.s13sq + dir * ds13, 0.012, 0.035);
                double v = eval_pt(ob.s23sq, ob.delta_pi, ns13, ob.dm31);
                if (v < ob.chi2) { ob.chi2 = v; ob.s13sq = ns13; }
            }
            for (int dir : {-1, 1}) {
                double ndm = ob.dm31 + dir * ddm;
                double v = eval_pt(ob.s23sq, ob.delta_pi, ob.s13sq, ndm);
                if (v < ob.chi2) { ob.chi2 = v; ob.dm31 = ndm; }
            }
            ds23 *= 0.5; dd *= 0.5; ds13 *= 0.5; ddm *= 0.5;
        }
        return ob;
    };

    // Check BOTH MOs exhaustively and polish multiple distinct basins (boundary 0.50,
    // best interior wrong-octant basin, and best alternate mirror/delta basin) so the
    // optimizer never gets trapped on the 0.50 wall when the mirror clone lies deeper.
    MinResult global_best{1e30, s23_mirror, pt.delta / static_cast<double>(PI), pt.s13sq, pt.dm31, false};
    for (bool try_io : {false, true}) {
        double dm_cand = try_io ? -(abs_dm31_true - pt.dm21) : abs_dm31_true;
        if (try_io == (pt.dm31 < 0.0)) dm_cand = pt.dm31;
        MinResult b_bnd{1e30, 0.5, pt.delta / static_cast<double>(PI), pt.s13sq, dm_cand, try_io};
        MinResult b_int{1e30, s23_mirror, pt.delta / static_cast<double>(PI), pt.s13sq, dm_cand, try_io};
        MinResult b_alt{1e30, s23_dis_mir, pt.delta / static_cast<double>(PI), pt.s13sq, dm_cand, try_io};
        for (double s23 : s23_grid) {
            bool is_bnd = std::fabs(s23 - 0.5) < 1e-9;
            for (double s13 : s13_grid) {
                for (int id = 0; id < 12; ++id) {
                    double d_pi = (2.0 * id) / 12.0;
                    double v = eval_pt(s23, d_pi, s13, dm_cand);
                    if (is_bnd) {
                        if (v < b_bnd.chi2) b_bnd = {v, s23, d_pi, s13, dm_cand, try_io};
                    } else if (v < b_int.chi2) {
                        b_alt = b_int;
                        b_int = {v, s23, d_pi, s13, dm_cand, try_io};
                    } else if (v < b_alt.chi2 && (std::fabs(s23 - b_int.s23sq) > 0.012 ||
                               std::fabs(std::fmod(d_pi - b_int.delta_pi + 3.0, 2.0) - 1.0) > 0.30)) {
                        b_alt = {v, s23, d_pi, s13, dm_cand, try_io};
                    }
                }
            }
        }
        for (const auto& seed : {b_bnd, b_int, b_alt}) {
            if (seed.chi2 < 1e29) {
                MinResult ref = polish(seed);
                if (ref.chi2 < global_best.chi2) global_best = ref;
            }
        }
    }
    return global_best;
}

void run_forecast() {
    // True baseline: Bari 2026.a NO values (except scanned s23sq & delta_pi)
    const double s12sq_0 = 0.3047;
    const double s13sq_0 = 0.02218;
    const double dm21_0 = 7.465e-5;
    const double dm31_0 = 2.509e-3;
    const double s13_sig_bari = 0.00055;

    // Published HK Tab. 2 calibration check at sin^2(theta_23) = 0.528, delta = 0
    auto hk10 = build_hk(1.0);
    auto dune1 = build_dune(168.0);   // Phase I: 20 kt * 1.2 MW * 7 yr
    auto dune_nom = build_dune(336.0);// Nominal: 40 kt * 1.2 MW * 7 yr
    auto dune2 = build_dune(624.0);   // Phase II: 40 kt * 2.4 MW * 6.5 yr equiv

    std::vector<ChannelSpec> comb_p1 = hk10;
    comb_p1.insert(comb_p1.end(), dune1.begin(), dune1.end());
    std::vector<ChannelSpec> comb_nom = hk10;
    comb_nom.insert(comb_nom.end(), dune_nom.begin(), dune_nom.end());
    std::vector<ChannelSpec> comb_p2 = hk10;
    comb_p2.insert(comb_p2.end(), dune2.begin(), dune2.end());

    // Systematics tiers matching HK Tab. 4 (0%, 2.7%, 4.9% nu_e/nubar_e xsec ratio)
    // Indices: 0=HK_app_norm, 1=HK_xsec_e_ratio, 2=HK_app_bkg, 3=HK_escale, 4=HK_dis_norm, 5=HK_dis_bkg
    //          6=DU_app_norm, 7=DU_xsec_e_ratio, 8=DU_app_bkg, 9=DU_escale, 10=DU_dis_norm, 11=DU_dis_bkg
    std::vector<SystTier> tiers = {
        {"stat_only",    {0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   0.0,   0.0}},
        {"improved",     {0.025, 0.027, 0.050, 0.010, 0.025, 0.050, 0.020, 0.020, 0.050, 0.010, 0.025, 0.050}},
        {"conservative", {0.040, 0.049, 0.080, 0.020, 0.040, 0.080, 0.035, 0.035, 0.080, 0.020, 0.040, 0.080}},
    };

    auto gen_obs = [&](const std::vector<ChannelSpec>& chs, const FastParams& pt) {
        std::array<double, 12> z{};
        z.fill(0.0);
        std::vector<std::vector<double>> obs;
        for (const auto& c : chs) obs.push_back(predict_channel(c, pt, z));
        return obs;
    };

    // Calibration event totals at benchmark (s23^2 = 0.528, delta = 1.5*pi) and exact HK Tab. 1 params
    FastParams pcal{s12sq_0, s13sq_0, 0.528, 1.5 * static_cast<double>(PI), dm21_0, dm31_0};
    FastParams phkt1{0.307, 0.0218, 0.528, -1.601, 7.53e-5, 2.509e-3 + 7.53e-5};
    auto sum_vec = [](const std::vector<double>& v) {
        double s = 0.0;
        for (double x : v) s += x;
        return s;
    };
    std::array<double, 12> z0{}; z0.fill(0.0);

    std::cout << std::setprecision(10);
    std::cout << "{\n";
    std::cout << "  \"model_assumptions\": {\n"
              << "    \"s12sq_true\": " << s12sq_0 << ", \"s13sq_true\": " << s13sq_0 << ",\n"
              << "    \"dm21_true_eV2\": " << dm21_0 << ", \"dm31_true_NO_eV2\": " << dm31_0 << ",\n"
              << "    \"s13_sigma_bari2026\": " << s13_sig_bari << ",\n"
              << "    \"hk_10yr_pot\": 2.7e22, \"hk_fhc_rhc_ratio\": \"1:3\", \"hk_L_km\": 295.0, \"hk_rho_gcm3\": 2.6,\n"
              << "    \"hk_dis_E_range_GeV\": [0.25, 2.95], \"hk_dis_bins\": 28,\n"
              << "    \"hk_dis_unosc_RS_FHC\": 23898.3, \"hk_dis_unosc_RS_RHC\": 25137.4,\n"
              << "    \"dune_phase1_kt_mw_yr\": 168.0, \"dune_nominal_kt_mw_yr\": 336.0, \"dune_phase2_kt_mw_yr\": 624.0,\n"
              << "    \"dune_E_range_GeV\": [0.5, 10.0], \"dune_bins\": 25,\n"
              << "    \"dune_fhc_rhc_ratio\": \"1:1\", \"dune_L_km\": 1300.0, \"dune_rho_gcm3\": 2.848,\n"
              << "    \"note\": \"Asimov binned-Poisson effective model (no energy-resolution smearing kernel); HK 1Rmu spans 0.25-2.95 GeV (28 bins, matching arXiv:2505.15019 Fig. 2) calibrated to Table 2 oscillated yields (8845.1 FHC, 12027.1 col-sum RHC; WS/other in bkg). DUNE spans 0.5-10.0 GeV (25 bins, matching arXiv:2006.16043 Figs. 10-11) calibrated at Table 8 NO params to Table 6 (delta=-pi/2: 1409/259 sig, 362/216 bkg) and Table 7 (delta=0: 7235+542/2656+1590, 275/142 non-mu bkg) with exact RS+WS oscillating sums inside each unmagnetized LArTPC bin. Minimizes over wrong octant (multi-basin: boundary + interior + alt mirror), both MOs, delta_CP, sin2_th13, dm31, and stated Gaussian nuisance pulls.\"\n"
              << "  },\n";
    std::cout << "  \"calibration_events_dune_tab67\": {\n";
    {
        double s12t8 = std::pow(std::sin(0.5903), 2.0);
        double s23t8 = std::pow(std::sin(0.866), 2.0);
        double s13t8 = std::pow(std::sin(0.150), 2.0);
        FastParams pt6{s12t8, s13t8, s23t8, -0.5 * static_cast<double>(PI), 7.39e-5, 2.451e-3 + 7.39e-5};
        FastParams pt7{s12t8, s13t8, s23t8, 0.0, 7.39e-5, 2.451e-3 + 7.39e-5};
        auto dump_d = [&](const char* key, const FastParams& fp) {
            std::cout << "    \"" << key << "\": {";
            for (size_t i = 0; i < dune_nom.size(); ++i) {
                const auto& c = dune_nom[i];
                double rs = 0.0, ws = 0.0, btot = 0.0;
                for (size_t b = 0; b < c.E_centers.size(); ++b) {
                    auto r = osc_probs_fast(fp, c.E_centers[b], c.L_km, c.rho_gcm3, c.Ye, c.is_anti);
                    rs += c.sig_unosc[b] * (c.is_app ? r.p_me : r.p_mm);
                    if (!c.ws_unosc.empty() && c.ws_unosc[b] > 0.0) {
                        auto rw = osc_probs_fast(fp, c.E_centers[b], c.L_km, c.rho_gcm3, c.Ye, !c.is_anti);
                        ws += c.ws_unosc[b] * (c.is_app ? rw.p_me : rw.p_mm);
                    }
                    btot += c.bkg[b];
                }
                std::cout << "\"" << c.name << "\": {\"rs\": " << rs << ", \"ws\": " << ws
                          << ", \"sig\": " << (rs + ws) << ", \"bkg\": " << btot
                          << ", \"total\": " << (rs + ws + btot) << "}"
                          << (i + 1 < dune_nom.size() ? ", " : "");
            }
            std::cout << "}";
        };
        dump_d("delta_m90_tab6", pt6);
        std::cout << ",\n";
        dump_d("delta_0_tab7_and_tab6_crosscheck", pt7);
        std::cout << "\n";
    }
    std::cout << "  },\n";
    std::cout << "  \"calibration_events_hk_tab1\": {\n";
    for (size_t i = 0; i < hk10.size(); ++i) {
        double tot = sum_vec(predict_channel(hk10[i], phkt1, z0));
        double btot = sum_vec(hk10[i].bkg);
        std::cout << "    \"" << hk10[i].name << "\": {\"total\": " << tot << ", \"bkg\": " << btot << "}"
                  << (i + 1 < hk10.size() ? "," : "") << "\n";
    }
    std::cout << "  },\n";
    std::cout << "  \"calibration_events_s23_0528_d150pi\": {\n";
    for (size_t i = 0; i < hk10.size(); ++i) {
        double tot = sum_vec(predict_channel(hk10[i], pcal, z0));
        double btot = sum_vec(hk10[i].bkg);
        std::cout << "    \"" << hk10[i].name << "\": {\"total\": " << tot << ", \"bkg\": " << btot << "},\n";
    }
    for (size_t i = 0; i < dune_nom.size(); ++i) {
        double tot = sum_vec(predict_channel(dune_nom[i], pcal, z0));
        double btot = sum_vec(dune_nom[i].bkg);
        std::cout << "    \"" << dune_nom[i].name << "\": {\"total\": " << tot << ", \"bkg\": " << btot << "}"
                  << (i + 1 < dune_nom.size() ? "," : "") << "\n";
    }
    std::cout << "  },\n";

    // Main scan at delta_CP = 1.186*pi (Bari 2026.a NO best fit) over sin2_th23 in [0.42..0.58]
    std::vector<double> s23_scan = {0.42, 0.44, 0.45, 0.46, 0.47, 0.48, 0.4908, 0.50, 0.52, 0.53, 0.54, 0.546, 0.55, 0.56, 0.568, 0.58};
    std::vector<std::pair<std::string, const std::vector<ChannelSpec>*>> exps = {
        {"HK_10yr", &hk10},
        {"DUNE_336", &dune_nom},
        {"DUNE_624", &dune2},
        {"COMB_HK_DUNE_168", &comb_p1},
        {"COMB_HK_DUNE_336", &comb_nom},
        {"COMB_HK_DUNE_624", &comb_p2},
    };

    std::cout << "  \"scan_bari_d1186pi\": [\n";
    size_t row_cnt = 0;
    size_t tot_rows = tiers.size() * s23_scan.size();
    for (const auto& tier : tiers) {
        for (double s23 : s23_scan) {
            FastParams pt{s12sq_0, s13sq_0, s23, 1.186 * static_cast<double>(PI), dm21_0, dm31_0};
            std::cout << "    {\"tier\": \"" << tier.name << "\", \"s23_true\": " << s23 << ", \"results\": {";
            for (size_t ie = 0; ie < exps.size(); ++ie) {
                const auto& ex = exps[ie];
                if (std::fabs(s23 - 0.5) < 1e-12) {
                    std::cout << "\"" << ex.first << "\": {\"dchi2_wo\": 0.0, \"wo_io\": false, \"wo_s23\": 0.5, \"wo_delta_pi\": 1.186, \"wo_s13\": " << s13sq_0 << "}";
                } else {
                    auto obs = gen_obs(*ex.second, pt);
                    auto res = minimize_wrong_octant(*ex.second, obs, pt, tier, s13_sig_bari, 0.0);
                    std::cout << "\"" << ex.first << "\": {\"dchi2_wo\": " << res.chi2
                              << ", \"wo_io\": " << (res.io ? "true" : "false")
                              << ", \"wo_s23\": " << res.s23sq
                              << ", \"wo_delta_pi\": " << res.delta_pi
                              << ", \"wo_s13\": " << res.s13sq << "}";
                }
                if (ie + 1 < exps.size()) std::cout << ", ";
            }
            std::cout << "}}" << (++row_cnt < tot_rows ? "," : "") << "\n";
        }
    }
    std::cout << "  ],\n";

    // Reactor theta_13 prior sensitivity at benchmark points (improved systematics)
    std::vector<double> s13_sigs = {0.0, 0.00030, 0.00055, 0.00110, 0.010};  // 0.010 = effectively free
    std::vector<double> s23_bms = {0.47, 0.48, 0.4908, 0.52, 0.546, 0.568};
    const auto& imp = tiers[1];
    std::cout << "  \"reactor_s13_prior_scan_improved\": [\n";
    size_t rcnt = 0, rtot = s23_bms.size() * s13_sigs.size();
    for (double s23 : s23_bms) {
        FastParams pt{s12sq_0, s13sq_0, s23, 1.186 * static_cast<double>(PI), dm21_0, dm31_0};
        auto obs_hk = gen_obs(hk10, pt);
        auto obs_du = gen_obs(dune_nom, pt);
        auto obs_co = gen_obs(comb_nom, pt);
        for (double ss : s13_sigs) {
            double c_hk = (ss == 0.0) ? minimize_wrong_octant(hk10, obs_hk, pt, imp, 1e-6, 0.0).chi2
                                      : minimize_wrong_octant(hk10, obs_hk, pt, imp, ss, 0.0).chi2;
            double c_du = (ss == 0.0) ? minimize_wrong_octant(dune_nom, obs_du, pt, imp, 1e-6, 0.0).chi2
                                      : minimize_wrong_octant(dune_nom, obs_du, pt, imp, ss, 0.0).chi2;
            double c_co = (ss == 0.0) ? minimize_wrong_octant(comb_nom, obs_co, pt, imp, 1e-6, 0.0).chi2
                                      : minimize_wrong_octant(comb_nom, obs_co, pt, imp, ss, 0.0).chi2;
            std::cout << "    {\"s23_true\": " << s23 << ", \"s13_sigma\": " << ss
                      << ", \"HK_10yr\": " << c_hk << ", \"DUNE_336\": " << c_du
                      << ", \"COMB_HK_DUNE_336\": " << c_co
                      << ", \"synergy\": " << (c_co - c_hk - c_du) << "}"
                      << (++rcnt < rtot ? "," : "") << "\n";
        }
    }
    std::cout << "  ],\n";

    // delta_CP sweep at Dec 2026 benchmarks (improved syst, Bari s13 prior)
    std::vector<double> d_scan = {0.0, 0.5, 1.0, 1.186, 1.5, 1.75};
    std::vector<double> s23_d = {0.48, 0.4908, 0.52, 0.546};
    std::cout << "  \"delta_sweep_improved\": [\n";
    size_t dcnt = 0, dtot = s23_d.size() * d_scan.size();
    for (double s23 : s23_d) {
        for (double dp : d_scan) {
            FastParams pt{s12sq_0, s13sq_0, s23, dp * static_cast<double>(PI), dm21_0, dm31_0};
            auto r_hk = minimize_wrong_octant(hk10, gen_obs(hk10, pt), pt, imp, s13_sig_bari, 0.0);
            auto r_du = minimize_wrong_octant(dune_nom, gen_obs(dune_nom, pt), pt, imp, s13_sig_bari, 0.0);
            auto r_co = minimize_wrong_octant(comb_nom, gen_obs(comb_nom, pt), pt, imp, s13_sig_bari, 0.0);
            auto r_p2 = minimize_wrong_octant(comb_p2, gen_obs(comb_p2, pt), pt, imp, s13_sig_bari, 0.0);
            std::cout << "    {\"s23_true\": " << s23 << ", \"delta_pi_true\": " << dp
                      << ", \"HK_10yr\": " << r_hk.chi2 << ", \"DUNE_336\": " << r_du.chi2
                      << ", \"COMB_336\": " << r_co.chi2 << ", \"COMB_624\": " << r_p2.chi2
                      << ", \"synergy_336\": " << (r_co.chi2 - r_hk.chi2 - r_du.chi2)
                      << ", \"wo_io_336\": " << (r_co.io ? "true" : "false") << "}"
                      << (++dcnt < dtot ? "," : "") << "\n";
        }
    }
    std::cout << "  ],\n";

    // Sensitivity check: narrow 0.25-1.15 GeV HK 1Rmu template rescaled to Table 2 oscillated yields
    // (illustrates model dependence at 0.480 and 0.4908 when unoscillated yields are forced to 54.5k/73.7k).
    auto hk10_nar = build_hk(1.0, true);
    std::vector<ChannelSpec> comb_nom_nar = hk10_nar;
    comb_nom_nar.insert(comb_nom_nar.end(), dune_nom.begin(), dune_nom.end());
    std::vector<ChannelSpec> comb_p2_nar = hk10_nar;
    comb_p2_nar.insert(comb_p2_nar.end(), dune2.begin(), dune2.end());
    std::vector<double> nar_pts = {0.48, 0.4908};
    std::cout << "  \"hk_narrow_rescale_sensitivity_d1186pi_improved\": [\n";
    for (size_t i = 0; i < nar_pts.size(); ++i) {
        double s23 = nar_pts[i];
        FastParams pt{s12sq_0, s13sq_0, s23, 1.186 * static_cast<double>(PI), dm21_0, dm31_0};
        auto r_hk = minimize_wrong_octant(hk10_nar, gen_obs(hk10_nar, pt), pt, imp, s13_sig_bari, 0.0);
        auto r_du = minimize_wrong_octant(dune_nom, gen_obs(dune_nom, pt), pt, imp, s13_sig_bari, 0.0);
        auto r_co = minimize_wrong_octant(comb_nom_nar, gen_obs(comb_nom_nar, pt), pt, imp, s13_sig_bari, 0.0);
        auto r_p2 = minimize_wrong_octant(comb_p2_nar, gen_obs(comb_p2_nar, pt), pt, imp, s13_sig_bari, 0.0);
        std::cout << "    {\"s23_true\": " << s23
                  << ", \"HK_10yr\": " << r_hk.chi2
                  << ", \"DUNE_336\": " << r_du.chi2
                  << ", \"COMB_336\": " << r_co.chi2
                  << ", \"COMB_624\": " << r_p2.chi2
                  << ", \"synergy_336\": " << (r_co.chi2 - r_hk.chi2 - r_du.chi2) << "}"
                  << (i + 1 < nar_pts.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";

    // DUNE 15 yr staged (1104 kt-MW-yr, arXiv:2006.16043 Table 5 / Snowmass ~1000 kt-MW-yr scale)
    auto dune15 = build_dune(1104.0);
    std::vector<ChannelSpec> comb_p15 = hk10;
    comb_p15.insert(comb_p15.end(), dune15.begin(), dune15.end());
    std::vector<double> p15_pts = {0.48, 0.546, 0.568};
    std::cout << "  \"dune_1104_check_d1186pi_improved\": [\n";
    for (size_t i = 0; i < p15_pts.size(); ++i) {
        double s23 = p15_pts[i];
        FastParams pt{s12sq_0, s13sq_0, s23, 1.186 * static_cast<double>(PI), dm21_0, dm31_0};
        auto r_du = minimize_wrong_octant(dune15, gen_obs(dune15, pt), pt, imp, s13_sig_bari, 0.0);
        auto r_co = minimize_wrong_octant(comb_p15, gen_obs(comb_p15, pt), pt, imp, s13_sig_bari, 0.0);
        std::cout << "    {\"s23_true\": " << s23 << ", \"DUNE_1104\": " << r_du.chi2
                  << ", \"COMB_HK_DUNE_1104\": " << r_co.chi2 << "}"
                  << (i + 1 < p15_pts.size() ? "," : "") << "\n";
    }
    std::cout << "  ],\n";

    // Cross-check fast double vs long double propagator precision on 6 points
    double max_ld_diff = 0.0;
    for (double s23 : {0.44, 0.4908, 0.546}) {
        for (double E : {0.6, 2.5}) {
            Params pl{s12sq_0, s13sq_0, s23, 1.186L * PI, dm21_0, dm31_0};
            FastParams pd{s12sq_0, s13sq_0, s23, 1.186 * static_cast<double>(PI), dm21_0, dm31_0};
            auto Pld = osc_probs(pl, E, 1300.0L, 2.848L, 0.5L, false);
            auto Pdd = osc_probs_fast(pd, E, 1300.0, 2.848, 0.5, false);
            max_ld_diff = std::max(max_ld_diff, std::fabs(static_cast<double>(Pld[1][1]) - Pdd.p_mm));
            max_ld_diff = std::max(max_ld_diff, std::fabs(static_cast<double>(Pld[0][1]) - Pdd.p_me));
        }
    }
    std::cout << "  \"fast_double_vs_long_double_max_err\": " << max_ld_diff << "\n";
    std::cout << "}\n";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: osc3f --benchmarks | --forecast\n";
        return 1;
    }
    std::string mode(argv[1]);
    if (mode == "--benchmarks") {
        run_benchmarks();
        return 0;
    } else if (mode == "--forecast") {
        run_forecast();
        return 0;
    }
    std::cerr << "Unknown mode: " << mode << "\n";
    return 1;
}
