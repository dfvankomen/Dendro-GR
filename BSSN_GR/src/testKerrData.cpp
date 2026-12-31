/**
 * @brief kerrData() is the exact Kerr solution on both sides of the throat.
 * Oracle: the metric below in long double, with Gt^i = -d_j gt^ij by complex
 * steps. Catches an unsigned lapse root inside the throat, a NaN on it,
 * wrong limits near the spin axis, and a hole left at the origin.
 * CITE: Brandt and Seidel 1996, arXiv:gr-qc/9601010 (quasi-isotropic radius);
 * Boyer and Lindquist 1967, doi:10.1063/1.1705193 (metric).
 */
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

#include "grDef.h"
#include "grUtils.h"
#include "parameters.h"

using namespace bssn;
using Real = long double;

namespace {

struct Sample {
    double x, y, z;
};

int checks = 0, failures = 0;

// r = R + M + (M^2 - a^2) / (4 R); the throat is R^2 = (M^2 - a^2) / 4.
// inner = R^2 - (M^2 - a^2) / 4 is negative inside it.
template <typename T>
struct Kerr {
    Real M, a;
    T x, y, z;
    T R, inner, r, sin2, Delta, Sigma, A, chi;

    Kerr(Real M_, Real a_, T x_, T y_, T z_)
        : M(M_), a(a_), x(x_), y(y_), z(z_) {
        R     = std::sqrt(x * x + y * y + z * z);
        inner = R * R - (M * M - a * a) / Real(4);
        r     = R + M + (M * M - a * a) / (Real(4) * R);
        sin2  = (x * x + y * y) / (R * R);
        Delta = (inner / R) * (inner / R);
        Sigma = r * r + a * a * z * z / (R * R);
        A     = (r * r + a * a) * (r * r + a * a) - a * a * Delta * sin2;
        chi   = R * R / std::pow(Sigma * A, Real(1) / 3);
    }

    T phi(int i) const { return i == 0 ? -y : (i == 1 ? x : T(0)); }

    // conformal metric
    T gt(int i, int j) const {
        const T frame =
            a * a * (r * r + a * a + Sigma - Delta) / (Sigma * R * R * R * R);
        return chi *
               ((i == j ? Sigma / (R * R) : T(0)) + frame * phi(i) * phi(j));
    }

    // inverse conformal metric; gt has unit determinant
    T gtu(int i, int j) const {
        const int i1 = (i + 1) % 3, i2 = (i + 2) % 3;
        const int j1 = (j + 1) % 3, j2 = (j + 2) % 3;
        return gt(i1, j1) * gt(i2, j2) - gt(i1, j2) * gt(i2, j1);
    }

    // conformal traceless K_ij = (D_i beta_j + D_j beta_i) / (2 lapse), with
    // the smooth lapse, which changes sign at the throat
    Real At(int i, int j) const {
        const Real dA_dr =
            4 * r * (r * r + a * a) - a * a * sin2 * (2 * r - 2 * M);
        const Real dbeta_dr = -2 * M * a * (A - r * dA_dr) / (A * A);
        const Real root     = std::sqrt(A / Sigma);
        const Real k_r      = root * (A / Sigma) * dbeta_dr / (2 * R * R * R);
        const Real k_th     = -2 * M * a * a * a * r * (inner / R) * root * z /
                              (Sigma * A * std::pow(R, 6));
        const Real dR[3]    = {x / R, y / R, z / R};
        const Real theta[3] = {x * z, y * z, -(x * x + y * y)};
        return chi * (k_r * (dR[i] * phi(j) + dR[j] * phi(i)) +
                      k_th * (theta[i] * phi(j) + theta[j] * phi(i)));
    }
};

Real exactGt(Real M, Real a, const Sample& p, int i) {
    using Complex = std::complex<Real>;
    const Real h  = 1e-30L;
    Real div      = 0;
    for (int j = 0; j < 3; j++) {
        Complex q[3] = {p.x, p.y, p.z};
        q[j] += Complex(0, h);
        div += Kerr<Complex>(M, a, q[0], q[1], q[2]).gtu(i, j).imag() / h;
    }
    return -div;
}

// error <= rel * |exact| + abs for every field, no NaN; pts are relative to
// the hole
void check(const char* group, double M, double a,
           const std::vector<Sample>& pts, double rel, double abs,
           const Sample& hole = {0, 0, 0}) {
    BH1          = BH(M, hole.x, hole.y, hole.z, 0, 0, 0, a, 0, 0);
    double worst = 0;
    int bad      = 0;
    for (const Sample& p : pts) {
        double u[BSSN_NUM_VARS];
        std::fill_n(u, BSSN_NUM_VARS, NAN);  // a skipped variable fails
        kerrData(hole.x + p.x, hole.y + p.y, hole.z + p.z, u);

        const Kerr<Real> k(M, a, p.x, p.y, p.z);
        const Real beta_phi = -2 * k.M * k.a * k.r / k.A;
        const Real lapse = std::fabs(k.inner) / k.R * std::sqrt(k.Sigma / k.A);
        std::vector<std::pair<int, Real>> exact = {{U_ALPHA, lapse},
                                                   {U_CHI, k.chi},
                                                   {U_K, 0},
                                                   {U_BETA0, -k.y * beta_phi},
                                                   {U_BETA1, k.x * beta_phi},
                                                   {U_BETA2, 0},
                                                   {U_B0, 0},
                                                   {U_B1, 0},
                                                   {U_B2, 0},
                                                   {U_GT0, exactGt(M, a, p, 0)},
                                                   {U_GT1, exactGt(M, a, p, 1)},
                                                   {U_GT2, exactGt(M, a, p, 2)},
                                                   {U_SYMGT0, k.gt(0, 0)},
                                                   {U_SYMGT1, k.gt(0, 1)},
                                                   {U_SYMGT2, k.gt(0, 2)},
                                                   {U_SYMGT3, k.gt(1, 1)},
                                                   {U_SYMGT4, k.gt(1, 2)},
                                                   {U_SYMGT5, k.gt(2, 2)},
                                                   {U_SYMAT0, k.At(0, 0)},
                                                   {U_SYMAT1, k.At(0, 1)},
                                                   {U_SYMAT2, k.At(0, 2)},
                                                   {U_SYMAT3, k.At(1, 1)},
                                                   {U_SYMAT4, k.At(1, 2)},
                                                   {U_SYMAT5, k.At(2, 2)}};
        bool ok                                 = true;
        for (const auto& [v, e] : exact) {
            const double err = std::fabs(u[v] - e) / (rel * std::fabs(e) + abs);
            ok &= err <= 1;  // false for NaN
            worst = std::isnan(err) ? HUGE_VAL : std::max(worst, err);
        }
        bad += !ok;
    }
    printf("%s M=%g a=%g %s: %d of %zu points wrong, worst error/limit %.2g\n",
           bad ? "FAIL" : "ok  ", M, a, group, bad, pts.size(), worst);
    checks++;
    failures += bad != 0;
}

}  // namespace

int main() {
    // grid coordinates are the physical ones
    for (int d = 0; d < 3; d++) {
        BSSN_COMPD_MIN[d] = BSSN_OCTREE_MIN[d] = 0;
        BSSN_COMPD_MAX[d] = BSSN_OCTREE_MAX[d] = 1;
    }

    // roundoff: the worst measured error is 0.34 of these limits, near the axis
    const double holes[3][2] = {{1, 0.6}, {1, -0.9}, {2.5, 1.7}};
    for (const auto& [M, a] : holes) {
        const double throat = 0.5 * std::sqrt(M * M - a * a);
        check("outside", M, a,
              {{0.9, -0.5, 1.4}, {-2, 1.5, -3}, {6, 0.3, 0}, {0, 0, 1.7}},
              1e-11, 1e-14);
        check("off center", M, a, {{0.9, -0.5, 1.4}, {-2, 1.5, -3}}, 1e-11,
              1e-14, {3, -2, 0.5});
        check("inside", M, a,
              {{0.1, 0.15, -0.2}, {0.05, -0.08, 0.1}, {-0.02, 0.01, 0.03}},
              1e-11, 1e-14);
        check("near the axis", M, a,
              {{1e-4, 1e-4, 2e-4},
               {1e-4, 0, 3e-5},
               {-1e-5, 1e-5, -0.2},
               {0, -7e-5, 0.7}},
              1e-11, 1e-14);

        // Delta_bar loses half the digits here, so the limit is absolute
        std::vector<Sample> sweep;
        for (int k = -2000; k <= 2000; k++) {
            const double R = throat + k * 1e-11;
            sweep.push_back({0.48 * R, 0.6 * R, 0.64 * R});
        }
        check("throat", M, a, sweep, 0, 1e-6);
    }
    printf("%d checks, %d failed\n", checks, failures);
    return failures != 0;
}
