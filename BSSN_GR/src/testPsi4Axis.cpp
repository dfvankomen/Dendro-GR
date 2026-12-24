/**
 * @brief Psi4 on the z axis is the limit of Psi4 around it.
 * Oracle: smooth fields and a conformally flat metric, whose angles are those
 * of flat space. Psi4 times exp(-2 i phi) (north) or exp(+2 i phi) (south) then
 * has one limit on the axis, and its mean over two opposite points approaches
 * it at second order. Catches a wrong or zero axis value.
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <utility>
#include <vector>

#ifdef DENDRO_USE_NEW_DERIVS
#include "derivatives.h"
#endif
#include "derivs.h"
#include "grDef.h"
#include "parameters.h"
#include "physcon.h"

using namespace bssn;

namespace {

constexpr double Z0 = 5.0;  // height of the block's center

void setUpDerivatives() {
    static std::vector<double> workspace;
    const unsigned int n        = 2 * BSSN_ELE_ORDER + 1;
    BSSN_DERIV_WORKSPACE_STRIDE = (size_t)n * n * n * BSSN_NUM_DERIVS;
    workspace.resize(BSSN_DERIV_WORKSPACE_STRIDE);
    BSSN_DERIV_WORKSPACE = workspace.data();
#ifdef DENDRO_USE_NEW_DERIVS
    static dendroderivs::DendroDerivatives derivs(
        BSSN_DERIVTYPE_FIRST, BSSN_DERIVTYPE_SECOND, BSSN_ELE_ORDER);
    derivs.set_maximum_block_size(n * n * n);
    BSSN_DERIVS_POOL = {&derivs};
#endif
    set_appropriate_derivs(BSSN_PADDING_WIDTH);
}

struct Sample {
    std::complex<double> axis;  // Psi4 on the axis
    double jump;                // farthest mean of two opposite neighbors
};

// smooth fields without symmetry, on a block centered on the axis at `side` *
// Z0
Sample sample(double h, int side) {
    const unsigned int n = 2 * BSSN_ELE_ORDER + 1, sz[3] = {n, n, n};
    const unsigned int size = n * n * n, mid = BSSN_ELE_ORDER;
    const double lo[3] = {-(mid * h), -(mid * h), side * Z0 - mid * h};
    const double hi[3] = {lo[0] + (n - 1) * h, lo[1] + (n - 1) * h,
                          lo[2] + (n - 1) * h};
    std::vector<double> data(BSSN_NUM_VARS * size),
        out(BSSN_CONSTRAINT_NUM_VARS * size);
    std::vector<const double*> u(BSSN_NUM_VARS);
    std::vector<double*> c(BSSN_CONSTRAINT_NUM_VARS);
    for (unsigned int v = 0; v < BSSN_NUM_VARS; v++) {
        u[v]           = &data[v * size];
        const bool one = v == U_ALPHA || v == U_CHI || v == U_SYMGT0 ||
                         v == U_SYMGT3 || v == U_SYMGT5;
        for (unsigned int k = 0; k < n; k++)
            for (unsigned int j = 0; j < n; j++)
                for (unsigned int i = 0; i < n; i++)
                    data[v * size + i + n * (j + n * k)] =
                        one + (v >= U_SYMGT0 && v <= U_SYMGT5 ? 0.0 : 0.01) *
                                  std::sin(0.3 * v + 0.5 * (lo[0] + i * h) +
                                           0.7 * (lo[1] + j * h) -
                                           0.4 * (lo[2] + k * h));
    }
    for (unsigned int v = 0; v < BSSN_CONSTRAINT_NUM_VARS; v++)
        c[v] = &out[v * size];
    const unsigned int bflag = 0;
    physical_constraints(c.data(), u.data(), 0, lo, hi, sz, bflag);

    const auto psi4 = [&](int di, int dj) {
        const size_t pp = (mid + di) + n * ((mid + dj) + n * mid);
        return std::complex<double>(c[C_PSI4_REAL][pp], c[C_PSI4_IMG][pp]);
    };
    double jump = 0.0;
    for (const auto& [di, dj] : {std::pair{1, 0}, {1, 1}, {0, 1}, {-1, 1}}) {
        const auto turn = std::polar(1.0, -2.0 * side * std::atan2(dj, di));
        const auto mean = 0.5 * turn * (psi4(di, dj) + psi4(-di, -dj));
        jump            = std::max(jump, std::abs(psi4(0, 0) - mean));
    }
    return {psi4(0, 0), jump};
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    setUpDerivatives();
    int failures = 0;
    for (const int side : {1, -1}) {
        const Sample a = sample(0.2, side), b = sample(0.1, side);
        // the ratio is 4 at second order
        const bool ok =
            a.jump > 3.5 * b.jump && b.jump < 0.05 * std::abs(b.axis);
        if (!ok) failures++;
        printf(
            "%s z = %+.0f: |Psi4| = %.3e on the axis, off by %.2e, then "
            "%.2e at half the spacing\n",
            ok ? "ok  " : "FAIL", side * Z0, std::abs(b.axis), a.jump, b.jump);
    }
    printf("%s testPsi4Axis: %d wrong\n", failures ? "FAILED" : "PASS",
           failures);
    MPI_Finalize();
    return failures ? 1 : 0;
}
