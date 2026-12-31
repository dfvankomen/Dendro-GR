/**
 * @brief The BSSN right-hand side of flat space is zero, on interior blocks and
 * at every outer wall, the constraint damping does not depend on which axis is
 * the coarse one, and its two forms have the coefficients they are defined by.
 * Oracles: Minkowski is a fixed point; swapping x and y swaps the result;
 * C dx^2 / (dt (1 + 10 dx^2)) and C dt dx / dx_min.
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#ifdef DENDRO_USE_NEW_DERIVS
#include "derivatives.h"
#endif
#include "derivs.h"
#include "grDef.h"
#include "parameters.h"
#include "rhs.h"

using namespace bssn;

namespace {

int checks = 0, failures = 0;

void check(const char* what, double err, double tol) {
    const bool ok = err <= tol;  // false for NaN
    printf("%s %s: %.2e (absolute, limit %.0e)\n", ok ? "ok  " : "FAIL", what,
           err, tol);
    checks++;
    failures += !ok;
}

// flat space on one block of the solver's smallest shape
struct Block {
    unsigned int n = 2 * BSSN_ELE_ORDER + 1, sz[3] = {n, n, n};
    unsigned int size = n * n * n;
    double lo[3], hi[3];
    std::vector<double> data, out, constraints;

    Block(double hx, double hy, double hz)
        : data(BSSN_NUM_VARS * size),
          out(BSSN_NUM_VARS * size, NAN),
          constraints(BSSN_CONSTRAINT_NUM_VARS * size) {
        const double h[3] = {hx, hy, hz};
        // away from the origin, where the radiative wall condition divides by r
        for (int d = 0; d < 3; d++) {
            lo[d] = 5.0;
            hi[d] = lo[d] + (n - 1) * h[d];
        }
        for (int v : {U_ALPHA, U_CHI, U_SYMGT0, U_SYMGT3, U_SYMGT5})
            std::fill_n(&data[v * size], size, 1.0);
    }

    void rhs(unsigned int bflag) {
        std::vector<double*> o(BSSN_NUM_VARS);
        std::vector<const double*> u(BSSN_NUM_VARS),
            c(BSSN_CONSTRAINT_NUM_VARS);
        for (unsigned int v = 0; v < BSSN_NUM_VARS; v++) {
            o[v] = &out[v * size];
            u[v] = &data[v * size];
        }
        for (unsigned int v = 0; v < BSSN_CONSTRAINT_NUM_VARS; v++)
            c[v] = &constraints[v * size];
        bssnrhs(o.data(), u.data(), 0, lo, hi, sz, bflag, 0.0, c.data());
    }

    // largest |rhs| over the points the solver keeps
    double largest() const {
        const unsigned int PW = BSSN_PADDING_WIDTH;
        double worst          = 0;
        for (unsigned int v = 0; v < BSSN_NUM_VARS; v++)
            for (unsigned int k = PW; k < n - PW; k++)
                for (unsigned int j = PW; j < n - PW; j++)
                    for (unsigned int i = PW; i < n - PW; i++) {
                        const double a =
                            std::fabs(out[v * size + i + n * (j + n * k)]);
                        worst = std::isnan(a) ? HUGE_VAL : std::max(worst, a);
                    }
        return worst;
    }
};

#ifdef BSSN_ENABLE_SSL_HD
// largest difference between chi's right-hand side on a block and on the same
// block with x and axis `other` swapped. The only fine axis is y against x (1),
// then x against z (2), so that no axis can be left out of the spacing
double axisSwapError(int other) {
    BSSN_CAHD_C              = 0.06;
    BSSN_RK45_TIME_STEP_SIZE = 0.025;
    Block block(other == 1 ? 0.2 : 0.1, other == 1 ? 0.1 : 0.2, 0.2),
        mirror(other == 1 ? 0.1 : 0.2, 0.2, other == 1 ? 0.2 : 0.1);
    const unsigned int n = block.n;
    auto at              = [n](unsigned int i, unsigned int j, unsigned int k) {
        return i + n * (j + n * k);
    };
    auto swapped = [&](unsigned int i, unsigned int j, unsigned int k) {
        return other == 1 ? at(j, i, k) : at(k, j, i);
    };
    for (unsigned int k = 0; k < n; k++)
        for (unsigned int j = 0; j < n; j++)
            for (unsigned int i = 0; i < n; i++) {
                const double chi = 1 + 0.1 * std::sin(0.2 * i) *
                                           std::cos(0.25 * j) *
                                           std::cos(0.1 * k);
                block.data[U_CHI * block.size + at(i, j, k)] = chi;
                mirror.data[U_CHI * mirror.size + swapped(i, j, k)] = chi;
            }
    block.rhs(0);
    mirror.rhs(0);
    BSSN_CAHD_C           = 0;

    const unsigned int PW = BSSN_PADDING_WIDTH;
    double worst = 0, size = 0;
    for (unsigned int k = PW; k < n - PW; k++)
        for (unsigned int j = PW; j < n - PW; j++)
            for (unsigned int i = PW; i < n - PW; i++) {
                const double a =
                    block.out[U_CHI * block.size + at(i, j, k)];
                const double b =
                    mirror.out[U_CHI * mirror.size + swapped(i, j, k)];
                worst = std::isnan(a - b) ? HUGE_VAL
                                          : std::max(worst, std::fabs(a - b));
                size  = std::max(size, std::fabs(a));
            }
    printf("     damped chi right-hand side is at most %.2e\n", size);
    return size > 1e-3 ? worst : HUGE_VAL;  // the damping must act
}

// how far the ratio of the two forms' damping terms is from its definition, on
// a block one level above the finest
double etienneRatioError() {
    const double h = 0.2, dt = 0.025, C = 0.06;
    BSSN_RK45_TIME_STEP_SIZE = dt;
    BSSN_CURRENT_MIN_DX      = h / 2;
    Block b(h, h, h);
    const unsigned int n = b.n, mid = n / 2 * (1 + n * (1 + n));
    for (unsigned int i = 0; i < b.size; i++)
        b.data[U_CHI * b.size + i] =
            1 + 0.1 * std::sin(0.2 * (i % n)) * std::cos(0.25 * (i / n % n));
    auto chi_rhs = [&](double c, bool etienne) {
        BSSN_CAHD_C       = c;
        BSSN_CAHD_ETIENNE = etienne;
        b.rhs(0);
        return b.out[U_CHI * b.size + mid];
    };
    const double none = chi_rhs(0, false);
    const double got =
        (chi_rhs(C, true) - none) / (chi_rhs(C, false) - none);
    BSSN_CAHD_C       = 0;
    BSSN_CAHD_ETIENNE = false;
    const double want = (dt * h / BSSN_CURRENT_MIN_DX) /
                        (h * h / (dt * (1 + 10 * h * h)));
    printf("     Etienne / production damping %.6f, defined as %.6f\n", got,
           want);
    return std::fabs(got - want);
}

#endif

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

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    setUpDerivatives();

    // the stencils of a constant cancel to roundoff
    const double tol = 1e-12;
    Block flat(0.1, 0.1, 0.1);
    flat.rhs(0);
    check("flat space, interior block", flat.largest(), tol);
    for (unsigned int d = 0; d < 6; d++) {
        flat.rhs(1u << d);
        char what[64];
        snprintf(what, sizeof what, "flat space, wall %u", d);
        check(what, flat.largest(), tol);
    }

#ifdef BSSN_ENABLE_SSL_HD  // the other kernels have no constraint damping
    check("constraint damping, x and y swapped", axisSwapError(1), tol);
    check("constraint damping, x and z swapped", axisSwapError(2), tol);
    check("constraint damping, Etienne form", etienneRatioError(), tol);
#endif

    printf("%d checks, %d failed\n", checks, failures);
    MPI_Finalize();
    return failures != 0;
}
