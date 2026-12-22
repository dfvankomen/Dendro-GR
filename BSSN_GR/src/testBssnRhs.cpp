/**
 * @brief The BSSN right-hand side of flat space is zero, on interior blocks and
 * at every outer wall.
 * Oracle: Minkowski is a fixed point.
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

    printf("%d checks, %d failed\n", checks, failures);
    MPI_Finalize();
    return failures != 0;
}
