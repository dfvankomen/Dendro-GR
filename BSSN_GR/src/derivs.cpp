#include "derivs.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

#ifdef DENDRO_USE_NEW_DERIVS
#include "derivatives.h"
#include "parameters.h"

/**
 * @brief Thin wrappers routing the C-style derivative function pointers to the
 * BSSNCtx-owned dendroderivs::DendroDerivatives object via the global bridge
 * pointer bssn::BSSN_DERIVS. Their signatures match the function-pointer type,
 * so every existing deriv_x(...)/deriv_xx(...) call site is reused unchanged.
 */
namespace {
// Per-thread selector for the puncture-block explicit fallback. Toggled per
// block by set_block_explicit_derivs(); thread_local so the threaded RHS block
// loop (DENDRO_HYBRID_OMP) never races on a shared deriv pointer. Each wrapper
// branches on it instead of swapping the shared global deriv_* pointers.
thread_local bool s_block_explicit_derivs = false;
// pure 2nd derivs only (physical-boundary blocks)
thread_local bool s_block_explicit_second = false;
// Per-point core (BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT): the weight of the
// configured scheme at each point of the current block, 0 in the core and 1
// beyond the ramp; empty unless the block has points of more than one kind.
thread_local std::vector<double> s_core_weight;

// Blend the explicit derivative into du by the current block's core weights.
template <class F>
void splice_core(double *const du, F explicit_fn) {
    if (s_core_weight.empty()) return;
    thread_local std::vector<double> ex;
    ex.resize(s_core_weight.size());
    explicit_fn(ex.data());
    for (size_t pp = 0; pp < s_core_weight.size(); pp++) {
        const double w = s_core_weight[pp];
        if (w == 0.0)
            du[pp] = ex[pp];
        else if (w < 1.0)
            du[pp] = (1.0 - w) * ex[pp] + w * du[pp];
    }
}

void new_deriv_x(double *const du, const double *const u, const double dx,
                 const unsigned int *sz, unsigned bflag) {
    auto *d = bssn::active_derivs();
    if (s_block_explicit_derivs) {
        d->grad_x_explicit(du, u, dx, sz, bflag);
        return;
    }
    d->grad_x(du, u, dx, sz, bflag);
    splice_core(du, [&](double *ex) {
        d->grad_x_explicit(ex, u, dx, sz, bflag);
    });
}
void new_deriv_y(double *const du, const double *const u, const double dy,
                 const unsigned int *sz, unsigned bflag) {
    auto *d = bssn::active_derivs();
    if (s_block_explicit_derivs) {
        d->grad_y_explicit(du, u, dy, sz, bflag);
        return;
    }
    d->grad_y(du, u, dy, sz, bflag);
    splice_core(du, [&](double *ex) {
        d->grad_y_explicit(ex, u, dy, sz, bflag);
    });
}
void new_deriv_z(double *const du, const double *const u, const double dz,
                 const unsigned int *sz, unsigned bflag) {
    auto *d = bssn::active_derivs();
    if (s_block_explicit_derivs) {
        d->grad_z_explicit(du, u, dz, sz, bflag);
        return;
    }
    d->grad_z(du, u, dz, sz, bflag);
    splice_core(du, [&](double *ex) {
        d->grad_z_explicit(ex, u, dz, sz, bflag);
    });
}
// Overwrite du with the explicit 2nd derivative on the ROWS nodes nearest
// each physical wall along `axis`; compact everywhere else.
template <class F>
void splice_wall_rows(double *const du, const unsigned int *sz, unsigned bflag,
                      unsigned axis, F explicit_fn) {
    const bool lo = bflag & (1u << (2 * axis));
    const bool hi = bflag & (1u << (2 * axis + 1));
    if (!lo && !hi) return;
    thread_local std::vector<double> ex;
    ex.resize((size_t)sz[0] * sz[1] * sz[2]);
    explicit_fn(ex.data());
    const unsigned pw  = bssn::BSSN_PADDING_WIDTH;
    const unsigned len = sz[axis] - 2 * pw;
    const unsigned rows =
        std::min(bssn::BSSN_DERIV_BDY_EXPLICIT_SECOND_ROWS, len / 2);
    for (unsigned k = 0; k < sz[2]; k++)
        for (unsigned j = 0; j < sz[1]; j++)
            for (unsigned i = 0; i < sz[0]; i++) {
                const unsigned a = axis == 0 ? i : (axis == 1 ? j : k);
                if ((lo && a >= pw && a < pw + rows) ||
                    (hi && a < sz[axis] - pw && a >= sz[axis] - pw - rows)) {
                    const size_t pp =
                        i + (size_t)sz[0] * (j + (size_t)sz[1] * k);
                    du[pp] = ex[pp];
                }
            }
}

#define NEW_DERIV_SECOND(NAME, GRAD, AXIS)                                     \
    void NAME(double *const du, const double *const u, const double h,       \
              const unsigned int *sz, unsigned bflag) {                        \
        auto *d = bssn::active_derivs();                                       \
        if (s_block_explicit_derivs ||                                         \
            (s_block_explicit_second &&                                        \
             bssn::BSSN_DERIV_BDY_EXPLICIT_SECOND_ROWS == 0)) {                \
            d->GRAD##_explicit(du, u, h, sz, bflag);                           \
            return;                                                            \
        }                                                                      \
        d->GRAD(du, u, h, sz, bflag);                                          \
        if (s_block_explicit_second)                                           \
            splice_wall_rows(du, sz, bflag, AXIS, [&](double *ex) {            \
                d->GRAD##_explicit(ex, u, h, sz, bflag);                       \
            });                                                                \
        splice_core(du, [&](double *ex) {                                      \
            d->GRAD##_explicit(ex, u, h, sz, bflag);                           \
        });                                                                    \
    }
NEW_DERIV_SECOND(new_deriv_xx, grad_xx, 0)
NEW_DERIV_SECOND(new_deriv_yy, grad_yy, 1)
NEW_DERIV_SECOND(new_deriv_zz, grad_zz, 2)
#undef NEW_DERIV_SECOND
}  // namespace
#endif

void (*deriv_x)(double *const, const double *const, const double,
                const unsigned int *, unsigned);
void (*deriv_y)(double *const, const double *const, const double,
                const unsigned int *, unsigned);
void (*deriv_z)(double *const, const double *const, const double,
                const unsigned int *, unsigned);

void (*deriv_xx)(double *const, const double *const, const double,
                 const unsigned int *, unsigned);
void (*deriv_yy)(double *const, const double *const, const double,
                 const unsigned int *, unsigned);
void (*deriv_zz)(double *const, const double *const, const double,
                 const unsigned int *, unsigned);

void (*ko_deriv_x)(double *const, const double *const, const double,
                   const unsigned int *, unsigned);
void (*ko_deriv_y)(double *const, const double *const, const double,
                   const unsigned int *, unsigned);
void (*ko_deriv_z)(double *const, const double *const, const double,
                   const unsigned int *, unsigned);

unsigned bssn_compiled_deriv_order() {
#ifdef BSSN_USE_4TH_ORDER_DERIVS
    return 4;
#elif defined(BSSN_USE_6TH_ORDER_DERIVS)
    return 6;
#elif defined(BSSN_USE_8TH_ORDER_DERIVS)
    return 8;
#else
    return 0;
#endif
}

void set_appropriate_derivs(const unsigned pw) {
#ifdef BSSN_USE_4TH_ORDER_DERIVS
#pragma message("4th Order Derivatives are enabled!")
    if (pw == 2) {
        // std::cout << "4th Order Derivatives set, detected padding width of 2"
        //           << std::endl;
        deriv_x    = deriv42_x_pw2;
        deriv_y    = deriv42_y_pw2;
        deriv_z    = deriv42_z_pw2;

        deriv_xx   = deriv42_xx_pw2;
        deriv_yy   = deriv42_yy_pw2;
        deriv_zz   = deriv42_zz_pw2;

        ko_deriv_x = ko_deriv21_x;
        ko_deriv_y = ko_deriv21_y;
        ko_deriv_z = ko_deriv21_z;
    } else if (pw == 3) {
        // std::cout << "4th Order Derivatives set, detected padding width of 3"
        //           << std::endl;
        deriv_x    = deriv42_x;
        deriv_y    = deriv42_y;
        deriv_z    = deriv42_z;

        deriv_xx   = deriv42_xx;
        deriv_yy   = deriv42_yy;
        deriv_zz   = deriv42_zz;

        ko_deriv_x = ko_deriv42_x;
        ko_deriv_y = ko_deriv42_y;
        ko_deriv_z = ko_deriv42_z;
    } else if (pw == 4) {
        // std::cout << "4th Order Derivatives set, detected padding width of 4"
        //           << std::endl;
        deriv_x    = deriv42_x_pw4;
        deriv_y    = deriv42_y_pw4;
        deriv_z    = deriv42_z_pw4;

        deriv_xx   = deriv42_xx_pw4;
        deriv_yy   = deriv42_yy_pw4;
        deriv_zz   = deriv42_zz_pw4;

        ko_deriv_x = ko_pw4_deriv42_x;
        ko_deriv_y = ko_pw4_deriv42_y;
        ko_deriv_z = ko_pw4_deriv42_z;
    } else {
        throw std::runtime_error(
            "There is currently no support for 4th order derivatives with a "
            "padding region that is not 2, 3, or 4!");
    }
#endif

#ifdef BSSN_USE_6TH_ORDER_DERIVS
    if (pw == 2) {
#pragma message("6th Order Derivatives are enabled!")
        // std::cout << "4th Order Derivatives set, detected padding width of 2"
        //           << std::endl;
        deriv_x    = deriv42_x_pw2;
        deriv_y    = deriv42_y_pw2;
        deriv_z    = deriv42_z_pw2;

        deriv_xx   = deriv42_xx_pw2;
        deriv_yy   = deriv42_yy_pw2;
        deriv_zz   = deriv42_zz_pw2;

        ko_deriv_x = ko_deriv21_x;
        ko_deriv_y = ko_deriv21_y;
        ko_deriv_z = ko_deriv21_z;
        std::cout << "WARNING!!!::: AS A TEMPORARY MEASURE, 4TH ORDER "
                     "DERIVATIVES AND KO_DERIVS HAVE BEEN ENABLED! 6TH ORDER "
                     "DERIVS WAS ASKED FOR, BUT ELE4 WAS PROVIDED! THIS SHOULD "
                     "NOT MAKE IT INTO PRODUCTION RUNS!!!"
                  << std::endl;
    } else if (pw == 3) {
        // std::cout << "6th Order Derivatives set, detected padding width of 3"
        //           << std::endl;
        deriv_x    = deriv644_x;
        deriv_y    = deriv644_y;
        deriv_z    = deriv644_z;

        deriv_xx   = deriv644_xx;
        deriv_yy   = deriv644_yy;
        deriv_zz   = deriv644_zz;

        ko_deriv_x = ko_deriv42_x;
        ko_deriv_y = ko_deriv42_y;
        ko_deriv_z = ko_deriv42_z;

    } else if (pw == 4) {
        std::cout << "NOTE: 6th order derivs at padding width 4 "
                     "(BSSN_ELE_ORDER=8). Rebuild with "
                     "-DBSSN_USE_8TH_ORDER_DERIVS=ON for 8th order stencils."
                  << std::endl;
        deriv_x    = deriv644_x_pw4;
        deriv_y    = deriv644_y_pw4;
        deriv_z    = deriv644_z_pw4;

        deriv_xx   = deriv644_xx_pw4;
        deriv_yy   = deriv644_yy_pw4;
        deriv_zz   = deriv644_zz_pw4;

        ko_deriv_x = ko_pw4_deriv42_x;
        ko_deriv_y = ko_pw4_deriv42_y;
        ko_deriv_z = ko_pw4_deriv42_z;
    } else {
        throw std::runtime_error(
            "There is currently no support for 6th order derivatives with a "
            "padding region that is not 3 or 4!");
    }

#endif

#ifdef BSSN_USE_8TH_ORDER_DERIVS
#pragma message("8th Order Derivatives are enabled!")

    if (pw == 4) {
        deriv_x    = deriv8642_x;
        deriv_y    = deriv8642_y;
        deriv_z    = deriv8642_z;

        deriv_xx   = deriv8642_xx;
        deriv_yy   = deriv8642_yy;
        deriv_zz   = deriv8642_zz;

        ko_deriv_x = ko_pw4_deriv42_x;
        ko_deriv_y = ko_pw4_deriv42_y;
        ko_deriv_z = ko_pw4_deriv42_z;

    } else {
        throw std::runtime_error(
            "There is currently no support for 8th order derivatives with a "
            "padding region that is not 4!");
    }
#endif

#ifdef DENDRO_USE_NEW_DERIVS
    // Override the central 1st/2nd derivative operators with the dendrolib
    // DendroDerivatives object. ko_deriv_* keep their order-based targets set
    // above; KO dissipation in new-derivs mode is applied via
    // DendroDerivatives::filter_cako() in the experimental RHS. The wrappers
    // dereference bssn::BSSN_DERIVS at call time, so the object must be
    // constructed (and the bridge pointer set) before the first RHS eval.
    deriv_x  = new_deriv_x;
    deriv_y  = new_deriv_y;
    deriv_z  = new_deriv_z;
    deriv_xx = new_deriv_xx;
    deriv_yy = new_deriv_yy;
    deriv_zz = new_deriv_zz;
#endif
}

#ifdef DENDRO_USE_NEW_DERIVS
bool is_puncture_block(const double *pmin, const double *pmax,
                       const unsigned int *sz, unsigned int pw) {
    const unsigned int Nb = bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS;
    const double R        = bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS;
    if (Nb == 0 && !(R > 0.0)) return false;
    for (unsigned int b = 0; b < 2; ++b) {
        const double bc[3] = {bssn::BSSN_BH_LOC[b].x(), bssn::BSSN_BH_LOC[b].y(),
                              bssn::BSSN_BH_LOC[b].z()};
        bool inside = (Nb > 0);
        double d2   = 0.0;  // squared distance from the puncture to the interior box
        for (unsigned int d = 0; d < 3; ++d) {
            const double h_d  = (pmax[d] - pmin[d]) / (sz[d] - 1);
            const double lo_i = pmin[d] + pw * h_d;
            const double hi_i = pmax[d] - pw * h_d;
            if (Nb > 0) {
                const double mrg = (Nb - 1) * (hi_i - lo_i);
                if (bc[d] < lo_i - mrg || bc[d] > hi_i + mrg) inside = false;
            }
            const double gap = std::max({lo_i - bc[d], 0.0, bc[d] - hi_i});
            d2 += gap * gap;
        }
        if (inside || (R > 0.0 && d2 <= R * R)) return true;
    }
    return false;
}

double puncture_core_radius() {
    return bssn::BSSN_DERIV_PUNCTURE_CORE_POINTS > 0.0
               ? bssn::BSSN_DERIV_PUNCTURE_CORE_POINTS * bssn::BSSN_CURRENT_MIN_DX
               : bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS;
}

double puncture_core_ramp() {
    return bssn::BSSN_DERIV_PUNCTURE_RAMP_POINTS * bssn::BSSN_CURRENT_MIN_DX;
}

bool begin_puncture_block(const double *pmin, const double *pmax,
                          const unsigned int *sz, unsigned int pw) {
    if (!bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT) {
        if (!is_puncture_block(pmin, pmax, sz, pw)) return false;
        set_block_explicit_derivs(true);
        return true;
    }
    const double R    = puncture_core_radius();
    const double ramp = puncture_core_ramp();
    const double R2   = R * R;
    const double Rout = R + ramp;
    bool near = false;  // does the padded box reach the core or the ramp?
    for (unsigned int b = 0; b < 2; ++b) {
        const double bc[3] = {bssn::BSSN_BH_LOC[b].x(), bssn::BSSN_BH_LOC[b].y(),
                              bssn::BSSN_BH_LOC[b].z()};
        double d2 = 0.0;
        for (unsigned int d = 0; d < 3; ++d) {
            const double gap = std::max({pmin[d] - bc[d], 0.0, bc[d] - pmax[d]});
            d2 += gap * gap;
        }
        near = near || d2 <= Rout * Rout;
    }
    if (!near) return false;
    double h[3];
    for (unsigned int d = 0; d < 3; ++d) h[d] = (pmax[d] - pmin[d]) / (sz[d] - 1);
    // a point's weight depends on its coordinates only, never on its block; the
    // product over the punctures stays smooth where two ramps overlap
    auto weight = [&](unsigned int i, unsigned int j, unsigned int k) {
        const double x[3] = {pmin[0] + i * h[0], pmin[1] + j * h[1],
                             pmin[2] + k * h[2]};
        double w = 1.0;
        for (unsigned int b = 0; b < 2; ++b) {
            const double dx = x[0] - bssn::BSSN_BH_LOC[b].x();
            const double dy = x[1] - bssn::BSSN_BH_LOC[b].y();
            const double dz = x[2] - bssn::BSSN_BH_LOC[b].z();
            const double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 <= R2) return 0.0;
            if (d2 < Rout * Rout) {  // quintic smoothstep: C2 at both ends
                const double s = std::min((std::sqrt(d2) - R) / ramp, 1.0);
                w *= s * s * s * (10.0 + s * (6.0 * s - 15.0));
            }
        }
        return w;
    };
    s_core_weight.resize((size_t)sz[0] * sz[1] * sz[2]);
    size_t n_core = 0, n_outside = 0;
    for (unsigned int k = 0; k < sz[2]; k++)
        for (unsigned int j = 0; j < sz[1]; j++)
            for (unsigned int i = 0; i < sz[0]; i++) {
                const double w = weight(i, j, k);
                s_core_weight[i + (size_t)sz[0] * (j + (size_t)sz[1] * k)] = w;
                n_core += w == 0.0;
                n_outside += w == 1.0;
            }
    // an all-core block takes the whole-block path: the same values, one pass
    const size_t n = s_core_weight.size();
    if (n_core == n || n_outside == n) s_core_weight.clear();
    if (n_outside == n) return false;
    if (n_core == n) set_block_explicit_derivs(true);
    return true;
}

void end_puncture_block() {
    set_block_explicit_derivs(false);
    s_core_weight.clear();
}

void set_block_explicit_derivs(bool on) {
    // Thread-local toggle (see s_block_explicit_derivs): safe to call per block
    // from inside the threaded RHS loop -- it does not touch the shared global
    // deriv_* pointers, so concurrent blocks never race. The new_deriv_*
    // wrappers branch on this flag to pick grad_*_explicit vs grad_*.
    s_block_explicit_derivs = on;
}

void set_block_explicit_second(bool on) { s_block_explicit_second = on; }

bool is_bdy_second_block(unsigned bflag) {
    return bssn::BSSN_DERIV_BDY_EXPLICIT_SECOND && bflag != 0;
}

#ifdef BSSN_DERIV_TRIM
void deriv_mixed_set(double *const dxy, double *const dxz, double *const dyz,
                     double *const ux, double *const uy, const double *const u,
                     const double dx, const double dy, const double dz,
                     const unsigned int *sz, unsigned bflag) {
    // the chain blends each pass by the core weights, as bssnrhs_derivs.h does
    if (!s_block_explicit_derivs && s_core_weight.empty()) {
        bssn::active_derivs()->grad_mixed_set(dxy, dxz, dyz, ux, uy, u, dx, dy,
                                              dz, sz, bflag);
        return;
    }
    new_deriv_x(ux, u, dx, sz, bflag);
    new_deriv_y(uy, u, dy, sz, bflag);
    new_deriv_y(dxy, ux, dy, sz, bflag);
    new_deriv_z(dxz, ux, dz, sz, bflag);
    new_deriv_z(dyz, uy, dz, sz, bflag);
}
#endif
#endif

void deriv42_x_wrapper(double *const Dxu, const double *const u,
                       const double dx, const unsigned int *sz, unsigned bflag,
                       const unsigned pw) {
    if (pw == 2) {
        deriv42_x_pw2(Dxu, u, dx, sz, bflag);
    } else if (pw == 3) {
        deriv42_x(Dxu, u, dx, sz, bflag);
    } else if (pw == 4) {
        deriv42_x_pw4(Dxu, u, dx, sz, bflag);
    } else {
        throw std::runtime_error(
            "X Derivative cannot be computed for a padding width that differs "
            "from 2, 3, or 4!");
    }
}

void deriv42_y_wrapper(double *const Dyu, const double *const u,
                       const double dy, const unsigned int *sz, unsigned bflag,
                       const unsigned pw) {
    if (pw == 2) {
        deriv42_y_pw2(Dyu, u, dy, sz, bflag);
    } else if (pw == 3) {
        deriv42_y(Dyu, u, dy, sz, bflag);
    } else if (pw == 4) {
        deriv42_y_pw4(Dyu, u, dy, sz, bflag);
    } else {
        throw std::runtime_error(
            "Y Derivative cannot be computed for a padding width that differs "
            "from 2, 3, or 4!");
    }
}

void deriv42_z_wrapper(double *const Dzu, const double *const u,
                       const double dz, const unsigned int *sz, unsigned bflag,
                       const unsigned pw) {
    if (pw == 2) {
        deriv42_z_pw2(Dzu, u, dz, sz, bflag);
    } else if (pw == 3) {
        deriv42_z(Dzu, u, dz, sz, bflag);
    } else if (pw == 4) {
        deriv42_z_pw4(Dzu, u, dz, sz, bflag);
    } else {
        throw std::runtime_error(
            "Y Derivative cannot be computed for a padding width that differs "
            "from 2, 3, or 4!");
    }
}

void deriv644_x_wrapper(double *const Dxu, const double *const u,
                        const double dx, const unsigned int *sz, unsigned bflag,
                        const unsigned pw) {
    if (pw == 3) {
        deriv644_x(Dxu, u, dx, sz, bflag);
    } else if (pw == 4) {
        deriv644_x_pw4(Dxu, u, dx, sz, bflag);
    } else {
        throw std::runtime_error(
            "X Derivative cannot be computed for a padding width that differs "
            "from 3 or 4!");
    }
}

void deriv644_y_wrapper(double *const Dyu, const double *const u,
                        const double dy, const unsigned int *sz, unsigned bflag,
                        const unsigned pw) {
    if (pw == 3) {
        deriv644_y(Dyu, u, dy, sz, bflag);
    } else if (pw == 4) {
        deriv644_y_pw4(Dyu, u, dy, sz, bflag);
    } else {
        throw std::runtime_error(
            "Y Derivative cannot be computed for a padding width that differs "
            "from 3 or 4!");
    }
}

void deriv644_z_wrapper(double *const Dzu, const double *const u,
                        const double dz, const unsigned int *sz, unsigned bflag,
                        const unsigned pw) {
    if (pw == 3) {
        deriv644_z(Dzu, u, dz, sz, bflag);
    } else if (pw == 4) {
        deriv644_z_pw4(Dzu, u, dz, sz, bflag);
    } else {
        throw std::runtime_error(
            "Z Derivative cannot be computed for a padding width that differs "
            "from 3 or 4!");
    }
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_x(double *const Dxu, const double *const u, const double dx,
               const unsigned int *sz, unsigned bflag) {
    const double idx       = 1.0 / dx;
    const double idx_by_2  = 0.5 * idx;
    const double idx_by_12 = idx / 12.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 1;
    const int kb           = 1;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 1;
    const int ke           = sz[2] - 1;

    const int n            = 1;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                Dxu[pp]      = (u[pp - 2] - 8.0 * u[pp - 1] + 8.0 * u[pp + 1] -
                           u[pp + 2]) *
                          idx_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                Dxu[IDX(3, j, k)] = (-3.0 * u[IDX(3, j, k)] +
                                     4.0 * u[IDX(4, j, k)] - u[IDX(5, j, k)]) *
                                    idx_by_2;
                Dxu[IDX(4, j, k)] =
                    (-u[IDX(3, j, k)] + u[IDX(5, j, k)]) * idx_by_2;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                Dxu[IDX(ie - 2, j, k)] =
                    (-u[IDX(ie - 3, j, k)] + u[IDX(ie - 1, j, k)]) * idx_by_2;

                Dxu[IDX(ie - 1, j, k)] =
                    (u[IDX(ie - 3, j, k)] - 4.0 * u[IDX(ie - 2, j, k)] +
                     3.0 * u[IDX(ie - 1, j, k)]) *
                    idx_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (isnan(Dxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_x_pw2(double *const Dxu, const double *const u, const double dx,
                   const unsigned int *sz, unsigned bflag) {
    const double idx       = 1.0 / dx;
    const double idx_by_2  = 0.5 * idx;
    const double idx_by_12 = idx / 12.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 2;
    const int jb           = 0;
    const int kb           = 0;
    const int ie           = sz[0] - 2;
    const int je           = sz[1] - 0;
    const int ke           = sz[2] - 0;

    const int n            = 1;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                Dxu[pp]      = (u[pp - 2] - 8.0 * u[pp - 1] + 8.0 * u[pp + 1] -
                           u[pp + 2]) *
                          idx_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                Dxu[IDX(2, j, k)] = (-3.0 * u[IDX(2, j, k)] +
                                     4.0 * u[IDX(3, j, k)] - u[IDX(4, j, k)]) *
                                    idx_by_2;
                Dxu[IDX(3, j, k)] =
                    (-u[IDX(2, j, k)] + u[IDX(4, j, k)]) * idx_by_2;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                Dxu[IDX(ie - 2, j, k)] =
                    (-u[IDX(ie - 3, j, k)] + u[IDX(ie - 1, j, k)]) * idx_by_2;

                Dxu[IDX(ie - 1, j, k)] =
                    (u[IDX(ie - 3, j, k)] - 4.0 * u[IDX(ie - 2, j, k)] +
                     3.0 * u[IDX(ie - 1, j, k)]) *
                    idx_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (isnan(Dxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_x_pw4(double *const Dxu, const double *const u, const double dx,
                   const unsigned int *sz, unsigned bflag) {
    const double idx       = 1.0 / dx;
    const double idx_by_2  = 0.5 * idx;
    const double idx_by_12 = idx / 12.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 4;
    const int jb           = 2;
    const int kb           = 2;
    const int ie           = sz[0] - 4;
    const int je           = sz[1] - 2;
    const int ke           = sz[2] - 2;

    const int n            = 1;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                Dxu[pp]      = (u[pp - 2] - 8.0 * u[pp - 1] + 8.0 * u[pp + 1] -
                           u[pp + 2]) *
                          idx_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                Dxu[IDX(4, j, k)] = (-3.0 * u[IDX(4, j, k)] +
                                     4.0 * u[IDX(5, j, k)] - u[IDX(6, j, k)]) *
                                    idx_by_2;
                Dxu[IDX(5, j, k)] =
                    (-u[IDX(4, j, k)] + u[IDX(6, j, k)]) * idx_by_2;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                Dxu[IDX(ie - 2, j, k)] =
                    (-u[IDX(ie - 3, j, k)] + u[IDX(ie - 1, j, k)]) * idx_by_2;

                Dxu[IDX(ie - 1, j, k)] =
                    (u[IDX(ie - 3, j, k)] - 4.0 * u[IDX(ie - 2, j, k)] +
                     3.0 * u[IDX(ie - 1, j, k)]) *
                    idx_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (isnan(Dxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_y(double *const Dyu, const double *const u, const double dy,
               const unsigned int *sz, unsigned bflag) {
    const double idy       = 1.0 / dy;
    const double idy_by_2  = 0.50 * idy;
    const double idy_by_12 = idy / 12.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 1;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 1;

    const int n            = nx;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                Dyu[pp]      = (u[pp - 2 * nx] - 8.0 * u[pp - nx] +
                           8.0 * u[pp + nx] - u[pp + 2 * nx]) *
                          idy_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dyu[IDX(i, 3, k)] = (-3.0 * u[IDX(i, 3, k)] +
                                     4.0 * u[IDX(i, 4, k)] - u[IDX(i, 5, k)]) *
                                    idy_by_2;

                Dyu[IDX(i, 4, k)] =
                    (-u[IDX(i, 3, k)] + u[IDX(i, 5, k)]) * idy_by_2;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dyu[IDX(i, je - 2, k)] =
                    (-u[IDX(i, je - 3, k)] + u[IDX(i, je - 1, k)]) * idy_by_2;

                Dyu[IDX(i, je - 1, k)] =
                    (u[IDX(i, je - 3, k)] - 4.0 * u[IDX(i, je - 2, k)] +
                     3.0 * u[IDX(i, je - 1, k)]) *
                    idy_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_y_pw2(double *const Dyu, const double *const u, const double dy,
                   const unsigned int *sz, unsigned bflag) {
    const double idy       = 1.0 / dy;
    const double idy_by_2  = 0.50 * idy;
    const double idy_by_12 = idy / 12.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 2;
    const int jb           = 2;
    const int kb           = 0;
    const int ie           = sz[0] - 2;
    const int je           = sz[1] - 2;
    const int ke           = sz[2] - 0;

    const int n            = nx;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                Dyu[pp]      = (u[pp - 2 * nx] - 8.0 * u[pp - nx] +
                           8.0 * u[pp + nx] - u[pp + 2 * nx]) *
                          idy_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dyu[IDX(i, 2, k)] = (-3.0 * u[IDX(i, 2, k)] +
                                     4.0 * u[IDX(i, 3, k)] - u[IDX(i, 4, k)]) *
                                    idy_by_2;

                Dyu[IDX(i, 3, k)] =
                    (-u[IDX(i, 2, k)] + u[IDX(i, 4, k)]) * idy_by_2;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dyu[IDX(i, je - 2, k)] =
                    (-u[IDX(i, je - 3, k)] + u[IDX(i, je - 1, k)]) * idy_by_2;

                Dyu[IDX(i, je - 1, k)] =
                    (u[IDX(i, je - 3, k)] - 4.0 * u[IDX(i, je - 2, k)] +
                     3.0 * u[IDX(i, je - 1, k)]) *
                    idy_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_y_pw4(double *const Dyu, const double *const u, const double dy,
                   const unsigned int *sz, unsigned bflag) {
    const double idy       = 1.0 / dy;
    const double idy_by_2  = 0.50 * idy;
    const double idy_by_12 = idy / 12.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 4;
    const int jb           = 4;
    const int kb           = 2;
    const int ie           = sz[0] - 4;
    const int je           = sz[1] - 4;
    const int ke           = sz[2] - 2;

    const int n            = nx;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                Dyu[pp]      = (u[pp - 2 * nx] - 8.0 * u[pp - nx] +
                           8.0 * u[pp + nx] - u[pp + 2 * nx]) *
                          idy_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dyu[IDX(i, 4, k)] = (-3.0 * u[IDX(i, 4, k)] +
                                     4.0 * u[IDX(i, 5, k)] - u[IDX(i, 6, k)]) *
                                    idy_by_2;

                Dyu[IDX(i, 5, k)] =
                    (-u[IDX(i, 4, k)] + u[IDX(i, 6, k)]) * idy_by_2;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dyu[IDX(i, je - 2, k)] =
                    (-u[IDX(i, je - 3, k)] + u[IDX(i, je - 1, k)]) * idy_by_2;

                Dyu[IDX(i, je - 1, k)] =
                    (u[IDX(i, je - 3, k)] - 4.0 * u[IDX(i, je - 2, k)] +
                     3.0 * u[IDX(i, je - 1, k)]) *
                    idy_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_z(double *const Dzu, const double *const u, const double dz,
               const unsigned int *sz, unsigned bflag) {
    const double idz       = 1.0 / dz;
    const double idz_by_2  = 0.50 * idz;
    const double idz_by_12 = idz / 12.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 3;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 3;

    const int n            = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                Dzu[pp] = (u[pp - 2 * n] - 8.0 * u[pp - n] + 8.0 * u[pp + n] -
                           u[pp + 2 * n]) *
                          idz_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dzu[IDX(i, j, 3)] = (-3.0 * u[IDX(i, j, 3)] +
                                     4.0 * u[IDX(i, j, 4)] - u[IDX(i, j, 5)]) *
                                    idz_by_2;

                Dzu[IDX(i, j, 4)] =
                    (-u[IDX(i, j, 3)] + u[IDX(i, j, 5)]) * idz_by_2;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dzu[IDX(i, j, ke - 2)] =
                    (-u[IDX(i, j, ke - 3)] + u[IDX(i, j, ke - 1)]) * idz_by_2;

                Dzu[IDX(i, j, ke - 1)] =
                    (u[IDX(i, j, ke - 3)] - 4.0 * u[IDX(i, j, ke - 2)] +
                     3.0 * u[IDX(i, j, ke - 1)]) *
                    idz_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_z_pw2(double *const Dzu, const double *const u, const double dz,
                   const unsigned int *sz, unsigned bflag) {
    const double idz       = 1.0 / dz;
    const double idz_by_2  = 0.50 * idz;
    const double idz_by_12 = idz / 12.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 2;
    const int jb           = 2;
    const int kb           = 2;
    const int ie           = sz[0] - 2;
    const int je           = sz[1] - 2;
    const int ke           = sz[2] - 2;

    const int n            = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                Dzu[pp] = (u[pp - 2 * n] - 8.0 * u[pp - n] + 8.0 * u[pp + n] -
                           u[pp + 2 * n]) *
                          idz_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dzu[IDX(i, j, 2)] = (-3.0 * u[IDX(i, j, 2)] +
                                     4.0 * u[IDX(i, j, 3)] - u[IDX(i, j, 4)]) *
                                    idz_by_2;

                Dzu[IDX(i, j, 3)] =
                    (-u[IDX(i, j, 2)] + u[IDX(i, j, 4)]) * idz_by_2;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dzu[IDX(i, j, ke - 2)] =
                    (-u[IDX(i, j, ke - 3)] + u[IDX(i, j, ke - 1)]) * idz_by_2;

                Dzu[IDX(i, j, ke - 1)] =
                    (u[IDX(i, j, ke - 3)] - 4.0 * u[IDX(i, j, ke - 2)] +
                     3.0 * u[IDX(i, j, ke - 1)]) *
                    idz_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_z_pw4(double *const Dzu, const double *const u, const double dz,
                   const unsigned int *sz, unsigned bflag) {
    const double idz       = 1.0 / dz;
    const double idz_by_2  = 0.50 * idz;
    const double idz_by_12 = idz / 12.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 4;
    const int jb           = 4;
    const int kb           = 4;
    const int ie           = sz[0] - 4;
    const int je           = sz[1] - 4;
    const int ke           = sz[2] - 4;

    const int n            = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                Dzu[pp] = (u[pp - 2 * n] - 8.0 * u[pp - n] + 8.0 * u[pp + n] -
                           u[pp + 2 * n]) *
                          idz_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dzu[IDX(i, j, 4)] = (-3.0 * u[IDX(i, j, 4)] +
                                     4.0 * u[IDX(i, j, 5)] - u[IDX(i, j, 6)]) *
                                    idz_by_2;

                Dzu[IDX(i, j, 5)] =
                    (-u[IDX(i, j, 4)] + u[IDX(i, j, 6)]) * idz_by_2;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dzu[IDX(i, j, ke - 2)] =
                    (-u[IDX(i, j, ke - 3)] + u[IDX(i, j, ke - 1)]) * idz_by_2;

                Dzu[IDX(i, j, ke - 1)] =
                    (u[IDX(i, j, ke - 3)] - 4.0 * u[IDX(i, j, ke - 2)] +
                     3.0 * u[IDX(i, j, ke - 1)]) *
                    idz_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_xx(double *const DxDxu, const double *const u, const double dx,
                const unsigned int *sz, unsigned bflag) {
    const double idx_sqrd       = 1.0 / (dx * dx);
    const double idx_sqrd_by_12 = idx_sqrd / 12.0;

    const int nx                = sz[0];
    const int ny                = sz[1];
    const int nz                = sz[2];
    const int ib                = 3;
    const int jb                = 3;
    const int kb                = 3;
    const int ie                = sz[0] - 3;
    const int je                = sz[1] - 3;
    const int ke                = sz[2] - 3;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                DxDxu[pp]    = (-u[pp - 2] + 16.0 * u[pp - 1] - 30.0 * u[pp] +
                             16.0 * u[pp + 1] - u[pp + 2]) *
                            idx_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                DxDxu[IDX(3, j, k)] =
                    (2.0 * u[IDX(3, j, k)] - 5.0 * u[IDX(4, j, k)] +
                     4.0 * u[IDX(5, j, k)] - u[IDX(6, j, k)]) *
                    idx_sqrd;

                DxDxu[IDX(4, j, k)] = (u[IDX(3, j, k)] - 2.0 * u[IDX(4, j, k)] +
                                       u[IDX(5, j, k)]) *
                                      idx_sqrd;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                DxDxu[IDX(ie - 2, j, k)] =
                    (u[IDX(ie - 3, j, k)] - 2.0 * u[IDX(ie - 2, j, k)] +
                     u[IDX(ie - 1, j, k)]) *
                    idx_sqrd;

                DxDxu[IDX(ie - 1, j, k)] =
                    (-u[IDX(ie - 4, j, k)] + 4.0 * u[IDX(ie - 3, j, k)] -
                     5.0 * u[IDX(ie - 2, j, k)] + 2.0 * u[IDX(ie - 1, j, k)]) *
                    idx_sqrd;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DxDxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_yy(double *const DyDyu, const double *const u, const double dy,
                const unsigned int *sz, unsigned bflag) {
    const double idy_sqrd       = 1.0 / (dy * dy);
    const double idy_sqrd_by_12 = idy_sqrd / 12.0;

    const int nx                = sz[0];
    const int ny                = sz[1];
    const int nz                = sz[2];
    const int ib                = 3;
    const int jb                = 3;
    const int kb                = 3;
    const int ie                = sz[0] - 3;
    const int je                = sz[1] - 3;
    const int ke                = sz[2] - 3;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                DyDyu[pp] =
                    (-u[pp - 2 * nx] + 16.0 * u[pp - nx] - 30.0 * u[pp] +
                     16.0 * u[pp + nx] - u[pp + 2 * nx]) *
                    idy_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DyDyu[IDX(i, 3, k)] =
                    (2.0 * u[IDX(i, 3, k)] - 5.0 * u[IDX(i, 4, k)] +
                     4.0 * u[IDX(i, 5, k)] - u[IDX(i, 6, k)]) *
                    idy_sqrd;

                DyDyu[IDX(i, 4, k)] = (u[IDX(i, 3, k)] - 2.0 * u[IDX(i, 4, k)] +
                                       u[IDX(i, 5, k)]) *
                                      idy_sqrd;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DyDyu[IDX(i, je - 2, k)] =
                    (u[IDX(i, je - 3, k)] - 2.0 * u[IDX(i, je - 2, k)] +
                     u[IDX(i, je - 1, k)]) *
                    idy_sqrd;

                DyDyu[IDX(i, je - 1, k)] =
                    (-u[IDX(i, je - 4, k)] + 4.0 * u[IDX(i, je - 3, k)] -
                     5.0 * u[IDX(i, je - 2, k)] + 2.0 * u[IDX(i, je - 1, k)]) *
                    idy_sqrd;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DyDyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_zz(double *const DzDzu, const double *const u, const double dz,
                const unsigned int *sz, unsigned bflag) {
    const double idz_sqrd       = 1.0 / (dz * dz);
    const double idz_sqrd_by_12 = idz_sqrd / 12.0;

    const int nx                = sz[0];
    const int ny                = sz[1];
    const int nz                = sz[2];
    const int ib                = 3;
    const int jb                = 3;
    const int kb                = 3;
    const int ie                = sz[0] - 3;
    const int je                = sz[1] - 3;
    const int ke                = sz[2] - 3;

    const int n                 = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                DzDzu[pp] = (-u[pp - 2 * n] + 16.0 * u[pp - n] - 30.0 * u[pp] +
                             16.0 * u[pp + n] - u[pp + 2 * n]) *
                            idz_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DzDzu[IDX(i, j, 3)] =
                    (2.0 * u[IDX(i, j, 3)] - 5.0 * u[IDX(i, j, 4)] +
                     4.0 * u[IDX(i, j, 5)] - u[IDX(i, j, 6)]) *
                    idz_sqrd;

                DzDzu[IDX(i, j, 4)] = (u[IDX(i, j, 3)] - 2.0 * u[IDX(i, j, 4)] +
                                       u[IDX(i, j, 5)]) *
                                      idz_sqrd;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DzDzu[IDX(i, j, ke - 2)] =
                    (u[IDX(i, j, ke - 3)] - 2.0 * u[IDX(i, j, ke - 2)] +
                     u[IDX(i, j, ke - 1)]) *
                    idz_sqrd;

                DzDzu[IDX(i, j, ke - 1)] =
                    (-u[IDX(i, j, ke - 4)] + 4.0 * u[IDX(i, j, ke - 3)] -
                     5.0 * u[IDX(i, j, ke - 2)] + 2.0 * u[IDX(i, j, ke - 1)]) *
                    idz_sqrd;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DzDzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_xx_pw2(double *const DxDxu, const double *const u, const double dx,
                    const unsigned int *sz, unsigned bflag) {
    const double idx_sqrd       = 1.0 / (dx * dx);
    const double idx_sqrd_by_12 = idx_sqrd / 12.0;

    const int nx                = sz[0];
    const int ny                = sz[1];
    const int nz                = sz[2];
    const int ib                = 2;
    const int jb                = 2;
    const int kb                = 2;
    const int ie                = sz[0] - 2;
    const int je                = sz[1] - 2;
    const int ke                = sz[2] - 2;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                DxDxu[pp]    = (-u[pp - 2] + 16.0 * u[pp - 1] - 30.0 * u[pp] +
                             16.0 * u[pp + 1] - u[pp + 2]) *
                            idx_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                DxDxu[IDX(2, j, k)] =
                    (2.0 * u[IDX(2, j, k)] - 5.0 * u[IDX(3, j, k)] +
                     4.0 * u[IDX(4, j, k)] - u[IDX(5, j, k)]) *
                    idx_sqrd;

                DxDxu[IDX(3, j, k)] = (u[IDX(2, j, k)] - 2.0 * u[IDX(3, j, k)] +
                                       u[IDX(4, j, k)]) *
                                      idx_sqrd;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                DxDxu[IDX(ie - 2, j, k)] =
                    (u[IDX(ie - 3, j, k)] - 2.0 * u[IDX(ie - 2, j, k)] +
                     u[IDX(ie - 1, j, k)]) *
                    idx_sqrd;

                DxDxu[IDX(ie - 1, j, k)] =
                    (-u[IDX(ie - 4, j, k)] + 4.0 * u[IDX(ie - 3, j, k)] -
                     5.0 * u[IDX(ie - 2, j, k)] + 2.0 * u[IDX(ie - 1, j, k)]) *
                    idx_sqrd;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DxDxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_yy_pw2(double *const DyDyu, const double *const u, const double dy,
                    const unsigned int *sz, unsigned bflag) {
    const double idy_sqrd       = 1.0 / (dy * dy);
    const double idy_sqrd_by_12 = idy_sqrd / 12.0;

    const int nx                = sz[0];
    const int ny                = sz[1];
    const int nz                = sz[2];
    const int ib                = 2;
    const int jb                = 2;
    const int kb                = 2;
    const int ie                = sz[0] - 2;
    const int je                = sz[1] - 2;
    const int ke                = sz[2] - 2;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                DyDyu[pp] =
                    (-u[pp - 2 * nx] + 16.0 * u[pp - nx] - 30.0 * u[pp] +
                     16.0 * u[pp + nx] - u[pp + 2 * nx]) *
                    idy_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DyDyu[IDX(i, 2, k)] =
                    (2.0 * u[IDX(i, 2, k)] - 5.0 * u[IDX(i, 3, k)] +
                     4.0 * u[IDX(i, 4, k)] - u[IDX(i, 5, k)]) *
                    idy_sqrd;

                DyDyu[IDX(i, 3, k)] = (u[IDX(i, 2, k)] - 2.0 * u[IDX(i, 3, k)] +
                                       u[IDX(i, 4, k)]) *
                                      idy_sqrd;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DyDyu[IDX(i, je - 2, k)] =
                    (u[IDX(i, je - 3, k)] - 2.0 * u[IDX(i, je - 2, k)] +
                     u[IDX(i, je - 1, k)]) *
                    idy_sqrd;

                DyDyu[IDX(i, je - 1, k)] =
                    (-u[IDX(i, je - 4, k)] + 4.0 * u[IDX(i, je - 3, k)] -
                     5.0 * u[IDX(i, je - 2, k)] + 2.0 * u[IDX(i, je - 1, k)]) *
                    idy_sqrd;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DyDyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_zz_pw2(double *const DzDzu, const double *const u, const double dz,
                    const unsigned int *sz, unsigned bflag) {
    const double idz_sqrd       = 1.0 / (dz * dz);
    const double idz_sqrd_by_12 = idz_sqrd / 12.0;

    const int nx                = sz[0];
    const int ny                = sz[1];
    const int nz                = sz[2];
    const int ib                = 2;
    const int jb                = 2;
    const int kb                = 2;
    const int ie                = sz[0] - 2;
    const int je                = sz[1] - 2;
    const int ke                = sz[2] - 2;

    const int n                 = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                DzDzu[pp] = (-u[pp - 2 * n] + 16.0 * u[pp - n] - 30.0 * u[pp] +
                             16.0 * u[pp + n] - u[pp + 2 * n]) *
                            idz_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DzDzu[IDX(i, j, 2)] =
                    (2.0 * u[IDX(i, j, 2)] - 5.0 * u[IDX(i, j, 3)] +
                     4.0 * u[IDX(i, j, 4)] - u[IDX(i, j, 5)]) *
                    idz_sqrd;

                DzDzu[IDX(i, j, 3)] = (u[IDX(i, j, 2)] - 2.0 * u[IDX(i, j, 3)] +
                                       u[IDX(i, j, 4)]) *
                                      idz_sqrd;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DzDzu[IDX(i, j, ke - 2)] =
                    (u[IDX(i, j, ke - 3)] - 2.0 * u[IDX(i, j, ke - 2)] +
                     u[IDX(i, j, ke - 1)]) *
                    idz_sqrd;

                DzDzu[IDX(i, j, ke - 1)] =
                    (-u[IDX(i, j, ke - 4)] + 4.0 * u[IDX(i, j, ke - 3)] -
                     5.0 * u[IDX(i, j, ke - 2)] + 2.0 * u[IDX(i, j, ke - 1)]) *
                    idz_sqrd;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DzDzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_xx_pw4(double *const DxDxu, const double *const u, const double dx,
                    const unsigned int *sz, unsigned bflag) {
    const double idx_sqrd       = 1.0 / (dx * dx);
    const double idx_sqrd_by_12 = idx_sqrd / 12.0;

    const int nx                = sz[0];
    const int ny                = sz[1];
    const int nz                = sz[2];
    const int ib                = 4;
    const int jb                = 4;
    const int kb                = 4;
    const int ie                = sz[0] - 4;
    const int je                = sz[1] - 4;
    const int ke                = sz[2] - 4;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                DxDxu[pp]    = (-u[pp - 2] + 16.0 * u[pp - 1] - 30.0 * u[pp] +
                             16.0 * u[pp + 1] - u[pp + 2]) *
                            idx_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                DxDxu[IDX(4, j, k)] =
                    (2.0 * u[IDX(4, j, k)] - 5.0 * u[IDX(5, j, k)] +
                     4.0 * u[IDX(6, j, k)] - u[IDX(7, j, k)]) *
                    idx_sqrd;

                DxDxu[IDX(5, j, k)] = (u[IDX(4, j, k)] - 2.0 * u[IDX(5, j, k)] +
                                       u[IDX(6, j, k)]) *
                                      idx_sqrd;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                DxDxu[IDX(ie - 2, j, k)] =
                    (u[IDX(ie - 3, j, k)] - 2.0 * u[IDX(ie - 2, j, k)] +
                     u[IDX(ie - 1, j, k)]) *
                    idx_sqrd;

                DxDxu[IDX(ie - 1, j, k)] =
                    (-u[IDX(ie - 4, j, k)] + 4.0 * u[IDX(ie - 3, j, k)] -
                     5.0 * u[IDX(ie - 2, j, k)] + 2.0 * u[IDX(ie - 1, j, k)]) *
                    idx_sqrd;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DxDxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_yy_pw4(double *const DyDyu, const double *const u, const double dy,
                    const unsigned int *sz, unsigned bflag) {
    const double idy_sqrd       = 1.0 / (dy * dy);
    const double idy_sqrd_by_12 = idy_sqrd / 12.0;

    const int nx                = sz[0];
    const int ny                = sz[1];
    const int nz                = sz[2];
    const int ib                = 4;
    const int jb                = 4;
    const int kb                = 4;
    const int ie                = sz[0] - 4;
    const int je                = sz[1] - 4;
    const int ke                = sz[2] - 4;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                DyDyu[pp] =
                    (-u[pp - 2 * nx] + 16.0 * u[pp - nx] - 30.0 * u[pp] +
                     16.0 * u[pp + nx] - u[pp + 2 * nx]) *
                    idy_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DyDyu[IDX(i, 4, k)] =
                    (2.0 * u[IDX(i, 4, k)] - 5.0 * u[IDX(i, 5, k)] +
                     4.0 * u[IDX(i, 6, k)] - u[IDX(i, 7, k)]) *
                    idy_sqrd;

                DyDyu[IDX(i, 5, k)] = (u[IDX(i, 3, k)] - 2.0 * u[IDX(i, 4, k)] +
                                       u[IDX(i, 5, k)]) *
                                      idy_sqrd;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DyDyu[IDX(i, je - 2, k)] =
                    (u[IDX(i, je - 3, k)] - 2.0 * u[IDX(i, je - 2, k)] +
                     u[IDX(i, je - 1, k)]) *
                    idy_sqrd;

                DyDyu[IDX(i, je - 1, k)] =
                    (-u[IDX(i, je - 4, k)] + 4.0 * u[IDX(i, je - 3, k)] -
                     5.0 * u[IDX(i, je - 2, k)] + 2.0 * u[IDX(i, je - 1, k)]) *
                    idy_sqrd;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DyDyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42_zz_pw4(double *const DzDzu, const double *const u, const double dz,
                    const unsigned int *sz, unsigned bflag) {
    const double idz_sqrd       = 1.0 / (dz * dz);
    const double idz_sqrd_by_12 = idz_sqrd / 12.0;

    const int nx                = sz[0];
    const int ny                = sz[1];
    const int nz                = sz[2];
    const int ib                = 4;
    const int jb                = 4;
    const int kb                = 4;
    const int ie                = sz[0] - 4;
    const int je                = sz[1] - 4;
    const int ke                = sz[2] - 4;

    const int n                 = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                DzDzu[pp] = (-u[pp - 2 * n] + 16.0 * u[pp - n] - 30.0 * u[pp] +
                             16.0 * u[pp + n] - u[pp + 2 * n]) *
                            idz_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DzDzu[IDX(i, j, 4)] =
                    (2.0 * u[IDX(i, j, 4)] - 5.0 * u[IDX(i, j, 5)] +
                     4.0 * u[IDX(i, j, 6)] - u[IDX(i, j, 7)]) *
                    idz_sqrd;

                DzDzu[IDX(i, j, 5)] = (u[IDX(i, j, 4)] - 2.0 * u[IDX(i, j, 5)] +
                                       u[IDX(i, j, 6)]) *
                                      idz_sqrd;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DzDzu[IDX(i, j, ke - 2)] =
                    (u[IDX(i, j, ke - 3)] - 2.0 * u[IDX(i, j, ke - 2)] +
                     u[IDX(i, j, ke - 1)]) *
                    idz_sqrd;

                DzDzu[IDX(i, j, ke - 1)] =
                    (-u[IDX(i, j, ke - 4)] + 4.0 * u[IDX(i, j, ke - 3)] -
                     5.0 * u[IDX(i, j, ke - 2)] + 2.0 * u[IDX(i, j, ke - 1)]) *
                    idz_sqrd;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DzDzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42adv_x(double *const Dxu, const double *const u, const double dx,
                  const unsigned int *sz, const double *const betax,
                  unsigned bflag) {
    const double idx       = 1.0 / dx;
    const double idx_by_2  = 0.50 * idx;
    const double idx_by_12 = idx / 12.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 3;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 3;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (betax[pp] > 0.0) {
                    Dxu[pp] = (-3.0 * u[pp - 1] - 10.0 * u[pp] +
                               18.0 * u[pp + 1] - 6.0 * u[pp + 2] + u[pp + 3]) *
                              idx_by_12;
                } else {
                    Dxu[pp] = (-u[pp - 3] + 6.0 * u[pp - 2] - 18.0 * u[pp - 1] +
                               10.0 * u[pp] + 3.0 * u[pp + 1]) *
                              idx_by_12;
                }
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
            for (int j = jb; j < je; j++) {
                Dxu[IDX(3, j, k)] = (-3.0 * u[IDX(3, j, k)] +
                                     4.0 * u[IDX(4, j, k)] - u[IDX(5, j, k)]) *
                                    idx_by_2;

                if (betax[IDX(4, j, k)] > 0.0) {
                    Dxu[IDX(4, j, k)] =
                        (-3.0 * u[IDX(4, j, k)] + 4.0 * u[IDX(5, j, k)] -
                         u[IDX(6, j, k)]) *
                        idx_by_2;
                } else {
                    Dxu[IDX(4, j, k)] =
                        (-u[IDX(3, j, k)] + u[IDX(5, j, k)]) * idx_by_2;
                }

                if (betax[IDX(5, j, k)] > 0.0) {
                    Dxu[IDX(5, j, k)] =
                        (-3.0 * u[IDX(4, j, k)] - 10.0 * u[IDX(5, j, k)] +
                         18.0 * u[IDX(6, j, k)] - 6.0 * u[IDX(7, j, k)] +
                         u[IDX(8, j, k)]) *
                        idx_by_12;
                } else {
                    Dxu[IDX(5, j, k)] =
                        (u[IDX(3, j, k)] - 4.0 * u[IDX(4, j, k)] +
                         3.0 * u[IDX(5, j, k)]) *
                        idx_by_2;
                }
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
            for (int j = jb; j < je; j++) {
                if (betax[IDX(ie - 3, j, k)] > 0.0) {
                    Dxu[IDX(ie - 3, j, k)] =
                        (-3.0 * u[IDX(ie - 3, j, k)] +
                         4.0 * u[IDX(ie - 2, j, k)] - u[IDX(ie - 1, j, k)]) *
                        idx_by_2;
                } else {
                    Dxu[IDX(ie - 3, j, k)] =
                        (-u[IDX(ie - 6, j, k)] + 6.0 * u[IDX(ie - 5, j, k)] -
                         18.0 * u[IDX(ie - 4, j, k)] +
                         10.0 * u[IDX(ie - 3, j, k)] +
                         3.0 * u[IDX(ie - 2, j, k)]) *
                        idx_by_12;
                }

                if (betax[IDX(ie - 2, j, k)] > 0.0) {
                    Dxu[IDX(ie - 2, j, k)] =
                        (-u[IDX(ie - 3, j, k)] + u[IDX(ie - 1, j, k)]) *
                        idx_by_2;
                } else {
                    Dxu[IDX(ie - 2, j, k)] =
                        (u[IDX(ie - 4, j, k)] - 4.0 * u[IDX(ie - 3, j, k)] +
                         3.0 * u[IDX(ie - 2, j, k)]) *
                        idx_by_2;
                }

                Dxu[IDX(ie - 1, j, k)] =
                    (u[IDX(ie - 3, j, k)] - 4.0 * u[IDX(ie - 2, j, k)] +
                     3.0 * u[IDX(ie - 1, j, k)]) *
                    idx_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42adv_y(double *const Dyu, const double *const u, const double dy,
                  const unsigned int *sz, const double *const betay,
                  unsigned bflag) {
    const double idy       = 1.0 / dy;
    const double idy_by_2  = 0.50 * idy;
    const double idy_by_12 = idy / 12.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 3;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 3;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                if (betay[pp] > 0.0) {
                    Dyu[pp] =
                        (-3.0 * u[pp - nx] - 10.0 * u[pp] + 18.0 * u[pp + nx] -
                         6.0 * u[pp + 2 * nx] + u[pp + 3 * nx]) *
                        idy_by_12;
                } else {
                    Dyu[pp] =
                        (-u[pp - 3 * nx] + 6.0 * u[pp - 2 * nx] -
                         18.0 * u[pp - nx] + 10.0 * u[pp] + 3.0 * u[pp + nx]) *
                        idy_by_12;
                }
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
            for (int i = ib; i < ie; i++) {
                Dyu[IDX(i, 3, k)] = (-3.0 * u[IDX(i, 3, k)] +
                                     4.0 * u[IDX(i, 4, k)] - u[IDX(i, 5, k)]) *
                                    idy_by_2;

                if (betay[IDX(i, 4, k)] > 0.0) {
                    Dyu[IDX(i, 4, k)] =
                        (-3.0 * u[IDX(i, 4, k)] + 4.0 * u[IDX(i, 5, k)] -
                         u[IDX(i, 6, k)]) *
                        idy_by_2;
                } else {
                    Dyu[IDX(i, 4, k)] =
                        (-u[IDX(i, 3, k)] + u[IDX(i, 5, k)]) * idy_by_2;
                }

                if (betay[IDX(i, 5, k)] > 0.0) {
                    Dyu[IDX(i, 5, k)] =
                        (-3.0 * u[IDX(i, 4, k)] - 10.0 * u[IDX(i, 5, k)] +
                         18.0 * u[IDX(i, 6, k)] - 6.0 * u[IDX(i, 7, k)] +
                         u[IDX(i, 8, k)]) *
                        idy_by_12;
                } else {
                    Dyu[IDX(i, 5, k)] =
                        (u[IDX(i, 3, k)] - 4.0 * u[IDX(i, 4, k)] +
                         3.0 * u[IDX(i, 5, k)]) *
                        idy_by_2;
                }
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
            for (int i = ib; i < ie; i++) {
                if (betay[IDX(i, je - 3, k)] > 0.0) {
                    Dyu[IDX(i, je - 3, k)] =
                        (-3.0 * u[IDX(i, je - 3, k)] +
                         4.0 * u[IDX(i, je - 2, k)] - u[IDX(i, je - 1, k)]) *
                        idy_by_2;
                } else {
                    Dyu[IDX(i, je - 3, k)] =
                        (-u[IDX(i, je - 6, k)] + 6.0 * u[IDX(i, je - 5, k)] -
                         18.0 * u[IDX(i, je - 4, k)] +
                         10.0 * u[IDX(i, je - 3, k)] +
                         3.0 * u[IDX(i, je - 2, k)]) *
                        idy_by_12;
                }

                if (betay[IDX(i, je - 2, k)] > 0.0) {
                    Dyu[IDX(i, je - 2, k)] =
                        (-u[IDX(i, je - 3, k)] + u[IDX(i, je - 1, k)]) *
                        idy_by_2;
                } else {
                    Dyu[IDX(i, je - 2, k)] =
                        (u[IDX(i, je - 4, k)] - 4.0 * u[IDX(i, je - 3, k)] +
                         3.0 * u[IDX(i, je - 2, k)]) *
                        idy_by_2;
                }

                Dyu[IDX(i, je - 1, k)] =
                    (u[IDX(i, je - 3, k)] - 4.0 * u[IDX(i, je - 2, k)] +
                     3.0 * u[IDX(i, je - 1, k)]) *
                    idy_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv42adv_z(double *const Dzu, const double *const u, const double dz,
                  const unsigned int *sz, const double *const betaz,
                  unsigned bflag) {
    const double idz       = 1.0 / dz;
    const double idz_by_2  = 0.50 * idz;
    const double idz_by_12 = idz / 12.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 3;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 3;

    const int n            = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                if (betaz[pp] > 0.0) {
                    Dzu[pp] =
                        (-3.0 * u[pp - n] - 10.0 * u[pp] + 18.0 * u[pp + n] -
                         6.0 * u[pp + 2 * n] + u[pp + 3 * n]) *
                        idz_by_12;
                } else {
                    Dzu[pp] =
                        (-u[pp - 3 * n] + 6.0 * u[pp - 2 * n] -
                         18.0 * u[pp - n] + 10.0 * u[pp] + 3.0 * u[pp + n]) *
                        idz_by_12;
                }
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                Dzu[IDX(i, j, 3)] = (-3.0 * u[IDX(i, j, 3)] +
                                     4.0 * u[IDX(i, j, 4)] - u[IDX(i, j, 5)]) *
                                    idz_by_2;

                if (betaz[IDX(i, j, 4)] > 0.0) {
                    Dzu[IDX(i, j, 4)] =
                        (-3.0 * u[IDX(i, j, 4)] + 4.0 * u[IDX(i, j, 5)] -
                         u[IDX(i, j, 6)]) *
                        idz_by_2;
                } else {
                    Dzu[IDX(i, j, 4)] =
                        (-u[IDX(i, j, 3)] + u[IDX(i, j, 5)]) * idz_by_2;
                }

                if (betaz[IDX(i, j, 5)] > 0.0) {
                    Dzu[IDX(i, j, 5)] =
                        (-3.0 * u[IDX(i, j, 4)] - 10.0 * u[IDX(i, j, 5)] +
                         18.0 * u[IDX(i, j, 6)] - 6.0 * u[IDX(i, j, 7)] +
                         u[IDX(i, j, 8)]) *
                        idz_by_12;
                } else {
                    Dzu[IDX(i, j, 5)] =
                        (u[IDX(i, j, 3)] - 4.0 * u[IDX(i, j, 4)] +
                         3.0 * u[IDX(i, j, 5)]) *
                        idz_by_2;
                }
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                if (betaz[IDX(i, j, ke - 3)] > 0.0) {
                    Dzu[IDX(i, j, ke - 3)] =
                        (-3.0 * u[IDX(i, j, ke - 3)] +
                         4.0 * u[IDX(i, j, ke - 2)] - u[IDX(i, j, ke - 1)]) *
                        idz_by_2;
                } else {
                    Dzu[IDX(i, j, ke - 3)] =
                        (-u[IDX(i, j, ke - 6)] + 6.0 * u[IDX(i, j, ke - 5)] -
                         18.0 * u[IDX(i, j, ke - 4)] +
                         10.0 * u[IDX(i, j, ke - 3)] +
                         3.0 * u[IDX(i, j, ke - 2)]) *
                        idz_by_12;
                }

                if (betaz[IDX(i, j, ke - 2)] > 0.0) {
                    Dzu[IDX(i, j, ke - 2)] =
                        (-u[IDX(i, j, ke - 3)] + u[IDX(i, j, ke - 1)]) *
                        idz_by_2;
                } else {
                    Dzu[IDX(i, j, ke - 2)] =
                        (u[IDX(i, j, ke - 4)] - 4.0 * u[IDX(i, j, ke - 3)] +
                         3.0 * u[IDX(i, j, ke - 2)]) *
                        idz_by_2;
                }

                Dzu[IDX(i, j, ke - 1)] =
                    (u[IDX(i, j, ke - 3)] - 4.0 * u[IDX(i, j, ke - 2)] +
                     3.0 * u[IDX(i, j, ke - 1)]) *
                    idz_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------
 *
 *
 *
 *----------------------------------------------------------------------*/
void ko_deriv21_x(double *const Du, const double *const u, const double dx,
                  const unsigned int *sz, unsigned bflag) {
    // According to
    // https://einsteintoolkit.org/thornguide/CactusNumerical/Dissipation/documentation.html#Xkreiss-oliger
    // this order has a -1 leading
    // The internal stencils are the "pure" stencils and the factors out front
    // will be negative
    double pre_factor_6_dx = -1.0 / 16.0 / dx;

    double smr2            = 4 * dx;
    double smr1            = 4 * dx;
    double spr2            = smr2;
    double spr1            = smr1;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 2;
    const int jb           = 2;
    const int kb           = 2;
    const int ie           = sz[0] - 2;
    const int je           = sz[1] - 2;
    const int ke           = sz[2] - 2;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                Du[pp]       = pre_factor_6_dx *
                         (1.0 * u[pp - 2] - 4.0 * u[pp - 1] + 6.0 * u[pp] -
                          4.0 * u[pp + 1] + 1.0 * u[pp + 2]);
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                Du[IDX(2, j, k)] = (u[IDX(2, j, k)] - 2.0 * u[IDX(3, j, k)] +
                                    u[IDX(4, j, k)]) /
                                   smr2;
                Du[IDX(3, j, k)] = (u[IDX(2, j, k)] - 2.0 * u[IDX(3, j, k)] +
                                    u[IDX(4, j, k)]) /
                                   smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                Du[IDX(ie - 2, j, k)] =
                    (u[IDX(ie - 3, j, k)] - 2.0 * u[IDX(ie - 2, j, k)] +
                     u[IDX(ie - 1, j, k)]) /
                    spr1;

                Du[IDX(ie - 1, j, k)] =
                    (u[IDX(ie - 3, j, k)] - 2.0 * u[IDX(ie - 2, j, k)] +
                     u[IDX(ie - 1, j, k)]) /
                    spr2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Du[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------
 *
 *
 *
 *----------------------------------------------------------------------*/
void ko_deriv21_y(double *const Du, const double *const u, const double dy,
                  const unsigned int *sz, unsigned bflag) {
    // According to
    // https://einsteintoolkit.org/thornguide/CactusNumerical/Dissipation/documentation.html#Xkreiss-oliger
    // this order has a -1 leading
    // The internal stencils are the "pure" stencils and the factors out front
    // will be negative
    double pre_factor_6_dy = -1.0 / 16.0 / dy;

    double smr2            = 4 * dy;
    double smr1            = 4 * dy;
    double spr2            = smr2;
    double spr1            = smr1;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 2;
    const int jb           = 2;
    const int kb           = 2;
    const int ie           = sz[0] - 2;
    const int je           = sz[1] - 2;
    const int ke           = sz[2] - 2;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                Du[pp] =
                    pre_factor_6_dy *
                    (1.0 * u[pp - 2 * nx] - 4.0 * u[pp - 1 * nx] + 6.0 * u[pp] -
                     4.0 * u[pp + 1 * nx] + 1.0 * u[pp + 2 * nx]);
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, 2, k)] = (u[IDX(i, 2, k)] - 2.0 * u[IDX(i, 3, k)] +
                                    u[IDX(i, 4, k)]) /
                                   smr2;
                Du[IDX(i, 3, k)] = (u[IDX(i, 2, k)] - 2.0 * u[IDX(i, 3, k)] +
                                    u[IDX(i, 4, k)]) /
                                   smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, je - 2, k)] =
                    (u[IDX(i, je - 3, k)] - 2.0 * u[IDX(i, je - 2, k)] +
                     u[IDX(i, je - 1, k)]) /
                    spr1;

                Du[IDX(i, je - 1, k)] =
                    (u[IDX(i, je - 3, k)] - 2.0 * u[IDX(i, je - 2, k)] +
                     u[IDX(i, je - 1, k)]) /
                    spr2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Du[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------
 *
 *
 *
 *----------------------------------------------------------------------*/
void ko_deriv21_z(double *const Du, const double *const u, const double dz,
                  const unsigned int *sz, unsigned bflag) {
    // According to
    // https://einsteintoolkit.org/thornguide/CactusNumerical/Dissipation/documentation.html#Xkreiss-oliger
    // this order has a -1 leading
    // The internal stencils are the "pure" stencils and the factors out front
    // will be negative
    double pre_factor_6_dz = -1.0 / 16.0 / dz;

    double smr2            = 4 * dz;
    double smr1            = 4 * dz;
    double spr2            = smr2;
    double spr1            = smr1;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 2;
    const int jb           = 2;
    const int kb           = 2;
    const int ie           = sz[0] - 2;
    const int je           = sz[1] - 2;
    const int ke           = sz[2] - 2;

    const int n            = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                Du[pp] =
                    pre_factor_6_dz *
                    (1.0 * u[pp - 2 * n] - 4.0 * u[pp - 1 * n] + 6.0 * u[pp] -
                     4.0 * u[pp + 1 * n] + 1.0 * u[pp + 2 * n]);
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, j, 2)] = (u[IDX(i, j, 2)] - 2.0 * u[IDX(i, j, 3)] +
                                    u[IDX(i, j, 4)]) /
                                   smr2;
                Du[IDX(i, j, 3)] = (u[IDX(i, j, 2)] - 2.0 * u[IDX(i, j, 3)] +
                                    u[IDX(i, j, 4)]) /
                                   smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, j, ke - 2)] =
                    (u[IDX(i, j, ke - 3)] - 2.0 * u[IDX(i, j, ke - 2)] +
                     u[IDX(i, j, ke - 1)]) /
                    spr1;

                Du[IDX(i, j, ke - 1)] =
                    (u[IDX(i, j, ke - 3)] - 2.0 * u[IDX(i, j, ke - 2)] +
                     u[IDX(i, j, ke - 1)]) /
                    spr2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Du[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------
 *
 *
 *
 *----------------------------------------------------------------------*/
void ko_deriv42_x(double *const Du, const double *const u, const double dx,
                  const unsigned int *sz, unsigned bflag) {
    double pre_factor_6_dx = -1.0 / 64.0 / dx;

    double smr3            = 59.0 / 48.0 * 64 * dx;
    double smr2            = 43.0 / 48.0 * 64 * dx;
    double smr1            = 49.0 / 48.0 * 64 * dx;
    double spr3            = smr3;
    double spr2            = smr2;
    double spr1            = smr1;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 3;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 3;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                Du[pp]       = pre_factor_6_dx *
                         (-u[pp - 3] + 6.0 * u[pp - 2] - 15.0 * u[pp - 1] +
                          20.0 * u[pp] - 15.0 * u[pp + 1] + 6.0 * u[pp + 2] -
                          u[pp + 3]);
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                Du[IDX(3, j, k)] = (u[IDX(6, j, k)] - 3.0 * u[IDX(5, j, k)] +
                                    3.0 * u[IDX(4, j, k)] - u[IDX(3, j, k)]) /
                                   smr3;
                Du[IDX(4, j, k)] =
                    (u[IDX(7, j, k)] - 6.0 * u[IDX(6, j, k)] +
                     12.0 * u[IDX(5, j, k)] - 10.0 * u[IDX(4, j, k)] +
                     3.0 * u[IDX(3, j, k)]) /
                    smr2;
                Du[IDX(5, j, k)] =
                    (u[IDX(8, j, k)] - 6.0 * u[IDX(7, j, k)] +
                     15.0 * u[IDX(6, j, k)] - 19.0 * u[IDX(5, j, k)] +
                     12.0 * u[IDX(4, j, k)] - 3.0 * u[IDX(3, j, k)]) /
                    smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                Du[IDX(ie - 3, j, k)] =
                    (u[IDX(ie - 6, j, k)] - 6.0 * u[IDX(ie - 5, j, k)] +
                     15.0 * u[IDX(ie - 4, j, k)] - 19.0 * u[IDX(ie - 3, j, k)] +
                     12.0 * u[IDX(ie - 2, j, k)] - 3.0 * u[IDX(ie - 1, j, k)]) /
                    spr1;

                Du[IDX(ie - 2, j, k)] =
                    (u[IDX(ie - 5, j, k)] - 6.0 * u[IDX(ie - 4, j, k)] +
                     12.0 * u[IDX(ie - 3, j, k)] - 10.0 * u[IDX(ie - 2, j, k)] +
                     3.0 * u[IDX(ie - 1, j, k)]) /
                    spr2;

                Du[IDX(ie - 1, j, k)] =
                    (u[IDX(ie - 4, j, k)] - 3.0 * u[IDX(ie - 3, j, k)] +
                     3.0 * u[IDX(ie - 2, j, k)] - u[IDX(ie - 1, j, k)]) /
                    spr3;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Du[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------
 *
 *
 *
 *----------------------------------------------------------------------*/
void ko_deriv42_y(double *const Du, const double *const u, const double dy,
                  const unsigned int *sz, unsigned bflag) {
    double pre_factor_6_dy = -1.0 / 64.0 / dy;

    double smr3            = 59.0 / 48.0 * 64 * dy;
    double smr2            = 43.0 / 48.0 * 64 * dy;
    double smr1            = 49.0 / 48.0 * 64 * dy;
    double spr3            = smr3;
    double spr2            = smr2;
    double spr1            = smr1;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 3;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 3;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                Du[pp]       = pre_factor_6_dy *
                         (-u[pp - 3 * nx] + 6.0 * u[pp - 2 * nx] -
                          15.0 * u[pp - nx] + 20.0 * u[pp] - 15.0 * u[pp + nx] +
                          6.0 * u[pp + 2 * nx] - u[pp + 3 * nx]);
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, 3, k)] = (u[IDX(i, 6, k)] - 3.0 * u[IDX(i, 5, k)] +
                                    3.0 * u[IDX(i, 4, k)] - u[IDX(i, 3, k)]) /
                                   smr3;
                Du[IDX(i, 4, k)] =
                    (u[IDX(i, 7, k)] - 6.0 * u[IDX(i, 6, k)] +
                     12.0 * u[IDX(i, 5, k)] - 10.0 * u[IDX(i, 4, k)] +
                     3.0 * u[IDX(i, 3, k)]) /
                    smr2;
                Du[IDX(i, 5, k)] =
                    (u[IDX(i, 8, k)] - 6.0 * u[IDX(i, 7, k)] +
                     15.0 * u[IDX(i, 6, k)] - 19.0 * u[IDX(i, 5, k)] +
                     12.0 * u[IDX(i, 4, k)] - 3.0 * u[IDX(i, 3, k)]) /
                    smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, je - 3, k)] =
                    (u[IDX(i, je - 6, k)] - 6.0 * u[IDX(i, je - 5, k)] +
                     15.0 * u[IDX(i, je - 4, k)] - 19.0 * u[IDX(i, je - 3, k)] +
                     12.0 * u[IDX(i, je - 2, k)] - 3.0 * u[IDX(i, je - 1, k)]) /
                    spr1;

                Du[IDX(i, je - 2, k)] =
                    (u[IDX(i, je - 5, k)] - 6.0 * u[IDX(i, je - 4, k)] +
                     12.0 * u[IDX(i, je - 3, k)] - 10.0 * u[IDX(i, je - 2, k)] +
                     3.0 * u[IDX(i, je - 1, k)]) /
                    spr2;

                Du[IDX(i, je - 1, k)] =
                    (u[IDX(i, je - 4, k)] - 3.0 * u[IDX(i, je - 3, k)] +
                     3.0 * u[IDX(i, je - 2, k)] - u[IDX(i, je - 1, k)]) /
                    spr3;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Du[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------
 *
 *
 *
 *----------------------------------------------------------------------*/
void ko_deriv42_z(double *const Du, const double *const u, const double dz,
                  const unsigned int *sz, unsigned bflag) {
    double pre_factor_6_dz = -1.0 / 64.0 / dz;

    double smr3            = 59.0 / 48.0 * 64 * dz;
    double smr2            = 43.0 / 48.0 * 64 * dz;
    double smr1            = 49.0 / 48.0 * 64 * dz;
    double spr3            = smr3;
    double spr2            = smr2;
    double spr1            = smr1;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 3;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 3;

    const int n            = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                Du[pp]       = pre_factor_6_dz *
                         (-u[pp - 3 * n] + 6.0 * u[pp - 2 * n] -
                          15.0 * u[pp - n] + 20.0 * u[pp] - 15.0 * u[pp + n] +
                          6.0 * u[pp + 2 * n] - u[pp + 3 * n]);
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, j, 3)] = (u[IDX(i, j, 6)] - 3.0 * u[IDX(i, j, 5)] +
                                    3.0 * u[IDX(i, j, 4)] - u[IDX(i, j, 3)]) /
                                   smr3;
                Du[IDX(i, j, 4)] =
                    (u[IDX(i, j, 7)] - 6.0 * u[IDX(i, j, 6)] +
                     12.0 * u[IDX(i, j, 5)] - 10.0 * u[IDX(i, j, 4)] +
                     3.0 * u[IDX(i, j, 3)]) /
                    smr2;
                Du[IDX(i, j, 5)] =
                    (u[IDX(i, j, 8)] - 6.0 * u[IDX(i, j, 7)] +
                     15.0 * u[IDX(i, j, 6)] - 19.0 * u[IDX(i, j, 5)] +
                     12.0 * u[IDX(i, j, 4)] - 3.0 * u[IDX(i, j, 3)]) /
                    smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, j, ke - 3)] =
                    (u[IDX(i, j, ke - 6)] - 6.0 * u[IDX(i, j, ke - 5)] +
                     15.0 * u[IDX(i, j, ke - 4)] - 19.0 * u[IDX(i, j, ke - 3)] +
                     12.0 * u[IDX(i, j, ke - 2)] - 3.0 * u[IDX(i, j, ke - 1)]) /
                    spr1;

                Du[IDX(i, j, ke - 2)] =
                    (u[IDX(i, j, ke - 5)] - 6.0 * u[IDX(i, j, ke - 4)] +
                     12.0 * u[IDX(i, j, ke - 3)] - 10.0 * u[IDX(i, j, ke - 2)] +
                     3.0 * u[IDX(i, j, ke - 1)]) /
                    spr2;

                Du[IDX(i, j, ke - 1)] =
                    (u[IDX(i, j, ke - 4)] - 3.0 * u[IDX(i, j, ke - 3)] +
                     3.0 * u[IDX(i, j, ke - 2)] - u[IDX(i, j, ke - 1)]) /
                    spr3;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Du[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

void ko_pw4_deriv42_x(double *const Du, const double *const u, const double dx,
                      const unsigned int *sz, unsigned bflag) {
    double pre_factor_6_dx = -1.0 / 64.0 / dx;
    double smr3            = 59.0 / 48.0 * 64 * dx;
    double smr2            = 43.0 / 48.0 * 64 * dx;
    double smr1            = 49.0 / 48.0 * 64 * dx;
    double spr3            = smr3;
    double spr2            = smr2;
    double spr1            = smr1;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 4;
    const int jb           = 4;
    const int kb           = 4;
    const int ie           = sz[0] - 4;
    const int je           = sz[1] - 4;
    const int ke           = sz[2] - 4;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                Du[pp]       = pre_factor_6_dx *
                         (-u[pp - 3] + 6.0 * u[pp - 2] - 15.0 * u[pp - 1] +
                          20.0 * u[pp] - 15.0 * u[pp + 1] + 6.0 * u[pp + 2] -
                          u[pp + 3]);
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                Du[IDX(4, j, k)] = (u[IDX(7, j, k)] - 3.0 * u[IDX(6, j, k)] +
                                    3.0 * u[IDX(5, j, k)] - u[IDX(4, j, k)]) /
                                   smr3;
                Du[IDX(5, j, k)] =
                    (u[IDX(8, j, k)] - 6.0 * u[IDX(7, j, k)] +
                     12.0 * u[IDX(6, j, k)] - 10.0 * u[IDX(5, j, k)] +
                     3.0 * u[IDX(4, j, k)]) /
                    smr2;
                Du[IDX(6, j, k)] =
                    (u[IDX(9, j, k)] - 6.0 * u[IDX(8, j, k)] +
                     15.0 * u[IDX(7, j, k)] - 19.0 * u[IDX(6, j, k)] +
                     12.0 * u[IDX(5, j, k)] - 3.0 * u[IDX(4, j, k)]) /
                    smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                Du[IDX(ie - 3, j, k)] =
                    (u[IDX(ie - 6, j, k)] - 6.0 * u[IDX(ie - 5, j, k)] +
                     15.0 * u[IDX(ie - 4, j, k)] - 19.0 * u[IDX(ie - 3, j, k)] +
                     12.0 * u[IDX(ie - 2, j, k)] - 3.0 * u[IDX(ie - 1, j, k)]) /
                    spr1;

                Du[IDX(ie - 2, j, k)] =
                    (u[IDX(ie - 5, j, k)] - 6.0 * u[IDX(ie - 4, j, k)] +
                     12.0 * u[IDX(ie - 3, j, k)] - 10.0 * u[IDX(ie - 2, j, k)] +
                     3.0 * u[IDX(ie - 1, j, k)]) /
                    spr2;

                Du[IDX(ie - 1, j, k)] =
                    (u[IDX(ie - 4, j, k)] - 3.0 * u[IDX(ie - 3, j, k)] +
                     3.0 * u[IDX(ie - 2, j, k)] - u[IDX(ie - 1, j, k)]) /
                    spr3;
            }
        }
    }
}

void ko_pw4_deriv42_y(double *const Du, const double *const u, const double dy,
                      const unsigned int *sz, unsigned bflag) {
    double pre_factor_6_dy = -1.0 / 64.0 / dy;

    double smr3            = 59.0 / 48.0 * 64 * dy;
    double smr2            = 43.0 / 48.0 * 64 * dy;
    double smr1            = 49.0 / 48.0 * 64 * dy;
    double spr3            = smr3;
    double spr2            = smr2;
    double spr1            = smr1;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 4;
    const int jb           = 4;
    const int kb           = 4;
    const int ie           = sz[0] - 4;
    const int je           = sz[1] - 4;
    const int ke           = sz[2] - 4;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                Du[pp]       = pre_factor_6_dy *
                         (-u[pp - 3 * nx] + 6.0 * u[pp - 2 * nx] -
                          15.0 * u[pp - nx] + 20.0 * u[pp] - 15.0 * u[pp + nx] +
                          6.0 * u[pp + 2 * nx] - u[pp + 3 * nx]);
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, 4, k)] = (u[IDX(i, 7, k)] - 3.0 * u[IDX(i, 6, k)] +
                                    3.0 * u[IDX(i, 5, k)] - u[IDX(i, 4, k)]) /
                                   smr3;
                Du[IDX(i, 5, k)] =
                    (u[IDX(i, 8, k)] - 6.0 * u[IDX(i, 7, k)] +
                     12.0 * u[IDX(i, 6, k)] - 10.0 * u[IDX(i, 5, k)] +
                     3.0 * u[IDX(i, 4, k)]) /
                    smr2;
                Du[IDX(i, 6, k)] =
                    (u[IDX(i, 9, k)] - 6.0 * u[IDX(i, 8, k)] +
                     15.0 * u[IDX(i, 7, k)] - 19.0 * u[IDX(i, 6, k)] +
                     12.0 * u[IDX(i, 5, k)] - 3.0 * u[IDX(i, 4, k)]) /
                    smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, je - 3, k)] =
                    (u[IDX(i, je - 6, k)] - 6.0 * u[IDX(i, je - 5, k)] +
                     15.0 * u[IDX(i, je - 4, k)] - 19.0 * u[IDX(i, je - 3, k)] +
                     12.0 * u[IDX(i, je - 2, k)] - 3.0 * u[IDX(i, je - 1, k)]) /
                    spr1;

                Du[IDX(i, je - 2, k)] =
                    (u[IDX(i, je - 5, k)] - 6.0 * u[IDX(i, je - 4, k)] +
                     12.0 * u[IDX(i, je - 3, k)] - 10.0 * u[IDX(i, je - 2, k)] +
                     3.0 * u[IDX(i, je - 1, k)]) /
                    spr2;

                Du[IDX(i, je - 1, k)] =
                    (u[IDX(i, je - 4, k)] - 3.0 * u[IDX(i, je - 3, k)] +
                     3.0 * u[IDX(i, je - 2, k)] - u[IDX(i, je - 1, k)]) /
                    spr3;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Du[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

void ko_pw4_deriv42_z(double *const Du, const double *const u, const double dz,
                      const unsigned int *sz, unsigned bflag) {
    double pre_factor_6_dz = -1.0 / 64.0 / dz;

    double smr3            = 59.0 / 48.0 * 64 * dz;
    double smr2            = 43.0 / 48.0 * 64 * dz;
    double smr1            = 49.0 / 48.0 * 64 * dz;
    double spr3            = smr3;
    double spr2            = smr2;
    double spr1            = smr1;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 4;
    const int jb           = 4;
    const int kb           = 4;
    const int ie           = sz[0] - 4;
    const int je           = sz[1] - 4;
    const int ke           = sz[2] - 4;

    const int n            = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                Du[pp]       = pre_factor_6_dz *
                         (-u[pp - 3 * n] + 6.0 * u[pp - 2 * n] -
                          15.0 * u[pp - n] + 20.0 * u[pp] - 15.0 * u[pp + n] +
                          6.0 * u[pp + 2 * n] - u[pp + 3 * n]);
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, j, 4)] = (u[IDX(i, j, 7)] - 3.0 * u[IDX(i, j, 6)] +
                                    3.0 * u[IDX(i, j, 5)] - u[IDX(i, j, 4)]) /
                                   smr3;
                Du[IDX(i, j, 5)] =
                    (u[IDX(i, j, 8)] - 6.0 * u[IDX(i, j, 7)] +
                     12.0 * u[IDX(i, j, 6)] - 10.0 * u[IDX(i, j, 5)] +
                     3.0 * u[IDX(i, j, 4)]) /
                    smr2;
                Du[IDX(i, j, 6)] =
                    (u[IDX(i, j, 9)] - 6.0 * u[IDX(i, j, 8)] +
                     15.0 * u[IDX(i, j, 7)] - 19.0 * u[IDX(i, j, 6)] +
                     12.0 * u[IDX(i, j, 5)] - 3.0 * u[IDX(i, j, 4)]) /
                    smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, j, ke - 3)] =
                    (u[IDX(i, j, ke - 6)] - 6.0 * u[IDX(i, j, ke - 5)] +
                     15.0 * u[IDX(i, j, ke - 4)] - 19.0 * u[IDX(i, j, ke - 3)] +
                     12.0 * u[IDX(i, j, ke - 2)] - 3.0 * u[IDX(i, j, ke - 1)]) /
                    spr1;

                Du[IDX(i, j, ke - 2)] =
                    (u[IDX(i, j, ke - 5)] - 6.0 * u[IDX(i, j, ke - 4)] +
                     12.0 * u[IDX(i, j, ke - 3)] - 10.0 * u[IDX(i, j, ke - 2)] +
                     3.0 * u[IDX(i, j, ke - 1)]) /
                    spr2;

                Du[IDX(i, j, ke - 1)] =
                    (u[IDX(i, j, ke - 4)] - 3.0 * u[IDX(i, j, ke - 3)] +
                     3.0 * u[IDX(i, j, ke - 2)] - u[IDX(i, j, ke - 1)]) /
                    spr3;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Du[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------
 *
 *
 *
 *----------------------------------------------------------------------*/
void disstvb3_x(double *const Du, const double *const u,
                const double *const lam, const double dx,
                const unsigned int *sz, unsigned bflag) {
    const double pre_factor = -1.0 / 12.0 / dx;

    const int nx            = sz[0];
    const int ny            = sz[1];
    const int nz            = sz[2];
    const int ib            = 3;
    const int jb            = 3;
    const int kb            = 3;
    const int ie            = sz[0] - 3;
    const int je            = sz[1] - 3;
    const int ke            = sz[2] - 3;

    const double smr3       = 59.0 / 48.0 * 64 * dx;
    const double smr2       = 43.0 / 48.0 * 64 * dx;
    const double smr1       = 49.0 / 48.0 * 64 * dx;
    const double spr3       = smr3;
    const double spr2       = smr2;
    const double spr1       = smr1;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib + 1; i < ie - 1; i++) {
                const int pp = IDX(i, j, k);
                Du[pp] =
                    pre_factor *
                    (lam[pp - 2] * u[pp - 2] - 4.0 * lam[pp - 1] * u[pp - 1] +
                     6.0 * lam[pp] * u[pp] - 4.0 * lam[pp + 1] * u[pp + 1] +
                     lam[pp + 2] * u[pp + 2]);
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
            for (int j = jb; j < je; j++) {
                Du[IDX(3, j, k)] = (u[IDX(6, j, k)] - 3.0 * u[IDX(5, j, k)] +
                                    3.0 * u[IDX(4, j, k)] - u[IDX(3, j, k)]) /
                                   smr3;
                Du[IDX(4, j, k)] =
                    (u[IDX(7, j, k)] - 6.0 * u[IDX(6, j, k)] +
                     12.0 * u[IDX(5, j, k)] - 10.0 * u[IDX(4, j, k)] +
                     3.0 * u[IDX(3, j, k)]) /
                    smr2;
                Du[IDX(5, j, k)] =
                    (u[IDX(8, j, k)] - 6.0 * u[IDX(7, j, k)] +
                     15.0 * u[IDX(6, j, k)] - 19.0 * u[IDX(5, j, k)] +
                     12.0 * u[IDX(4, j, k)] - 3.0 * u[IDX(3, j, k)]) /
                    smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
            for (int j = jb; j < je; j++) {
                Du[IDX(ie - 3, j, k)] =
                    (u[IDX(ie - 6, j, k)] - 6.0 * u[IDX(ie - 5, j, k)] +
                     15.0 * u[IDX(ie - 4, j, k)] - 19.0 * u[IDX(ie - 3, j, k)] +
                     12.0 * u[IDX(ie - 2, j, k)] - 3.0 * u[IDX(ie - 1, j, k)]) /
                    spr1;

                Du[IDX(ie - 2, j, k)] =
                    (u[IDX(ie - 5, j, k)] - 6.0 * u[IDX(ie - 4, j, k)] +
                     12.0 * u[IDX(ie - 3, j, k)] - 10.0 * u[IDX(ie - 2, j, k)] +
                     3.0 * u[IDX(ie - 1, j, k)]) /
                    spr2;

                Du[IDX(ie - 1, j, k)] =
                    (u[IDX(ie - 4, j, k)] - 3.0 * u[IDX(ie - 3, j, k)] +
                     3.0 * u[IDX(ie - 2, j, k)] - u[IDX(ie - 1, j, k)]) /
                    spr3;
            }
        }
    }
}

/*----------------------------------------------------------------------
 *
 *
 *
 *----------------------------------------------------------------------*/
void disstvb3_y(double *const Du, const double *const u,
                const double *const lam, const double dy,
                const unsigned int *sz, unsigned bflag) {
    const double pre_factor = -1.0 / 12.0 / dy;

    double smr3             = 59.0 / 48.0 * 64 * dy;
    double smr2             = 43.0 / 48.0 * 64 * dy;
    double smr1             = 49.0 / 48.0 * 64 * dy;
    double spr3             = smr3;
    double spr2             = smr2;
    double spr1             = smr1;

    const int nx            = sz[0];
    const int ny            = sz[1];
    const int nz            = sz[2];
    const int ib            = 3;
    const int jb            = 3;
    const int kb            = 3;
    const int ie            = sz[0] - 3;
    const int je            = sz[1] - 3;
    const int ke            = sz[2] - 3;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
            for (int j = jb + 1; j < je - 1; j++) {
                const int pp = IDX(i, j, k);
                Du[pp]       = pre_factor * (lam[pp - 2 * nx] * u[pp - 2 * nx] -
                                       4.0 * lam[pp - nx] * u[pp - nx] +
                                       6.0 * lam[pp] * u[pp] -
                                       4.0 * lam[pp + nx] * u[pp + nx] +
                                       lam[pp + 2 * nx] * u[pp + 2 * nx]);
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, 3, k)] = (u[IDX(i, 6, k)] - 3.0 * u[IDX(i, 5, k)] +
                                    3.0 * u[IDX(i, 4, k)] - u[IDX(i, 3, k)]) /
                                   smr3;
                Du[IDX(i, 4, k)] =
                    (u[IDX(i, 7, k)] - 6.0 * u[IDX(i, 6, k)] +
                     12.0 * u[IDX(i, 5, k)] - 10.0 * u[IDX(i, 4, k)] +
                     3.0 * u[IDX(i, 3, k)]) /
                    smr2;
                Du[IDX(i, 5, k)] =
                    (u[IDX(i, 8, k)] - 6.0 * u[IDX(i, 7, k)] +
                     15.0 * u[IDX(i, 6, k)] - 19.0 * u[IDX(i, 5, k)] +
                     12.0 * u[IDX(i, 4, k)] - 3.0 * u[IDX(i, 3, k)]) /
                    smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, je - 3, k)] =
                    (u[IDX(i, je - 6, k)] - 6.0 * u[IDX(i, je - 5, k)] +
                     15.0 * u[IDX(i, je - 4, k)] - 19.0 * u[IDX(i, je - 3, k)] +
                     12.0 * u[IDX(i, je - 2, k)] - 3.0 * u[IDX(i, je - 1, k)]) /
                    spr1;

                Du[IDX(i, je - 2, k)] =
                    (u[IDX(i, je - 5, k)] - 6.0 * u[IDX(i, je - 4, k)] +
                     12.0 * u[IDX(i, je - 3, k)] - 10.0 * u[IDX(i, je - 2, k)] +
                     3.0 * u[IDX(i, je - 1, k)]) /
                    spr2;

                Du[IDX(i, je - 1, k)] =
                    (u[IDX(i, je - 4, k)] - 3.0 * u[IDX(i, je - 3, k)] +
                     3.0 * u[IDX(i, je - 2, k)] - u[IDX(i, je - 1, k)]) /
                    spr3;
            }
        }
    }
}

/*----------------------------------------------------------------------
 *
 *
 *
 *----------------------------------------------------------------------*/
void disstvb3_z(double *const Du, const double *const u,
                const double *const lam, const double dz, const unsigned *sz,
                unsigned bflag) {
    const double pre_factor = -1.0 / 12.0 / dz;

    double smr3             = 59.0 / 48.0 * 64 * dz;
    double smr2             = 43.0 / 48.0 * 64 * dz;
    double smr1             = 49.0 / 48.0 * 64 * dz;
    double spr3             = smr3;
    double spr2             = smr2;
    double spr1             = smr1;

    const int nx            = sz[0];
    const int ny            = sz[1];
    const int nz            = sz[2];
    const int ib            = 3;
    const int jb            = 3;
    const int kb            = 3;
    const int ie            = sz[0] - 3;
    const int je            = sz[1] - 3;
    const int ke            = sz[2] - 3;

    const int n             = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
            for (int k = kb + 1; k < ke - 1; k++) {
                const int pp = IDX(i, j, k);
                Du[pp]       = pre_factor * (lam[pp - 2 * n] * u[pp - 2 * n] -
                                       4.0 * lam[pp - n] * u[pp - n] +
                                       6.0 * lam[pp] * u[pp] -
                                       4.0 * lam[pp + n] * u[pp + n] +
                                       lam[pp + 2 * n] * u[pp + 2 * n]);
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, j, 3)] = (u[IDX(i, j, 6)] - 3.0 * u[IDX(i, j, 5)] +
                                    3.0 * u[IDX(i, j, 4)] - u[IDX(i, j, 3)]) /
                                   smr3;
                Du[IDX(i, j, 4)] =
                    (u[IDX(i, j, 7)] - 6.0 * u[IDX(i, j, 6)] +
                     12.0 * u[IDX(i, j, 5)] - 10.0 * u[IDX(i, j, 4)] +
                     3.0 * u[IDX(i, j, 3)]) /
                    smr2;
                Du[IDX(i, j, 5)] =
                    (u[IDX(i, j, 8)] - 6.0 * u[IDX(i, j, 7)] +
                     15.0 * u[IDX(i, j, 6)] - 19.0 * u[IDX(i, j, 5)] +
                     12.0 * u[IDX(i, j, 4)] - 3.0 * u[IDX(i, j, 3)]) /
                    smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, j, ke - 3)] =
                    (u[IDX(i, j, ke - 6)] - 6.0 * u[IDX(i, j, ke - 5)] +
                     15.0 * u[IDX(i, j, ke - 4)] - 19.0 * u[IDX(i, j, ke - 3)] +
                     12.0 * u[IDX(i, j, ke - 2)] - 3.0 * u[IDX(i, j, ke - 1)]) /
                    spr1;

                Du[IDX(i, j, ke - 2)] =
                    (u[IDX(i, j, ke - 5)] - 6.0 * u[IDX(i, j, ke - 4)] +
                     12.0 * u[IDX(i, j, ke - 3)] - 10.0 * u[IDX(i, j, ke - 2)] +
                     3.0 * u[IDX(i, j, ke - 1)]) /
                    spr2;

                Du[IDX(i, j, ke - 1)] =
                    (u[IDX(i, j, ke - 4)] - 3.0 * u[IDX(i, j, ke - 3)] +
                     3.0 * u[IDX(i, j, ke - 2)] - u[IDX(i, j, ke - 1)]) /
                    spr3;
            }
        }
    }
}

/*----------------------------------------------------------------------
 *
 *
 *
 *----------------------------------------------------------------------*/
void disstvb5_x(double *const Du, const double *const u,
                const double *const lam, const double dx,
                const unsigned int *sz, unsigned bflag) {
    double pre_factor_6_dx = 2.0 / 75.0 / dx;

    double smr3            = 59.0 / 48.0 * 64 * dx;
    double smr2            = 43.0 / 48.0 * 64 * dx;
    double smr1            = 49.0 / 48.0 * 64 * dx;
    double spr3            = smr3;
    double spr2            = smr2;
    double spr1            = smr1;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 3;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 3;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            int pp = IDX(ib, j, k);
            Du[pp] = (lam[pp + 3] * u[pp + 3] - 6.0 * lam[pp + 2] * u[pp + 2] +
                      15.0 * lam[pp + 1] * u[pp + 1] - 19.0 * lam[pp] * u[pp] +
                      12.0 * lam[pp - 1] * u[pp - 1] -
                      3.0 * lam[pp - 2] * u[pp - 2]) /
                     smr1;

            for (int i = ib + 1; i < ie - 1; i++) {
                pp     = IDX(i, j, k);
                Du[pp] = pre_factor_6_dx *
                         (std::max(lam[pp + 3], lam[pp + 2]) *
                              (u[pp + 3] - u[pp + 2]) -
                          5.0 * std::max(lam[pp + 2], lam[pp + 1]) *
                              (u[pp + 2] - u[pp + 1]) +
                          10.0 * std::max(lam[pp + 1], lam[pp]) *
                              (u[pp + 1] - u[pp]) -
                          10.0 * std::max(lam[pp], lam[pp - 1]) *
                              (u[pp] - u[pp - 1]) +
                          5.0 * std::max(lam[pp - 1], lam[pp - 2]) *
                              (u[pp - 1] - u[pp - 2]) -
                          std::max(lam[pp - 2], lam[pp - 3]) *
                              (u[pp - 2] - u[pp - 3]));
            }

            pp     = IDX(ie - 1, j, k);
            Du[pp] = (lam[pp - 4] * u[pp - 4] - 6.0 * lam[pp - 3] * u[pp - 3] +
                      15.0 * lam[pp - 2] * u[pp - 2] -
                      19.0 * lam[pp - 1] * u[pp - 1] + 12.0 * lam[pp] * u[pp] -
                      3.0 * lam[pp + 1] * u[pp + 1]) /
                     spr1;
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
            for (int j = jb; j < je; j++) {
                Du[IDX(3, j, k)] = (u[IDX(6, j, k)] - 3.0 * u[IDX(5, j, k)] +
                                    3.0 * u[IDX(4, j, k)] - u[IDX(3, j, k)]) /
                                   smr3;
                Du[IDX(4, j, k)] =
                    (u[IDX(7, j, k)] - 6.0 * u[IDX(6, j, k)] +
                     12.0 * u[IDX(5, j, k)] - 10.0 * u[IDX(4, j, k)] +
                     3.0 * u[IDX(3, j, k)]) /
                    smr2;
                Du[IDX(5, j, k)] =
                    (u[IDX(8, j, k)] - 6.0 * u[IDX(7, j, k)] +
                     15.0 * u[IDX(6, j, k)] - 19.0 * u[IDX(5, j, k)] +
                     12.0 * u[IDX(4, j, k)] - 3.0 * u[IDX(3, j, k)]) /
                    smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
            for (int j = jb; j < je; j++) {
                Du[IDX(ie - 3, j, k)] =
                    (u[IDX(ie - 6, j, k)] - 6.0 * u[IDX(ie - 5, j, k)] +
                     15.0 * u[IDX(ie - 4, j, k)] - 19.0 * u[IDX(ie - 3, j, k)] +
                     12.0 * u[IDX(ie - 2, j, k)] - 3.0 * u[IDX(ie - 1, j, k)]) /
                    spr1;

                Du[IDX(ie - 2, j, k)] =
                    (u[IDX(ie - 5, j, k)] - 6.0 * u[IDX(ie - 4, j, k)] +
                     12.0 * u[IDX(ie - 3, j, k)] - 10.0 * u[IDX(ie - 2, j, k)] +
                     3.0 * u[IDX(ie - 1, j, k)]) /
                    spr2;

                Du[IDX(ie - 1, j, k)] =
                    (u[IDX(ie - 4, j, k)] - 3.0 * u[IDX(ie - 3, j, k)] +
                     3.0 * u[IDX(ie - 2, j, k)] - u[IDX(ie - 1, j, k)]) /
                    spr3;
            }
        }
    }
}

/*----------------------------------------------------------------------
 *
 *
 *
 *----------------------------------------------------------------------*/
void disstvb5_y(double *const Du, const double *const u,
                const double *const lam, const double dy,
                const unsigned int *sz, unsigned bflag) {
    double pre_factor_6_dy = 2.0 / 75.0 / dy;

    double smr3            = 59.0 / 48.0 * 64 * dy;
    double smr2            = 43.0 / 48.0 * 64 * dy;
    double smr1            = 49.0 / 48.0 * 64 * dy;
    double spr3            = smr3;
    double spr2            = smr2;
    double spr1            = smr1;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 3;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 3;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
            int pp = IDX(i, jb, k);

            Du[pp] =
                (lam[pp + 3 * nx] * u[pp + 3 * nx] -
                 6.0 * lam[pp + 2 * nx] * u[pp + 2 * nx] +
                 15.0 * lam[pp + nx] * u[pp + nx] - 19.0 * lam[pp] * u[pp] +
                 12.0 * lam[pp - nx] * u[pp - nx] -
                 3.0 * lam[pp - 2 * nx] * u[pp - 2 * nx]) /
                smr1;

            for (int j = jb + 1; j < je - 1; j++) {
                pp     = IDX(i, j, k);
                Du[pp] = pre_factor_6_dy *
                         (std::max(lam[pp + 3 * nx], lam[pp + 2 * nx]) *
                              (u[pp + 3 * nx] - u[pp + 2 * nx]) -
                          5.0 * std::max(lam[pp + 2 * nx], lam[pp + nx]) *
                              (u[pp + 2 * nx] - u[pp + nx]) +
                          10.0 * std::max(lam[pp + nx], lam[pp]) *
                              (u[pp + nx] - u[pp]) -
                          10.0 * std::max(lam[pp], lam[pp - nx]) *
                              (u[pp] - u[pp - nx]) +
                          5.0 * std::max(lam[pp - nx], lam[pp - 2 * nx]) *
                              (u[pp - nx] - u[pp - 2 * nx]) -
                          std::max(lam[pp - 2 * nx], lam[pp - 3 * nx]) *
                              (u[pp - 2 * nx] - u[pp - 3 * nx]));
            }

            pp = IDX(i, je - 1, k);
            Du[pp] =
                (lam[pp - 4 * nx] * u[pp - 4 * nx] -
                 6.0 * lam[pp - 3 * nx] * u[pp - 3 * nx] +
                 15.0 * lam[pp - 2 * nx] * u[pp - 2 * nx] -
                 19.0 * lam[pp - nx] * u[pp - nx] + 12.0 * lam[pp] * u[pp] -
                 3.0 * lam[pp + nx] * u[pp + nx]) /
                spr1;
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, 3, k)] = (u[IDX(i, 6, k)] - 3.0 * u[IDX(i, 5, k)] +
                                    3.0 * u[IDX(i, 4, k)] - u[IDX(i, 3, k)]) /
                                   smr3;
                Du[IDX(i, 4, k)] =
                    (u[IDX(i, 7, k)] - 6.0 * u[IDX(i, 6, k)] +
                     12.0 * u[IDX(i, 5, k)] - 10.0 * u[IDX(i, 4, k)] +
                     3.0 * u[IDX(i, 3, k)]) /
                    smr2;
                Du[IDX(i, 5, k)] =
                    (u[IDX(i, 8, k)] - 6.0 * u[IDX(i, 7, k)] +
                     15.0 * u[IDX(i, 6, k)] - 19.0 * u[IDX(i, 5, k)] +
                     12.0 * u[IDX(i, 4, k)] - 3.0 * u[IDX(i, 3, k)]) /
                    smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, je - 3, k)] =
                    (u[IDX(i, je - 6, k)] - 6.0 * u[IDX(i, je - 5, k)] +
                     15.0 * u[IDX(i, je - 4, k)] - 19.0 * u[IDX(i, je - 3, k)] +
                     12.0 * u[IDX(i, je - 2, k)] - 3.0 * u[IDX(i, je - 1, k)]) /
                    spr1;

                Du[IDX(i, je - 2, k)] =
                    (u[IDX(i, je - 5, k)] - 6.0 * u[IDX(i, je - 4, k)] +
                     12.0 * u[IDX(i, je - 3, k)] - 10.0 * u[IDX(i, je - 2, k)] +
                     3.0 * u[IDX(i, je - 1, k)]) /
                    spr2;

                Du[IDX(i, je - 1, k)] =
                    (u[IDX(i, je - 4, k)] - 3.0 * u[IDX(i, je - 3, k)] +
                     3.0 * u[IDX(i, je - 2, k)] - u[IDX(i, je - 1, k)]) /
                    spr3;
            }
        }
    }
}

/*----------------------------------------------------------------------
 *
 *
 *
 *----------------------------------------------------------------------*/

void disstvb5_z(double *const Du, const double *const u,
                const double *const lam, const double dz, const unsigned *sz,
                unsigned bflag) {
    double pre_factor_6_dz = -1.0 / 64.0 / dz;

    double smr3            = 59.0 / 48.0 * 64 * dz;
    double smr2            = 43.0 / 48.0 * 64 * dz;
    double smr1            = 49.0 / 48.0 * 64 * dz;
    double spr3            = smr3;
    double spr2            = smr2;
    double spr1            = smr1;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 3;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 3;

    const int n            = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
            int pp = IDX(i, j, kb);
            Du[pp] = (lam[pp + 3 * n] * u[pp + 3 * n] -
                      6.0 * lam[pp + 2 * n] * u[pp + 2 * n] +
                      15.0 * lam[pp + n] * u[pp + n] - 19.0 * lam[pp] * u[pp] +
                      12.0 * lam[pp - n] * u[pp - n] -
                      3.0 * lam[pp - 2 * n] * u[pp - 2 * n]) /
                     smr1;

            for (int k = kb + 1; k < ke - 1; k++) {
                pp     = IDX(i, j, k);
                Du[pp] = pre_factor_6_dz *
                         (std::max(lam[pp + 3 * n], lam[pp + 2 * n]) *
                              (u[pp + 3 * n] - u[pp + 2 * n]) -
                          5.0 * std::max(lam[pp + 2 * n], lam[pp + n]) *
                              (u[pp + 2 * n] - u[pp + n]) +
                          10.0 * std::max(lam[pp + n], lam[pp]) *
                              (u[pp + n] - u[pp]) -
                          10.0 * std::max(lam[pp], lam[pp - n]) *
                              (u[pp] - u[pp - n]) +
                          5.0 * std::max(lam[pp - n], lam[pp - 2 * n]) *
                              (u[pp - n] - u[pp - 2 * n]) -
                          std::max(lam[pp - 2 * n], lam[pp - 3 * n]) *
                              (u[pp - 2 * n] - u[pp - 3 * n]));
            }

            pp     = IDX(i, j, ke - 1);
            Du[pp] = (lam[pp - 4 * n] * u[pp - 4 * n] -
                      6.0 * lam[pp - 3 * n] * u[pp - 3 * n] +
                      15.0 * lam[pp - 2 * n] * u[pp - 2 * n] -
                      19.0 * lam[pp - n] * u[pp - n] + 12.0 * lam[pp] * u[pp] -
                      3.0 * lam[pp + n] * u[pp + n]) /
                     spr1;
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, j, 3)] = (u[IDX(i, j, 6)] - 3.0 * u[IDX(i, j, 5)] +
                                    3.0 * u[IDX(i, j, 4)] - u[IDX(i, j, 3)]) /
                                   smr3;
                Du[IDX(i, j, 4)] =
                    (u[IDX(i, j, 7)] - 6.0 * u[IDX(i, j, 6)] +
                     12.0 * u[IDX(i, j, 5)] - 10.0 * u[IDX(i, j, 4)] +
                     3.0 * u[IDX(i, j, 3)]) /
                    smr2;
                Du[IDX(i, j, 5)] =
                    (u[IDX(i, j, 8)] - 6.0 * u[IDX(i, j, 7)] +
                     15.0 * u[IDX(i, j, 6)] - 19.0 * u[IDX(i, j, 5)] +
                     12.0 * u[IDX(i, j, 4)] - 3.0 * u[IDX(i, j, 3)]) /
                    smr1;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                Du[IDX(i, j, ke - 3)] =
                    (u[IDX(i, j, ke - 6)] - 6.0 * u[IDX(i, j, ke - 5)] +
                     15.0 * u[IDX(i, j, ke - 4)] - 19.0 * u[IDX(i, j, ke - 3)] +
                     12.0 * u[IDX(i, j, ke - 2)] - 3.0 * u[IDX(i, j, ke - 1)]) /
                    spr1;

                Du[IDX(i, j, ke - 2)] =
                    (u[IDX(i, j, ke - 5)] - 6.0 * u[IDX(i, j, ke - 4)] +
                     12.0 * u[IDX(i, j, ke - 3)] - 10.0 * u[IDX(i, j, ke - 2)] +
                     3.0 * u[IDX(i, j, ke - 1)]) /
                    spr2;

                Du[IDX(i, j, ke - 1)] =
                    (u[IDX(i, j, ke - 4)] - 3.0 * u[IDX(i, j, ke - 3)] +
                     3.0 * u[IDX(i, j, ke - 2)] - u[IDX(i, j, ke - 1)]) /
                    spr3;
            }
        }
    }
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv644_x(double *const Dxu, const double *const u, const double dx,
                const unsigned int *sz, unsigned bflag) {
    const double idx       = 1.0 / dx;
    const double idx_by_12 = idx / 12.0;
    const double idx_by_60 = idx / 60.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 0;
    const int kb           = 0;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 0;
    const int ke           = sz[2] - 0;

    const int n            = 1;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                Dxu[pp] = (-u[pp - 3] + 9.0 * u[pp - 2] - 45.0 * u[pp - 1] +
                           45.0 * u[pp + 1] - 9.0 * u[pp + 2] + u[pp + 3]) *
                          idx_by_60;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
            for (int j = jb; j < je; j++) {
                Dxu[IDX(3, j, k)] =
                    (-25.0 * u[IDX(3, j, k)] + 48.0 * u[IDX(4, j, k)] -
                     36.0 * u[IDX(5, j, k)] + 16.0 * u[IDX(6, j, k)] -
                     3.0 * u[IDX(7, j, k)]) *
                    idx_by_12;

                Dxu[IDX(4, j, k)] =
                    (-3.0 * u[IDX(3, j, k)] - 10.0 * u[IDX(4, j, k)] +
                     18.0 * u[IDX(5, j, k)] - 6.0 * u[IDX(6, j, k)] +
                     u[IDX(7, j, k)]) *
                    idx_by_12;

                Dxu[IDX(5, j, k)] = (+u[IDX(3, j, k)] - 8.0 * u[IDX(4, j, k)] +
                                     8.0 * u[IDX(6, j, k)] - u[IDX(7, j, k)]) *
                                    idx_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
            for (int j = jb; j < je; j++) {
                Dxu[IDX(ie - 3, j, k)] =
                    (+u[IDX(ie - 5, j, k)] - 8.0 * u[IDX(ie - 4, j, k)] +
                     8.0 * u[IDX(ie - 2, j, k)] - u[IDX(ie - 1, j, k)]) *
                    idx_by_12;

                Dxu[IDX(ie - 2, j, k)] =
                    (-u[IDX(ie - 5, j, k)] + 6.0 * u[IDX(ie - 4, j, k)] -
                     18.0 * u[IDX(ie - 3, j, k)] + 10.0 * u[IDX(ie - 2, j, k)] +
                     3.0 * u[IDX(ie - 1, j, k)]) *
                    idx_by_12;

                Dxu[IDX(ie - 1, j, k)] =
                    (3.0 * u[IDX(ie - 5, j, k)] - 16.0 * u[IDX(ie - 4, j, k)] +
                     36.0 * u[IDX(ie - 3, j, k)] - 48.0 * u[IDX(ie - 2, j, k)] +
                     25.0 * u[IDX(ie - 1, j, k)]) *
                    idx_by_12;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (isnan(Dxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv644_y(double *const Dyu, const double *const u, const double dy,
                const unsigned int *sz, unsigned bflag) {
    const double idy       = 1.0 / dy;
    const double idy_by_12 = idy / 12.0;
    const double idy_by_60 = idy / 60.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 0;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 0;

    const int n            = nx;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                Dyu[pp]      = (-u[pp - 3 * nx] + 9.0 * u[pp - 2 * nx] -
                           45.0 * u[pp - nx] + 45.0 * u[pp + nx] -
                           9.0 * u[pp + 2 * nx] + u[pp + 3 * nx]) *
                          idy_by_60;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dyu[IDX(i, 3, k)] =
                    (-25.0 * u[IDX(i, 3, k)] + 48.0 * u[IDX(i, 4, k)] -
                     36.0 * u[IDX(i, 5, k)] + 16.0 * u[IDX(i, 6, k)] -
                     3.0 * u[IDX(i, 7, k)]) *
                    idy_by_12;

                Dyu[IDX(i, 4, k)] =
                    (-3.0 * u[IDX(i, 3, k)] - 10.0 * u[IDX(i, 4, k)] +
                     18.0 * u[IDX(i, 5, k)] - 6.0 * u[IDX(i, 6, k)] +
                     u[IDX(i, 7, k)]) *
                    idy_by_12;

                Dyu[IDX(i, 5, k)] = (u[IDX(i, 3, k)] - 8.0 * u[IDX(i, 4, k)] +
                                     8.0 * u[IDX(i, 6, k)] - u[IDX(i, 7, k)]) *
                                    idy_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dyu[IDX(i, je - 3, k)] =
                    (u[IDX(i, je - 5, k)] - 8.0 * u[IDX(i, je - 4, k)] +
                     8.0 * u[IDX(i, je - 2, k)] - u[IDX(i, je - 1, k)]) *
                    idy_by_12;

                Dyu[IDX(i, je - 2, k)] =
                    (-u[IDX(i, je - 5, k)] + 6.0 * u[IDX(i, je - 4, k)] -
                     18.0 * u[IDX(i, je - 3, k)] + 10.0 * u[IDX(i, je - 2, k)] +
                     3.0 * u[IDX(i, je - 1, k)]) *
                    idy_by_12;

                Dyu[IDX(i, je - 1, k)] =
                    (+3.0 * u[IDX(i, je - 5, k)] - 16.0 * u[IDX(i, je - 4, k)] +
                     36.0 * u[IDX(i, je - 3, k)] - 48.0 * u[IDX(i, je - 2, k)] +
                     25.0 * u[IDX(i, je - 1, k)]) *
                    idy_by_12;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv644_z(double *const Dzu, const double *const u, const double dz,
                const unsigned int *sz, unsigned bflag) {
    const double idz       = 1.0 / dz;
    const double idz_by_12 = idz / 12.0;
    const double idz_by_60 = idz / 60.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 3;
    const int jb           = 3;
    const int kb           = 3;
    const int ie           = sz[0] - 3;
    const int je           = sz[1] - 3;
    const int ke           = sz[2] - 3;

    const int n            = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                Dzu[pp] =
                    (-u[pp - 3 * n] + 9.0 * u[pp - 2 * n] - 45.0 * u[pp - n] +
                     45.0 * u[pp + n] - 9.0 * u[pp + 2 * n] + u[pp + 3 * n]) *
                    idz_by_60;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dzu[IDX(i, j, 3)] =
                    (-25.0 * u[IDX(i, j, 3)] + 48.0 * u[IDX(i, j, 4)] -
                     36.0 * u[IDX(i, j, 5)] + 16.0 * u[IDX(i, j, 6)] -
                     3.0 * u[IDX(i, j, 7)]) *
                    idz_by_12;

                Dzu[IDX(i, j, 4)] =
                    (-3.0 * u[IDX(i, j, 3)] - 10.0 * u[IDX(i, j, 4)] +
                     18.0 * u[IDX(i, j, 5)] - 6.0 * u[IDX(i, j, 6)] +
                     u[IDX(i, j, 7)]) *
                    idz_by_12;

                Dzu[IDX(i, j, 5)] = (u[IDX(i, j, 3)] - 8.0 * u[IDX(i, j, 4)] +
                                     8.0 * u[IDX(i, j, 6)] - u[IDX(i, j, 7)]) *
                                    idz_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dzu[IDX(i, j, ke - 3)] =
                    (u[IDX(i, j, ke - 5)] - 8.0 * u[IDX(i, j, ke - 4)] +
                     8.0 * u[IDX(i, j, ke - 2)] - u[IDX(i, j, ke - 1)]) *
                    idz_by_12;

                Dzu[IDX(i, j, ke - 2)] =
                    (-u[IDX(i, j, ke - 5)] + 6.0 * u[IDX(i, j, ke - 4)] -
                     18.0 * u[IDX(i, j, ke - 3)] + 10.0 * u[IDX(i, j, ke - 2)] +
                     3.0 * u[IDX(i, j, ke - 1)]) *
                    idz_by_12;

                Dzu[IDX(i, j, ke - 1)] =
                    (3.0 * u[IDX(i, j, ke - 5)] - 16.0 * u[IDX(i, j, ke - 4)] +
                     36.0 * u[IDX(i, j, ke - 3)] - 48.0 * u[IDX(i, j, ke - 2)] +
                     25.0 * u[IDX(i, j, ke - 1)]) *
                    idz_by_12;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv644_x_pw4(double *const Dxu, const double *const u, const double dx,
                    const unsigned int *sz, unsigned bflag) {
    const double idx       = 1.0 / dx;
    const double idx_by_12 = idx / 12.0;
    const double idx_by_60 = idx / 60.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 4;
    const int jb           = 0;
    const int kb           = 0;
    const int ie           = sz[0] - 4;
    const int je           = sz[1] - 0;
    const int ke           = sz[2] - 0;

    const int n            = 1;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                Dxu[pp] = (-u[pp - 3] + 9.0 * u[pp - 2] - 45.0 * u[pp - 1] +
                           45.0 * u[pp + 1] - 9.0 * u[pp + 2] + u[pp + 3]) *
                          idx_by_60;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
            for (int j = jb; j < je; j++) {
                Dxu[IDX(4, j, k)] =
                    (-25.0 * u[IDX(4, j, k)] + 48.0 * u[IDX(5, j, k)] -
                     36.0 * u[IDX(6, j, k)] + 16.0 * u[IDX(7, j, k)] -
                     3.0 * u[IDX(8, j, k)]) *
                    idx_by_12;

                Dxu[IDX(5, j, k)] =
                    (-3.0 * u[IDX(4, j, k)] - 10.0 * u[IDX(5, j, k)] +
                     18.0 * u[IDX(6, j, k)] - 6.0 * u[IDX(7, j, k)] +
                     u[IDX(8, j, k)]) *
                    idx_by_12;

                Dxu[IDX(6, j, k)] = (+u[IDX(4, j, k)] - 8.0 * u[IDX(5, j, k)] +
                                     8.0 * u[IDX(7, j, k)] - u[IDX(8, j, k)]) *
                                    idx_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
            for (int j = jb; j < je; j++) {
                Dxu[IDX(ie - 3, j, k)] =
                    (+u[IDX(ie - 5, j, k)] - 8.0 * u[IDX(ie - 4, j, k)] +
                     8.0 * u[IDX(ie - 2, j, k)] - u[IDX(ie - 1, j, k)]) *
                    idx_by_12;

                Dxu[IDX(ie - 2, j, k)] =
                    (-u[IDX(ie - 5, j, k)] + 6.0 * u[IDX(ie - 4, j, k)] -
                     18.0 * u[IDX(ie - 3, j, k)] + 10.0 * u[IDX(ie - 2, j, k)] +
                     3.0 * u[IDX(ie - 1, j, k)]) *
                    idx_by_12;

                Dxu[IDX(ie - 1, j, k)] =
                    (3.0 * u[IDX(ie - 5, j, k)] - 16.0 * u[IDX(ie - 4, j, k)] +
                     36.0 * u[IDX(ie - 3, j, k)] - 48.0 * u[IDX(ie - 2, j, k)] +
                     25.0 * u[IDX(ie - 1, j, k)]) *
                    idx_by_12;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (isnan(Dxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv644_y_pw4(double *const Dyu, const double *const u, const double dy,
                    const unsigned int *sz, unsigned bflag) {
    const double idy       = 1.0 / dy;
    const double idy_by_12 = idy / 12.0;
    const double idy_by_60 = idy / 60.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 4;
    const int jb           = 4;
    const int kb           = 0;
    const int ie           = sz[0] - 4;
    const int je           = sz[1] - 4;
    const int ke           = sz[2] - 0;

    const int n            = nx;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                Dyu[pp]      = (-u[pp - 3 * nx] + 9.0 * u[pp - 2 * nx] -
                           45.0 * u[pp - nx] + 45.0 * u[pp + nx] -
                           9.0 * u[pp + 2 * nx] + u[pp + 3 * nx]) *
                          idy_by_60;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dyu[IDX(i, 4, k)] =
                    (-25.0 * u[IDX(i, 4, k)] + 48.0 * u[IDX(i, 5, k)] -
                     36.0 * u[IDX(i, 6, k)] + 16.0 * u[IDX(i, 7, k)] -
                     3.0 * u[IDX(i, 8, k)]) *
                    idy_by_12;

                Dyu[IDX(i, 5, k)] =
                    (-3.0 * u[IDX(i, 4, k)] - 10.0 * u[IDX(i, 5, k)] +
                     18.0 * u[IDX(i, 6, k)] - 6.0 * u[IDX(i, 7, k)] +
                     u[IDX(i, 8, k)]) *
                    idy_by_12;

                Dyu[IDX(i, 6, k)] = (u[IDX(i, 4, k)] - 8.0 * u[IDX(i, 5, k)] +
                                     8.0 * u[IDX(i, 7, k)] - u[IDX(i, 8, k)]) *
                                    idy_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dyu[IDX(i, je - 3, k)] =
                    (u[IDX(i, je - 5, k)] - 8.0 * u[IDX(i, je - 4, k)] +
                     8.0 * u[IDX(i, je - 2, k)] - u[IDX(i, je - 1, k)]) *
                    idy_by_12;

                Dyu[IDX(i, je - 2, k)] =
                    (-u[IDX(i, je - 5, k)] + 6.0 * u[IDX(i, je - 4, k)] -
                     18.0 * u[IDX(i, je - 3, k)] + 10.0 * u[IDX(i, je - 2, k)] +
                     3.0 * u[IDX(i, je - 1, k)]) *
                    idy_by_12;

                Dyu[IDX(i, je - 1, k)] =
                    (+3.0 * u[IDX(i, je - 5, k)] - 16.0 * u[IDX(i, je - 4, k)] +
                     36.0 * u[IDX(i, je - 3, k)] - 48.0 * u[IDX(i, je - 2, k)] +
                     25.0 * u[IDX(i, je - 1, k)]) *
                    idy_by_12;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv644_z_pw4(double *const Dzu, const double *const u, const double dz,
                    const unsigned int *sz, unsigned bflag) {
    const double idz       = 1.0 / dz;
    const double idz_by_12 = idz / 12.0;
    const double idz_by_60 = idz / 60.0;

    const int nx           = sz[0];
    const int ny           = sz[1];
    const int nz           = sz[2];
    const int ib           = 4;
    const int jb           = 4;
    const int kb           = 4;
    const int ie           = sz[0] - 4;
    const int je           = sz[1] - 4;
    const int ke           = sz[2] - 4;

    const int n            = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                Dzu[pp] =
                    (-u[pp - 3 * n] + 9.0 * u[pp - 2 * n] - 45.0 * u[pp - n] +
                     45.0 * u[pp + n] - 9.0 * u[pp + 2 * n] + u[pp + 3 * n]) *
                    idz_by_60;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dzu[IDX(i, j, 4)] =
                    (-25.0 * u[IDX(i, j, 4)] + 48.0 * u[IDX(i, j, 5)] -
                     36.0 * u[IDX(i, j, 6)] + 16.0 * u[IDX(i, j, 7)] -
                     3.0 * u[IDX(i, j, 8)]) *
                    idz_by_12;

                Dzu[IDX(i, j, 5)] =
                    (-3.0 * u[IDX(i, j, 4)] - 10.0 * u[IDX(i, j, 5)] +
                     18.0 * u[IDX(i, j, 6)] - 6.0 * u[IDX(i, j, 7)] +
                     u[IDX(i, j, 8)]) *
                    idz_by_12;

                Dzu[IDX(i, j, 6)] = (u[IDX(i, j, 4)] - 8.0 * u[IDX(i, j, 5)] +
                                     8.0 * u[IDX(i, j, 7)] - u[IDX(i, j, 8)]) *
                                    idz_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                Dzu[IDX(i, j, ke - 3)] =
                    (u[IDX(i, j, ke - 5)] - 8.0 * u[IDX(i, j, ke - 4)] +
                     8.0 * u[IDX(i, j, ke - 2)] - u[IDX(i, j, ke - 1)]) *
                    idz_by_12;

                Dzu[IDX(i, j, ke - 2)] =
                    (-u[IDX(i, j, ke - 5)] + 6.0 * u[IDX(i, j, ke - 4)] -
                     18.0 * u[IDX(i, j, ke - 3)] + 10.0 * u[IDX(i, j, ke - 2)] +
                     3.0 * u[IDX(i, j, ke - 1)]) *
                    idz_by_12;

                Dzu[IDX(i, j, ke - 1)] =
                    (3.0 * u[IDX(i, j, ke - 5)] - 16.0 * u[IDX(i, j, ke - 4)] +
                     36.0 * u[IDX(i, j, ke - 3)] - 48.0 * u[IDX(i, j, ke - 2)] +
                     25.0 * u[IDX(i, j, ke - 1)]) *
                    idz_by_12;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv644_xx(double *const DxDxu, const double *const u, const double dx,
                 const unsigned int *sz, unsigned bflag) {
    const double idx_sqrd        = 1.0 / (dx * dx);
    const double idx_sqrd_by_180 = idx_sqrd / 180.0;
    const double idx_sqrd_by_12  = idx_sqrd / 12.0;

    const int nx                 = sz[0];
    const int ny                 = sz[1];
    const int nz                 = sz[2];
    const int ib                 = 3;
    const int jb                 = 3;
    const int kb                 = 3;
    const int ie                 = sz[0] - 3;
    const int je                 = sz[1] - 3;
    const int ke                 = sz[2] - 3;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);

                DxDxu[pp] =
                    (2.0 * u[pp - 3] - 27.0 * u[pp - 2] + 270.0 * u[pp - 1] -
                     490.0 * u[pp] + 270.0 * u[pp + 1] - 27.0 * u[pp + 2] +
                     2.0 * u[pp + 3]) *
                    idx_sqrd_by_180;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                // The above two should be replaced by 4th order approximations:
                DxDxu[IDX(3, j, k)] =
                    (45.0 * u[IDX(3, j, k)] - 154.0 * u[IDX(4, j, k)] +
                     214.0 * u[IDX(5, j, k)] - 156.0 * u[IDX(6, j, k)] +
                     61.0 * u[IDX(7, j, k)] - 10.0 * u[IDX(8, j, k)]) *
                    idx_sqrd_by_12;

                DxDxu[IDX(4, j, k)] =
                    (10.0 * u[IDX(3, j, k)] - 15.0 * u[IDX(4, j, k)] -
                     4.0 * u[IDX(5, j, k)] + 14.0 * u[IDX(6, j, k)] -
                     6.0 * u[IDX(7, j, k)] + u[IDX(8, j, k)]) *
                    idx_sqrd_by_12;

                DxDxu[IDX(5, j, k)] =
                    (-u[IDX(3, j, k)] + 16.0 * u[IDX(4, j, k)] -
                     30.0 * u[IDX(5, j, k)] + 16.0 * u[IDX(6, j, k)] -
                     u[IDX(7, j, k)]) *
                    idx_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                DxDxu[IDX(ie - 3, j, k)] =
                    (-u[IDX(ie - 5, j, k)] + 16.0 * u[IDX(ie - 4, j, k)] -
                     30.0 * u[IDX(ie - 3, j, k)] + 16.0 * u[IDX(ie - 2, j, k)] -
                     u[IDX(ie - 1, j, k)]) *
                    idx_sqrd_by_12;

                // The above two should be replaced by 4th order approximations:
                DxDxu[IDX(ie - 2, j, k)] =
                    (u[IDX(ie - 6, j, k)] - 6.0 * u[IDX(ie - 5, j, k)] +
                     14.0 * u[IDX(ie - 4, j, k)] - 4.0 * u[IDX(ie - 3, j, k)] -
                     15.0 * u[IDX(ie - 2, j, k)] +
                     10.0 * u[IDX(ie - 1, j, k)]) *
                    idx_sqrd_by_12;

                DxDxu[IDX(ie - 1, j, k)] = (-10.0 * u[IDX(ie - 6, j, k)] +
                                            61.0 * u[IDX(ie - 5, j, k)] -
                                            156.0 * u[IDX(ie - 4, j, k)] +
                                            214.0 * u[IDX(ie - 3, j, k)] -
                                            154.0 * u[IDX(ie - 2, j, k)] +
                                            45.0 * u[IDX(ie - 1, j, k)]) *
                                           idx_sqrd_by_12;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DxDxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv644_yy(double *const DyDyu, const double *const u, const double dy,
                 const unsigned int *sz, unsigned bflag) {
    const double idy_sqrd        = 1.0 / (dy * dy);
    const double idy_sqrd_by_180 = idy_sqrd / 180.0;
    const double idy_sqrd_by_12  = idy_sqrd / 12.0;

    const int nx                 = sz[0];
    const int ny                 = sz[1];
    const int nz                 = sz[2];
    const int ib                 = 3;
    const int jb                 = 3;
    const int kb                 = 3;
    const int ie                 = sz[0] - 3;
    const int je                 = sz[1] - 3;
    const int ke                 = sz[2] - 3;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                DyDyu[pp] =
                    (2.0 * u[pp - 3 * nx] - 27.0 * u[pp - 2 * nx] +
                     270.0 * u[pp - nx] - 490.0 * u[pp] + 270.0 * u[pp + nx] -
                     27.0 * u[pp + 2 * nx] + 2.0 * u[pp + 3 * nx]) *
                    idy_sqrd_by_180;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                // The above two should be replaced by 4th order approximations:
                DyDyu[IDX(i, 3, k)] =
                    (45.0 * u[IDX(i, 3, k)] - 154.0 * u[IDX(i, 4, k)] +
                     214.0 * u[IDX(i, 5, k)] - 156.0 * u[IDX(i, 6, k)] +
                     61.0 * u[IDX(i, 7, k)] - 10.0 * u[IDX(i, 8, k)]) *
                    idy_sqrd_by_12;

                DyDyu[IDX(i, 4, k)] =
                    (10.0 * u[IDX(i, 3, k)] - 15.0 * u[IDX(i, 4, k)] -
                     4.0 * u[IDX(i, 5, k)] + 14.0 * u[IDX(i, 6, k)] -
                     6.0 * u[IDX(i, 7, k)] + u[IDX(i, 8, k)]) *
                    idy_sqrd_by_12;

                DyDyu[IDX(i, 5, k)] =
                    (-u[IDX(i, 3, k)] + 16.0 * u[IDX(i, 4, k)] -
                     30.0 * u[IDX(i, 5, k)] + 16.0 * u[IDX(i, 6, k)] -
                     u[IDX(i, 7, k)]) *
                    idy_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DyDyu[IDX(i, je - 3, k)] =
                    (-u[IDX(i, je - 5, k)] + 16.0 * u[IDX(i, je - 4, k)] -
                     30.0 * u[IDX(i, je - 3, k)] + 16.0 * u[IDX(i, je - 2, k)] -
                     u[IDX(i, je - 1, k)]) *
                    idy_sqrd_by_12;

                // The above two should be replaced by 4th order approximations:
                DyDyu[IDX(i, je - 2, k)] =
                    (u[IDX(i, je - 6, k)] - 6.0 * u[IDX(i, je - 5, k)] +
                     14.0 * u[IDX(i, je - 4, k)] - 4.0 * u[IDX(i, je - 3, k)] -
                     15.0 * u[IDX(i, je - 2, k)] +
                     10.0 * u[IDX(i, je - 1, k)]) *
                    idy_sqrd_by_12;

                DyDyu[IDX(i, je - 1, k)] = (-10.0 * u[IDX(i, je - 6, k)] +
                                            61.0 * u[IDX(i, je - 5, k)] -
                                            156.0 * u[IDX(i, je - 4, k)] +
                                            214.0 * u[IDX(i, je - 3, k)] -
                                            154.0 * u[IDX(i, je - 2, k)] +
                                            45.0 * u[IDX(i, je - 1, k)]) *
                                           idy_sqrd_by_12;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DyDyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv644_zz(double *const DzDzu, const double *const u, const double dz,
                 const unsigned int *sz, unsigned bflag) {
    const double idz_sqrd        = 1.0 / (dz * dz);
    const double idz_sqrd_by_180 = idz_sqrd / 180.0;
    const double idz_sqrd_by_12  = idz_sqrd / 12.0;

    const int nx                 = sz[0];
    const int ny                 = sz[1];
    const int nz                 = sz[2];
    const int ib                 = 3;
    const int jb                 = 3;
    const int kb                 = 3;
    const int ie                 = sz[0] - 3;
    const int je                 = sz[1] - 3;
    const int ke                 = sz[2] - 3;

    const int n                  = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                DzDzu[pp] =
                    (2.0 * u[pp - 3 * n] - 27.0 * u[pp - 2 * n] +
                     270.0 * u[pp - n] - 490.0 * u[pp] + 270.0 * u[pp + n] -
                     27.0 * u[pp + 2 * n] + 2.0 * u[pp + 3 * n]) *
                    idz_sqrd_by_180;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                // The above two should be replaced by 4th order approximations:
                DzDzu[IDX(i, j, 3)] =
                    (45.0 * u[IDX(i, j, 3)] - 154.0 * u[IDX(i, j, 4)] +
                     214.0 * u[IDX(i, j, 5)] - 156.0 * u[IDX(i, j, 6)] +
                     61.0 * u[IDX(i, j, 7)] - 10.0 * u[IDX(i, j, 8)]) *
                    idz_sqrd_by_12;

                DzDzu[IDX(i, j, 4)] =
                    (10.0 * u[IDX(i, j, 3)] - 15.0 * u[IDX(i, j, 4)] -
                     4.0 * u[IDX(i, j, 5)] + 14.0 * u[IDX(i, j, 6)] -
                     6.0 * u[IDX(i, j, 7)] + u[IDX(i, j, 8)]) *
                    idz_sqrd_by_12;

                DzDzu[IDX(i, j, 5)] =
                    (-u[IDX(i, j, 3)] + 16.0 * u[IDX(i, j, 4)] -
                     30.0 * u[IDX(i, j, 5)] + 16.0 * u[IDX(i, j, 6)] -
                     u[IDX(i, j, 7)]) *
                    idz_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DzDzu[IDX(i, j, ke - 3)] =
                    (-u[IDX(i, j, ke - 5)] + 16.0 * u[IDX(i, j, ke - 4)] -
                     30.0 * u[IDX(i, j, ke - 3)] + 16.0 * u[IDX(i, j, ke - 2)] -
                     u[IDX(i, j, ke - 1)]) *
                    idz_sqrd_by_12;
                // The above two should be replaced by 4th order approximations:
                DzDzu[IDX(i, j, ke - 2)] =
                    (u[IDX(i, j, ke - 6)] - 6.0 * u[IDX(i, j, ke - 5)] +
                     14.0 * u[IDX(i, j, ke - 4)] - 4.0 * u[IDX(i, j, ke - 3)] -
                     15.0 * u[IDX(i, j, ke - 2)] +
                     10.0 * u[IDX(i, j, ke - 1)]) *
                    idz_sqrd_by_12;

                DzDzu[IDX(i, j, ke - 1)] = (-10.0 * u[IDX(i, j, ke - 6)] +
                                            61.0 * u[IDX(i, j, ke - 5)] -
                                            156.0 * u[IDX(i, j, ke - 4)] +
                                            214.0 * u[IDX(i, j, ke - 3)] -
                                            154.0 * u[IDX(i, j, ke - 2)] +
                                            45.0 * u[IDX(i, j, ke - 1)]) *
                                           idz_sqrd_by_12;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DzDzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

void deriv644_xx_pw4(double *const DxDxu, const double *const u, const double dx,
                 const unsigned int *sz, unsigned bflag) {
    const double idx_sqrd        = 1.0 / (dx * dx);
    const double idx_sqrd_by_180 = idx_sqrd / 180.0;
    const double idx_sqrd_by_12  = idx_sqrd / 12.0;

    const int nx                 = sz[0];
    const int ny                 = sz[1];
    const int nz                 = sz[2];
    const int ib                 = 4;
    const int jb                 = 4;
    const int kb                 = 4;
    const int ie                 = sz[0] - 4;
    const int je                 = sz[1] - 4;
    const int ke                 = sz[2] - 4;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);

                DxDxu[pp] =
                    (2.0 * u[pp - 3] - 27.0 * u[pp - 2] + 270.0 * u[pp - 1] -
                     490.0 * u[pp] + 270.0 * u[pp + 1] - 27.0 * u[pp + 2] +
                     2.0 * u[pp + 3]) *
                    idx_sqrd_by_180;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                // The above two should be replaced by 4th order approximations:
                DxDxu[IDX(4, j, k)] =
                    (45.0 * u[IDX(4, j, k)] - 154.0 * u[IDX(5, j, k)] +
                     214.0 * u[IDX(6, j, k)] - 156.0 * u[IDX(7, j, k)] +
                     61.0 * u[IDX(8, j, k)] - 10.0 * u[IDX(9, j, k)]) *
                    idx_sqrd_by_12;

                DxDxu[IDX(5, j, k)] =
                    (10.0 * u[IDX(4, j, k)] - 15.0 * u[IDX(5, j, k)] -
                     4.0 * u[IDX(6, j, k)] + 14.0 * u[IDX(7, j, k)] -
                     6.0 * u[IDX(8, j, k)] + u[IDX(9, j, k)]) *
                    idx_sqrd_by_12;

                DxDxu[IDX(6, j, k)] =
                    (-u[IDX(4, j, k)] + 16.0 * u[IDX(5, j, k)] -
                     30.0 * u[IDX(6, j, k)] + 16.0 * u[IDX(7, j, k)] -
                     u[IDX(8, j, k)]) *
                    idx_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                DxDxu[IDX(ie - 3, j, k)] =
                    (-u[IDX(ie - 5, j, k)] + 16.0 * u[IDX(ie - 4, j, k)] -
                     30.0 * u[IDX(ie - 3, j, k)] + 16.0 * u[IDX(ie - 2, j, k)] -
                     u[IDX(ie - 1, j, k)]) *
                    idx_sqrd_by_12;

                // The above two should be replaced by 4th order approximations:
                DxDxu[IDX(ie - 2, j, k)] =
                    (u[IDX(ie - 6, j, k)] - 6.0 * u[IDX(ie - 5, j, k)] +
                     14.0 * u[IDX(ie - 4, j, k)] - 4.0 * u[IDX(ie - 3, j, k)] -
                     15.0 * u[IDX(ie - 2, j, k)] +
                     10.0 * u[IDX(ie - 1, j, k)]) *
                    idx_sqrd_by_12;

                DxDxu[IDX(ie - 1, j, k)] = (-10.0 * u[IDX(ie - 6, j, k)] +
                                            61.0 * u[IDX(ie - 5, j, k)] -
                                            156.0 * u[IDX(ie - 4, j, k)] +
                                            214.0 * u[IDX(ie - 3, j, k)] -
                                            154.0 * u[IDX(ie - 2, j, k)] +
                                            45.0 * u[IDX(ie - 1, j, k)]) *
                                           idx_sqrd_by_12;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DxDxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

void deriv644_yy_pw4(double *const DyDyu, const double *const u, const double dy,
                 const unsigned int *sz, unsigned bflag) {
    const double idy_sqrd        = 1.0 / (dy * dy);
    const double idy_sqrd_by_180 = idy_sqrd / 180.0;
    const double idy_sqrd_by_12  = idy_sqrd / 12.0;

    const int nx                 = sz[0];
    const int ny                 = sz[1];
    const int nz                 = sz[2];
    const int ib                 = 4;
    const int jb                 = 4;
    const int kb                 = 4;
    const int ie                 = sz[0] - 4;
    const int je                 = sz[1] - 4;
    const int ke                 = sz[2] - 4;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);
                DyDyu[pp] =
                    (2.0 * u[pp - 3 * nx] - 27.0 * u[pp - 2 * nx] +
                     270.0 * u[pp - nx] - 490.0 * u[pp] + 270.0 * u[pp + nx] -
                     27.0 * u[pp + 2 * nx] + 2.0 * u[pp + 3 * nx]) *
                    idy_sqrd_by_180;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                // The above two should be replaced by 4th order approximations:
                DyDyu[IDX(i, 4, k)] =
                    (45.0 * u[IDX(i, 4, k)] - 154.0 * u[IDX(i, 5, k)] +
                     214.0 * u[IDX(i, 6, k)] - 156.0 * u[IDX(i, 7, k)] +
                     61.0 * u[IDX(i, 8, k)] - 10.0 * u[IDX(i, 9, k)]) *
                    idy_sqrd_by_12;

                DyDyu[IDX(i, 5, k)] =
                    (10.0 * u[IDX(i, 4, k)] - 15.0 * u[IDX(i, 5, k)] -
                     4.0 * u[IDX(i, 6, k)] + 14.0 * u[IDX(i, 7, k)] -
                     6.0 * u[IDX(i, 8, k)] + u[IDX(i, 9, k)]) *
                    idy_sqrd_by_12;

                DyDyu[IDX(i, 6, k)] =
                    (-u[IDX(i, 4, k)] + 16.0 * u[IDX(i, 5, k)] -
                     30.0 * u[IDX(i, 6, k)] + 16.0 * u[IDX(i, 7, k)] -
                     u[IDX(i, 8, k)]) *
                    idy_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DyDyu[IDX(i, je - 3, k)] =
                    (-u[IDX(i, je - 5, k)] + 16.0 * u[IDX(i, je - 4, k)] -
                     30.0 * u[IDX(i, je - 3, k)] + 16.0 * u[IDX(i, je - 2, k)] -
                     u[IDX(i, je - 1, k)]) *
                    idy_sqrd_by_12;

                // The above two should be replaced by 4th order approximations:
                DyDyu[IDX(i, je - 2, k)] =
                    (u[IDX(i, je - 6, k)] - 6.0 * u[IDX(i, je - 5, k)] +
                     14.0 * u[IDX(i, je - 4, k)] - 4.0 * u[IDX(i, je - 3, k)] -
                     15.0 * u[IDX(i, je - 2, k)] +
                     10.0 * u[IDX(i, je - 1, k)]) *
                    idy_sqrd_by_12;

                DyDyu[IDX(i, je - 1, k)] = (-10.0 * u[IDX(i, je - 6, k)] +
                                            61.0 * u[IDX(i, je - 5, k)] -
                                            156.0 * u[IDX(i, je - 4, k)] +
                                            214.0 * u[IDX(i, je - 3, k)] -
                                            154.0 * u[IDX(i, je - 2, k)] +
                                            45.0 * u[IDX(i, je - 1, k)]) *
                                           idy_sqrd_by_12;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DyDyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

void deriv644_zz_pw4(double *const DzDzu, const double *const u, const double dz,
                 const unsigned int *sz, unsigned bflag) {
    const double idz_sqrd        = 1.0 / (dz * dz);
    const double idz_sqrd_by_180 = idz_sqrd / 180.0;
    const double idz_sqrd_by_12  = idz_sqrd / 12.0;

    const int nx                 = sz[0];
    const int ny                 = sz[1];
    const int nz                 = sz[2];
    const int ib                 = 4;
    const int jb                 = 4;
    const int kb                 = 4;
    const int ie                 = sz[0] - 4;
    const int je                 = sz[1] - 4;
    const int ke                 = sz[2] - 4;

    const int n                  = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);
                DzDzu[pp] =
                    (2.0 * u[pp - 3 * n] - 27.0 * u[pp - 2 * n] +
                     270.0 * u[pp - n] - 490.0 * u[pp] + 270.0 * u[pp + n] -
                     27.0 * u[pp + 2 * n] + 2.0 * u[pp + 3 * n]) *
                    idz_sqrd_by_180;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                // The above two should be replaced by 4th order approximations:
                DzDzu[IDX(i, j, 4)] =
                    (45.0 * u[IDX(i, j, 4)] - 154.0 * u[IDX(i, j, 5)] +
                     214.0 * u[IDX(i, j, 6)] - 156.0 * u[IDX(i, j, 7)] +
                     61.0 * u[IDX(i, j, 8)] - 10.0 * u[IDX(i, j, 9)]) *
                    idz_sqrd_by_12;

                DzDzu[IDX(i, j, 5)] =
                    (10.0 * u[IDX(i, j, 4)] - 15.0 * u[IDX(i, j, 5)] -
                     4.0 * u[IDX(i, j, 6)] + 14.0 * u[IDX(i, j, 7)] -
                     6.0 * u[IDX(i, j, 8)] + u[IDX(i, j, 9)]) *
                    idz_sqrd_by_12;

                DzDzu[IDX(i, j, 6)] =
                    (-u[IDX(i, j, 4)] + 16.0 * u[IDX(i, j, 5)] -
                     30.0 * u[IDX(i, j, 6)] + 16.0 * u[IDX(i, j, 7)] -
                     u[IDX(i, j, 8)]) *
                    idz_sqrd_by_12;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                DzDzu[IDX(i, j, ke - 3)] =
                    (-u[IDX(i, j, ke - 5)] + 16.0 * u[IDX(i, j, ke - 4)] -
                     30.0 * u[IDX(i, j, ke - 3)] + 16.0 * u[IDX(i, j, ke - 2)] -
                     u[IDX(i, j, ke - 1)]) *
                    idz_sqrd_by_12;
                // The above two should be replaced by 4th order approximations:
                DzDzu[IDX(i, j, ke - 2)] =
                    (u[IDX(i, j, ke - 6)] - 6.0 * u[IDX(i, j, ke - 5)] +
                     14.0 * u[IDX(i, j, ke - 4)] - 4.0 * u[IDX(i, j, ke - 3)] -
                     15.0 * u[IDX(i, j, ke - 2)] +
                     10.0 * u[IDX(i, j, ke - 1)]) *
                    idz_sqrd_by_12;

                DzDzu[IDX(i, j, ke - 1)] = (-10.0 * u[IDX(i, j, ke - 6)] +
                                            61.0 * u[IDX(i, j, ke - 5)] -
                                            156.0 * u[IDX(i, j, ke - 4)] +
                                            214.0 * u[IDX(i, j, ke - 3)] -
                                            154.0 * u[IDX(i, j, ke - 2)] +
                                            45.0 * u[IDX(i, j, ke - 1)]) *
                                           idz_sqrd_by_12;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DzDzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv8642_x_wrapper(double *const Dxu, const double *const u,
                         const double dx, const unsigned int *sz,
                         unsigned bflag, const unsigned pw) {
    if (pw == 4) {
        deriv8642_x(Dxu, u, dx, sz, bflag);
    } else {
        throw std::runtime_error(
            "X Derivative cannot be computed for a padding width that differs "
            "from 4!");
    }
}

void deriv8642_y_wrapper(double *const Dyu, const double *const u,
                         const double dy, const unsigned int *sz,
                         unsigned bflag, const unsigned pw) {
    if (pw == 4) {
        deriv8642_y(Dyu, u, dy, sz, bflag);
    } else {
        throw std::runtime_error(
            "Y Derivative cannot be computed for a padding width that differs "
            "from 4!");
    }
}

void deriv8642_z_wrapper(double *const Dzu, const double *const u,
                         const double dz, const unsigned int *sz,
                         unsigned bflag, const unsigned pw) {
    if (pw == 4) {
        deriv8642_z(Dzu, u, dz, sz, bflag);
    } else {
        throw std::runtime_error(
            "Z Derivative cannot be computed for a padding width that differs "
            "from 4!");
    }
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv8642_x(double *const Dxu, const double *const u, const double dx,
                 const unsigned int *sz, unsigned bflag) {
    const double idx         = 1.0 / dx;
    const double idx_by_2    = 0.5 * idx;
    const double idx_by_12   = idx / 12.0;
    const double idx_by_60   = idx / 60.0;
    const double idx_by_2520 = idx / 2520.0;

    const int nx             = sz[0];
    const int ny             = sz[1];
    const int nz             = sz[2];
    const int ib             = 4;
    const int jb             = 0;
    const int kb             = 0;
    const int ie             = sz[0] - 4;
    const int je             = sz[1] - 0;
    const int ke             = sz[2] - 0;

    const int n              = 1;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);

                Dxu[pp] =
                    (9.0 * u[pp - 4] - 96.0 * u[pp - 3] + 504.0 * u[pp - 2] -
                     2016.0 * u[pp - 1] + 2016.0 * u[pp + 1] -
                     504.0 * u[pp + 2] + 96.0 * u[pp + 3] - 9.0 * u[pp + 4]) *
                    idx_by_2520;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                // This is a (totally) shifted second order stencil.
                Dxu[IDX(4, j, k)] = (-3.0 * u[IDX(4, j, k)] +
                                     4.0 * u[IDX(5, j, k)] - u[IDX(6, j, k)]) *
                                    idx_by_2;

                // This is a centered second order stencil.
                Dxu[IDX(5, j, k)] =
                    (-u[IDX(4, j, k)] + u[IDX(6, j, k)]) * idx_by_2;

                // This is a centered fourth order stencil.
                Dxu[IDX(6, j, k)] = (u[IDX(4, j, k)] - 8.0 * u[IDX(5, j, k)] +
                                     8.0 * u[IDX(7, j, k)] - u[IDX(8, j, k)]) *
                                    idx_by_12;

                // This is a centered sixth order stencil.
                Dxu[IDX(7, j, k)] =
                    (-u[IDX(4, j, k)] + 9.0 * u[IDX(5, j, k)] -
                     45.0 * u[IDX(6, j, k)] + 45.0 * u[IDX(8, j, k)] -
                     9.0 * u[IDX(9, j, k)] + u[IDX(10, j, k)]) *
                    idx_by_60;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                // This is a centered sixth order stencil.
                Dxu[IDX(ie - 4, j, k)] =
                    (-u[IDX(ie - 7, j, k)] + 9.0 * u[IDX(ie - 6, j, k)] -
                     45.0 * u[IDX(ie - 5, j, k)] + 45.0 * u[IDX(ie - 3, j, k)] -
                     9.0 * u[IDX(ie - 2, j, k)] + u[IDX(ie - 1, j, k)]) *
                    idx_by_60;

                // This is a centered fourth order stencil.
                Dxu[IDX(ie - 3, j, k)] =
                    (u[IDX(ie - 5, j, k)] - 8.0 * u[IDX(ie - 4, j, k)] +
                     8.0 * u[IDX(ie - 2, j, k)] - u[IDX(ie - 1, j, k)]) *
                    idx_by_12;

                // This is a centered second order stencil.
                Dxu[IDX(ie - 2, j, k)] =
                    (-u[IDX(ie - 3, j, k)] + u[IDX(ie - 1, j, k)]) * idx_by_2;

                // This is a (totally) shifted second order stencil.
                Dxu[IDX(ie - 1, j, k)] =
                    (u[IDX(ie - 3, j, k)] - 4.0 * u[IDX(ie - 2, j, k)] +
                     3.0 * u[IDX(ie - 1, j, k)]) *
                    idx_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (isnan(Dxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv8642_y(double *const Dyu, const double *const u, const double dy,
                 const unsigned int *sz, unsigned bflag) {
    const double idy         = 1.0 / dy;
    const double idy_by_2    = 0.5 * idy;
    const double idy_by_12   = idy / 12.0;
    const double idy_by_60   = idy / 60.0;
    const double idy_by_2520 = idy / 2520.0;

    const int nx             = sz[0];
    const int ny             = sz[1];
    const int nz             = sz[2];
    const int ib             = 4;
    const int jb             = 4;
    const int kb             = 0;
    const int ie             = sz[0] - 4;
    const int je             = sz[1] - 4;
    const int ke             = sz[2] - 0;

    const int n              = nx;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);

                Dyu[pp]      = (9.0 * u[pp - 4 * n] - 96.0 * u[pp - 3 * n] +
                           504.0 * u[pp - 2 * n] - 2016.0 * u[pp - n] +
                           2016.0 * u[pp + n] - 504.0 * u[pp + 2 * n] +
                           96.0 * u[pp + 3 * n] - 9.0 * u[pp + 4 * n]) *
                          idy_by_2520;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                // This is a (totally) shifted second order stencil.
                Dyu[IDX(i, 4, k)] = (-3.0 * u[IDX(i, 4, k)] +
                                     4.0 * u[IDX(i, 5, k)] - u[IDX(i, 6, k)]) *
                                    idy_by_2;

                // This is a centered second order stencil.
                Dyu[IDX(i, 5, k)] =
                    (-u[IDX(i, 4, k)] + u[IDX(i, 6, k)]) * idy_by_2;

                // This is a centered fourth order stencil.
                Dyu[IDX(i, 6, k)] = (u[IDX(i, 4, k)] - 8.0 * u[IDX(i, 5, k)] +
                                     8.0 * u[IDX(i, 7, k)] - u[IDX(i, 8, k)]) *
                                    idy_by_12;

                // This is a centered sixth order stencil.
                Dyu[IDX(i, 7, k)] =
                    (-u[IDX(i, 4, k)] + 9.0 * u[IDX(i, 5, k)] -
                     45.0 * u[IDX(i, 6, k)] + 45.0 * u[IDX(i, 8, k)] -
                     9.0 * u[IDX(i, 9, k)] + u[IDX(i, 10, k)]) *
                    idy_by_60;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                // This is a centered sixth order stencil.
                Dyu[IDX(i, je - 4, k)] =
                    (-u[IDX(i, je - 7, k)] + 9.0 * u[IDX(i, je - 6, k)] -
                     45.0 * u[IDX(i, je - 5, k)] + 45.0 * u[IDX(i, je - 3, k)] -
                     9.0 * u[IDX(i, je - 2, k)] + u[IDX(i, je - 1, k)]) *
                    idy_by_60;

                // This is a centered fourth order stencil.
                Dyu[IDX(i, je - 3, k)] =
                    (u[IDX(i, je - 5, k)] - 8.0 * u[IDX(i, je - 4, k)] +
                     8.0 * u[IDX(i, je - 2, k)] - u[IDX(i, je - 1, k)]) *
                    idy_by_12;

                // This is a centered second order stencil.
                Dyu[IDX(i, je - 2, k)] =
                    (-u[IDX(i, je - 3, k)] + u[IDX(i, je - 1, k)]) * idy_by_2;

                // This is a (totally) shifted second order stencil.
                Dyu[IDX(i, je - 1, k)] =
                    (u[IDX(i, je - 3, k)] - 4.0 * u[IDX(i, je - 2, k)] +
                     3.0 * u[IDX(i, je - 1, k)]) *
                    idy_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv8642_z(double *const Dzu, const double *const u, const double dz,
                 const unsigned int *sz, unsigned bflag) {
    const double idz         = 1.0 / dz;
    const double idz_by_2    = 0.5 * idz;
    const double idz_by_12   = idz / 12.0;
    const double idz_by_60   = idz / 60.0;
    const double idz_by_2520 = idz / 2520.0;

    const int nx             = sz[0];
    const int ny             = sz[1];
    const int nz             = sz[2];
    const int ib             = 4;
    const int jb             = 4;
    const int kb             = 4;
    const int ie             = sz[0] - 4;
    const int je             = sz[1] - 4;
    const int ke             = sz[2] - 4;

    const int n              = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);

                Dzu[pp]      = (9.0 * u[pp - 4 * n] - 96.0 * u[pp - 3 * n] +
                           504.0 * u[pp - 2 * n] - 2016.0 * u[pp - n] +
                           2016.0 * u[pp + n] - 504.0 * u[pp + 2 * n] +
                           96.0 * u[pp + 3 * n] - 9.0 * u[pp + 4 * n]) *
                          idz_by_2520;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                // This is a (totally) shifted second order stencil.
                Dzu[IDX(i, j, 4)] = (-3.0 * u[IDX(i, j, 4)] +
                                     4.0 * u[IDX(i, j, 5)] - u[IDX(i, j, 6)]) *
                                    idz_by_2;

                // This is a centered second order stencil.
                Dzu[IDX(i, j, 5)] =
                    (-u[IDX(i, j, 4)] + u[IDX(i, j, 6)]) * idz_by_2;

                // This is a centered fourth order stencil.
                Dzu[IDX(i, j, 6)] = (u[IDX(i, j, 4)] - 8.0 * u[IDX(i, j, 5)] +
                                     8.0 * u[IDX(i, j, 7)] - u[IDX(i, j, 8)]) *
                                    idz_by_12;

                // This is a centered sixth order stencil.
                Dzu[IDX(i, j, 7)] =
                    (-u[IDX(i, j, 4)] + 9.0 * u[IDX(i, j, 5)] -
                     45.0 * u[IDX(i, j, 6)] + 45.0 * u[IDX(i, j, 8)] -
                     9.0 * u[IDX(i, j, 9)] + u[IDX(i, j, 10)]) *
                    idz_by_60;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                // This is a centered sixth order stencil.
                Dzu[IDX(i, j, ke - 4)] =
                    (-u[IDX(i, j, ke - 7)] + 9.0 * u[IDX(i, j, ke - 6)] -
                     45.0 * u[IDX(i, j, ke - 5)] + 45.0 * u[IDX(i, j, ke - 3)] -
                     9.0 * u[IDX(i, j, ke - 2)] + u[IDX(i, j, ke - 1)]) *
                    idz_by_60;

                // This is a centered fourth order stencil.
                Dzu[IDX(i, j, ke - 3)] =
                    (u[IDX(i, j, ke - 5)] - 8.0 * u[IDX(i, j, ke - 4)] +
                     8.0 * u[IDX(i, j, ke - 2)] - u[IDX(i, j, ke - 1)]) *
                    idz_by_12;

                // This is a centered second order stencil.
                Dzu[IDX(i, j, ke - 2)] =
                    (-u[IDX(i, j, ke - 3)] + u[IDX(i, j, ke - 1)]) * idz_by_2;

                // This is a (totally) shifted second order stencil.
                Dzu[IDX(i, j, ke - 1)] =
                    (u[IDX(i, j, ke - 3)] - 4.0 * u[IDX(i, j, ke - 2)] +
                     3.0 * u[IDX(i, j, ke - 1)]) *
                    idz_by_2;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(Dzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv8642_xx(double *const DxDxu, const double *const u, const double dx,
                  const unsigned int *sz, unsigned bflag) {
    const double idx_sqrd         = 1.0 / (dx * dx);
    const double idx_sqrd_by_12   = idx_sqrd / 12.0;
    const double idx_sqrd_by_180  = idx_sqrd / 180.0;
    const double idx_sqrd_by_5040 = idx_sqrd / 5040.0;

    const int nx                  = sz[0];
    const int ny                  = sz[1];
    const int nz                  = sz[2];
    const int ib                  = 4;
    const int jb                  = 4;
    const int kb                  = 4;
    const int ie                  = sz[0] - 4;
    const int je                  = sz[1] - 4;
    const int ke                  = sz[2] - 4;

    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);

                DxDxu[pp] =
                    (-9.0 * u[pp - 4] + 128.0 * u[pp - 3] - 1008.0 * u[pp - 2] +
                     8064.0 * u[pp - 1] - 14350.0 * u[pp] + 8064.0 * u[pp + 1] -
                     1008.0 * u[pp + 2] + 128.0 * u[pp + 3] - 9.0 * u[pp + 4]) *
                    idx_sqrd_by_5040;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_LEFT)) {
        for (int k = kb; k < ke; k++) {
            for (int j = jb; j < je; j++) {
                // This is a (totally) shifted second order stencil.
                DxDxu[IDX(4, j, k)] =
                    (2.0 * u[IDX(4, j, k)] - 5.0 * u[IDX(5, j, k)] +
                     4.0 * u[IDX(6, j, k)] - u[IDX(7, j, k)]) *
                    idx_sqrd;

                // This is a centered second order stencil.
                DxDxu[IDX(5, j, k)] = (u[IDX(4, j, k)] - 2.0 * u[IDX(5, j, k)] +
                                       u[IDX(6, j, k)]) *
                                      idx_sqrd;

                // This is a centered fourth order stencil.
                DxDxu[IDX(6, j, k)] =
                    (-u[IDX(4, j, k)] + 16.0 * u[IDX(5, j, k)] -
                     30.0 * u[IDX(6, j, k)] + 16.0 * u[IDX(7, j, k)] -
                     u[IDX(8, j, k)]) *
                    idx_sqrd_by_12;

                // This is a centered sixth order stencil.
                DxDxu[IDX(7, j, k)] =
                    (2.0 * u[IDX(4, j, k)] - 27.0 * u[IDX(5, j, k)] +
                     270.0 * u[IDX(6, j, k)] - 490.0 * u[IDX(7, j, k)] +
                     270.0 * u[IDX(8, j, k)] - 27.0 * u[IDX(9, j, k)] +
                     2.0 * u[IDX(10, j, k)]) *
                    idx_sqrd_by_180;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_RIGHT)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                // This is a centered sixth order stencil.
                DxDxu[IDX(ie - 4, j, k)] =
                    (2.0 * u[IDX(ie - 7, j, k)] - 27.0 * u[IDX(ie - 6, j, k)] +
                     270.0 * u[IDX(ie - 5, j, k)] -
                     490.0 * u[IDX(ie - 4, j, k)] +
                     270.0 * u[IDX(ie - 3, j, k)] -
                     27.0 * u[IDX(ie - 2, j, k)] + 2.0 * u[IDX(ie - 1, j, k)]) *
                    idx_sqrd_by_180;

                // This is a centered fourth order stencil.
                DxDxu[IDX(ie - 3, j, k)] =
                    (-u[IDX(ie - 5, j, k)] + 16.0 * u[IDX(ie - 4, j, k)] -
                     30.0 * u[IDX(ie - 3, j, k)] + 16.0 * u[IDX(ie - 2, j, k)] -
                     u[IDX(ie - 1, j, k)]) *
                    idx_sqrd_by_12;

                // This is a centered second order stencil.
                DxDxu[IDX(ie - 2, j, k)] =
                    (u[IDX(ie - 3, j, k)] - 2.0 * u[IDX(ie - 2, j, k)] +
                     u[IDX(ie - 1, j, k)]) *
                    idx_sqrd;

                // This is a (totally) shifted second order stencil.
                DxDxu[IDX(ie - 1, j, k)] =
                    (-u[IDX(ie - 4, j, k)] + 4.0 * u[IDX(ie - 3, j, k)] -
                     5.0 * u[IDX(ie - 2, j, k)] + 2.0 * u[IDX(ie - 1, j, k)]) *
                    idx_sqrd;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DxDxu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv8642_yy(double *const DyDyu, const double *const u, const double dy,
                  const unsigned int *sz, unsigned bflag) {
    const double idy_sqrd         = 1.0 / (dy * dy);
    const double idy_sqrd_by_12   = idy_sqrd / 12.0;
    const double idy_sqrd_by_180  = idy_sqrd / 180.0;
    const double idy_sqrd_by_5040 = idy_sqrd / 5040.0;

    const int nx                  = sz[0];
    const int ny                  = sz[1];
    const int nz                  = sz[2];
    const int ib                  = 4;
    const int jb                  = 4;
    const int kb                  = 4;
    const int ie                  = sz[0] - 4;
    const int je                  = sz[1] - 4;
    const int ke                  = sz[2] - 4;

    for (int k = kb; k < ke; k++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int j = jb; j < je; j++) {
                const int pp = IDX(i, j, k);

                DyDyu[pp]    = (-9.0 * u[pp - 4 * nx] + 128.0 * u[pp - 3 * nx] -
                             1008.0 * u[pp - 2 * nx] + 8064.0 * u[pp - nx] -
                             14350.0 * u[pp] + 8064.0 * u[pp + nx] -
                             1008.0 * u[pp + 2 * nx] + 128.0 * u[pp + 3 * nx] -
                             9.0 * u[pp + 4 * nx]) *
                            idy_sqrd_by_5040;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_DOWN)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                // This is a (totally) shifted second order stencil.
                DyDyu[IDX(i, 4, k)] =
                    (2.0 * u[IDX(i, 4, k)] - 5.0 * u[IDX(i, 5, k)] +
                     4.0 * u[IDX(i, 6, k)] - u[IDX(i, 7, k)]) *
                    idy_sqrd;

                // This is a centered second order stencil.
                DyDyu[IDX(i, 5, k)] = (u[IDX(i, 4, k)] - 2.0 * u[IDX(i, 5, k)] +
                                       u[IDX(i, 6, k)]) *
                                      idy_sqrd;

                // This is a centered fourth order stencil.
                DyDyu[IDX(i, 6, k)] =
                    (-u[IDX(i, 4, k)] + 16.0 * u[IDX(i, 5, k)] -
                     30.0 * u[IDX(i, 6, k)] + 16.0 * u[IDX(i, 7, k)] -
                     u[IDX(i, 8, k)]) *
                    idy_sqrd_by_12;

                // This is a centered sixth order stencil.
                DyDyu[IDX(i, 7, k)] =
                    (2.0 * u[IDX(i, 4, k)] - 27.0 * u[IDX(i, 5, k)] +
                     270.0 * u[IDX(i, 6, k)] - 490.0 * u[IDX(i, 7, k)] +
                     270.0 * u[IDX(i, 8, k)] - 27.0 * u[IDX(i, 9, k)] +
                     2.0 * u[IDX(i, 10, k)]) *
                    idy_sqrd_by_180;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_UP)) {
        for (int k = kb; k < ke; k++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                // This is a centered sixth order stencil.
                DyDyu[IDX(i, je - 4, k)] =
                    (2.0 * u[IDX(i, je - 7, k)] - 27.0 * u[IDX(i, je - 6, k)] +
                     270.0 * u[IDX(i, je - 5, k)] -
                     490.0 * u[IDX(i, je - 4, k)] +
                     270.0 * u[IDX(i, je - 3, k)] -
                     27.0 * u[IDX(i, je - 2, k)] + 2.0 * u[IDX(i, je - 1, k)]) *
                    idy_sqrd_by_180;

                // This is a centered fourth order stencil.
                DyDyu[IDX(i, je - 3, k)] =
                    (-u[IDX(i, je - 5, k)] + 16.0 * u[IDX(i, je - 4, k)] -
                     30.0 * u[IDX(i, je - 3, k)] + 16.0 * u[IDX(i, je - 2, k)] -
                     u[IDX(i, je - 1, k)]) *
                    idy_sqrd_by_12;

                // This is a centered second order stencil.
                DyDyu[IDX(i, je - 2, k)] =
                    (u[IDX(i, je - 3, k)] - 2.0 * u[IDX(i, je - 2, k)] +
                     u[IDX(i, je - 1, k)]) *
                    idy_sqrd;

                // This is a (totally) shifted second order stencil.
                DyDyu[IDX(i, je - 1, k)] =
                    (-u[IDX(i, je - 4, k)] + 4.0 * u[IDX(i, je - 3, k)] -
                     5.0 * u[IDX(i, je - 2, k)] + 2.0 * u[IDX(i, je - 1, k)]) *
                    idy_sqrd;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DyDyu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
void deriv8642_zz(double *const DzDzu, const double *const u, const double dz,
                  const unsigned int *sz, unsigned bflag) {
    const double idz_sqrd         = 1.0 / (dz * dz);
    const double idz_sqrd_by_12   = idz_sqrd / 12.0;
    const double idz_sqrd_by_180  = idz_sqrd / 180.0;
    const double idz_sqrd_by_5040 = idz_sqrd / 5040.0;

    const int nx                  = sz[0];
    const int ny                  = sz[1];
    const int nz                  = sz[2];
    const int ib                  = 4;
    const int jb                  = 4;
    const int kb                  = 4;
    const int ie                  = sz[0] - 4;
    const int je                  = sz[1] - 4;
    const int ke                  = sz[2] - 4;

    const int n                   = nx * ny;

    for (int j = jb; j < je; j++) {
        for (int i = ib; i < ie; i++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int k = kb; k < ke; k++) {
                const int pp = IDX(i, j, k);

                DzDzu[pp]    = (-9.0 * u[pp - 4 * n] + 128.0 * u[pp - 3 * n] -
                             1008.0 * u[pp - 2 * n] + 8064.0 * u[pp - n] -
                             14350.0 * u[pp] + 8064.0 * u[pp + n] -
                             1008.0 * u[pp + 2 * n] + 128.0 * u[pp + 3 * n] -
                             9.0 * u[pp + 4 * n]) *
                            idz_sqrd_by_5040;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_BACK)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                // This is a (totally) shifted second order stencil.
                DzDzu[IDX(i, j, 4)] =
                    (2.0 * u[IDX(i, j, 4)] - 5.0 * u[IDX(i, j, 5)] +
                     4.0 * u[IDX(i, j, 6)] - u[IDX(i, j, 7)]) *
                    idz_sqrd;

                // This is a centered second order stencil.
                DzDzu[IDX(i, j, 5)] = (u[IDX(i, j, 4)] - 2.0 * u[IDX(i, j, 5)] +
                                       u[IDX(i, j, 6)]) *
                                      idz_sqrd;

                // This is a centered fourth order stencil.
                DzDzu[IDX(i, j, 6)] =
                    (-u[IDX(i, j, 4)] + 16.0 * u[IDX(i, j, 5)] -
                     30.0 * u[IDX(i, j, 6)] + 16.0 * u[IDX(i, j, 7)] -
                     u[IDX(i, j, 8)]) *
                    idz_sqrd_by_12;

                // This is a centered sixth order stencil.
                DzDzu[IDX(i, j, 7)] =
                    (2.0 * u[IDX(i, j, 4)] - 27.0 * u[IDX(i, j, 5)] +
                     270.0 * u[IDX(i, j, 6)] - 490.0 * u[IDX(i, j, 7)] +
                     270.0 * u[IDX(i, j, 8)] - 27.0 * u[IDX(i, j, 9)] +
                     2.0 * u[IDX(i, j, 10)]) *
                    idz_sqrd_by_180;
            }
        }
    }

    if (bflag & (1u << OCT_DIR_FRONT)) {
        for (int j = jb; j < je; j++) {
#ifdef DERIV_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__DERIV_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
            for (int i = ib; i < ie; i++) {
                // This is a centered sixth order stencil.
                DzDzu[IDX(i, j, ke - 4)] =
                    (2.0 * u[IDX(i, j, ke - 7)] - 27.0 * u[IDX(i, j, ke - 6)] +
                     270.0 * u[IDX(i, j, ke - 5)] -
                     490.0 * u[IDX(i, j, ke - 4)] +
                     270.0 * u[IDX(i, j, ke - 3)] -
                     27.0 * u[IDX(i, j, ke - 2)] + 2.0 * u[IDX(i, j, ke - 1)]) *
                    idz_sqrd_by_180;

                // This is a centered fourth order stencil.
                DzDzu[IDX(i, j, ke - 3)] =
                    (-u[IDX(i, j, ke - 5)] + 16.0 * u[IDX(i, j, ke - 4)] -
                     30.0 * u[IDX(i, j, ke - 3)] + 16.0 * u[IDX(i, j, ke - 2)] -
                     u[IDX(i, j, ke - 1)]) *
                    idz_sqrd_by_12;

                // This is a centered second order stencil.
                DzDzu[IDX(i, j, ke - 2)] =
                    (u[IDX(i, j, ke - 3)] - 2.0 * u[IDX(i, j, ke - 2)] +
                     u[IDX(i, j, ke - 1)]) *
                    idz_sqrd;

                // This is a (totally) shifted second order stencil.
                DzDzu[IDX(i, j, ke - 1)] =
                    (-u[IDX(i, j, ke - 4)] + 4.0 * u[IDX(i, j, ke - 3)] -
                     5.0 * u[IDX(i, j, ke - 2)] + 2.0 * u[IDX(i, j, ke - 1)]) *
                    idz_sqrd;
            }
        }
    }

#ifdef DEBUG_DERIVS_COMP
#pragma message("DEBUG_DERIVS_COMP: ON")
    for (int k = kb; k < ke; k++) {
        for (int j = jb; j < je; j++) {
            for (int i = ib; i < ie; i++) {
                const int pp = IDX(i, j, k);
                if (std::isnan(DzDzu[pp]))
                    std::cout << "NAN detected function " << __func__
                              << " file: " << __FILE__ << " line: " << __LINE__
                              << std::endl;
            }
        }
    }
#endif
}

/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
/*----------------------------------------------------------------------;
 *
 *
 *
 *----------------------------------------------------------------------*/
