#ifndef _DERVS_H
#define _DERVS_H

#include <cmath>

#include "TreeNode.h"

#define IDX(i, j, k) ((i) + nx * ((j) + ny * (k)))

// stores the padding width.
extern unsigned int DERIV_PW;

// avx vector length
#define __DERIV_AVX_SIMD_LEN__ 16
#define __RHS_AVX_SIMD_LEN__   16
#define __DEFAULT_AVX_SIMD_LEN 16

extern void (*deriv_x)(double *const, const double *const, const double,
                       const unsigned int *, unsigned);
extern void (*deriv_y)(double *const, const double *const, const double,
                       const unsigned int *, unsigned);
extern void (*deriv_z)(double *const, const double *const, const double,
                       const unsigned int *, unsigned);

extern void (*deriv_xx)(double *const, const double *const, const double,
                        const unsigned int *, unsigned);
extern void (*deriv_yy)(double *const, const double *const, const double,
                        const unsigned int *, unsigned);
extern void (*deriv_zz)(double *const, const double *const, const double,
                        const unsigned int *, unsigned);

extern void (*ko_deriv_x)(double *const, const double *const, const double,
                          const unsigned int *, unsigned);
extern void (*ko_deriv_y)(double *const, const double *const, const double,
                          const unsigned int *, unsigned);
extern void (*ko_deriv_z)(double *const, const double *const, const double,
                          const unsigned int *, unsigned);

void set_appropriate_derivs(const unsigned pw);

// derivative order this binary was compiled for, 0 if none was selected
unsigned bssn_compiled_deriv_order();

#ifdef DENDRO_USE_NEW_DERIVS
/**
 * @brief Swap the central 1st/2nd-derivative pointers to the explicit
 * puncture-block fallbacks (on=true) or back (on=false). Called per block, not
 * per derivative; relies on the serial per-block RHS loop.
 */
void set_block_explicit_derivs(bool on);

/**
 * @brief Like set_block_explicit_derivs, but swaps only the pure 2nd-derivative
 * pointers. Used on physical-boundary blocks (BSSN_DERIV_BDY_EXPLICIT_SECOND).
 */
void set_block_explicit_second(bool on);

// should this block take the explicit 2nd-deriv fallback for the outer wall?
bool is_bdy_second_block(unsigned bflag);

#ifdef BSSN_DERIV_TRIM
// xy/xz/yz of u plus the grad_x/grad_y feeders, trimmed to what the chains read
void deriv_mixed_set(double *const dxy, double *const dxz, double *const dyz,
                     double *const ux, double *const uy, const double *const u,
                     const double dx, const double dy, const double dz,
                     const unsigned int *sz, unsigned bflag);
#endif

/**
 * @brief Does a puncture lie in this block (interior bounds expanded by
 * BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS-1 block widths), or within
 * BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS of its interior? Shared by the RHS and
 * the constraints so the two cannot disagree about which blocks are punctures.
 */
bool is_puncture_block(const double *pmin, const double *pmax,
                       const unsigned int *sz, unsigned int pw);

/**
 * @brief Select this block's puncture-core derivatives until
 * end_puncture_block(). Without BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT: the
 * whole block is explicit if is_puncture_block. With it: each point within
 * puncture_core_radius() of a puncture takes the explicit value, each point
 * beyond a further puncture_core_ramp() the configured one, and a point between
 * them (1 - w) explicit + w configured, w rising smoothly from 0 to 1.
 * @return false (and nothing selected) when no point of the block is explicit
 */
bool begin_puncture_block(const double *pmin, const double *pmax,
                          const unsigned int *sz, unsigned int pw);
void end_puncture_block();

/** Radius of the per-point core, in M. */
double puncture_core_radius();
/** Width of the ramp outside the per-point core, in M. */
double puncture_core_ramp();
#endif

void deriv42_x_wrapper(double *const Dxu, const double *const u,
                       const double dx, const unsigned int *sz, unsigned bflag,
                       const unsigned pw);

void deriv42_y_wrapper(double *const Dyu, const double *const u,
                       const double dy, const unsigned int *sz, unsigned bflag,
                       const unsigned pw);

void deriv42_z_wrapper(double *const Dzu, const double *const u,
                       const double dz, const unsigned int *sz, unsigned bflag,
                       const unsigned pw);

void deriv42_x(double *const Dxu, const double *const u, const double dx,
               const unsigned int *sz, unsigned bflag);
void deriv42_y(double *const Dyu, const double *const u, const double dy,
               const unsigned int *sz, unsigned bflag);
void deriv42_z(double *const Dzu, const double *const u, const double dz,
               const unsigned int *sz, unsigned bflag);

void deriv42_x_pw2(double *const Dxu, const double *const u, const double dx,
                   const unsigned int *sz, unsigned bflag);
void deriv42_y_pw2(double *const Dyu, const double *const u, const double dy,
                   const unsigned int *sz, unsigned bflag);
void deriv42_z_pw2(double *const Dzu, const double *const u, const double dz,
                   const unsigned int *sz, unsigned bflag);

void deriv42_x_pw4(double *const Dxu, const double *const u, const double dx,
                   const unsigned int *sz, unsigned bflag);
void deriv42_y_pw4(double *const Dyu, const double *const u, const double dy,
                   const unsigned int *sz, unsigned bflag);
void deriv42_z_pw4(double *const Dzu, const double *const u, const double dz,
                   const unsigned int *sz, unsigned bflag);

void deriv42adv_x(double *const Dxu, const double *const u, const double dx,
                  const unsigned int *sz, const double *const betax,
                  unsigned bflag);
void deriv42adv_y(double *const Dyu, const double *const u, const double dy,
                  const unsigned int *sz, const double *const betay,
                  unsigned bflag);
void deriv42adv_z(double *const Dzu, const double *const u, const double dz,
                  const unsigned int *sz, const double *const betaz,
                  unsigned bflag);

void deriv42_xx(double *const DxDxu, const double *const u, const double dx,
                const unsigned int *sz, unsigned bflag);
void deriv42_yy(double *const Du, const double *const u, const double dy,
                const unsigned int *sz, unsigned bflag);
void deriv42_zz(double *const Du, const double *const u, const double dz,
                const unsigned int *sz, unsigned bflag);

void deriv42_xx_pw2(double *const DxDxu, const double *const u, const double dx,
                    const unsigned int *sz, unsigned bflag);
void deriv42_yy_pw2(double *const Du, const double *const u, const double dy,
                    const unsigned int *sz, unsigned bflag);
void deriv42_zz_pw2(double *const Du, const double *const u, const double dz,
                    const unsigned int *sz, unsigned bflag);

void deriv42_xx_pw4(double *const DxDxu, const double *const u, const double dx,
                    const unsigned int *sz, unsigned bflag);
void deriv42_yy_pw4(double *const Du, const double *const u, const double dy,
                    const unsigned int *sz, unsigned bflag);
void deriv42_zz_pw4(double *const Du, const double *const u, const double dz,
                    const unsigned int *sz, unsigned bflag);

void ko_deriv21_x(double *const Du, const double *const u, const double dx,
                  const unsigned int *sz, unsigned bflag);
void ko_deriv21_y(double *const Du, const double *const u, const double dy,
                  const unsigned int *sz, unsigned bflag);
void ko_deriv21_z(double *const Du, const double *const u, const double dz,
                  const unsigned int *sz, unsigned bflag);

void ko_deriv42_x(double *const Du, const double *const u, const double dx,
                  const unsigned int *sz, unsigned bflag);
void ko_deriv42_y(double *const Du, const double *const u, const double dy,
                  const unsigned int *sz, unsigned bflag);
void ko_deriv42_z(double *const Du, const double *const u, const double dz,
                  const unsigned int *sz, unsigned bflag);

void ko_pw4_deriv42_x(double *const Du, const double *const u, const double dx,
                      const unsigned int *sz, unsigned bflag);
void ko_pw4_deriv42_y(double *const Du, const double *const u, const double dy,
                      const unsigned int *sz, unsigned bflag);
void ko_pw4_deriv42_z(double *const Du, const double *const u, const double dz,
                      const unsigned int *sz, unsigned bflag);

void disstvb3_x(double *const Du, const double *const u,
                const double *const lam, const double dx,
                const unsigned int *sz, unsigned bflag);
void disstvb3_y(double *const Du, const double *const u,
                const double *const lam, const double dx,
                const unsigned int *sz, unsigned bflag);
void disstvb3_z(double *const Du, const double *const u,
                const double *const lam, const double dx,
                const unsigned int *sz, unsigned bflag);

void disstvb5_x(double *const Du, const double *const u,
                const double *const lam, const double dx,
                const unsigned int *sz, unsigned bflag);
void disstvb5_y(double *const Du, const double *const u,
                const double *const lam, const double dx,
                const unsigned int *sz, unsigned bflag);
void disstvb5_z(double *const Du, const double *const u,
                const double *const lam, const double dx,
                const unsigned int *sz, unsigned bflag);

// 6th order derivatives.

void deriv644_x_wrapper(double *const Dxu, const double *const u,
                        const double dx, const unsigned int *sz, unsigned bflag,
                        const unsigned pw);
void deriv644_y_wrapper(double *const Dyu, const double *const u,
                        const double dy, const unsigned int *sz, unsigned bflag,
                        const unsigned pw);
void deriv644_z_wrapper(double *const Dzu, const double *const u,
                        const double dz, const unsigned int *sz, unsigned bflag,
                        const unsigned pw);

void deriv644_x(double *const Dxu, const double *const u, const double dx,
                const unsigned int *sz, unsigned bflag);
void deriv644_y(double *const Dyu, const double *const u, const double dy,
                const unsigned int *sz, unsigned bflag);
void deriv644_z(double *const Dzu, const double *const u, const double dz,
                const unsigned int *sz, unsigned bflag);

void deriv644_xx(double *const DxDxu, const double *const u, const double dx,
                 const unsigned int *sz, unsigned bflag);
void deriv644_yy(double *const Du, const double *const u, const double dy,
                 const unsigned int *sz, unsigned bflag);
void deriv644_zz(double *const Du, const double *const u, const double dz,
                 const unsigned int *sz, unsigned bflag);

void deriv644_x_pw4(double *const Dxu, const double *const u, const double dx,
                    const unsigned int *sz, unsigned bflag);
void deriv644_y_pw4(double *const Dyu, const double *const u, const double dy,
                    const unsigned int *sz, unsigned bflag);
void deriv644_z_pw4(double *const Dzu, const double *const u, const double dz,
                    const unsigned int *sz, unsigned bflag);

void deriv644_xx_pw4(double *const DxDxu, const double *const u,
                     const double dx, const unsigned int *sz, unsigned bflag);
void deriv644_yy_pw4(double *const Du, const double *const u, const double dy,
                     const unsigned int *sz, unsigned bflag);
void deriv644_zz_pw4(double *const Du, const double *const u, const double dz,
                     const unsigned int *sz, unsigned bflag);

// 8th order derivatives.

void deriv8642_x_wrapper(double *const Dxu, const double *const u,
                         const double dx, const unsigned int *sz,
                         unsigned bflag, const unsigned pw);
void deriv8642_y_wrapper(double *const Dyu, const double *const u,
                         const double dy, const unsigned int *sz,
                         unsigned bflag, const unsigned pw);
void deriv8642_z_wrapper(double *const Dzu, const double *const u,
                         const double dz, const unsigned int *sz,
                         unsigned bflag, const unsigned pw);

void deriv8642_x(double *const Dxu, const double *const u, const double dx,
                 const unsigned int *sz, unsigned bflag);
void deriv8642_y(double *const Dyu, const double *const u, const double dy,
                 const unsigned int *sz, unsigned bflag);
void deriv8642_z(double *const Dzu, const double *const u, const double dz,
                 const unsigned int *sz, unsigned bflag);

void deriv8642_xx(double *const DxDxu, const double *const u, const double dx,
                  const unsigned int *sz, unsigned bflag);
void deriv8642_yy(double *const Du, const double *const u, const double dy,
                  const unsigned int *sz, unsigned bflag);
void deriv8642_zz(double *const Du, const double *const u, const double dz,
                  const unsigned int *sz, unsigned bflag);

// these are the derivs that will be used in the SOLVER CODE based on the FD
// derivative order.
// #ifdef BSSN_USE_4TH_ORDER_DERIVS
// #define deriv_x deriv42_x_wrapper
// #define deriv_y deriv42_y_wrapper
// #define deriv_z deriv42_z_wrapper
//
// #define deriv_xx deriv42_xx
// #define deriv_yy deriv42_yy
// #define deriv_zz deriv42_zz
//
// #define adv_deriv_x deriv42adv_x
// #define adv_deriv_y deriv42adv_y
// #define adv_deriv_z deriv42adv_z
//
// #define ko_deriv_x ko_deriv42_x
// #define ko_deriv_y ko_deriv42_y
// #define ko_deriv_z ko_deriv42_z
// #endif
//
// #ifdef BSSN_USE_6TH_ORDER_DERIVS
// #define deriv_x deriv644_x_wrapper
// #define deriv_y deriv644_y_wrapper
// #define deriv_z deriv644_z_wrapper
//
// #define deriv_xx deriv644_xx
// #define deriv_yy deriv644_yy
// #define deriv_zz deriv644_zz
//
// #define adv_deriv_x deriv644adv_x
// #define adv_deriv_y deriv644adv_y
// #define adv_deriv_z deriv644adv_z
//
// #define ko_deriv_x ko_deriv42_x
// #define ko_deriv_y ko_deriv42_y
// #define ko_deriv_z ko_deriv42_z
// #endif
//
// #ifdef BSSN_USE_8TH_ORDER_DERIVS
// #define deriv_x deriv8642_x
// #define deriv_y deriv8642_y
// #define deriv_z deriv8642_z
//
// #define deriv_xx deriv8642_xx
// #define deriv_yy deriv8642_yy
// #define deriv_zz deriv8642_zz
//
// #define ko_deriv_x ko_pw4_deriv42_x
// #define ko_deriv_y ko_pw4_deriv42_y
// #define ko_deriv_z ko_pw4_deriv42_z
// #endif

#endif
