//
// Created by milinda on 7/25/17.
/**
 *@author Milinda Fernando
 *School of Computing, University of Utah
 *@brief This file contains all the parameters related to BSSN simulation.
 */
//

#pragma once
#include <string.h>

#include <algorithm>

#include <iostream>
#include <toml.hpp>
#include <vector>

#ifdef DENDRO_HYBRID_OMP
#include <omp.h>  // omp_get_max_threads / omp_get_thread_num for the hybrid path
#endif

#include "aeh_bhahaha.h"
#include "bh.h"
#include "dendro.h"
#include "grDef.h"
#include "memory_pool.h"

namespace bssn {

#ifdef DENDRO_USE_NEW_DERIVS
/**
 * @brief Configuration for the object-based derivatives (dendrolib's
 * dendroderivs::DendroDerivatives), selected at compile time via
 * -DDENDRO_USE_NEW_DERIVS. The scheme-name strings pick the operator (e.g.
 * "E6", "JTT6", "KIM4"); see derivs_factory.h for the registry.
 */
extern std::string BSSN_DERIVTYPE_FIRST;          // 1st-derivative scheme
extern std::string BSSN_DERIVTYPE_SECOND;         // 2nd-derivative scheme
// post-RHS filter name for DendroDerivatives ("default" = stencil KO for the
// element order; "KO4Matrix" etc. = matrix-form KO, roundoff vs the stencil)
extern std::string BSSN_DERIV_POSTRHS_FILTER;
extern std::vector<double> BSSN_DERIV_FIRST_COEFFS;
extern std::vector<double> BSSN_DERIV_SECOND_COEFFS;
extern unsigned int BSSN_DERIV_FIRST_MATID;
extern unsigned int BSSN_DERIV_SECOND_MATID;
extern std::string BSSN_DERIV_INMATFILT_FIRST;    // in-matrix filter type
extern std::string BSSN_DERIV_INMATFILT_SECOND;
extern std::vector<double> BSSN_DERIV_INMATFILT_FIRST_COEFFS;
extern std::vector<double> BSSN_DERIV_INMATFILT_SECOND_COEFFS;

// Puncture-block explicit fallback. NBLOCKS: 0 = off, N>=1 = explicit derivs on
// blocks within N-1 block-widths of a puncture. FALLBACK_*: "auto" matches the
// configured scheme's order, else an explicit scheme name (e.g. "E6").
// RADIUS (M, default 0 = off): also explicit on any block whose interior comes
// within RADIUS of a puncture, so the core reaches across block faces.
// TODO(David): experimental (puncture_core 2026-12-23); remove if the q=2 radius test does not adopt it.
extern unsigned int BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS;
extern double BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS;
// PER_POINT (default false): explicit at exactly the points within RADIUS of a
// puncture, whatever block holds them; NBLOCKS is then not used.
// TODO(David): experimental (core_pt 2026-12-26); becomes the rule or goes with RADIUS.
extern bool BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT;
// With PER_POINT: core radius (replaces RADIUS if > 0) and ramp width, in units
// of the mesh's finest spacing; both jump if a remesh changes that level.
// TODO(David): experimental (hybrid_build 2026-12-28); goes with PER_POINT.
extern double BSSN_DERIV_PUNCTURE_CORE_POINTS;
extern double BSSN_DERIV_PUNCTURE_RAMP_POINTS;
extern std::string BSSN_DERIV_PUNCTURE_FALLBACK_FIRST;
extern std::string BSSN_DERIV_PUNCTURE_FALLBACK_SECOND;
// Average the points neighboring blocks share when zipping (default off).
// TODO(David): experiment (2026-12-23); at merge make it the default for
// compact schemes if the long binary run adopts it, else delete.
extern bool BSSN_ZIP_AVERAGE;
// Outer-boundary blocks (bflag != 0) use the explicit 2nd-deriv fallback:
// compact 2nd-deriv wall closures are unstable there.
extern bool BSSN_DERIV_BDY_EXPLICIT_SECOND;
// 0 = whole block; N > 0 = only the N nodes nearest each wall
extern unsigned int BSSN_DERIV_BDY_EXPLICIT_SECOND_ROWS;

/**
 * @brief Non-owning bridge to the BSSNCtx-owned DendroDerivatives instances:
 * one per OpenMP thread so the RHS block loop can thread under the hybrid path
 * (a single Derivs object is not safe for concurrent use; each thread needs its
 * own clone). Index 0 is used when not threaded. The type is forward-declared
 * to keep this header light.
 */
}  // namespace bssn
namespace dendroderivs {
class DendroDerivatives;
}
namespace bssn {
extern std::vector<dendroderivs::DendroDerivatives*> BSSN_DERIVS_POOL;

/** @brief: the calling thread's derivative object (per-thread under
 * DENDRO_HYBRID_OMP; index 0 otherwise). */
inline dendroderivs::DendroDerivatives* active_derivs() {
#ifdef DENDRO_HYBRID_OMP
    return BSSN_DERIVS_POOL[omp_get_thread_num()];
#else
    return BSSN_DERIVS_POOL[0];
#endif
}
#endif

// Group octants into blocks the same way on both sides of z = 0, whatever the
// partition (dendrolib's mirror block rule; default off).
// TODO(David): experiment (2026-12-28); at merge make it the default if the
// compact arms keep the punctures in the plane with it, else delete.
extern bool BSSN_BLOCKS_MIRROR_Z;

extern mem::memory_pool<double> BSSN_MEM_POOL;
/**@brief element order*/
extern unsigned int BSSN_ELE_ORDER;

/**@brief padding width for the blocks*/
extern unsigned int BSSN_PADDING_WIDTH;

/**@brief number of variables*/
static const unsigned int BSSN_NUM_VARS            = 24;

/**@brief number of constraints variables*/
static const unsigned int BSSN_CONSTRAINT_NUM_VARS = 10;

/***@brief number of RK45 stages*/
static const unsigned int BSSN_RK45_STAGES         = 6;

/***@brief number of RK4 stages*/
static const unsigned int BSSN_RK4_STAGES          = 4;

/**@brief number of rk4 stages*/
static const unsigned int BSSN_RK3_STAGES          = 3;

/**@brief: parameter used for adaptive time step update. */
static const double BSSN_SAFETY_FAC                = 0.8;

/**@brief number of internal variables*/
static const unsigned int BSSN_NUM_VARS_INTENL =
    (BSSN_RK45_STAGES + 1) * BSSN_NUM_VARS;

/**@brief CFL stability number number (specifies how dt=BSSN_CFL_FACTOR*dx)*/
extern double BSSN_CFL_FACTOR;

/**@brief amplitude of the Gaussian-enveloped deterministic noise (ID 7),
 * ported from CCZ4 so the two theories can be compared on the same data */
extern double BSSN_NOISE_AMP;

/** @brief the minimum dx spacing of the grid, this needs to be stored and
 * updated */
extern double BSSN_CURRENT_MIN_DX;

/** @brief The ability to scale KO Diss by the conformal factor
 *
 * This comes from the followign paper: https://arxiv.org/pdf/2404.01137.pdf
 */
extern bool BSSN_KO_SIGMA_SCALE_BY_CONFORMAL;

/** @brief The ability to scale KO Diss by the conformal factor
 *
 * This comes from the followign paper: https://arxiv.org/pdf/2404.01137.pdf
 */
extern bool BSSN_KO_SIGMA_SCALE_BY_CONFORMAL_POST_MERGER_ONLY;

/** @brief The amount to scale each of the gauge variables by when conformal KO
 * scaling is on */
extern double BSSN_EPSILON_CAKO_GAUGE;

/** @brief The amount to scale each of the other variables by when conformal KO
 * scaling is on */
extern double BSSN_EPSILON_CAKO_OTHER;

/** @brief The boolean that controls whether or not the CAKO should be enabled
 *
 * This is only an internal variable. The BSSN_KO_SIGMA_SCALE_BY_CONFORMAL
 * controls if it should turn on
 */
extern bool BSSN_CAKO_ENABLED;

/** @brief the parameter that controls the CAHD strength */
extern double BSSN_CAHD_C;

/**@brief CAHD form: "production" (C dx^2 / dt) or "etienne"
 * (C dt dx / dx_min); empty = production*/
extern std::string BSSN_CAHD_FORM;

/**@brief Etienne-form coefficient; < 0 = BSSN_CAHD_C / CFL^2*/
extern double BSSN_CAHD_ETIENNE_C;

/**@brief whether the run damps with the Etienne form (set by the par reader)*/
extern bool BSSN_CAHD_ETIENNE;

/**@brief min bh domain add these to the parameter file.*/
extern double BSSN_COMPD_MIN[3];
/**@brief min bh domain @todo add these to the parameter file. */
extern double BSSN_COMPD_MAX[3];

/** @brief smallest domain width; dt and min dx come from it */
inline double min_domain_width() {
    return std::min({BSSN_COMPD_MAX[0] - BSSN_COMPD_MIN[0],
                     BSSN_COMPD_MAX[1] - BSSN_COMPD_MIN[1],
                     BSSN_COMPD_MAX[2] - BSSN_COMPD_MIN[2]});
}

/**@brief min coords of the OCTREE */
extern double BSSN_OCTREE_MIN[3];
/**@brief max coords of the OCTREE */
extern double BSSN_OCTREE_MAX[3];

/**@brief solution output frequency*/
extern unsigned int BSSN_IO_OUTPUT_FREQ;

/**@brief Gravitational wave data extraction frequency*/
extern unsigned int BSSN_GW_EXTRACT_FREQ;

/**@brief Gravitational wave data extraction frequency (after merger)*/
extern unsigned int BSSN_GW_EXTRACT_FREQ_AFTER_MERGER;

/**@brief timestep norms out put freq.*/
extern unsigned int BSSN_TIME_STEP_OUTPUT_FREQ;

/**@brief remesh test frequency*/
extern unsigned int BSSN_REMESH_TEST_FREQ;

/**@brief remesh test freq. after the merger*/
extern unsigned int BSSN_REMESH_TEST_FREQ_AFTER_MERGER;

/**@brief hard ceiling on total (global) mesh element count; once reached,
 * every refinement path refuses further OCT_SPLIT flags (coarsening still
 * allowed) so a runaway wavelet/onion criterion can't grow the mesh past a
 * bounded compute budget. 0 disables the ceiling. */
extern unsigned int BSSN_MAX_MESH_ELEMENTS;

/**@brief checkpoint store frequency*/
extern unsigned int BSSN_CHECKPT_FREQ;

/**@brief restore the solver from check point if set to 1. */
extern unsigned int BSSN_RESTORE_SOLVER;

/**@brief restore from this checkpoint slot instead of auto-detecting. -1 picks
 * the newer of slots 0/1; slot 3 is the post-merger snapshot, which the
 * auto-detect never considers. Falls back to auto-detect if the slot is
 * missing. */
extern int BSSN_RESTORE_CHECKPT_SLOT;

/**@brief use the block adaptivity and disable the AMR*/
extern unsigned int BSSN_ENABLE_BLOCK_ADAPTIVITY;

/**@brief file prefix for VTU*/
extern std::string BSSN_VTU_FILE_PREFIX;

/**@brief visualization output format: "vtu", "vtkhdf" or "both"*/
extern std::string BSSN_VIS_FORMAT;

/**@brief deflate level (0-9) for VTKHDF output, 0 disables compression*/
extern unsigned int BSSN_VTKHDF_COMPRESSION;

/**@brief file prefix for write check point*/
extern std::string BSSN_CHKPT_FILE_PREFIX;

/**@brief file prefix to write profile info.*/
extern std::string BSSN_PROFILE_FILE_PREFIX;

/**@brief number of refine variables*/
extern unsigned int BSSN_NUM_REFINE_VARS;

/**@brief indices of refine var ids*/
extern unsigned int BSSN_REFINE_VARIABLE_INDICES[BSSN_NUM_VARS];

/**@brief number of evolution variables written to vtu files*/
extern unsigned int BSSN_NUM_EVOL_VARS_VTU_OUTPUT;

/**@brief number of constrint variables written to vtu files*/
extern unsigned int BSSN_NUM_CONST_VARS_VTU_OUTPUT;

/**@brief evolution variable IDs written to vtu files*/
extern unsigned int BSSN_VTU_OUTPUT_EVOL_INDICES[BSSN_NUM_VARS];

/**@brief constraint variable IDs written to vtu files*/
extern unsigned int BSSN_VTU_OUTPUT_CONST_INDICES[BSSN_CONSTRAINT_NUM_VARS];

/**@brief prefered grain sz to use when selecting active npes*/
extern unsigned int BSSN_DENDRO_GRAIN_SZ;

/**@brief AMR coarsening factor (we coarsen if
 * tol<BSSN_DENDRO_AMR_FAC*BSSN_WAVELET_TOL)*/
extern double BSSN_DENDRO_AMR_FAC;
/**@brief post-merger coarsening factor */
extern double BSSN_DENDRO_AMR_FAC_POST_MERGER;

/**@brief: AMR radius for the BH location based refinement. (BH1)*/
extern double BSSN_BH1_AMR_R;

/**@brief: AMR radius for the BH location based refinement. (BH2) */
extern double BSSN_BH2_AMR_R;

/** @brief: AMR ratio for the far factor, this was originally just 2.5, which is
 * why it's the default **/
extern double BSSN_AMR_R_RATIO;

/**@brief: BH Mass. (BH1)*/
extern double BSSN_BH1_MASS;

/**@brief: BH Mass. (BH2)*/
extern double BSSN_BH2_MASS;

/**@brief: skip grid point distance from bh < BSSN_BH1_CONSTRAINT_R when
 * computing the constraint norms for BH1*/
extern double BSSN_BH1_CONSTRAINT_R;

/**@brief: skip grid point distance from bh < BSSN_BH2_CONSTRAINT_R when
 * computing the constraint norms  for BH2*/
extern double BSSN_BH2_CONSTRAINT_R;

/**@brief: if > 0, also write _ConstraintNorms.dat: per-point and
 * volume-weighted norms over the whole mesh, outside the BSSN_BH{1,2}
 * balls, and outside balls of this radius around both BHs. 0 = off.*/
extern double BSSN_CONSTRAINT_FAR_R;

/**@brief: Maximum refinement level for BH1 */
extern unsigned int BSSN_BH1_MAX_LEV;

/**@brief: Maximum refinement level for BH2 */
extern unsigned int BSSN_BH2_MAX_LEV;

/**@brief: grid iterations till the grid converges*/
extern unsigned int BSSN_INIT_GRID_ITER;

/**@brief wavelet tolerance value. */
extern double BSSN_WAVELET_TOL;

/**@brief: wabelet tolernace for GW extration(refinement after the merger)*/
extern double BSSN_GW_REFINE_WTOL;

/**@brief load-imbalance tolerance value. */
extern double BSSN_LOAD_IMB_TOL;
/**@brief: Splitter fix value*/
extern unsigned int BSSN_SPLIT_FIX;

/**@brief: async. communication at a time. (upper bound shoud be BSSN_NUM_VARS)
 */
extern unsigned int BSSN_ASYNC_COMM_K;

/**@brief simulation begin time. */
extern double BSSN_RK_TIME_BEGIN;
/**@brief simulation end time*/
extern double BSSN_RK_TIME_END;
/**@brief rk time step size. */
extern double BSSN_RK45_TIME_STEP_SIZE;

/**@brief rk method type*/
extern unsigned int BSSN_RK_TYPE;

/** desired tolerance value for the rk45 method (adaptive time stepping. )*/
extern double BSSN_RK45_DESIRED_TOL;

/**@brief embedded RK error control: 0 off, 1 estimate (log only), 2 adaptive
 * dt capped at the CFL dt. Needs RK45_CASH_KARP, RKF45 or RK45_DORMAND_PRINCE;
 * BSSN_RK45_DESIRED_TOL is both atol and rtol, BSSN_SAFETY_FAC the safety. */
extern unsigned int BSSN_RK_ERR_CTRL;

/**@brief Black hole 1 */
extern BH BH1;
/**@brief Black hole 2 */
extern BH BH2;

/**@brief: evolved locations of the 0-BH1, 1 BH2*/
extern Point BSSN_BH_LOC[2];

/**@brief BBH initial data type */
extern unsigned int BSSN_ID_TYPE;

/**@brief physical coordinates for grid, x_min */
extern double BSSN_GRID_MIN_X;

/**@brief physical coordinates for grid, x_max */
extern double BSSN_GRID_MAX_X;

/**@brief physical coordinates for grid, y_min */
extern double BSSN_GRID_MIN_Y;

/**@brief physical coordinates for grid, y_max */
extern double BSSN_GRID_MAX_Y;

/**@brief physical coordinates for grid, z_min */
extern double BSSN_GRID_MIN_Z;

/**@brief physical coordinates for grid, z_max */
extern double BSSN_GRID_MAX_Z;

/**@brief physical coordinates for the blk adaptive x_min*/
extern double BSSN_BLK_MIN_X;

/**@brief physical coordinates for the blk adaptive x_min*/
extern double BSSN_BLK_MIN_Y;

/**@brief physical coordinates for the blk adaptive x_min*/
extern double BSSN_BLK_MIN_Z;

/**@brief physical coordinates for the blk adaptive x_min*/
extern double BSSN_BLK_MAX_X;

/**@brief physical coordinates for the blk adaptive x_min*/
extern double BSSN_BLK_MAX_Y;

/**@brief physical coordinates for the blk adaptive x_min*/
extern double BSSN_BLK_MAX_Z;

/**@brief: dimension of the grid*/
extern unsigned int BSSN_DIM;

/**@brief: minimum refinement level default=2*/
extern unsigned int BSSN_MINDEPTH;

/**@brief: max refinement level*/
extern unsigned int BSSN_MAXDEPTH;

/**@brief: lambda values for evolution */
extern unsigned int BSSN_LAMBDA[4];

/**@brief: lambda values for evolution */
extern double BSSN_LAMBDA_F[2];

/**@brief : parameters for eta_damping function */
extern double BSSN_ETA_R0;
extern double BSSN_ETA_POWER[2];

// Sommerfeld rhs on the N nodes nearest each outer wall (1 = wall node only);
// rhs_experimental.cpp only, pristine rhs.cpp ignores it
extern unsigned int BSSN_SOMMERFELD_LAYERS;

/**@brief : parameters for RIT eta_damping function */
extern double RIT_ETA_OUTER;
extern double RIT_ETA_CENTRAL;
extern double RIT_ETA_WIDTH;

/**@brief: lambda values for evolution */
extern double BSSN_TRK0;

/**@brief: base value for eta in evolution */
extern double ETA_CONST;

/**@brief: eta_R0, radius where eta is damped for evolution */
extern double ETA_R0;

/**@brief: eta damping for evolution */
extern double ETA_DAMPING;

/**@brief: eta damping exponent for evolution */
extern double ETA_DAMPING_EXP;

/**@brief: chi floor value */
extern double CHI_FLOOR;

/**@brief: Kreiss-Oliger dissipation */
extern double KO_DISS_SIGMA;

/**@brief: BSSN_USE_WAVELET_TOL_FUNCTION */
extern unsigned int BSSN_USE_WAVELET_TOL_FUNCTION;

/**@brief: BSSN_WAVELET_TOL_FUNCTION_R0 */
extern double BSSN_WAVELET_TOL_FUNCTION_R0;

/**@brief: BSSN_WAVELET_TOL_FUNCTION_R0 */
extern double BSSN_WAVELET_TOL_FUNCTION_R1;

/**@brief: BSSN_WAVELET_TOL_MAX */
extern double BSSN_WAVELET_TOL_MAX;

/**@brief: eta function parameters*/
extern double BSSN_ETA_R0;

/**@brief: eta function parameters (powers)*/
extern double BSSN_ETA_POWER[2];

/**@brief: xi parameters to change between different gauge conditions*/
extern unsigned int BSSN_XI[3];

/**@brief: @david can you please add some comeents for these parameters. */
extern unsigned int BSSN_DISSIPATION_NC;

/**@brief: @david can you please add some comeents for these parameters. */
extern unsigned int BSSN_DISSIPATION_S;

/**@brief: tolerance for refinement based on EH */
extern double BSSN_EH_REFINE_VAL;

/**@brief: tolerance for coarsen based on EH */
extern double BSSN_EH_COARSEN_VAL;

/**@brief: refinement mode for the application*/
extern RefinementMode BSSN_REFINEMENT_MODE;

/**@brief: option to enable if the set refinement mode should be used for
 * initial grid converge */
extern bool BSSN_USE_SET_REF_MODE_FOR_INITIAL_CONVERGE;

/**@brief: write the slice normal to z instead of the full volume. The X, Y
 * and Z slice switches combine: any that are set are all written*/
extern bool BSSN_VTU_Z_SLICE_ONLY;

/**@brief: write the slice normal to x instead of the full volume*/
extern bool BSSN_VTU_X_SLICE;

/**@brief: write the slice normal to y instead of the full volume*/
extern bool BSSN_VTU_Y_SLICE;

/**@brief TS off set for LTS in BSSN*/
extern unsigned int BSSN_LTS_TS_OFFSET;

/**@brief to track if a merged checkpoint file is writte.*/
extern bool BSSN_MERGED_CHKPT_WRITTEN;

/**@brief BSSN RK coordinate time*/
extern double BSSN_CURRENT_RK_COORD_TIME;

/**@brief BSSN RK step*/
extern unsigned int BSSN_CURRENT_RK_STEP;

/***@brief: derivs workspace*/
extern double* BSSN_DERIV_WORKSPACE;

/**@brief: per-thread stride into BSSN_DERIV_WORKSPACE. Under DENDRO_HYBRID_OMP
 * the workspace holds one such slab per OpenMP thread so the RHS block loop can
 * be threaded; each thread uses BSSN_DERIV_WORKSPACE + tid * stride. */
extern size_t BSSN_DERIV_WORKSPACE_STRIDE;

/**@brief: number of per-thread deriv-workspace slabs / DendroDerivatives pool
 * clones allocated under DENDRO_HYBRID_OMP (= omp_get_max_threads() captured at
 * workspace allocation). Every tid-indexed parallel region (RHS, constraints)
 * pins num_threads() to this so omp_get_thread_num() can never index past the
 * allocated slabs/pool. Stays 1 when the flag is off. */
extern unsigned int BSSN_HYBRID_NTHREADS;

/**@brief: OpenMP schedule for the production RHS block loop (rhs.cpp, which uses
 * schedule(runtime)). Format "kind[,chunk]" with kind in
 * {static,dynamic,guided,auto}; "" / "env" / "runtime" mean "do not override"
 * (honor OMP_SCHEDULE / the historical dynamic,1 default). A bare "static" is the
 * NUMA-locality variant -- each thread owns a contiguous block range matching the
 * static first-touch of the unzip buffers. Only consulted under DENDRO_HYBRID_OMP.
 * See bssn::set_rhs_omp_schedule(). Precedence: this parfile value > OMP_SCHEDULE
 * env > dynamic,1. */
extern std::string BSSN_HYBRID_RHS_SCHEDULE;

/** @brief: do the RK4 update of each block inside the RHS block loop, while its
 * RHS is in cache. Same scheme, so results differ by roundoff only. Needs RK4,
 * DENDRO_HYBRID_OMP, DENDRO_ZIP_PLAN and BSSN_RK_FUSE, an RHS schedule other
 * than "balanced", and BSSN_ZIP_AVERAGE off. The RHS timers then include the
 * update and the zip, whose own timer stays zero.
 * TODO: (DFVK) make this the default and drop the key once a production run used
 * it.*/
extern bool BSSN_RK_UPDATE_IN_RHS;

/** @brief: Nyquist goal for nyquist-based refinement **/
extern unsigned int BSSN_NYQUIST_M;

/** @brief Levels added to the refinement floor about the merged hole, which is
 * set from the box width alone; a run one level deeper than another sets 1 more,
 * so both keep the same level structure after merger. **/
extern int BSSN_POST_MERGER_LEVEL_OFFSET;

extern bool BSSN_SCALE_VTU_AND_GW_EXTRACTION;

// terminal_output RMS-deviation-from-flat norm selection (matches CCZ4 dump):
// variable index lists (count = list length). Empty -> off.
extern std::vector<unsigned int> BSSN_TERMINAL_OUTPUT_EVOL_INDICES;
extern std::vector<unsigned int> BSSN_TERMINAL_OUTPUT_CONST_INDICES;

extern unsigned int BSSN_GW_EXTRACT_FREQ_TRUE;

extern unsigned int BSSN_IO_OUTPUT_FREQ_TRUE;

/**@brief level-scale an output cadence. 0 in, 0 out: a disabled frequency must
 * survive the shift, and a live one must not be shifted away to look disabled. */
inline unsigned int scaleOutputFreq(unsigned int freq, unsigned int levelShift) {
    return (freq == 0) ? 0u : std::max(1u, freq >> levelShift);
}

extern double BSSN_SSL_SIGMA;
extern double BSSN_SSL_H;

// merger time storage to access outside ctx obj
extern double BSSN_BH_MERGE_TIME;
extern unsigned int BSSN_BH_MERGE_STEP;

// note ko derivs are not included
#ifdef BSSN_USE_ADVECTIVE_DERIVS
const unsigned int BSSN_NUM_DERIVS = 138 + 74;
#else
const unsigned int BSSN_NUM_DERIVS = 138;
#endif

extern std::string DENDRO_LOG_FILE;
// DEBUG is 1
extern int DENDRO_LOG_FILE_LEVEL;
// INFO is 2
extern int DENDRO_LOG_CONSOLE_LEVEL;

extern bool DENDRO_LOG_FORCE_FILE_FLUSH;

void readParamTOMLFile(const char* fName, MPI_Comm comm);
void writeParamTOMLFile(const char* fName, MPI_Comm comm);

}  // namespace bssn

namespace TPID {
static const double TP_epsilon              = 1.0e-6;
static const int swap_xz                    = 0;
static const int use_sources                = 0;
static const int rescale_sources            = 0;
static const int use_external_initial_guess = 0;
static const int do_residuum_debug_output   = 1;
static const int do_initial_debug_output    = 1;
static const int multiply_old_lapse         = 0;
static const double TP_Tiny                 = 1.0e-15;
static const double TP_Extend_Radius        = 0.0;
static const int Newton_maxit               = 15;

extern double target_M_plus;
extern double target_M_minus;
extern double par_m_plus;
extern double par_m_minus;
extern double par_b;
extern double par_P_plus[3];
extern double par_P_minus[3];
extern double par_S_plus[3];
extern double par_S_minus[3];
extern double center_offset[3];
extern double initial_lapse_psi_exponent;
extern int npoints_A;
extern int npoints_B;
extern int npoints_phi;
extern int give_bare_mass;
extern int initial_lapse;
extern int solve_momentum_constraint;
extern int grid_setup_method;
extern int verbose;
extern double adm_tol;
extern double Newton_tol;
extern std::string FILE_PREFIX;
extern bool replace_lapse_with_sqrt_chi;
}  // namespace TPID

/**@brief parameters related to BH location extraction*/
namespace BHLOC {
// Note: Current implementation of the BH location extraction is simple
// clustering property based on the initial location of the BH Later we can add
// the code to compute the BH locations based on the event horizon extraction.

/**@brief variable ID used for BH location extraction*/
extern unsigned int EXTRACTION_VAR_ID;

/**@brief tolerance for BH extraction*/
extern double EXTRACTION_TOL;

}  // namespace BHLOC

/**@brief parameters related to GW extraction*/
namespace GW {

/**@brief max allowed radii values*/
static const unsigned int BSSN_GW_MAX_RADAII       = 20;

/**@brief max allowed lmode values*/
static const unsigned int BSSN_GW_MAX_LMODES       = 8;

/**@brief largest l in the harmonic table*/
static const unsigned int BSSN_GW_MAX_L            = 10;

static const unsigned int BSSN_GW_LEBEDEV_PREC     = 25;

/**@brief: GW output precision in .dat files*/
static const unsigned int BSSN_GW_OUTPUT_PRECISION = 10;

/**@brief: number of different radius values for psi4 poly fit*/
extern unsigned int BSSN_GW_NUM_RADAII;

/**@brief: number of L mode values*/
extern unsigned int BSSN_GW_NUM_LMODES;

/**@brief: vallues of extraction radaii*/
extern double BSSN_GW_RADAII[BSSN_GW_MAX_RADAII];

/**@brief: value of the spin*/
extern unsigned int BSSN_GW_SPIN;

/**@brief values for l modes in SWSH*/
extern unsigned int BSSN_GW_L_MODES[BSSN_GW_MAX_LMODES];

}  // namespace GW

namespace AEH {

extern std::unique_ptr<dendro_aeh::AEH_BHaHAHA> ah_bah;

/**@brief absolute tolerance for AH convergence*/
extern double AEH_ATOL;
extern std::vector<int> MAX_ITERATIONS;

extern unsigned int N_HORIZONS;
extern unsigned int N_RESOLUTIONS_MULTIGRID;
extern std::vector<double> INITIAL_X_CENTER;
extern std::vector<double> INITIAL_Y_CENTER;
extern std::vector<double> INITIAL_Z_CENTER;
extern std::vector<double> M_SCALE;
extern std::vector<double> CFL_FACTOR;
extern std::vector<double> THETA_L2_M_TOL;
extern std::vector<double> THETA_LINF_M_TOL;
extern std::vector<double> ETA_DAMP_M;
extern std::vector<double> KO_STRENGTH;
extern std::vector<double> MAX_SEARCH_RADIUS;
extern std::vector<int> NR_INTERP_MAX;
extern int NTHETA_MAX;
extern int NPHI_MAX;
extern std::string AEH_SAVE_DIR;
extern int NUM_RESOLUTIONS_AFTER_FIND;
extern std::vector<int> NTHETA_ARRAY;
extern std::vector<int> NPHI_ARRAY;
extern int ENABLE_ETA_VARYING_ALG;
extern int VERBOSITY_LEVEL;

// these indices will be extracted for the AEH solver internally, they MUST
// match up with the lambda that will be written
const std::vector<int> AEH_INDICES = {
    bssn::U_CHI,    bssn::U_K,      bssn::U_SYMAT0, bssn::U_SYMAT1,
    bssn::U_SYMAT2, bssn::U_SYMAT3, bssn::U_SYMAT4, bssn::U_SYMAT5,
    bssn::U_SYMGT0, bssn::U_SYMGT1, bssn::U_SYMGT2, bssn::U_SYMGT3,
    bssn::U_SYMGT4, bssn::U_SYMGT5};

/**@brief lmax used for AH surface parameterization*/
extern unsigned int AEH_LMAX;

/**@brief quadrature points in the theta direction*/
extern unsigned int AEH_Q_THETA;

/**@brief quadrature points in the phi direction*/
extern unsigned int AEH_Q_PHI;

/**@brief number of max. iterations for AH solver*/
extern unsigned int AEH_MAXITER;

/**@brief relative tolerance for AH convergence*/
extern double AEH_RTOL;

extern unsigned int AEH_SOLVER_FREQ;

/***@brief AEH update A = (alpha / (lmax * (lmax + 1)))  + beta  and B=
 * beta/alpha and dlambda = A / (1 + B * l * (l + 1) ) */
extern double AEH_ALPHA;

/***@brief AEH update A = (alpha / (lmax * (lmax + 1)))  + beta  and B=
 * beta/alpha and dlambda = A / (1 + B * l * (l + 1) ) */
extern double AEH_BETA;

}  // namespace AEH

namespace CCE {

/**@brief master switch: if false, writeCceWorldtube() is never called
 * (CCE_OUTPUT_FREQ is also independently checked at the call site, but
 * this flag exists so a worldtube-writer build can be disabled outright
 * without needing to zero out CCE_OUTPUT_FREQ specifically). */
extern bool CCE_ENABLED;

/**@brief how many timesteps between worldtube writes -- 0 disables
 * writing. See Dendro_CCE_v2.0.md Section 7 for the recommendation to use
 * something like 10-100 rather than every step for production runs, once
 * a real accuracy/cost tradeoff has been characterized; the compiled-in
 * default of 1 is intentionally conservative (every step) for initial
 * testing/validation against the analytic test suite (Section 8). */
extern unsigned int CCE_OUTPUT_FREQ;

/**@brief path to the output worldtube HDF5 file. */
extern std::string CCE_OUTPUT_FILE;

/**@brief SWSH angular resolution for the worldtube's own nodal grid (NOT
 * necessarily the same as the downstream CharacteristicExtract executable's
 * own Cce.LMax -- see Dendro_CCE_v2.0.md Section 6 for why there is no
 * fixed relationship between the two for the AdmMetricNodal format, and
 * why this may need to be set higher than Cce.LMax for adequate
 * antialiasing margin. Default 20, matching the SpECTRE tutorial's
 * documented Cce.LMax example value -- see the TODO below on making this
 * independently configurable/higher. */
extern unsigned int CCE_LMAX;

/**@brief NOT consumed by the worldtube writer itself or by
 * PreprocessCceWorldtube (confirmed: FilterLMax is a CharacteristicExtract-
 * only option, see Dendro_CCE_v2.0.md Section 6, Question 2) -- stored
 * here purely so CCE_LMAX and CCE_FILTER_LMAX live in one place in the
 * .par file for a user to bump together (e.g. to 24/22 for a higher-
 * resolution run) when hand-writing the downstream CharacteristicExtract
 * input YAML, per the project's request. */
extern unsigned int CCE_FILTER_LMAX;

/**@brief worldtube extraction coordinate radius, in code units (= M for
 * mass-normalized configs). Defaults to the max of GW::BSSN_GW_RADAII
 * (computed once at parameter-parse time, after GW::BSSN_GW_RADAII itself
 * has been parsed -- see parameters.cpp), matching the project's decision
 * to use the outermost existing GW-extraction radius as the CCE worldtube
 * radius until larger radii become available. Can be overridden
 * explicitly via CCE_PARAMS.CCE_EXTRACTION_RADIUS in the .par file. */
extern double CCE_EXTRACTION_RADIUS;

// TODO(generalize): CCE_LMAX/CCE_FILTER_LMAX/CCE_EXTRACTION_RADIUS are
// currently simple scalars with fixed defaults (20/18/max(GW radii)) per
// an explicit "do it this way for now" instruction -- a natural next step
// is to make these (and the antialiasing-margin question flagged above)
// first-class, independently documented .par file options rather than
// silent compiled-in defaults, so a user wanting a higher-resolution run
// doesn't need to edit source.

}  // namespace CCE
