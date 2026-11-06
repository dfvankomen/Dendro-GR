/**
 * @file bssnCtx.cpp
 * @author Milinda Fernando (milinda@cs.utah.edu)
 * @brief BSSN contex file.
 * @version 0.1
 * @date 2019-12-20
 *
 * School of Computing, University of Utah.
 * @copyright Copyright (c) 2019
 *
 */

#include "bssnCtx.h"

#include "enuts.h"
#include "bssn_partitioning.h"

#include <mpi.h>
#include <sys/types.h>

#include <array>
#include <cstdint>
#include <cstring>
#include <set>

#include "bssnChkptSchema.h"
#include <string>

#include <iomanip>
#include <limits>
#include <vector>

#include "grUtils.h"
#include "logger.h"
#include "mathUtils.h"   // normRMSE, vecMin/vecMax(ptr,n,comm)
#include "meshUtils.h"   // calculateL2FullMeshIntegration, integrateScalarFieldOnMesh
#include "parUtils.h"
#include "parameters.h"

#ifdef DENDRO_USE_NEW_DERIVS
#include "derivatives.h"
#include "derivatives/derivs_utils.h"  // prewarm_kernel_cache, BlockShape

namespace {
/**
 * @brief Build (once) a per-thread pool of DendroDerivatives clones from the
 * BSSN_DERIV_* parameters, publish their raw pointers through
 * bssn::BSSN_DERIVS_POOL, and size each clone's workspace to the largest block
 * on the current mesh. Under DENDRO_HYBRID_OMP the pool has one entry per
 * OpenMP thread (a single Derivs object is not safe for concurrent use), so the
 * RHS block loop can be threaded; otherwise it is a single entry. Called right
 * before each set_appropriate_derivs() so the wrappers have live objects before
 * the first RHS evaluation.
 */
void bssn_setup_new_derivs(
    std::vector<std::unique_ptr<dendroderivs::DendroDerivatives>>& pool,
    const ot::Mesh* mesh) {
#ifdef DENDRO_HYBRID_OMP
    const unsigned int n_threads = (unsigned int)omp_get_max_threads();
#else
    const unsigned int n_threads = 1;
#endif
    if (pool.size() != n_threads) {
        pool.clear();
        // construct the prototype, then clone it for the remaining threads
        // (DendroDerivatives' copy ctor clones the internal operators).
        pool.push_back(std::make_unique<dendroderivs::DendroDerivatives>(
            bssn::BSSN_DERIVTYPE_FIRST, bssn::BSSN_DERIVTYPE_SECOND,
            bssn::BSSN_ELE_ORDER, bssn::BSSN_DERIV_FIRST_COEFFS,
            bssn::BSSN_DERIV_SECOND_COEFFS, bssn::BSSN_DERIV_FIRST_MATID,
            bssn::BSSN_DERIV_SECOND_MATID, bssn::BSSN_DERIV_INMATFILT_FIRST,
            bssn::BSSN_DERIV_INMATFILT_SECOND,
            bssn::BSSN_DERIV_INMATFILT_FIRST_COEFFS,
            bssn::BSSN_DERIV_INMATFILT_SECOND_COEFFS,
            bssn::BSSN_DERIV_POSTRHS_FILTER,
            bssn::BSSN_DERIV_PUNCTURE_FALLBACK_FIRST,
            bssn::BSSN_DERIV_PUNCTURE_FALLBACK_SECOND));
        for (unsigned int t = 1; t < n_threads; t++)
            pool.push_back(std::make_unique<dendroderivs::DendroDerivatives>(
                *pool[0]));
    }

    // publish raw (non-owning) pointers for the wrappers / experimental RHS
    bssn::BSSN_DERIVS_POOL.resize(pool.size());
    for (size_t t = 0; t < pool.size(); t++)
        bssn::BSSN_DERIVS_POOL[t] = pool[t].get();

    if (mesh && mesh->isActive()) {
        unsigned int max_blk_sz               = 0;
        const std::vector<ot::Block>& blkList = mesh->getLocalBlockList();
        // Dedup block shapes + 1D sizes so the prewarm is cheap on big meshes
        // (thousands of blocks but only a handful of distinct shapes).
        std::set<std::array<unsigned int, 3>> uniq_shapes;
        std::set<unsigned int> uniq_dims;
        for (unsigned int i = 0; i < blkList.size(); i++) {
            const unsigned int nx = blkList[i].getAllocationSzX();
            const unsigned int ny = blkList[i].getAllocationSzY();
            const unsigned int nz = blkList[i].getAllocationSzZ();
            const unsigned int n  = nx * ny * nz;
            if (n > max_blk_sz) max_blk_sz = n;
            uniq_shapes.insert({nx, ny, nz});
            uniq_dims.insert(nx);
            uniq_dims.insert(ny);
            uniq_dims.insert(nz);
        }
        if (max_blk_sz > 0)
            for (auto& d : pool) d->set_maximum_block_size(max_blk_sz);

        // Pre-build all matrix-deriv state (libxsmm kernels + D-matrices)
        // single-threaded; lazy JIT under the threaded RHS races and corrupts
        // results. Re-run on every remesh (new block sizes), not just at init.
        std::vector<dendroderivs::BlockShape> shapes;
        shapes.reserve(uniq_shapes.size());
        for (const auto& s : uniq_shapes) shapes.push_back({s[0], s[1], s[2]});
        dendroderivs::prewarm_kernel_cache(
            shapes, (unsigned int)bssn::BSSN_PADDING_WIDTH);
        for (unsigned int sz : uniq_dims)
            for (auto& d : pool) d->pre_create_for_size(sz);
    }
}
}  // namespace
#endif

namespace bssn {
void BSSNCtx::reinit_derivs_pool() {
#ifdef DENDRO_USE_NEW_DERIVS
    bssn_setup_new_derivs(m_derivs_pool, m_uiMesh);
#endif
}

BSSNCtx::BSSNCtx(ot::Mesh* pMesh) : Ctx() {
    m_uiMesh = pMesh;

    m_var[VL::CPU_EV].create_vector(m_uiMesh, ot::DVEC_TYPE::OCT_SHARED_NODES,
                                    ot::DVEC_LOC::HOST, BSSN_NUM_VARS, true);
    m_var[VL::CPU_EV_UZ_IN].create_vector(
        m_uiMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_NUM_VARS, true);
    m_var[VL::CPU_EV_UZ_OUT].create_vector(
        m_uiMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_NUM_VARS, true);

    m_var[VL::CPU_CV].create_vector(m_uiMesh, ot::DVEC_TYPE::OCT_SHARED_NODES,
                                    ot::DVEC_LOC::HOST,
                                    BSSN_CONSTRAINT_NUM_VARS, true);
    m_var[VL::CPU_CV_UZ_IN].create_vector(
        m_uiMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_CONSTRAINT_NUM_VARS, true);

    m_uiTinfo._m_uiStep = 0;
    m_uiTinfo._m_uiT    = 0;
    m_uiTinfo._m_uiTb   = bssn::BSSN_RK_TIME_BEGIN;
    m_uiTinfo._m_uiTe   = bssn::BSSN_RK_TIME_END;
    m_uiTinfo._m_uiTh   = bssn::BSSN_RK45_TIME_STEP_SIZE;

    m_uiElementOrder    = bssn::BSSN_ELE_ORDER;

    m_uiMinPt           = Point(bssn::BSSN_GRID_MIN_X, bssn::BSSN_GRID_MIN_Y,
                                bssn::BSSN_GRID_MIN_Z);
    m_uiMaxPt           = Point(bssn::BSSN_GRID_MAX_X, bssn::BSSN_GRID_MAX_Y,
                                bssn::BSSN_GRID_MAX_Z);

    deallocate_bssn_deriv_workspace();
    allocate_bssn_deriv_workspace(m_uiMesh, 1);

    ot::dealloc_mpi_ctx<DendroScalar>(m_uiMesh, m_mpi_ctx, BSSN_NUM_VARS,
                                      BSSN_ASYNC_COMM_K);
    ot::alloc_mpi_ctx<DendroScalar>(m_uiMesh, m_mpi_ctx, BSSN_NUM_VARS,
                                    BSSN_ASYNC_COMM_K);

    // set up the BH history tracker, seeding the angular-velocity history from
    // the par-file initial data (Dq = BH2 - BH1, Dv = BH2.V - BH1.V)
    {
        dendro_bh::BHHistoryConfig cfg;
        cfg.num_bodies           = 2;
        cfg.t_begin              = bssn::BSSN_RK_TIME_BEGIN;
        cfg.initial_rel_position = bssn::BH2.getBHCoord() - bssn::BH1.getBHCoord();
        cfg.initial_rel_velocity = bssn::BH2.getV() - bssn::BH1.getV();
        cfg.merged_sep_tol       = 1.0;
        m_bhHistory = std::make_unique<dendro_bh::BHHistory>(cfg);
    }

    return;
}

BSSNCtx::~BSSNCtx() {
    for (unsigned int i = 0; i < VL::END; i++) m_var[i].destroy_vector();

    deallocate_bssn_deriv_workspace();
    ot::dealloc_mpi_ctx<DendroScalar>(m_uiMesh, m_mpi_ctx, BSSN_NUM_VARS,
                                      BSSN_ASYNC_COMM_K);
    delete m_keptSFC;
}

int BSSNCtx::rhs(DVec* in, DVec* out, unsigned int sz, DendroScalar time) {
    // Phase timers for the ETS path; t_rhs is incremented inside bssnRHS().
    bssn::timer::t_rkStep.start();
    bssn::timer::t_unzip_sync.start();
    this->unzip(*in, m_var[VL::CPU_EV_UZ_IN], bssn::BSSN_ASYNC_COMM_K);
    bssn::timer::t_unzip_sync.stop();

    // AT THIS POINT THE CONSTRAINT VARIABLES SHOULD BE CALCULATED.
    // Just need to set up the proper variable representation.
    DVec& m_cvar_unz = m_var[VL::CPU_CV_UZ_IN];
    DendroScalar* consUnzipVar[bssn::BSSN_CONSTRAINT_NUM_VARS];
    m_cvar_unz.to_2d(consUnzipVar);

#ifdef __PROFILE_CTX__
    this->m_uiCtxpt[ts::CTXPROFILE::RHS].start();
#endif

    DendroScalar* unzipIn[BSSN_NUM_VARS];
    DendroScalar* unzipOut[BSSN_NUM_VARS];

    m_var[CPU_EV_UZ_IN].to_2d(unzipIn);
    m_var[CPU_EV_UZ_OUT].to_2d(unzipOut);

    const ot::Block* blkList     = m_uiMesh->getLocalBlockList().data();
    const unsigned int numBlocks = m_uiMesh->getLocalBlockList().size();

    bssnRHS(unzipOut, (const DendroScalar**)unzipIn, blkList, numBlocks, time,
            (const DendroScalar**)consUnzipVar);

#ifdef __PROFILE_CTX__
    this->m_uiCtxpt[ts::CTXPROFILE::RHS].stop();
#endif

    bssn::timer::t_zip.start();
    this->zip(m_var[CPU_EV_UZ_OUT], *out);
    bssn::timer::t_zip.stop();
    bssn::timer::t_rkStep.stop();

    return 0;
}

// DENDRO_LTS_RANK_WORK=1 (opt-in): per-rank totals of the block right-hand
// sides (calls, padded points, seconds summed over threads), printed by
// lts_rank_work_report() at the end of the run.
static const bool s_lts_rank_work = std::getenv("DENDRO_LTS_RANK_WORK") != nullptr;
static double s_lts_rw_calls = 0.0, s_lts_rw_pts = 0.0, s_lts_rw_secs = 0.0;
// owned (interior) points of those calls, and seconds in pre_stage_blk
static double s_lts_rw_own = 0.0, s_lts_rw_pre = 0.0;

void BSSNCtx::lts_rank_work_report() {
    if (!s_lts_rank_work || !m_uiMesh->isActive()) return;
    const std::vector<ot::Block>& blkList = m_uiMesh->getLocalBlockList();
    double pts1 = 0.0, big = 0.0, single = 0.0;
    for (const ot::Block& b : blkList) {
        const double nn = (double)b.getAllocationSzX() * b.getAllocationSzY() *
                          b.getAllocationSzZ();
        pts1 += nn;
        big = std::max(big, nn);
        if (b.numElements() == 1) single += 1.0;
    }
    const ts::EnutsProf& P = ts::EnutsProf::global();  // zeros without DENDRO_ENUTS_PROF=1
    double loc[14] = {(double)blkList.size(), (double)m_uiMesh->getNumLocalMeshElements(),
                      s_lts_rw_calls, s_lts_rw_pts, s_lts_rw_secs, pts1, big, single,
                      P.t[ts::EnutsProf::RHS], P.t[ts::EnutsProf::EDG_END],
                      P.t[ts::EnutsProf::SYNC_BLK],
                      P.partial > 0 ? P.blk_sum / P.partial : 0.0,
                      s_lts_rw_own, s_lts_rw_pre};
    MPI_Comm comm = m_uiMesh->getMPICommunicator();
    const int np  = m_uiMesh->getMPICommSize();
    std::vector<double> all(14 * (size_t)np, 0.0);
    MPI_Gather(loc, 14, MPI_DOUBLE, all.data(), 14, MPI_DOUBLE, 0, comm);
    if (m_uiMesh->getMPIRank()) return;
    printf("[lts-rank-work] rank blocks single_elem_blocks elements rhs_calls "
           "rhs_points rhs_thread_secs ns_per_point points_one_pass largest_block "
           "rhs_phase_wall eledg_end_wall sync_blk_wall active_blocks_per_substep "
           "rhs_owned_points ns_per_owned_point pre_stage_thread_secs\n");
    for (int r = 0; r < np; r++) {
        const double* a = &all[14 * (size_t)r];
        printf("[lts-rank-work] %d %.0f %.0f %.0f %.0f %.6g %.4f %.3f %.6g %.0f %.3f %.3f %.3f %.2f %.6g %.3f %.4f\n", r,
               a[0], a[7], a[1], a[2], a[3], a[4],
               a[3] > 0 ? 1e9 * a[4] / a[3] : 0.0, a[5], a[6], a[8], a[9], a[10], a[11],
               a[12], a[12] > 0 ? 1e9 * a[4] / a[12] : 0.0, a[13]);
    }
    fflush(stdout);
}

int BSSNCtx::rhs_blk(const DendroScalar* in, DendroScalar* out,
                     unsigned int dof, unsigned int local_blk_id,
                     DendroScalar blk_time) {
#ifdef __PROFILE_CTX__
    this->m_uiCtxpt[ts::CTXPROFILE::RHS_BLK].start();
#endif
    const unsigned int blk = local_blk_id;
    const ot::Block* blkList = m_uiMesh->getLocalBlockList().data();
    const ts::BlockView b    = block_view(blk);
    const unsigned int NN    = b.nn;
    const unsigned int PW    = bssn::BSSN_PADDING_WIDTH;
    const DendroScalar* unzipIn[BSSN_NUM_VARS];
    DendroScalar* unzipOut[BSSN_NUM_VARS];
    b.split(in, unzipIn, dof);
    b.split(out, unzipOut, dof);

    // bssnrhs takes (blk_time, uZipConstVars) and forms &uZipConstVars[v][offset],
    // so hand it a block-aligned slice of the ctx's constraint unzip and offset 0
    // (matching the block-local in/out buffers). a constraint-coupled term (CAHD)
    // would read whatever the last compute_constraint_variables() left there.
    DendroScalar* consFull[bssn::BSSN_CONSTRAINT_NUM_VARS];
    m_var[VL::CPU_CV_UZ_IN].to_2d(consFull);
    const unsigned int cvOffset = blkList[blk].getOffset();
    const DendroScalar* consBlk[bssn::BSSN_CONSTRAINT_NUM_VARS];
    for (unsigned int v = 0; v < bssn::BSSN_CONSTRAINT_NUM_VARS; v++)
        consBlk[v] = consFull[v] + cvOffset;

    const double rw_t0 = s_lts_rank_work ? MPI_Wtime() : 0.0;
#ifdef BSSN_RHS_STAGED_COMP
    bssnrhs_sep(unzipOut, unzipIn, 0, b.ptmin, b.ptmax, b.sz, b.bflag, blk_time,
                (const DendroScalar**)consBlk);
#else
    bssnrhs(unzipOut, unzipIn, 0, b.ptmin, b.ptmax, b.sz, b.bflag, blk_time,
            (const DendroScalar**)consBlk);
#endif
    if (s_lts_rank_work) {
        const double rw_dt = MPI_Wtime() - rw_t0;
#pragma omp atomic
        s_lts_rw_calls += 1.0;
#pragma omp atomic
        s_lts_rw_pts += (double)NN;
#pragma omp atomic
        s_lts_rw_secs += rw_dt;
#pragma omp atomic
        s_lts_rw_own += (double)(b.sz[0] - 2 * PW) * (b.sz[1] - 2 * PW) * (b.sz[2] - 2 * PW);
    }

#ifdef __PROFILE_CTX__
    this->m_uiCtxpt[ts::CTXPROFILE::RHS_BLK].stop();
#endif

    return 0;
}

int BSSNCtx::pre_stage_blk(DendroScalar* in, unsigned int dof,
                           unsigned int local_blk_id, DendroScalar blk_time) {
    const double rw_t0 = s_lts_rank_work ? MPI_Wtime() : 0.0;
    enforce_blk(in, dof, local_blk_id);
    if (s_lts_rank_work) {
        const double rw_dt = MPI_Wtime() - rw_t0;
#pragma omp atomic
        s_lts_rw_pre += rw_dt;
    }
    return 0;
}

int BSSNCtx::post_stage_blk(DendroScalar* in, unsigned int dof,
                            unsigned int local_blk_id, DendroScalar blk_time) {
    return 0;
}

int BSSNCtx::pre_timestep_blk(DendroScalar* in, unsigned int dof,
                              unsigned int local_blk_id,
                              DendroScalar blk_time) {
    lts_track_bh_blk(in, local_blk_id, blk_time);
    return 0;
}

int BSSNCtx::post_timestep_blk(DendroScalar* in, unsigned int dof,
                               unsigned int local_blk_id,
                               DendroScalar blk_time) {
    enforce_blk(in, dof, local_blk_id);
    return 0;
}

void BSSNCtx::on_mesh_changed(bool remeshed) {
    deallocate_bssn_deriv_workspace();
    allocate_bssn_deriv_workspace(m_uiMesh, 1);
    reinit_derivs_pool();
    calculate_full_grid_size();
    if (!remeshed) return;

    const bool root = !m_uiMesh->getMPIRankGlobal();
    unsigned int lmin, lmax;
    m_uiMesh->computeMinMaxLevel(lmin, lmax);
    if (root) printf("post merger grid level = (%d, %d)\n", lmin, lmax);

    bssn::BSSN_CURRENT_MIN_DX =
        ((bssn::BSSN_COMPD_MAX[0] - bssn::BSSN_COMPD_MIN[0]) *
         ((1u << (m_uiMaxDepth - lmax)) / ((double)bssn::BSSN_ELE_ORDER)) /
         ((double)(1u << (m_uiMaxDepth))));
    bssn::BSSN_RK45_TIME_STEP_SIZE =
        bssn::BSSN_CFL_FACTOR *
        ((bssn::BSSN_COMPD_MAX[0] - bssn::BSSN_COMPD_MIN[0]) *
         ((1u << (m_uiMaxDepth - lmax)) / ((double)bssn::BSSN_ELE_ORDER)) /
         ((double)(1u << (m_uiMaxDepth))));
    m_uiTinfo._m_uiTh = bssn::BSSN_RK45_TIME_STEP_SIZE;

    if (bssn::BSSN_SCALE_VTU_AND_GW_EXTRACTION) {
        // the true max depth of the array is m_uiMaxDepth - 2
        const unsigned int levelShift = m_uiMaxDepth - 2 - lmax;
        bssn::BSSN_IO_OUTPUT_FREQ_TRUE =
            bssn::scaleOutputFreq(bssn::BSSN_IO_OUTPUT_FREQ, levelShift);
        bssn::BSSN_GW_EXTRACT_FREQ_TRUE =
            bssn::scaleOutputFreq(bssn::BSSN_GW_EXTRACT_FREQ, levelShift);
        if (root)
            std::cout << "    IO Output Freq updated to: "
                      << bssn::BSSN_IO_OUTPUT_FREQ_TRUE
                      << " | GW Output Freq updated to: "
                      << bssn::BSSN_GW_EXTRACT_FREQ_TRUE << std::endl;
    }
    if (root)
        std::cout << GRN << "[ETS] : Remesh sequence finished" << NRM
                  << std::endl;

    // no RHS kernel reads the stored constraints (the CAHD forms compute the
    // Hamiltonian inline); every output computes them on demand, and the new
    // mesh starts with m_bConstraintsComputed false. DENDRO_REMESH_LAZY_CONS=1
    // skips this eager pass; _CHECK=1 also fills the constraint unzip the RHS
    // is handed with NaN, so a reader shows up as a non-finite solution
    static const bool lazyCons = [] {
        const char* e = std::getenv("DENDRO_REMESH_LAZY_CONS");
        return e && e[0] == '1';
    }();
    static const bool lazyConsChk = [] {
        const char* e = std::getenv("DENDRO_REMESH_LAZY_CONS_CHECK");
        return e && e[0] == '1';
    }();
    if (!lazyCons) {
        compute_constraint_variables();
        return;
    }
    if (lazyConsChk && m_var[VL::CPU_CV_UZ_IN].get_vec_ptr()) {
        DVec& cu = m_var[VL::CPU_CV_UZ_IN];
        std::fill(cu.get_vec_ptr(), cu.get_vec_ptr() + cu.get_size(),
                  std::numeric_limits<DendroScalar>::quiet_NaN());
        if (root) std::cout << "[lazy-cons] check: constraint unzip = NaN" << std::endl;
    }
}

ts::BlockView BSSNCtx::block_view(unsigned int blk) const {
    const Point oct_min(bssn::BSSN_OCTREE_MIN[0], bssn::BSSN_OCTREE_MIN[1],
                        bssn::BSSN_OCTREE_MIN[2]);
    const Point oct_max(bssn::BSSN_OCTREE_MAX[0], bssn::BSSN_OCTREE_MAX[1],
                        bssn::BSSN_OCTREE_MAX[2]);
    const Point dom_min(bssn::BSSN_COMPD_MIN[0], bssn::BSSN_COMPD_MIN[1],
                        bssn::BSSN_COMPD_MIN[2]);
    const Point dom_max(bssn::BSSN_COMPD_MAX[0], bssn::BSSN_COMPD_MAX[1],
                        bssn::BSSN_COMPD_MAX[2]);
    return ts::BlockView(m_uiMesh->getLocalBlockList()[blk], oct_min, oct_max,
                         dom_min, dom_max, bssn::BSSN_PADDING_WIDTH);
}

void BSSNCtx::enforce_blk(DendroScalar* in, unsigned int dof,
                          unsigned int blk) {
    const ts::BlockView b = block_view(blk);
    DendroScalar* u[BSSN_NUM_VARS];
    b.split(in, u, dof);
    // det(gt) before enforcement over the interior, as post_timestep records
    // it on every stage of the uniform stepper
    double minDet = std::numeric_limits<double>::max();
    ts::for_each_enforced_node(b, [&](unsigned int n, bool interior) {
        const double det = enforce_bssn_constraints(u, n);
        if (interior) minDet = std::min(minDet, det);
    });
#ifdef DENDRO_HYBRID_OMP
#pragma omp critical(bssn_lts_min_det)
#endif
    m_dMinDetGt = std::min(m_dMinDetGt, minDet);
}

int BSSNCtx::initialize() {
    if (bssn::BSSN_RESTORE_SOLVER) {
        if (!this->restore_checkpt()) {
            return 0;
        }
        if (!m_uiMesh->getMPIRankGlobal()) {
            std::cout << "[BSSNCtx : initialization]  Continuing normal "
                         "initialization due to failed checkpoint restoration."
                      << std::endl;
        }

        // restore_checkpt() brings back the old TIME_END, override it
        // with whatever the par file says now
        m_uiTinfo._m_uiTe = bssn::BSSN_RK_TIME_END;
    }

    this->init_grid();

    bool isRefine = false;
    DendroIntL oldElements, oldElements_g;
    DendroIntL newElements, newElements_g;

    DendroIntL oldGridPoints, oldGridPoints_g;
    DendroIntL newGridPoints, newGridPoints_g;

    unsigned int iterCount         = 1;
    const unsigned int max_iter    = bssn::BSSN_INIT_GRID_ITER;
    const unsigned int rank_global = m_uiMesh->getMPIRankGlobal();
    MPI_Comm gcomm                 = m_uiMesh->getMPIGlobalCommunicator();

    DendroScalar* unzipVar[bssn::BSSN_NUM_VARS];
    unsigned int refineVarIds[bssn::BSSN_NUM_REFINE_VARS];

    for (unsigned int vIndex = 0; vIndex < bssn::BSSN_NUM_REFINE_VARS; vIndex++)
        refineVarIds[vIndex] = bssn::BSSN_REFINE_VARIABLE_INDICES[vIndex];

    double wTol = bssn::BSSN_WAVELET_TOL;
    std::function<double(double, double, double, double* hx)> waveletTolFunc =
        [](double x, double y, double z, double* hx) {
            return bssn::computeWTolDCoords(x, y, z, hx);
        };

    DVec& m_evar     = m_var[VL::CPU_EV];
    DVec& m_evar_unz = m_var[VL::CPU_EV_UZ_IN];

    // calculate the initial size of the grid
    this->calculate_full_grid_size();

    do {
        // hold on to the "old numbers" for final check
        oldElements_g   = m_uiGlobalMeshElements;
        oldGridPoints_g = m_uiGlobalGridPoints;

        this->unzip(m_evar, m_evar_unz, bssn::BSSN_ASYNC_COMM_K);
        m_evar_unz.to_2d(unzipVar);
        // isRefine=this->is_remesh();
        // NOTE: use a parameter to determine if initial grid covergence should
        // be based on WAMR or the input method
        if (bssn::BSSN_USE_SET_REF_MODE_FOR_INITIAL_CONVERGE) {
            // is remesh will use whatever the parameter was set to, not the
            // default WAMR though... WAMR may actually be selected! But this
            // way, any of the other initial refinement modes can be called
            // instead during the initial convergence!
            isRefine = this->is_remesh();
        } else {
            // enforce WMAR refinement based refinement initially.
            isRefine =
                bssn::isReMeshWAMR(m_uiMesh, (const double**)unzipVar,
                                   refineVarIds, bssn::BSSN_NUM_REFINE_VARS,
                                   waveletTolFunc, bssn::BSSN_DENDRO_AMR_FAC);
        }

        if (isRefine) {
            ot::Mesh* newMesh =
                this->remesh(bssn::BSSN_DENDRO_GRAIN_SZ,
                             bssn::BSSN_LOAD_IMB_TOL, bssn::BSSN_SPLIT_FIX);

            newElements   = newMesh->getNumLocalMeshElements();
            newGridPoints = newMesh->getNumLocalMeshNodes();

            par::Mpi_Allreduce(&newElements, &newElements_g, 1, MPI_SUM, gcomm);
            par::Mpi_Allreduce(&newGridPoints, &newGridPoints_g, 1, MPI_SUM,
                               gcomm);

            if (!rank_global) {
                std::cout << "[bssnCtx] iter : " << iterCount
                          << " (Remesh triggered) ->  old mesh : "
                          << m_uiGlobalMeshElements
                          << " new mesh : " << newElements_g << std::endl;
                std::cout << "[bssnCtx] iter : " << iterCount
                          << " (Remesh triggered) ->  old mesh (zip nodes) : "
                          << m_uiGlobalGridPoints
                          << " new mesh (zip nodes) : " << newGridPoints_g
                          << std::endl;
            }

            this->grid_transfer(newMesh);

            std::swap(m_uiMesh, newMesh);
            delete newMesh;

            // then update the size of the grid, no need to recompute
            m_uiGlobalMeshElements = newElements_g;
            m_uiGlobalGridPoints   = newGridPoints_g;

#ifdef __CUDACC__
            device::MeshGPU*& dptr_mesh = this->get_meshgpu_device_ptr();
            device::MeshGPU* mesh_gpu   = this->get_meshgpu_host_handle();

            mesh_gpu->dealloc_mesh_on_device(dptr_mesh);
            dptr_mesh = mesh_gpu->alloc_mesh_on_device(m_uiMesh);
#endif
        }

        iterCount += 1;

    } while (isRefine &&
             (newElements_g != oldElements_g ||
              newGridPoints_g != oldGridPoints_g) &&
             (iterCount < max_iter));

    if (!rank_global) {
        std::cout << "Now initializing grid..." << std::endl;
    }
    this->init_grid();
    if (bssn::BSSN_ID_TYPE == 0) TwoPuncturesRelease();
    if (!rank_global) {
        std::cout << GRN << "Grid initialized!" << NRM << std::endl;
    }

    // // realloc bssn deriv space
    deallocate_bssn_deriv_workspace();
    allocate_bssn_deriv_workspace(m_uiMesh, 1);

    unsigned int lmin, lmax;
    m_uiMesh->computeMinMaxLevel(lmin, lmax);

    // calculate the minimum dx
    bssn::BSSN_CURRENT_MIN_DX =
        ((bssn::BSSN_COMPD_MAX[0] - bssn::BSSN_COMPD_MIN[0]) *
         ((1u << (m_uiMaxDepth - lmax)) / ((double)bssn::BSSN_ELE_ORDER)) /
         ((double)(1u << (m_uiMaxDepth))));

    bssn::BSSN_RK45_TIME_STEP_SIZE =
        bssn::BSSN_CFL_FACTOR *
        ((bssn::BSSN_COMPD_MAX[0] - bssn::BSSN_COMPD_MIN[0]) *
         ((1u << (m_uiMaxDepth - lmax)) / ((double)bssn::BSSN_ELE_ORDER)) /
         ((double)(1u << (m_uiMaxDepth))));
    m_uiTinfo._m_uiTh = bssn::BSSN_RK45_TIME_STEP_SIZE;

    if (bssn::BSSN_SCALE_VTU_AND_GW_EXTRACTION) {
        // REMEMBER: the true max depth of the array is two minus m_uiMaxDepth
        const unsigned int levelShift = m_uiMaxDepth - 2 - lmax;
        bssn::BSSN_IO_OUTPUT_FREQ_TRUE =
            bssn::scaleOutputFreq(bssn::BSSN_IO_OUTPUT_FREQ, levelShift);
        bssn::BSSN_GW_EXTRACT_FREQ_TRUE =
            bssn::scaleOutputFreq(bssn::BSSN_GW_EXTRACT_FREQ, levelShift);
    }

    if (!m_uiMesh->getMPIRankGlobal()) {
        const DendroScalar dx_finest =
            ((bssn::BSSN_COMPD_MAX[0] - bssn::BSSN_COMPD_MIN[0]) *
             ((1u << (m_uiMaxDepth - lmax)) / ((double)bssn::BSSN_ELE_ORDER)) /
             ((double)(1u << (m_uiMaxDepth))));
        const DendroScalar dt_finest = bssn::BSSN_CFL_FACTOR * dx_finest;

        std::cout << "================= Grid Info (After init grid "
                     "converge):==============================================="
                     "========"
                  << std::endl;
        std::cout << "lmin: " << lmin << " lmax:" << lmax << std::endl;
        std::cout << "dx: " << dx_finest << std::endl;
        std::cout << "dt: " << dt_finest << std::endl;
        std::cout << "VTU IO Output Freq: " << bssn::BSSN_IO_OUTPUT_FREQ_TRUE
                  << std::endl;
        std::cout << "GW IO Output Freq: " << bssn::BSSN_GW_EXTRACT_FREQ_TRUE
                  << std::endl;
        std::cout << "========================================================="
                     "======================================================"
                  << std::endl;
    }

#ifdef DENDRO_USE_NEW_DERIVS
    bssn_setup_new_derivs(m_derivs_pool, m_uiMesh);
#endif
    set_appropriate_derivs(bssn::BSSN_PADDING_WIDTH);

    if (!rank_global)
        std::cout << "Derivatives: compiled order "
                  << bssn_compiled_deriv_order() << ", element order "
                  << bssn::BSSN_ELE_ORDER << ", padding width "
                  << bssn::BSSN_PADDING_WIDTH << std::endl;

    // init_grid writes local nodes only, so the ghosts of the evolution vector
    // are still zero here. a remesh before the first unzip (the LTS weighted
    // repartition does one) would ship those zeros to the new owners.
    if (m_uiMesh->isActive()) {
        DendroScalar* evar[bssn::BSSN_NUM_VARS];
        m_var[VL::CPU_EV].to_2d(evar);
        m_uiMesh->readFromGhostBegin(evar[0], bssn::BSSN_NUM_VARS);
        m_uiMesh->readFromGhostEnd(evar[0], bssn::BSSN_NUM_VARS);
    }

    return 0;
}

int BSSNCtx::init_grid() {
    DVec& m_evar                = m_var[VL::CPU_EV];
    DVec& m_dptr_evar           = m_var[VL::GPU_EV];

    const ot::TreeNode* pNodes  = &(*(m_uiMesh->getAllElements().begin()));
    const unsigned int eleOrder = m_uiMesh->getElementOrder();
    const unsigned int* e2n_cg  = &(*(m_uiMesh->getE2NMapping().begin()));
    const unsigned int* e2n_dg  = &(*(m_uiMesh->getE2NMapping_DG().begin()));
    const unsigned int nPe      = m_uiMesh->getNumNodesPerElement();
    const unsigned int nodeLocalBegin = m_uiMesh->getNodeLocalBegin();
    const unsigned int nodeLocalEnd   = m_uiMesh->getNodeLocalEnd();

    DendroScalar* zipIn[bssn::BSSN_NUM_VARS];
    m_evar.to_2d(zipIn);

    DendroScalar var1[bssn::BSSN_NUM_VARS];

    DendroScalar mp, mm, mp_adm, mm_adm, E, J1, J2, J3;
    // set the TP communicator.
    if (bssn::BSSN_ID_TYPE == 0) {
        TP_MPI_COMM = m_uiMesh->getMPIGlobalCommunicator();
        TwoPunctures((double)0, (double)0, (double)0, var1, &mp, &mm, &mp_adm,
                     &mm_adm, &E, &J1, &J2, &J3);
    }

    // TwoPunctures costs ~ms per point: gather each local node's coordinates
    // (last element wins, as in the serial loop), then evaluate threaded.
    std::vector<DendroScalar> tpXYZ;
    if (bssn::BSSN_ID_TYPE == 0)
        tpXYZ.assign(3 * (size_t)(nodeLocalEnd - nodeLocalBegin),
                     std::numeric_limits<DendroScalar>::quiet_NaN());

    for (unsigned int elem = m_uiMesh->getElementLocalBegin();
         elem < m_uiMesh->getElementLocalEnd(); elem++) {
        DendroScalar var[bssn::BSSN_NUM_VARS];
        for (unsigned int k = 0; k < (eleOrder + 1); k++)
            for (unsigned int j = 0; j < (eleOrder + 1); j++)
                for (unsigned int i = 0; i < (eleOrder + 1); i++) {
                    const unsigned int nodeLookUp_CG =
                        e2n_cg[elem * nPe +
                               k * (eleOrder + 1) * (eleOrder + 1) +
                               j * (eleOrder + 1) + i];
                    if (nodeLookUp_CG >= nodeLocalBegin &&
                        nodeLookUp_CG < nodeLocalEnd) {
                        const unsigned int nodeLookUp_DG =
                            e2n_dg[elem * nPe +
                                   k * (eleOrder + 1) * (eleOrder + 1) +
                                   j * (eleOrder + 1) + i];
                        unsigned int ownerID, ii_x, jj_y, kk_z;
                        m_uiMesh->dg2eijk(nodeLookUp_DG, ownerID, ii_x, jj_y,
                                          kk_z);
                        const DendroScalar len =
                            (double)(1u << (m_uiMaxDepth -
                                            pNodes[ownerID].getLevel()));

                        const DendroScalar x =
                            pNodes[ownerID].getX() + ii_x * (len / (eleOrder));
                        const DendroScalar y =
                            pNodes[ownerID].getY() + jj_y * (len / (eleOrder));
                        const DendroScalar z =
                            pNodes[ownerID].getZ() + kk_z * (len / (eleOrder));

                        if (bssn::BSSN_ID_TYPE == 0) {
                            DendroScalar* p =
                                &tpXYZ[3 * (size_t)(nodeLookUp_CG -
                                                    nodeLocalBegin)];
                            p[0] = GRIDX_TO_X(x);
                            p[1] = GRIDY_TO_Y(y);
                            p[2] = GRIDZ_TO_Z(z);
                            continue;
                        }
                        // all other values are handled in the initial data
                        // wrapper including an error message
                        initialDataFunctionWrapper((double)x, (double)y,
                                                   (double)z, var);
                        for (unsigned int v = 0; v < bssn::BSSN_NUM_VARS; v++)
                            zipIn[v][nodeLookUp_CG] = var[v];
                    }
                }
    }

    if (bssn::BSSN_ID_TYPE == 0) {
        const long nLocal = (long)(nodeLocalEnd - nodeLocalBegin);
#ifdef DENDRO_HYBRID_OMP
#pragma omp parallel for schedule(dynamic, 64)
#endif
        for (long n = 0; n < nLocal; n++) {
            const DendroScalar* p = &tpXYZ[3 * (size_t)n];
            if (std::isnan(p[0])) continue;
            DendroScalar var[bssn::BSSN_NUM_VARS];
            DendroScalar tmp, tmm, tmp_adm, tmm_adm, tE, tJ1, tJ2, tJ3;
            TwoPunctures((double)p[0], (double)p[1], (double)p[2], var, &tmp,
                         &tmm, &tmp_adm, &tmm_adm, &tE, &tJ1, &tJ2, &tJ3);
            for (unsigned int v = 0; v < bssn::BSSN_NUM_VARS; v++)
                zipIn[v][nodeLocalBegin + n] = var[v];
        }
    }

    for (unsigned int node = m_uiMesh->getNodeLocalBegin();
         node < m_uiMesh->getNodeLocalEnd(); node++)
        m_dMinDetGt =
            std::min(m_dMinDetGt, enforce_bssn_constraints(zipIn, node));

#ifdef BSSN_EXTRACT_BH_LOCATIONS
    m_uiBHLoc[0] = Point(bssn::BH1.getBHCoordX(), bssn::BH1.getBHCoordY(),
                         bssn::BH1.getBHCoordZ());
    m_uiBHLoc[1] = Point(bssn::BH2.getBHCoordX(), bssn::BH2.getBHCoordY(),
                         bssn::BH2.getBHCoordZ());
#endif

    return 0;
}

int BSSNCtx::finalize() { return 0; }

void BSSNCtx::compute_constraint_variables() {
    dendro::logger::info("Compute constraint variables called");
    if (m_bConstraintsComputed) return;

    dendro::logger::info(
        "Constraint variables not previously computed this time step, "
        "continuing");

    DVec& m_evar     = m_var[VL::CPU_EV];
    DVec& m_evar_unz = m_var[VL::CPU_EV_UZ_IN];
    DVec& m_cvar     = m_var[VL::CPU_CV];
    DVec& m_cvar_unz = m_var[VL::CPU_CV_UZ_IN];

    // Timed as the "constraints" phase in the profile JSONL (feeds GW extract).
    bssn::timer::t_cons.start();

    bssn::timer::t_cons_unzip.start();
    this->unzip(m_evar, m_evar_unz, BSSN_ASYNC_COMM_K);
    bssn::timer::t_cons_unzip.stop();

    DendroScalar* consUnzipVar[bssn::BSSN_CONSTRAINT_NUM_VARS];
    DendroScalar* consVar[bssn::BSSN_CONSTRAINT_NUM_VARS];

    DendroScalar* evolUnzipVar[bssn::BSSN_NUM_VARS];
    DendroScalar* evolVar[bssn::BSSN_NUM_VARS];

    m_evar_unz.to_2d(evolUnzipVar);
    m_cvar_unz.to_2d(consUnzipVar);

    m_evar.to_2d(evolVar);
    m_cvar.to_2d(consVar);

#if BSSN_COMPUTE_CONSTRAINTS

    if (!(m_uiMesh->getMPIRankGlobal())) {
        std::cout << BLU << "[BSSN] - Now computing constraints" << NRM
                  << std::endl;
    }

    const std::vector<ot::Block> blkList = m_uiMesh->getLocalBlockList();

    unsigned int offset;
    double ptmin[3], ptmax[3];
    unsigned int sz[3];
    unsigned int bflag;
    double dx, dy, dz;
    const Point pt_min(bssn::BSSN_COMPD_MIN[0], bssn::BSSN_COMPD_MIN[1],
                       bssn::BSSN_COMPD_MIN[2]);
    const Point pt_max(bssn::BSSN_COMPD_MAX[0], bssn::BSSN_COMPD_MAX[1],
                       bssn::BSSN_COMPD_MAX[2]);
    const unsigned int PW = bssn::BSSN_PADDING_WIDTH;

    // Blocks are independent (disjoint constraint-output writes); each thread
    // uses its own deriv workspace slab + DendroDerivatives clone, so this
    // mirrors the threaded RHS block loop. num_threads pins to the allocated
    // slab/pool count (see BSSN_HYBRID_NTHREADS).
    // Before the pragma: `parallel for` requires the loop nest next.
    bssn::timer::t_cons_kernel.start();
#ifdef DENDRO_HYBRID_OMP
#pragma omp parallel for schedule(dynamic, 1) \
    num_threads(bssn::BSSN_HYBRID_NTHREADS)   \
    private(offset, sz, bflag, dx, dy, dz, ptmin, ptmax)
#endif
    for (unsigned int blk = 0; blk < blkList.size(); blk++) {
        offset   = blkList[blk].getOffset();
        sz[0]    = blkList[blk].getAllocationSzX();
        sz[1]    = blkList[blk].getAllocationSzY();
        sz[2]    = blkList[blk].getAllocationSzZ();

        bflag    = blkList[blk].getBlkNodeFlag();

        dx       = blkList[blk].computeDx(pt_min, pt_max);
        dy       = blkList[blk].computeDy(pt_min, pt_max);
        dz       = blkList[blk].computeDz(pt_min, pt_max);

        ptmin[0] = GRIDX_TO_X(blkList[blk].getBlockNode().minX()) - PW * dx;
        ptmin[1] = GRIDY_TO_Y(blkList[blk].getBlockNode().minY()) - PW * dy;
        ptmin[2] = GRIDZ_TO_Z(blkList[blk].getBlockNode().minZ()) - PW * dz;

        ptmax[0] = GRIDX_TO_X(blkList[blk].getBlockNode().maxX()) + PW * dx;
        ptmax[1] = GRIDY_TO_Y(blkList[blk].getBlockNode().maxY()) + PW * dy;
        ptmax[2] = GRIDZ_TO_Z(blkList[blk].getBlockNode().maxZ()) + PW * dz;

        physical_constraints(consUnzipVar, (const DendroScalar**)evolUnzipVar,
                             offset, ptmin, ptmax, sz, bflag);
    }
    bssn::timer::t_cons_kernel.stop();

    /*double consVecMin[bssn::BSSN_CONSTRAINT_NUM_VARS];
    double consVecMax[bssn::BSSN_CONSTRAINT_NUM_VARS];*/
    double constraintMaskedL2[bssn::BSSN_CONSTRAINT_NUM_VARS];
    bssn::timer::t_cons_zipex.start();
    this->zip(m_cvar_unz, m_cvar);
    m_uiMesh->readFromGhostBegin(m_cvar.get_vec_ptr(), m_cvar.get_dof());
    m_uiMesh->readFromGhostEnd(m_cvar.get_vec_ptr(), m_cvar.get_dof());
    bssn::timer::t_cons_zipex.stop();

    if (!(m_uiMesh->getMPIRankGlobal())) {
        std::cout << BLU << "[BSSN] - Finished computing constraints!" << NRM
                  << std::endl;
    }

#endif

    bssn::timer::t_cons.stop();

    m_bConstraintsComputed = true;

    dendro::logger::info("Constraint variables computed!");
}

int BSSNCtx::extract_constraints() {
    dendro::logger::debug("Now extracting constraints");

    // make sure constraints are computed
    this->compute_constraint_variables();

    // variables should be ghost-exchanged and unzipped thanks to
    // compute_constraint_variables

    DVec& m_evar     = m_var[VL::CPU_EV];
    DVec& m_evar_unz = m_var[VL::CPU_EV_UZ_IN];
    DVec& m_cvar     = m_var[VL::CPU_CV];
    DVec& m_cvar_unz = m_var[VL::CPU_CV_UZ_IN];

    DendroScalar* evolVar[bssn::BSSN_NUM_VARS];
    DendroScalar* consVar[bssn::BSSN_CONSTRAINT_NUM_VARS];

    m_evar.to_2d(evolVar);
    m_cvar.to_2d(consVar);

    // pre-enforcement min since the last write; NaN if nothing was enforced
    double minDetGt = std::numeric_limits<double>::quiet_NaN();
    if (m_uiMesh->isActive()) {
        MPI_Allreduce(&m_dMinDetGt, &minDetGt, 1, MPI_DOUBLE, MPI_MIN,
                      m_uiMesh->getMPICommunicator());
        if (minDetGt == std::numeric_limits<double>::max())
            minDetGt = std::numeric_limits<double>::quiet_NaN();
        m_dMinDetGt = std::numeric_limits<double>::max();
    }

    bssn::extractConstraints(m_uiMesh, (const DendroScalar**)consVar,
                             evolVar[BHLOC::EXTRACTION_VAR_ID],
                             BHLOC::EXTRACTION_TOL, m_uiTinfo._m_uiStep,
                             m_uiTinfo._m_uiT, minDetGt);

    dendro::logger::info("Finished extracting constraints!");
    return 0;
}

int BSSNCtx::extract_gravitational_waves() {
#ifndef BSSN_KERR_SCHILD_TEST
#ifdef BSSN_EXTRACT_GRAVITATIONAL_WAVES

    dendro::logger::debug("Now extracting gravitational waves");
    // make sure constraints are compuated
    this->compute_constraint_variables();

    DVec& m_cvar = m_var[VL::CPU_CV];
    DendroScalar* consVar[bssn::BSSN_CONSTRAINT_NUM_VARS];
    m_cvar.to_2d(consVar);

#ifdef BSSN_GW_USE_DENDROLIB
    dendro_gr::extractFarFieldPsi4(m_uiMesh, (const DendroScalar**)consVar,
                                   m_uiTinfo._m_uiStep, m_uiTinfo._m_uiT,
                                   bssn::makeGWExtractionConfig());
#else
    GW::extractFarFieldPsi4(m_uiMesh, (const DendroScalar**)consVar,
                            m_uiTinfo._m_uiStep, m_uiTinfo._m_uiT);
#endif

    dendro::logger::info("Finished extracting gravitational waves");
#endif
#endif
    return 0;
}

int BSSNCtx::write_vtu() {
    if (!m_uiMesh->isActive()) return 0;

    bssn::timer::t_ioVtu.start();

    dendro::logger::debug("Now writing variables to VTU files");

    DVec& m_evar     = m_var[VL::CPU_EV];
    DVec& m_evar_unz = m_var[VL::CPU_EV_UZ_IN];
    DVec& m_cvar     = m_var[VL::CPU_CV];
    DVec& m_cvar_unz = m_var[VL::CPU_CV_UZ_IN];

    this->unzip(m_evar, m_evar_unz, BSSN_ASYNC_COMM_K);

    DendroScalar* consUnzipVar[bssn::BSSN_CONSTRAINT_NUM_VARS];
    DendroScalar* consVar[bssn::BSSN_CONSTRAINT_NUM_VARS];

    DendroScalar* evolUnzipVar[bssn::BSSN_NUM_VARS];
    DendroScalar* evolVar[bssn::BSSN_NUM_VARS];

    m_evar_unz.to_2d(evolUnzipVar);
    m_cvar_unz.to_2d(consUnzipVar);

    m_evar.to_2d(evolVar);
    m_cvar.to_2d(consVar);

    // make sure the constraint variables are computed, they should be, but at
    // least it'll early exit if they are this time step
    this->compute_constraint_variables();

#ifdef BSSN_ENABLE_VTU_OUTPUT
    if (!(m_uiMesh->getMPIRankGlobal())) {
        std::cout << GRN << "=== Now Writing VTU Output Files! ===" << NRM
                  << std::endl;
    }

    std::vector<std::string> pDataNames;
    const unsigned int numConstVars = bssn::BSSN_NUM_CONST_VARS_VTU_OUTPUT;
    const unsigned int numEvolVars  = bssn::BSSN_NUM_EVOL_VARS_VTU_OUTPUT;

    double* pData[(numConstVars + numEvolVars)];

    for (unsigned int i = 0; i < numEvolVars; i++) {
        pDataNames.push_back(
            std::string(bssn::BSSN_VAR_NAMES[BSSN_VTU_OUTPUT_EVOL_INDICES[i]]));
        pData[i] = evolVar[BSSN_VTU_OUTPUT_EVOL_INDICES[i]];
    }

    for (unsigned int i = 0; i < numConstVars; i++) {
        pDataNames.push_back(std::string(
            bssn::BSSN_CONSTRAINT_VAR_NAMES[BSSN_VTU_OUTPUT_CONST_INDICES[i]]));
        pData[numEvolVars + i] = consVar[BSSN_VTU_OUTPUT_CONST_INDICES[i]];
    }

    std::vector<char*> pDataNames_char;
    pDataNames_char.reserve(pDataNames.size());

    for (unsigned int i = 0; i < pDataNames.size(); i++)
        pDataNames_char.push_back(const_cast<char*>(pDataNames[i].c_str()));

    const char* fDataNames[] = {"Time", "Cycle"};
    const double fData[]     = {m_uiTinfo._m_uiT, (double)m_uiTinfo._m_uiStep};

    char fPrefix[256];
    sprintf(fPrefix, "%s_%d", bssn::BSSN_VTU_FILE_PREFIX.c_str(),
            m_uiTinfo._m_uiStep);

    bssn::writeVisOutput(
        m_uiMesh, fPrefix, 2, fDataNames, fData, (numEvolVars + numConstVars),
        (const char**)&pDataNames_char[0], (const double**)pData);

    dendro::logger::info("Finished writing variables to output VTU files!");
#endif

    bssn::timer::t_ioVtu.stop();
    return 0;
}

int BSSNCtx::write_bh_coords() {
#ifdef BSSN_EXTRACT_BH_LOCATIONS
    dendro::logger::debug("Now writing BH coords");
    // ensure that the black hole locations have been updated, it does early
    // exit if it's happened
    this->evolve_bh_loc();
    bssn::writeBHCoordinates((const ot::Mesh*)m_uiMesh, (const Point*)m_uiBHLoc,
                             2, m_uiTinfo._m_uiStep, m_uiTinfo._m_uiT);
    dendro::logger::info("Finished writing BH coordinates!");
#endif
    return 0;
}

int BSSNCtx::s_iSubcycled = -1;

int BSSNCtx::write_checkpt(int slot) {
    if (!m_uiMesh->isActive()) return 0;

    // every other checkpoint index should be 0 or 1, this allows "alternate"
    // file writing
    const unsigned int cpIndex =
        slot >= 0 ? (unsigned int)(slot % 2)
                  : (m_uiTinfo._m_uiStep / bssn::BSSN_CHECKPT_FREQ) % 2;

    const bool is_merged =
        ((bssn::BSSN_BH_LOC[0] - bssn::BSSN_BH_LOC[1]).abs() < 0.1);

    // Slot 3 is the permanent post-merger snapshot, written ALONGSIDE the
    // normal slot (it used to replace it). Latch first so both files record it.
    if (is_merged && !bssn::BSSN_MERGED_CHKPT_WRITTEN) {
        bssn::BSSN_MERGED_CHKPT_WRITTEN = true;
        dendro::logger::info(
            "BHs merged: writing the permanent post-merger checkpoint to slot "
            "3");
        write_checkpt_to_slot(3);
    }

    int ret       = write_checkpt_to_slot(cpIndex);

    // Publish the sentinel LAST, and only for the normal slot: a crash partway
    // through a write leaves .latest still naming the previous complete
    // checkpoint. Slot 3 is never published, so auto-detect keeps landing on
    // the newest normal slot rather than the merger snapshot. The reduction
    // also holds rank 0 until every rank has closed its files.
    int retGlobal = 0;
    par::Mpi_Allreduce(&ret, &retGlobal, 1, MPI_MAX,
                       m_uiMesh->getMPICommunicator());
    if (retGlobal == 0)
        chkpt_publish_latest(bssn::BSSN_CHKPT_FILE_PREFIX, cpIndex,
                             m_uiTinfo._m_uiStep, m_uiMesh->getMPIRank());
    else if (!m_uiMesh->getMPIRank())
        std::cout << RED << "[BSSNCtx] checkpoint slot " << cpIndex
                  << " failed to write; .latest still names the previous one"
                  << NRM << std::endl;

    return retGlobal;
}

int BSSNCtx::write_checkpt_to_slot(unsigned int cpIndex) {
    dendro::logger::debug("Now writing checkpoint file");

    dendro::logger::debug("Will checkpoint to file index {}", cpIndex);

    unsigned int rank = m_uiMesh->getMPIRank();
    unsigned int npes = m_uiMesh->getMPICommSize();

    DendroScalar* eVar[BSSN_NUM_VARS];
    DVec& m_evar = m_var[VL::CPU_EV];
    m_evar.to_2d(eVar);

    char fName[256];
    const ot::TreeNode* pNodes = &(*(m_uiMesh->getAllElements().begin() +
                                     m_uiMesh->getElementLocalBegin()));
    chkpt_fname_oct(fName, sizeof(fName), bssn::BSSN_CHKPT_FILE_PREFIX,
                    cpIndex, rank);

    int status = io::checkpoint::writeOctToFile(
        fName, pNodes, m_uiMesh->getNumLocalMeshElements());

    unsigned int numVars  = bssn::BSSN_NUM_VARS;
    const char** varNames = bssn::BSSN_VAR_NAMES;

    chkpt_fname_var(fName, sizeof(fName), bssn::BSSN_CHKPT_FILE_PREFIX, cpIndex,
                    rank);
    status |= io::checkpoint::writeVecToFile(
        fName, m_uiMesh, (const double**)eVar, bssn::BSSN_NUM_VARS);

    if (!rank)
        std::cout << "   ...Finished writing the octree checkpoints!"
                  << std::endl;

    // rank 0 writes the global min
    double minDetGt = m_dMinDetGt;
    MPI_Allreduce(&m_dMinDetGt, &minDetGt, 1, MPI_DOUBLE, MPI_MIN,
                  m_uiMesh->getMPICommunicator());

    dendro::logger::debug(
        "Now writing json checkpoint file with current status");
    if (!rank) {
        chkpt_fname_step(fName, sizeof(fName), bssn::BSSN_CHKPT_FILE_PREFIX,
                         cpIndex);
        std::cout << "[BSSNCtx] \t writing checkpoint file : " << fName
                  << std::endl;
        std::ofstream outfile(fName);
        if (!outfile) {
            // no early return: the AEH checkpoint below is collective
            std::cout << fName << " file open failed " << std::endl;
            status = 1;
        }

        // field list lives in bssnChkptSchema.h -- add new fields there
        ChkptMeta meta;
        meta.tb                 = m_uiTinfo._m_uiTb;
        meta.te                 = m_uiTinfo._m_uiTe;
        meta.t                  = m_uiTinfo._m_uiT;
        meta.th                 = m_uiTinfo._m_uiTh;
        meta.step               = m_uiTinfo._m_uiStep;
        meta.elementOrder       = m_uiElementOrder;
        meta.waveletTol         = bssn::BSSN_WAVELET_TOL;
        meta.loadImbTol         = bssn::BSSN_LOAD_IMB_TOL;
        meta.numVars            = numVars;
        meta.activeCommSz       = m_uiMesh->getMPICommSize();
        meta.bh1[0]             = m_uiBHLoc[0].x();
        meta.bh1[1]             = m_uiBHLoc[0].y();
        meta.bh1[2]             = m_uiBHLoc[0].z();
        meta.bh2[0]             = m_uiBHLoc[1].x();
        meta.bh2[1]             = m_uiBHLoc[1].y();
        meta.bh2[2]             = m_uiBHLoc[1].z();
        meta.bhVelValid         = m_bBHVelValid;
        meta.subcycled          = s_iSubcycled;
        meta.bhv1[0]            = m_uiBHVel[0].x();
        meta.bhv1[1]            = m_uiBHVel[0].y();
        meta.bhv1[2]            = m_uiBHVel[0].z();
        meta.bhv2[0]            = m_uiBHVel[1].x();
        meta.bhv2[1]            = m_uiBHVel[1].y();
        meta.bhv2[2]            = m_uiBHVel[1].z();
        meta.bhMerged           = m_bIsBHMerged;
        meta.mergeTime          = m_dMergeTime;
        meta.mergeStep          = m_uiMergeStep;
        // must round-trip, or a post-merger restart re-writes slot 3
        meta.mergedChkptWritten = bssn::BSSN_MERGED_CHKPT_WRITTEN;
        meta.minDetGt           = minDetGt;

        json checkPoint;
        chkpt_write_meta(checkPoint, meta);

        // BH history + QoIs (base91); own encode/restore pair, three formats
        checkPoint["DENDRO_BSSN_BH_HISTORY"] = m_bhHistory->encode();

        outfile << std::setw(4) << checkPoint << std::endl;
        outfile.close();
        if (!outfile) {
            std::cout << fName << " file write failed " << std::endl;
            status = 1;
        }

        std::cout << "   ...Finished writing the plain-text checkpoint!"
                  << std::endl;

        std::cout << "Now checkpointing the AEH solver..." << std::endl;
    }

    std::string aeh_chkpt_file = bssn::BSSN_CHKPT_FILE_PREFIX +
                                 "_aeh_solver_checkpt-cp" +
                                 std::to_string(cpIndex) + ".json";

    AEH::ah_bah->create_checkpoint(m_uiMesh, aeh_chkpt_file);

    if (!rank) {
        std::cout << "Finished AEH solver checkpoint!" << std::endl;
        std::cout << "[BSSNCtx] \t finished writing full checkpoint! "
                  << std::endl;
    }

    dendro::logger::info("Finished writing checkpoint file");

    return status;
}

// Restore the BH history tracker, preferring the new BHHistory blob and falling
// back to the two legacy formats (replayed via append into the empty tracker).
static void restore_bh_history_(dendro_bh::BHHistory* hist,
                                const json& checkPoint) {
    if (hist == nullptr) return;

    // preferred: new combined BHHistory blob
    if (checkPoint.contains("DENDRO_BSSN_BH_HISTORY")) {
        hist->restore(checkPoint["DENDRO_BSSN_BH_HISTORY"].get<std::string>());
        return;
    }

    // legacy base91 (decode_bh_locs) form
    if (checkPoint.contains("DENDRO_BSSN_BH_LOC_T")) {
        auto bh_decoded = decode_bh_locs(
            checkPoint["DENDRO_BSSN_BH_LOC_B1"].get<std::string>(),
            checkPoint["DENDRO_BSSN_BH_LOC_B2"].get<std::string>(),
            checkPoint["DENDRO_BSSN_BH_LOC_T"].get<std::string>());
        const auto& locs  = std::get<0>(bh_decoded);
        const auto& times = std::get<1>(bh_decoded);
        for (size_t i = 0; i < locs.size() && i < times.size(); ++i)
            hist->append(locs[i].first, locs[i].second, times[i]);
        return;
    }

    // oldest per-pair JSON array form
    if (checkPoint.contains("DENDRO_BSSN_BH_LOC_TIMES") &&
        checkPoint.contains("DENDRO_BSSN_BH_LOC_HISTORY")) {
        auto times =
            checkPoint["DENDRO_BSSN_BH_LOC_TIMES"].get<std::vector<double>>();
        size_t i = 0;
        for (const auto& pair_json :
             checkPoint["DENDRO_BSSN_BH_LOC_HISTORY"]) {
            Point bh1pt(pair_json["bh1"]["x"].get<double>(),
                        pair_json["bh1"]["y"].get<double>(),
                        pair_json["bh1"]["z"].get<double>());
            Point bh2pt(pair_json["bh2"]["x"].get<double>(),
                        pair_json["bh2"]["y"].get<double>(),
                        pair_json["bh2"]["z"].get<double>());
            if (i < times.size())
                hist->append(bh1pt, bh2pt, times[i]);
            ++i;
        }
    }
}

int BSSNCtx::restore_checkpt() {
    dendro::logger::info("Now attempting to restore a checkpoint");
    unsigned int numVars = 0;
    std::vector<ot::TreeNode> octree;
    json checkPoint;

    int rank;
    int npes;
    MPI_Comm comm = m_uiMesh->getMPIGlobalCommunicator();
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &npes);

    unsigned int activeCommSz;

    char fName[256];

    // 0 -> everything is fine
    // 1 -> file failed to open
    // 2 -> file doesn't exist
    unsigned int restoreStatus = 0;
    unsigned int restoreStatusGlobal =
        0;  // 0 indicates successfully restorable.

    ot::Mesh* newMesh;
    unsigned int restoreStep[2];
    restoreStep[0]                = 0;
    restoreStep[1]                = 0;

    unsigned int restoreFileIndex = 0;

    // Explicit slot skips the scan below, which only ever looks at 0/1 -- slot
    // 3 is otherwise unreachable. Missing slot falls back, never aborts.
    bool slotDecided              = false;
    bool explicitSlot             = false;
    if (bssn::BSSN_RESTORE_CHECKPT_SLOT >= 0) {
        const unsigned int slot = (unsigned int)bssn::BSSN_RESTORE_CHECKPT_SLOT;
        unsigned int slotExists = 0;

        if (!rank) {
            slotExists = chkpt_resolve_step(fName, sizeof(fName),
                                            bssn::BSSN_CHKPT_FILE_PREFIX, slot)
                             ? 1
                             : 0;
            if (!slotExists) {
                std::cout << YLW << "WARNING: " << NRM
                          << "BSSN_RESTORE_CHECKPT_SLOT=" << slot
                          << " requested but " << fName
                          << " does not exist; falling back to auto-detect."
                          << std::endl;
            }
        }
        par::Mpi_Bcast(&slotExists, 1, 0, comm);

        if (slotExists) {
            slotDecided      = true;
            explicitSlot     = true;
            restoreFileIndex = slot;
            if (!rank)
                std::cout << GRN << "[BSSNCtx] : " << NRM
                          << "BSSN_RESTORE_CHECKPT_SLOT=" << slot
                          << ", skipping checkpoint auto-detect." << std::endl;
        }
    }

    // The sentinel names the last checkpoint that finished writing, so it beats
    // comparing step numbers (a torn write can leave a newer-looking but
    // incomplete slot). Checkpoint sets written before the sentinel existed
    // simply don't have one, and fall through to the step-comparison scan.
    if (!slotDecided) {
        unsigned int latestSlot  = 0;
        unsigned int latestValid = 0;

        if (!rank) {
            latestValid =
                (chkpt_read_latest(bssn::BSSN_CHKPT_FILE_PREFIX, latestSlot) &&
                 chkpt_resolve_step(fName, sizeof(fName),
                                    bssn::BSSN_CHKPT_FILE_PREFIX, latestSlot))
                    ? 1
                    : 0;
        }
        par::Mpi_Bcast(&latestValid, 1, 0, comm);
        par::Mpi_Bcast(&latestSlot, 1, 0, comm);

        if (latestValid) {
            slotDecided  = true;
            restoreFileIndex = latestSlot;
            if (!rank)
                std::cout << "[BSSNCtx] : sentinel names slot " << latestSlot
                          << std::endl;
        }
    }

    for (unsigned int cpIndex = 0; !slotDecided && cpIndex < 2; cpIndex++) {
        restoreStatus = 0;

        if (!rank) {
            const bool cpFound =
                chkpt_resolve_step(fName, sizeof(fName),
                                   bssn::BSSN_CHKPT_FILE_PREFIX, cpIndex);

            std::cout << "    Checking to see if " << fName
                      << " is a valid checkpoint file..." << std::endl;

            if (!cpFound) {
                // std::cout << YLW << "WARNING: " << NRM << "Checkpoint
                // filename " << fName << " does not exist!" << std::endl;
                restoreStatus = 2;
                continue;
            }

            std::ifstream infile(fName);
            if (!infile) {
                std::cout << fName << " file open failed " << std::endl;
                restoreStatus = 1;
            }

            if (restoreStatus == 0) {
                infile >> checkPoint;
                // Only the step is needed to pick a slot. Applying every field
                // here replayed legacy BH history through append() once per
                // slot, duplicating the track.
                restoreStep[cpIndex] = checkPoint["DENDRO_TS_STEP_CURRENT"];
            }
        }
    }

    // must stay guarded, or an overridden slot is reset to 0 and broadcast
    if (!slotDecided) {
        if (!rank) {
            if (restoreStep[0] < restoreStep[1])
                restoreFileIndex = 1;
            else
                restoreFileIndex = 0;
        }

        dendro::logger::debug("Restore file index determined to be: {}",
                              restoreFileIndex);

        par::Mpi_Bcast(&restoreFileIndex, 1, 0, comm);
    }

    // A write that died partway (full disk, killed job) leaves short files;
    // restore the other normal slot rather than abort on them. An explicitly
    // requested slot is restored as asked.
    if (!explicitSlot && restoreFileIndex < 2 &&
        !chkpt_slot_complete(bssn::BSSN_CHKPT_FILE_PREFIX, restoreFileIndex,
                             BSSN_NUM_VARS, comm)) {
        const unsigned int other = 1 - restoreFileIndex;
        if (chkpt_slot_complete(bssn::BSSN_CHKPT_FILE_PREFIX, other,
                                BSSN_NUM_VARS, comm)) {
            if (!rank)
                std::cout << YLW << "WARNING: " << NRM << "checkpoint slot "
                          << restoreFileIndex
                          << " is incomplete; restoring slot " << other
                          << " instead." << std::endl;
            restoreFileIndex = other;
        }
    }

    restoreStatus = 0;
    octree.clear();
    m_iRestoredSlot = (int)restoreFileIndex;
    if (!rank)
        std::cout << "[BSSNCtx] :  Trying to restore from checkpoint index : "
                  << restoreFileIndex << std::endl;

    // now we do the "true" restore, where every process knows which one is the
    // right one
    const bool cpFound = chkpt_resolve_step(
        fName, sizeof(fName), bssn::BSSN_CHKPT_FILE_PREFIX, restoreFileIndex);

    dendro::logger::debug("Attempting to restore from file: ", fName);

    // first check to see if the file even exists
    if (!cpFound) {
        if (!rank) {
            std::cout << YLW << "WARNING: " << NRM << "Checkpoint filename "
                      << fName << " does not exist!" << std::endl;
        }
        restoreStatus = 2;
    }

    if (restoreStatus == 0) {
        std::ifstream infile(fName);
        if (!infile) {
            if (!rank) {
                std::cout << fName << " file open failed " << std::endl;
            }
            restoreStatus = 1;
        }

        dendro::logger::debug(
            "Now loading in the data from the checkpoint JSON file");
        if (restoreStatus == 0) {
            infile >> checkPoint;

            // seed with current state so absent optional keys are no-ops
            ChkptMeta meta;
            meta.bhMerged           = m_bIsBHMerged;
            meta.mergeTime          = m_dMergeTime;
            meta.mergeStep          = m_uiMergeStep;
            meta.mergedChkptWritten = bssn::BSSN_MERGED_CHKPT_WRITTEN;
            meta.minDetGt           = m_dMinDetGt;
            chkpt_read_meta(checkPoint, meta);
            m_dMinDetGt             = meta.minDetGt;

            m_uiTinfo._m_uiTb       = meta.tb;
            m_uiTinfo._m_uiTe       = meta.te;
            m_uiTinfo._m_uiT        = meta.t;
            m_uiTinfo._m_uiStep     = meta.step;
            m_uiTinfo._m_uiTh       = meta.th;
            if (meta.elementOrder != bssn::BSSN_ELE_ORDER) {
                if (!rank)
                    std::cout << "[BSSNCtx] : Checkpoint element order "
                              << meta.elementOrder
                              << " differs from BSSN_ELE_ORDER "
                              << bssn::BSSN_ELE_ORDER << std::endl;
                MPI_Abort(comm, 1);
            }
            m_uiElementOrder        = meta.elementOrder;

            bssn::BSSN_WAVELET_TOL  = meta.waveletTol;
            bssn::BSSN_LOAD_IMB_TOL = meta.loadImbTol;

            numVars                 = meta.numVars;
            activeCommSz            = meta.activeCommSz;

            m_uiBHLoc[0] = Point(meta.bh1[0], meta.bh1[1], meta.bh1[2]);
            m_uiBHLoc[1] = Point(meta.bh2[0], meta.bh2[1], meta.bh2[2]);
            m_bBHVelValid = meta.bhVelValid;
            if (meta.subcycled >= 0 && s_iSubcycled >= 0 &&
                meta.subcycled != s_iSubcycled) {
                // BSSN_RESTORE_ANY_STEPPER: take the fields and the time anyway
                // (timing windows restart every code from one run's
                // checkpoints). the step count stays the writer's, so the
                // uniform stepper's step-gated output is offset; LTS gates by time
                const bool any = bssn::BSSN_RESTORE_ANY_STEPPER;
                if (!rank)
                    std::cout << (any ? RED : "")
                              << " [BSSNCtx] : checkpoint written by the "
                              << (meta.subcycled ? "LTS" : "uniform")
                              << (any ? " stepper restored under the "
                                      : " stepper cannot be restored under the ")
                              << (s_iSubcycled ? "LTS" : "uniform")
                              << " stepper (the step counts differ)"
                              << (any ? "; BSSN_RESTORE_ANY_STEPPER keeps "
                                        "the writer's step count."
                                      : ".")
                              << (any ? NRM : "") << std::endl;
                if (!any) MPI_Abort(comm, 1);
            }
            m_uiBHVel[0]  = Point(meta.bhv1[0], meta.bhv1[1], meta.bhv1[2]);
            m_uiBHVel[1]  = Point(meta.bhv2[0], meta.bhv2[1], meta.bhv2[2]);

            if (meta.hasBhMerge) {
                m_bIsBHMerged = meta.bhMerged;
                // set internally and externally
                set_bh_merge_time(meta.mergeTime, meta.mergeStep);
            }

            // Older checkpoints predate this key; BH_MERGE latches on the same
            // 0.1 separation test, so it is an exact stand-in.
            bssn::BSSN_MERGED_CHKPT_WRITTEN =
                meta.hasMergedLatch ? meta.mergedChkptWritten : m_bIsBHMerged;

            // restore BH location/QoI history (new blob or legacy formats)
            restore_bh_history_(m_bhHistory.get(), checkPoint);

            // no restoreStep[restoreFileIndex] write here -- dead, and it
            // overflowed the 2-element array for slot 3
        }
    }

    par::Mpi_Allreduce(&restoreStatus, &restoreStatusGlobal, 1, MPI_MAX, comm);
    if (restoreStatusGlobal == 1) {
        if (!rank)
            std::cout
                << "[BSSNCtx] : Restore step failed, restore file corrupted. "
                << std::endl;
        MPI_Abort(comm, 1);
    } else if (restoreStatusGlobal == 2) {
        if (!rank) {
            std::cout << "[BSSNCtx] : " << YLW << "WARNING:" << NRM
                      << " No checkpoint files could be found. The program "
                      << GRN << "will continue" << NRM
                      << " as BSSN_RESTORE_SOLVER were false!" << std::endl;
        }
        return 2;
    }

    bssn::BSSN_BH_LOC[0] = m_uiBHLoc[0];
    bssn::BSSN_BH_LOC[1] = m_uiBHLoc[1];

    if (activeCommSz > npes) {
        if (!rank)
            std::cout
                << " [BSSNCtx] : checkpoint file written from  a larger "
                   "communicator than the current global comm. (i.e. "
                   "communicator shrinking not allowed in the restore step. )"
                << std::endl;

        MPI_Abort(comm, 1);
    }

    bool isActive = (rank < activeCommSz);

    MPI_Comm newComm;
    par::splitComm2way(isActive, &newComm, comm);

    if (isActive) {
        int activeRank;
        int activeNpes;

        MPI_Comm_rank(newComm, &activeRank);
        MPI_Comm_size(newComm, &activeNpes);
        assert(activeNpes == activeCommSz);

        chkpt_resolve_oct(fName, sizeof(fName), bssn::BSSN_CHKPT_FILE_PREFIX,
                          restoreFileIndex, activeRank);
        restoreStatus = io::checkpoint::readOctFromFile(fName, octree);
        assert(par::test::isUniqueAndSorted(octree, newComm));
    }

    par::Mpi_Allreduce(&restoreStatus, &restoreStatusGlobal, 1, MPI_MAX, comm);
    if (restoreStatusGlobal == 1) {
        if (!rank)
            std::cout << "[BSSNCtx]: octree (*.oct) restore file is corrupted "
                      << std::endl;
        MPI_Abort(comm, 1);
    }

    dendro::logger::debug("Now creating mesh from restored data");
    newMesh = new ot::Mesh(octree, 1, m_uiElementOrder, activeCommSz, comm);
    newMesh->setDomainBounds(Point(bssn::BSSN_GRID_MIN_X, bssn::BSSN_GRID_MIN_Y,
                                   bssn::BSSN_GRID_MIN_Z),
                             Point(bssn::BSSN_GRID_MAX_X, bssn::BSSN_GRID_MAX_Y,
                                   bssn::BSSN_GRID_MAX_Z));
    // no need to transfer data only to resize the contex variables.
    // this->grid_transfer(newMesh);
    for (unsigned int i = 0; i < VL::END; i++) m_var[i].destroy_vector();

    m_var[VL::CPU_EV].create_vector(newMesh, ot::DVEC_TYPE::OCT_SHARED_NODES,
                                    ot::DVEC_LOC::HOST, BSSN_NUM_VARS, true);
    m_var[VL::CPU_EV_UZ_IN].create_vector(
        newMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_NUM_VARS, true);
    m_var[VL::CPU_EV_UZ_OUT].create_vector(
        newMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_NUM_VARS, true);

    m_var[VL::CPU_CV].create_vector(newMesh, ot::DVEC_TYPE::OCT_SHARED_NODES,
                                    ot::DVEC_LOC::HOST,
                                    BSSN_CONSTRAINT_NUM_VARS, true);
    m_var[VL::CPU_CV_UZ_IN].create_vector(
        newMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_CONSTRAINT_NUM_VARS, true);

    ot::dealloc_mpi_ctx<DendroScalar>(m_uiMesh, m_mpi_ctx, BSSN_NUM_VARS,
                                      BSSN_ASYNC_COMM_K);
    ot::alloc_mpi_ctx<DendroScalar>(newMesh, m_mpi_ctx, BSSN_NUM_VARS,
                                    BSSN_ASYNC_COMM_K);

    // only reads the evolution variables.
    if (isActive) {
        int activeRank;
        int activeNpes;

        DendroScalar* inVec[BSSN_NUM_VARS];
        DVec& m_evar = m_var[VL::CPU_EV];
        m_evar.to_2d(inVec);

        MPI_Comm_rank(newComm, &activeRank);
        MPI_Comm_size(newComm, &activeNpes);
        assert(activeNpes == activeCommSz);

        chkpt_fname_var(fName, sizeof(fName), bssn::BSSN_CHKPT_FILE_PREFIX,
                        restoreFileIndex, activeRank);
        restoreStatus = io::checkpoint::readVecFromFile(fName, newMesh, inVec,
                                                        bssn::BSSN_NUM_VARS);
    }

    MPI_Comm_free(&newComm);
    par::Mpi_Allreduce(&restoreStatus, &restoreStatusGlobal, 1, MPI_MAX, comm);
    if (restoreStatusGlobal == 1) {
        if (!rank)
            std::cout << "[BSSNCtx]: varible (*.var) restore file currupted "
                      << std::endl;
        MPI_Abort(comm, 1);
    }

    std::swap(m_uiMesh, newMesh);
    delete newMesh;

    // realloc bssn deriv space
    deallocate_bssn_deriv_workspace();
    allocate_bssn_deriv_workspace(m_uiMesh, 1);

    unsigned int localSz    = m_uiMesh->getNumLocalMeshElements();
    unsigned int totalElems = 0;
    par::Mpi_Allreduce(&localSz, &totalElems, 1, MPI_SUM, comm);

    // NOTE: this chunk is only needed to restore the grid-derived values
    // needed in some computations. Since the initialization ends as soon as the
    // restore is complete, it's important to recalculate these since they won't
    // be set again until a remesh
    unsigned int lmin, lmax;
    m_uiMesh->computeMinMaxLevel(lmin, lmax);
    bssn::BSSN_CURRENT_MIN_DX =
        ((bssn::BSSN_COMPD_MAX[0] - bssn::BSSN_COMPD_MIN[0]) *
         ((1u << (m_uiMaxDepth - lmax)) / ((double)bssn::BSSN_ELE_ORDER)) /
         ((double)(1u << (m_uiMaxDepth))));

    bssn::BSSN_RK45_TIME_STEP_SIZE = m_uiTinfo._m_uiTh;

    if (bssn::BSSN_SCALE_VTU_AND_GW_EXTRACTION) {
        // REMEMBER: the true max depth of the array is two minus m_uiMaxDepth
        const unsigned int levelShift = m_uiMaxDepth - 2 - lmax;
        bssn::BSSN_IO_OUTPUT_FREQ_TRUE =
            bssn::scaleOutputFreq(bssn::BSSN_IO_OUTPUT_FREQ, levelShift);
        bssn::BSSN_GW_EXTRACT_FREQ_TRUE =
            bssn::scaleOutputFreq(bssn::BSSN_GW_EXTRACT_FREQ, levelShift);
    }

    // finally restore the aeh_chkpt_file. Absent when the AH solver was off, or
    // for GPU checkpoints written before the CUDA path ran BHaHAHA. Say so once
    // on rank 0 rather than letting every rank print an open failure.
    if (!rank) {
        std::cout << "Now restoring AEH solver from checkpoint..." << std::endl;
    }
    std::string aeh_chkpt_file = bssn::BSSN_CHKPT_FILE_PREFIX +
                                 "_aeh_solver_checkpt-cp" +
                                 std::to_string(restoreFileIndex) + ".json";

    if (std::filesystem::exists(aeh_chkpt_file)) {
        AEH::ah_bah->restore_checkpoint(m_uiMesh, aeh_chkpt_file);

        // re-sync QoIs from the restored AH finder so it stays authoritative
        if (m_bhHistory && m_uiMesh->isActive()) {
            for (unsigned int h = 0; h < AEH::ah_bah->get_num_horizons(); ++h)
                m_bhHistory->set_horizon_qoi(h, AEH::ah_bah->get_horizon_qoi(h));
        }
    } else if (!rank) {
        std::cout << YLW << "WARNING: " << NRM << aeh_chkpt_file
                  << " not found; the AH solver starts fresh." << std::endl;
    }

    if (!rank) {
        std::cout << "Finished restoring AEH solver!" << std::endl;
    }

    if (!rank) {
        std::cout << GRN << "---------------------------------------"
                  << std::endl;
        std::cout << "CHECKPOINT RESTORE SUCCESSFUL: " << NRM << std::endl;
        std::cout << "   checkpoint at step : " << m_uiTinfo._m_uiStep
                  << " | active Comm. sz: " << activeCommSz
                  << " | restored mesh size: " << totalElems << std::endl
                  << std::endl;
        std::cout << " restored mesh min dx: " << bssn::BSSN_CURRENT_MIN_DX
                  << " | dt: " << bssn::BSSN_RK45_TIME_STEP_SIZE << std::endl;
        std::cout << GRN << "---------------------------------------" << NRM
                  << std::endl;
    }

    m_uiIsETSSynced = false;

    dendro::logger::info("Finished restoring checkpoint!");

    // make sure derivatives are set
#ifdef DENDRO_USE_NEW_DERIVS
    bssn_setup_new_derivs(m_derivs_pool, m_uiMesh);
#endif
    set_appropriate_derivs(bssn::BSSN_PADDING_WIDTH);

    return 0;
}

int BSSNCtx::post_stage(DVec& sIn) { return 0; }

int BSSNCtx::post_timestep(DVec& sIn) {
    DendroScalar* evar[BSSN_NUM_VARS];
    sIn.to_2d(evar);
    // Node-independent algebraic constraint enforcement; runs every RK stage.
    const unsigned int nb = m_uiMesh->getNodeLocalBegin();
    const unsigned int ne = m_uiMesh->getNodeLocalEnd();
    double minDet         = m_dMinDetGt;
#ifdef DENDRO_HYBRID_OMP
#pragma omp parallel for num_threads(bssn::BSSN_HYBRID_NTHREADS) \
    reduction(min : minDet)
#endif
    for (unsigned int node = nb; node < ne; node++)
        minDet = std::min(minDet, enforce_bssn_constraints(evar, node));
    m_dMinDetGt = minDet;

    return 0;
}

#ifdef BSSN_RK_FUSE
void BSSNCtx::rk_fused_enforce(const DendroScalar* base, unsigned int n,
                               const DendroScalar* cf, const DVec* const* src,
                               DVec& out) {
    // Same per-node op order as axpy_multi then post_timestep, tiled so the
    // enforce pass reads the tile from cache.
    constexpr unsigned int MAXJ = 16;
    constexpr unsigned int TILE = 256;
    const unsigned int sz       = out.get_size() / BSSN_NUM_VARS;
    const unsigned int nb       = m_uiMesh->getNodeLocalBegin();
    const unsigned int ne       = m_uiMesh->getNodeLocalEnd();
    const unsigned int ntiles   = (ne - nb + TILE - 1) / TILE;
    const DendroScalar* sp[MAXJ];
    for (unsigned int j = 0; j < n; j++) sp[j] = src[j]->get_vec_ptr();
    DendroScalar* optr = out.get_vec_ptr();
    DendroScalar* evar[BSSN_NUM_VARS];
    out.to_2d(evar);

    // track the pre-enforcement min det(gt), as post_timestep does
    double minDet = m_dMinDetGt;
#ifdef DENDRO_HYBRID_OMP
#pragma omp parallel for num_threads(bssn::BSSN_HYBRID_NTHREADS) \
    reduction(min : minDet)
#endif
    for (unsigned int t = 0; t < ntiles; t++) {
        const unsigned int b = nb + t * TILE;
        const unsigned int e = std::min(b + TILE, ne);
        for (unsigned int v = 0; v < BSSN_NUM_VARS; v++)
            for (unsigned int node = b; node < e; node++) {
                const unsigned int idx = v * sz + node;
                DendroScalar acc       = base[idx];
                for (unsigned int j = 0; j < n; j++) acc += cf[j] * sp[j][idx];
                optr[idx] = acc;
            }
        for (unsigned int node = b; node < e; node++)
            minDet = std::min(minDet, enforce_bssn_constraints(evar, node));
    }
    m_dMinDetGt = minDet;
}

int BSSNCtx::rk_stage_input(const DVec& base, unsigned int n,
                            const DendroScalar* cf, const DVec* const* src,
                            DVec& out) {
    if (n > 16 || base.get_loc() != ot::DVEC_LOC::HOST ||
        base.get_type() != ot::DVEC_TYPE::OCT_SHARED_NODES ||
        base.get_size() != out.get_size() ||
        base.get_dof() != BSSN_NUM_VARS || out.get_vec_ptr() == nullptr)
        return ts::Ctx<BSSNCtx, DendroScalar, unsigned int>::rk_stage_input(
            base, n, cf, src, out);

    // ghosts are copied untouched, as copy_data did
    const unsigned int sz     = out.get_size() / BSSN_NUM_VARS;
    const unsigned int nb     = m_uiMesh->getNodeLocalBegin();
    const unsigned int ne     = m_uiMesh->getNodeLocalEnd();
    const DendroScalar* bptr  = base.get_vec_ptr();
    DendroScalar* optr        = out.get_vec_ptr();
#ifdef DENDRO_HYBRID_OMP
#pragma omp parallel for num_threads(bssn::BSSN_HYBRID_NTHREADS)
#endif
    for (unsigned int v = 0; v < BSSN_NUM_VARS; v++) {
        std::copy(bptr + v * sz, bptr + v * sz + nb, optr + v * sz);
        std::copy(bptr + v * sz + ne, bptr + (v + 1) * sz, optr + v * sz + ne);
    }
    rk_fused_enforce(bptr, n, cf, src, out);
    return 0;
}

int BSSNCtx::rk_combine(unsigned int n, const DendroScalar* cf,
                        const DVec* const* src, DVec& y) {
    if (n > 16 || y.get_loc() != ot::DVEC_LOC::HOST ||
        y.get_type() != ot::DVEC_TYPE::OCT_SHARED_NODES ||
        y.get_dof() != BSSN_NUM_VARS || y.get_vec_ptr() == nullptr)
        return ts::Ctx<BSSNCtx, DendroScalar, unsigned int>::rk_combine(n, cf,
                                                                        src, y);
    rk_fused_enforce(y.get_vec_ptr(), n, cf, src, y);
    return 0;
}
#endif

#ifdef BSSN_WITH_GRAPH_PARTITIONING
static bool env_on(const char* name) {
    const char* v = std::getenv(name);
    return v && v[0] == '1';
}
// default-on knobs: =0 reverts
static bool env_not_off(const char* name) {
    const char* v = std::getenv(name);
    return !(v && v[0] == '0');
}
// DENDRO_REMESH_KEEP_SFC=1 (K1): keep the SFC mesh a labelled mesh was built
// from and reuse it as the next remesh test's twin. _CHECK=1 also builds the
// twin and aborts (77) on any difference.
static bool keep_sfc_enabled() {
    static const bool on = env_on("DENDRO_REMESH_KEEP_SFC");
    return on;
}
// DENDRO_REMESH_ONEHOP (K7, default on, =0 reverts): remesh test on the
// labelled mesh, only flags and topology visit the SFC twin, field values move
// once labelled to labelled. _CHECK=1 also runs the two-hop transfer and
// aborts (76) on any local value that differs bitwise.
static bool onehop_enabled() {
    static const bool on = env_not_off("DENDRO_REMESH_ONEHOP");
    return on;
}

// under one-hop the remesh test's full unzip runs on the labelled mesh, whose
// serial path is slower than the SFC twin's planned one, so it is threaded
// (the library's DENDRO_UNZIP_LABELLED_OMP body and checks); =0 keeps it serial
static bool onehop_test_omp() {
    static const bool on = [] {
        const char* v = std::getenv("DENDRO_ONEHOP_TEST_OMP");
        return !(v && v[0] == '0');
    }();
    return on;
}

static void keep_sfc_compare(const ot::Mesh* kept, const ot::Mesh* twin) {
    const int rk = kept->getMPIRankGlobal();
    auto fail    = [&](const char* what) {
        std::cerr << "[keep-sfc] MISMATCH rank " << rk << ": " << what
                  << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 77);
    };
    if (kept->isActive() != twin->isActive()) fail("isActive");
    if (!kept->isActive()) return;
    if (kept->getNumLocalMeshElements() != twin->getNumLocalMeshElements())
        fail("local element count");
    if (kept->getNumLocalMeshNodes() != twin->getNumLocalMeshNodes())
        fail("local node count");
    if (kept->getNumPreGhostElements() != twin->getNumPreGhostElements() ||
        kept->getNumPostGhostElements() != twin->getNumPostGhostElements())
        fail("ghost element counts");
    const auto& ka = kept->getAllElements();
    const auto& ta = twin->getAllElements();
    if (ka.size() != ta.size()) fail("all-elements size");
    for (size_t i = 0; i < ka.size(); i++)
        if (!(ka[i] == ta[i]) || ka[i].getLevel() != ta[i].getLevel())
            fail("element list");
}

#endif

int BSSNCtx::swap_to_graph_partition(ot::Mesh* graphMesh, bool labelled) {
#ifdef BSSN_WITH_GRAPH_PARTITIONING
    if (graphMesh == nullptr || graphMesh == m_uiMesh) return 0;

    // the evolution data moves; the working vectors carry no state
    bssn::redistributeDVec(m_uiMesh, graphMesh, m_var[VL::CPU_EV]);

    m_var[VL::CPU_CV].destroy_vector();
    m_var[VL::CPU_CV_UZ_IN].destroy_vector();
    m_var[VL::CPU_EV_UZ_IN].destroy_vector();
    m_var[VL::CPU_EV_UZ_OUT].destroy_vector();
    m_var[VL::CPU_CV].create_vector(graphMesh, ot::DVEC_TYPE::OCT_SHARED_NODES,
                                    ot::DVEC_LOC::HOST,
                                    BSSN_CONSTRAINT_NUM_VARS, true);
    m_var[VL::CPU_CV_UZ_IN].create_vector(
        graphMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_CONSTRAINT_NUM_VARS, true);
    m_var[VL::CPU_EV_UZ_IN].create_vector(
        graphMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_NUM_VARS, true);
    m_var[VL::CPU_EV_UZ_OUT].create_vector(
        graphMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_NUM_VARS, true);

    ot::dealloc_mpi_ctx<DendroScalar>(m_uiMesh, m_mpi_ctx, BSSN_NUM_VARS,
                                      BSSN_ASYNC_COMM_K);
    ot::alloc_mpi_ctx<DendroScalar>(graphMesh, m_mpi_ctx, BSSN_NUM_VARS,
                                    BSSN_ASYNC_COMM_K);

    ot::Mesh* oldMesh = m_uiMesh;
    m_uiMesh          = graphMesh;
    if (labelled && !m_uiIsLabelled && keep_sfc_enabled()) {
        delete m_keptSFC;
        m_keptSFC    = oldMesh;
        m_keptSFCFor = graphMesh;
    } else {
        delete oldMesh;
    }

    m_uiIsLabelled         = labelled;
    m_uiIsETSSynced        = false;
    m_bConstraintsComputed = false;
#endif
    return 0;
}

bool BSSNCtx::to_sfc_partition() {
#ifdef BSSN_WITH_GRAPH_PARTITIONING
    if (!m_uiIsLabelled || m_uiMesh == nullptr) return false;

    // re-canonicalize ghost-shared values before the move (no-op unless
    // DENDRO_FORCE_POS_BCAST), as the remesh sandwich of the first port did
    if (m_uiMesh->isActive() && m_var[VL::CPU_EV].get_vec_ptr())
        m_uiMesh->broadcastCgValuesByPhysPosPublic(
            m_var[VL::CPU_EV].get_vec_ptr(), m_var[VL::CPU_EV].get_dof());
    // a full SFC mesh (with blocks): the refinement test and the remesh run on
    // it unchanged, then maybe_apply_partitioning() labels the result
    ot::Mesh* sfcMesh = take_sfc_twin(true);
    swap_to_graph_partition(sfcMesh, false);
    return true;
#else
    return false;
#endif
}

bool BSSNCtx::maybe_apply_partitioning() {
#ifdef BSSN_WITH_GRAPH_PARTITIONING
    if (bssn::BSSN_PARTITIONING_METHOD == 0 || m_uiMesh == nullptr) return false;

    Point pt_min(bssn::BSSN_GRID_MIN_X, bssn::BSSN_GRID_MIN_Y,
                 bssn::BSSN_GRID_MIN_Z);
    Point pt_max(bssn::BSSN_GRID_MAX_X, bssn::BSSN_GRID_MAX_Y,
                 bssn::BSSN_GRID_MAX_Z);
    // a mesh restored on more ranks than wrote it is active on the old count
    // only, and the labelled rebuild needs every rank: spread it by SFC first
    bool spread = false;
    if (!m_uiMesh->allRanksActive()) {
        ot::Mesh* sfcMesh = bssn::buildSFCTwin(
            m_uiMesh, bssn::BSSN_ELE_ORDER, bssn::BSSN_DENDRO_GRAIN_SZ,
            bssn::BSSN_LOAD_IMB_TOL, bssn::BSSN_SPLIT_FIX, pt_min, pt_max,
            true);
        if (sfcMesh->allRanksActive()) {
            swap_to_graph_partition(sfcMesh, false);
            spread = true;
        } else {
            delete sfcMesh;
        }
    }
    ot::Mesh* graphMesh = bssn::buildGraphTwin(
        m_uiMesh, bssn::BSSN_ELE_ORDER, bssn::BSSN_DENDRO_GRAIN_SZ,
        bssn::BSSN_LOAD_IMB_TOL, bssn::BSSN_SPLIT_FIX, pt_min, pt_max);
    if (graphMesh == m_uiMesh) return spread;
    swap_to_graph_partition(graphMesh);
    return true;
#else
    return false;
#endif
}

bool BSSNCtx::onehop_ready() const {
#ifdef BSSN_WITH_GRAPH_PARTITIONING
    return onehop_enabled() && m_uiIsLabelled && m_uiMesh != nullptr &&
           bssn::BSSN_REFINEMENT_MODE == bssn::RefinementMode::WAMR &&
           !bssn::BSSN_ENABLE_BLOCK_ADAPTIVITY;
#else
    return false;
#endif
}

ot::Mesh* BSSNCtx::take_sfc_twin(bool withBlocks) {
#ifdef BSSN_WITH_GRAPH_PARTITIONING
    Point pt_min(bssn::BSSN_GRID_MIN_X, bssn::BSSN_GRID_MIN_Y,
                 bssn::BSSN_GRID_MIN_Z);
    Point pt_max(bssn::BSSN_GRID_MAX_X, bssn::BSSN_GRID_MAX_Y,
                 bssn::BSSN_GRID_MAX_Z);
    auto build = [&] {
        return bssn::buildSFCTwin(m_uiMesh, bssn::BSSN_ELE_ORDER,
                                  bssn::BSSN_DENDRO_GRAIN_SZ,
                                  bssn::BSSN_LOAD_IMB_TOL, bssn::BSSN_SPLIT_FIX,
                                  pt_min, pt_max, withBlocks);
    };
    m_bLastTwinKept = false;
    if (!keep_sfc_enabled()) return build();
    // collective: kept-ness can only differ across ranks on a bug
    int ok = (m_keptSFC != nullptr && m_keptSFCFor == m_uiMesh) ? 1 : 0, okMin = 0;
    MPI_Allreduce(&ok, &okMin, 1, MPI_INT, MPI_MIN,
                  m_uiMesh->getMPIGlobalCommunicator());
    ot::Mesh* twin = okMin ? m_keptSFC : nullptr;
    if (!okMin) delete m_keptSFC;
    m_keptSFC    = nullptr;
    m_keptSFCFor = nullptr;
    if (twin && env_on("DENDRO_REMESH_KEEP_SFC_CHECK")) {
        ot::Mesh* chk = build();
        keep_sfc_compare(twin, chk);
        delete chk;
        if (!m_uiMesh->getMPIRankGlobal())
            std::cout << "[keep-sfc] check=ok" << std::endl;
    }
    if (!m_uiMesh->getMPIRankGlobal())
        std::cout << "[keep-sfc] reused=" << (twin ? 1 : 0) << std::endl;
    m_bLastTwinKept = twin != nullptr;
    return twin ? twin : build();
#else
    return nullptr;
#endif
}

void BSSNCtx::return_sfc_twin(ot::Mesh* twin) {
#ifdef BSSN_WITH_GRAPH_PARTITIONING
    // only a kept twin has blocks for sure (to_sfc_partition steps on it)
    if (m_bLastTwinKept && m_keptSFC == nullptr) {
        m_keptSFC    = twin;
        m_keptSFCFor = m_uiMesh;
    } else {
        delete twin;
    }
#endif
}

bool BSSNCtx::is_remesh_labelled(ot::Mesh* twin) {
#ifdef BSSN_WITH_GRAPH_PARTITIONING
    m_bRemeshRawFlags = true;
    m_uiMesh->setForceLabelledOmp(onehop_test_omp());
    const bool raw = is_remesh();
    m_uiMesh->setForceLabelledOmp(false);
    m_bRemeshRawFlags = false;
    // raw is global: every rank skips or joins the filter
    return raw && m_uiMesh->filterRefineFlagsOnSFC(twin);
#else
    return is_remesh();
#endif
}

bool BSSNCtx::remesh_if_needed_onehop(unsigned int grain_sz, double ld_tol,
                                      unsigned int sf_k) {
#ifdef BSSN_WITH_GRAPH_PARTITIONING
    ot::Mesh* twin    = take_sfc_twin(false);
    const bool remesh = is_remesh_labelled(twin);
    if (remesh) {
        if (!m_uiMesh->getMPIRankGlobal())
            std::cout << "[ETS] : Remesh is triggered." << std::endl;
        remesh_onehop(twin, grain_sz, ld_tol, sf_k);
    } else {
        // no remesh: relabel as the SFC round trip does; to_sfc adopts the
        // twin if it was the kept one
        return_sfc_twin(twin);
        to_sfc_partition();
        maybe_apply_partitioning();
    }
    on_mesh_changed(remesh);
    return remesh;
#else
    return false;
#endif
}

void BSSNCtx::remesh_onehop(ot::Mesh* twin, unsigned int grain_sz,
                            double ld_tol, unsigned int sf_k) {
#ifdef BSSN_WITH_GRAPH_PARTITIONING
    const double t0 = MPI_Wtime();
    Point pt_min(bssn::BSSN_GRID_MIN_X, bssn::BSSN_GRID_MIN_Y,
                 bssn::BSSN_GRID_MIN_Z);
    Point pt_max(bssn::BSSN_GRID_MAX_X, bssn::BSSN_GRID_MAX_Y,
                 bssn::BSSN_GRID_MAX_Z);
    DVec& ev = m_var[VL::CPU_EV];
    // as to_sfc_partition did (no-op unless DENDRO_FORCE_POS_BCAST)
    if (m_uiMesh->isActive() && ev.get_vec_ptr())
        m_uiMesh->broadcastCgValuesByPhysPosPublic(ev.get_vec_ptr(),
                                                   ev.get_dof());
    for (auto v : {VL::CPU_CV, VL::CPU_CV_UZ_IN, VL::CPU_EV_UZ_IN,
                   VL::CPU_EV_UZ_OUT})
        m_var[v].destroy_vector();
    ot::dealloc_mpi_ctx<DendroScalar>(m_uiMesh, m_mpi_ctx, BSSN_NUM_VARS,
                                      BSSN_ASYNC_COMM_K);

    // the twin carries the filtered flags (is_remesh_labelled)
    ot::Mesh* oldLab  = m_uiMesh;
    m_uiMesh          = twin;
    ot::Mesh* newMesh = this->remesh(grain_sz, ld_tol, sf_k);
    m_uiMesh          = oldLab;
    // final (post-balance) flags back to the labelled source
    std::vector<unsigned int> fl;
    twin->redistributeVec<DendroScalar>(oldLab, nullptr, nullptr, 0, nullptr,
                                        &fl);
    if (oldLab->isActive()) oldLab->setLocalElementFlags(fl);
    // DENDRO_ONEHOP_EARLY_FREE=1: free the old meshes as soon as they are
    // done (layout probe), not after the successor's vectors are allocated
    static const bool earlyFree =
        env_on("DENDRO_ONEHOP_EARLY_FREE") &&
        !env_on("DENDRO_REMESH_ONEHOP_CHECK");
    if (earlyFree) {
        delete twin;
        twin = nullptr;
    }
    const double tRM = MPI_Wtime();

    ot::Mesh* labMesh = bssn::buildGraphTwin(newMesh, bssn::BSSN_ELE_ORDER,
                                             grain_sz, ld_tol, sf_k, pt_min,
                                             pt_max);
    const double tRB = MPI_Wtime();

    DVec evNew;
    evNew.create_vector(labMesh, ev.get_type(), ev.get_loc(), ev.get_dof(),
                        ev.is_ghost_allocated());
    const bool ok = labMesh != newMesh &&
                    oldLab->oneHopTransfer(newMesh, labMesh, ev.get_vec_ptr(),
                                           evNew.get_vec_ptr(), ev.get_dof(),
                                           ot::INTERGRID_TRANSFER_MODE::INJECTION);
    const double tX = MPI_Wtime();
    if (!ok || env_on("DENDRO_REMESH_ONEHOP_CHECK")) {
        // the two-hop transfer: labelled -> twin, IGT, -> labelled successor
        DVec ref;
        ref.create_vector(oldLab, ev.get_type(), ev.get_loc(), ev.get_dof(),
                          ev.is_ghost_allocated());
        std::memcpy(ref.get_vec_ptr(), ev.get_vec_ptr(),
                    sizeof(DendroScalar) * ev.get_size());
        bssn::redistributeDVec(oldLab, twin, ref);
        DVec::grid_transfer(twin, newMesh, ref);
        if (labMesh != newMesh) bssn::redistributeDVec(newMesh, labMesh, ref);
        if (!ok) {
            std::swap(evNew, ref);
        } else if (labMesh->isActive()) {
            const unsigned int dof = ev.get_dof();
            const size_t sz        = labMesh->getDegOfFreedom();
            const unsigned int nB  = labMesh->getNodeLocalBegin();
            const unsigned int nE  = labMesh->getNodeLocalEnd();
            const DendroScalar* a  = evNew.get_vec_ptr();
            const DendroScalar* b  = ref.get_vec_ptr();
            unsigned long long c[2] = {0, 0};
            for (unsigned int v = 0; v < dof; v++)
                for (size_t cg = nB; cg < nE; cg++) {
                    c[0]++;
                    c[1] += std::memcmp(&a[v * sz + cg], &b[v * sz + cg],
                                        sizeof(DendroScalar)) != 0;
                }
            MPI_Allreduce(MPI_IN_PLACE, c, 2, MPI_UNSIGNED_LONG_LONG, MPI_SUM,
                          labMesh->getMPICommunicator());
            if (!labMesh->getMPIRank())
                std::cout << "[onehop-check] local=" << c[0]
                          << " mismatches=" << c[1] << std::endl;
            if (c[1]) MPI_Abort(MPI_COMM_WORLD, 76);
        }
        ref.destroy_vector();
    }
    std::swap(ev, evNew);
    evNew.destroy_vector();

    // inactive ranks: the successor stays SFC (buildGraphTwin returned it)
    auto release = [&]() {
        if (labMesh != newMesh && keep_sfc_enabled()) {
            delete m_keptSFC;
            m_keptSFC    = newMesh;
            m_keptSFCFor = labMesh;
        } else if (labMesh != newMesh) {
            delete newMesh;
        }
        delete oldLab;
        delete twin;
    };
    if (earlyFree) release();

    m_var[VL::CPU_CV].create_vector(labMesh, ot::DVEC_TYPE::OCT_SHARED_NODES,
                                    ot::DVEC_LOC::HOST,
                                    BSSN_CONSTRAINT_NUM_VARS, true);
    m_var[VL::CPU_CV_UZ_IN].create_vector(
        labMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_CONSTRAINT_NUM_VARS, true);
    m_var[VL::CPU_EV_UZ_IN].create_vector(
        labMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_NUM_VARS, true);
    m_var[VL::CPU_EV_UZ_OUT].create_vector(
        labMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_NUM_VARS, true);
    ot::alloc_mpi_ctx<DendroScalar>(labMesh, m_mpi_ctx, BSSN_NUM_VARS,
                                    BSSN_ASYNC_COMM_K);

    if (!earlyFree) release();
    m_uiMesh               = labMesh;
    m_uiIsLabelled         = labMesh != newMesh;
    m_uiIsETSSynced        = false;
    m_bConstraintsComputed = false;
    if (!m_uiMesh->getMPIRankGlobal())
        std::cout << "[onehop] ok=" << ok << " remesh=" << (tRM - t0)
                  << " rebuild=" << (tRB - tRM) << " xfer=" << (tX - tRB)
                  << " total=" << (MPI_Wtime() - t0) << " s" << std::endl;
#endif
}

bool BSSNCtx::is_remesh() {
    bool isRefine         = false;
    // wkb 27 March 2025
    // if pre-merger, use AMR_FAC normally
    double amr_coarse_fac = bssn::BSSN_DENDRO_AMR_FAC;
    // otherwise, use POST_MERGER value if non-zero
    if (bssn::BSSN_MERGED_CHKPT_WRITTEN &&
        (bssn::BSSN_DENDRO_AMR_FAC_POST_MERGER > 0)) {
        // overwrite post-merger value
        amr_coarse_fac = bssn::BSSN_DENDRO_AMR_FAC_POST_MERGER;
    }

    if (bssn::BSSN_ENABLE_BLOCK_ADAPTIVITY) return false;

    MPI_Comm comm    = m_uiMesh->getMPIGlobalCommunicator();

    DVec& m_evar     = m_var[VL::CPU_EV];
    DVec& m_evar_unz = m_var[VL::CPU_EV_UZ_IN];

    this->unzip(m_evar, m_evar_unz, bssn::BSSN_ASYNC_COMM_K);

    DendroScalar* unzipVar[BSSN_NUM_VARS];
    m_evar_unz.to_2d(unzipVar);

    unsigned int refineVarIds[bssn::BSSN_NUM_REFINE_VARS];
    for (unsigned int vIndex = 0; vIndex < bssn::BSSN_NUM_REFINE_VARS; vIndex++)
        refineVarIds[vIndex] = bssn::BSSN_REFINE_VARIABLE_INDICES[vIndex];

    double wTol = bssn::BSSN_WAVELET_TOL;
    std::function<double(double, double, double, double* hx)> waveletTolFunc =
        [](double x, double y, double z, double* hx) {
            return bssn::computeWTolDCoords(x, y, z, hx);
        };

    if (bssn::BSSN_REFINEMENT_MODE == bssn::RefinementMode::WAMR) {
        isRefine = bssn::isReMeshWAMR(m_uiMesh, (const double**)unzipVar,
                                      refineVarIds, bssn::BSSN_NUM_REFINE_VARS,
                                      waveletTolFunc, amr_coarse_fac,
                                      m_bRemeshRawFlags);

    } else if (bssn::BSSN_REFINEMENT_MODE == bssn::RefinementMode::EH) {
        isRefine = bssn::isRemeshEH(
            m_uiMesh, (const double**)unzipVar, bssn::VAR::U_ALPHA,
            bssn::BSSN_EH_REFINE_VAL, bssn::BSSN_EH_COARSEN_VAL, true);

    } else if (bssn::BSSN_REFINEMENT_MODE == bssn::RefinementMode::EH_WAMR) {
        const bool isR1 = bssn::isReMeshWAMR(
            m_uiMesh, (const double**)unzipVar, refineVarIds,
            bssn::BSSN_NUM_REFINE_VARS, waveletTolFunc, amr_coarse_fac);
        const bool isR2 = bssn::isRemeshEH(
            m_uiMesh, (const double**)unzipVar, bssn::VAR::U_ALPHA,
            bssn::BSSN_EH_REFINE_VAL, bssn::BSSN_EH_COARSEN_VAL, false);

        isRefine = (isR1 || isR2);
    } else if (bssn::BSSN_REFINEMENT_MODE == bssn::RefinementMode::BH_LOC) {
        isRefine = bssn::isRemeshBH(m_uiMesh, m_uiBHLoc, this->get_bh_history(),
                                    AEH::ah_bah.get());
    } else if (bssn::BSSN_REFINEMENT_MODE == bssn::RefinementMode::BH_WAMR) {
        // BHLB refinement for baseline
        const bool isR1 = bssn::isRemeshBH(
            m_uiMesh, m_uiBHLoc, this->get_bh_history(), AEH::ah_bah.get());
        // WAMR for additional refinement
        const bool isR2 = bssn::addRemeshWAMR(
            m_uiMesh, (const double**)unzipVar, refineVarIds,
            bssn::BSSN_NUM_REFINE_VARS, waveletTolFunc, amr_coarse_fac);

        isRefine = (isR1 || isR2);
    }

    return isRefine;
}

DVec& BSSNCtx::get_evolution_vars() { return m_var[CPU_EV]; }

DVec& BSSNCtx::get_constraint_vars() { return m_var[CPU_CV]; }

int BSSNCtx::terminal_output() {
    if (m_uiMesh->isActive()) {
        DendroScalar min = 0, max = 0;
        DVec& m_evar = m_var[VL::CPU_EV];
        min = vecMin(m_uiMesh, m_evar.get_vec_ptr(), ot::VEC_TYPE::CG_NODAL,
                     true);
        max = vecMax(m_uiMesh, m_evar.get_vec_ptr(), ot::VEC_TYPE::CG_NODAL,
                     true);

        if (!(m_uiMesh->getMPIRankGlobal())) {
            std::cout << "[BSSNCtx]:  "
                      << bssn::BSSN_VAR_NAMES[bssn::VAR::U_ALPHA]
                      << " (min,max) : \t ( " << min << ", " << max << " ) "
                      << std::endl;
            if (std::isnan(min) || std::isnan(max)) {
                std::cout << "[Error]: NAN detected " << std::endl;
                MPI_Abort(m_uiMesh->getMPICommunicator(), 1);
            }
        }

        // Optional RMS-deviation-from-flat norm dump, matching the CCZ4
        // terminal_output so the two codes can be compared directly. Only the
        // variables listed in BSSN_TERMINAL_OUTPUT_*_INDICES are computed (each
        // costs a ghost exchange); constraints are computed only if any are
        // selected. Both lists empty -> nothing extra is done.
        const auto& termEvolSel = bssn::BSSN_TERMINAL_OUTPUT_EVOL_INDICES;
        const auto& termConsSel = bssn::BSSN_TERMINAL_OUTPUT_CONST_INDICES;
        if (!termEvolSel.empty() || !termConsSel.empty()) {
            const int rank = m_uiMesh->getMPIRank();
            const MPI_Comm comm = m_uiMesh->getMPICommunicator();
            const unsigned int nLocal = m_uiMesh->getNumLocalMeshNodes();
            const unsigned int nodeBegin = m_uiMesh->getNodeLocalBegin();
            const size_t dof = m_uiMesh->getDegOfFreedom();

            // flat-space (Minkowski) reference: lapse, chi, gt diagonal = 1
            double flat_ref[bssn::BSSN_NUM_VARS];
            for (unsigned int v = 0; v < bssn::BSSN_NUM_VARS; v++)
                flat_ref[v] = 0.0;
            flat_ref[bssn::VAR::U_ALPHA]  = 1.0;
            flat_ref[bssn::VAR::U_CHI]    = 1.0;
            flat_ref[bssn::VAR::U_SYMGT0] = 1.0;  // gt_xx
            flat_ref[bssn::VAR::U_SYMGT3] = 1.0;  // gt_yy
            flat_ref[bssn::VAR::U_SYMGT5] = 1.0;  // gt_zz

            // V = int 1 dV (AMR and uniform grids alike)
            std::vector<double> onesVec;
            m_uiMesh->createVector(onesVec);
            for (size_t i = 0; i < dof; i++) onesVec[i] = 1.0;
            const double meshVolume =
                integrateScalarFieldOnMesh(m_uiMesh, onesVec.data());
            const double invMeshVolume =
                (meshVolume > 0.0) ? (1.0 / meshVolume) : 0.0;

            if (rank == 0)
                std::cout << "[BSSN] step=" << bssn::BSSN_CURRENT_RK_STEP
                          << " t=" << bssn::BSSN_CURRENT_RK_COORD_TIME
                          << std::endl;

            if (!termEvolSel.empty()) {
                DendroScalar* zippedUp[bssn::BSSN_NUM_VARS];
                m_var[VL::CPU_EV].to_2d(zippedUp);
                std::vector<double> devVec;
                m_uiMesh->createVector(devVec);
                for (unsigned int v : termEvolSel) {
                    if (v >= bssn::BSSN_NUM_VARS) continue;
                    double l_min = vecMin(&zippedUp[v][nodeBegin], nLocal, comm);
                    double l_max = vecMax(&zippedUp[v][nodeBegin], nLocal, comm);
                    for (size_t i = 0; i < dof; i++)
                        devVec[i] = zippedUp[v][i] - flat_ref[v];
                    double rms = normRMSE(&devVec[nodeBegin], nLocal, comm);
                    double rms_vol = std::sqrt(
                        calculateL2FullMeshIntegration(m_uiMesh, devVec.data()) *
                        invMeshVolume);
                    if (rank == 0)
                        std::cout << "\t[var]:  " << std::setw(12)
                                  << bssn::BSSN_VAR_NAMES[v]
                                  << " (min, max, rms_dev, rms_dev_vol) : \t ( "
                                  << l_min << ", " << l_max << ", " << rms << ", "
                                  << rms_vol << ") " << std::endl;
                }
            }

            if (!termConsSel.empty()) {
                this->compute_constraint_variables();
                DendroScalar* zippedCons[bssn::BSSN_CONSTRAINT_NUM_VARS];
                m_var[VL::CPU_CV].to_2d(zippedCons);
                for (unsigned int v : termConsSel) {
                    if (v >= bssn::BSSN_CONSTRAINT_NUM_VARS) continue;
                    double l_min = vecMin(&zippedCons[v][nodeBegin], nLocal, comm);
                    double l_max = vecMax(&zippedCons[v][nodeBegin], nLocal, comm);
                    double rms = normRMSE(&zippedCons[v][nodeBegin], nLocal, comm);
                    double rms_vol = std::sqrt(
                        calculateL2FullMeshIntegration(m_uiMesh, zippedCons[v]) *
                        invMeshVolume);
                    // Puncture-excised RMS (ball of BSSN_BH{1,2}_CONSTRAINT_R
                    // around each BH), the same value extractConstraints
                    // writes to _Constraints.dat. Surfaced here because that
                    // path only runs when BSSN_GW_EXTRACT_FREQ > 0. Matches
                    // CCZ4's rms_msk column. The mask args are unused.
                    double rms_msk = bssn::computeConstraintL2Norm(
                        m_uiMesh, zippedCons[v], (const DendroScalar*)nullptr,
                        (DendroScalar)0.0);
                    if (rank == 0)
                        std::cout << "\t[con]:  " << std::setw(12)
                                  << bssn::BSSN_CONSTRAINT_VAR_NAMES[v]
                                  << " (min, max, rms, rms_vol, rms_msk) : \t ( "
                                  << l_min << ", " << l_max << ", " << rms << ", "
                                  << rms_vol << ", " << rms_msk << ") "
                                  << std::endl;
                }
            }
        }
    }

    return 0;
}

void BSSNCtx::write_grid_summary_data() {
    dendro::logger::debug("Now writing grid summary data");
    if (m_uiMesh->isActive()) {
        if (!m_uiMesh->getMPIRankGlobal()) {
            std::string fname =
                bssn::BSSN_PROFILE_FILE_PREFIX + "_GridInfo.dat";
            try {
                std::ofstream file_grid_data;
                file_grid_data.open(fname, std::ofstream::app);
                file_grid_data.precision(12);
                file_grid_data << std::scientific;

                if (!m_uiWroteGridInfoHeader) {
                    // a resumed run appends to the file it already has
                    file_grid_data.seekp(0, std::ios::end);
                    if (file_grid_data.tellp() == 0)
                        file_grid_data << "timeStep,simTime,commSize,wTime,"
                                          "meshSize,totalGridPoints,stepSize\n";

                    m_uiWroteGridInfoHeader = true;
                }

                file_grid_data << bssn::BSSN_CURRENT_RK_STEP << ",";
                file_grid_data << bssn::BSSN_CURRENT_RK_COORD_TIME << ",";
                file_grid_data << m_uiMesh->getMPICommSize() << ",";
                file_grid_data << MPI_Wtime() << ",";
                file_grid_data << m_uiGlobalMeshElements << ",";
                file_grid_data << m_uiGlobalGridPoints << ",";
                file_grid_data << bssn::BSSN_RK45_TIME_STEP_SIZE << "\n";
                file_grid_data.close();
            } catch (const std::exception& e) {
                std::cout << "Error occured while writing grid summary data!"
                          << std::endl;
                return;
            }
            std::cout << "[BSSNCtx]: Finished writing grid summary data to "
                      << fname << std::endl;
        }
    }

    dendro::logger::info("Finished writing grid summary data");
    return;
}

void BSSNCtx::calculate_full_grid_size() {
    if (m_uiMesh->isActive()) {
        // number of mesh elements
        DendroIntL mesh_elements = m_uiMesh->getNumLocalMeshElements();

        DendroIntL grid_points   = m_uiMesh->getNumLocalMeshNodes();

        // perform an all reduce on the mesh
        par::Mpi_Allreduce(&mesh_elements, &m_uiGlobalMeshElements, 1, MPI_SUM,
                           m_uiMesh->getMPICommunicator());

        par::Mpi_Allreduce(&grid_points, &m_uiGlobalGridPoints, 1, MPI_SUM,
                           m_uiMesh->getMPICommunicator());
    }
}

int BSSNCtx::grid_transfer(const ot::Mesh* m_new) {
#ifdef __PROFILE_CTX__
    m_uiCtxpt[ts::CTXPROFILE::GRID_TRASFER].start();
#endif
    DVec& m_evar = m_var[VL::CPU_EV];
    DVec::grid_transfer(m_uiMesh, m_new, m_evar);
    // printf("igt ended\n");

    m_var[VL::CPU_CV].destroy_vector();
    m_var[VL::CPU_CV_UZ_IN].destroy_vector();

    m_var[VL::CPU_EV_UZ_IN].destroy_vector();
    m_var[VL::CPU_EV_UZ_OUT].destroy_vector();

    m_var[VL::CPU_CV].create_vector(m_new, ot::DVEC_TYPE::OCT_SHARED_NODES,
                                    ot::DVEC_LOC::HOST,
                                    BSSN_CONSTRAINT_NUM_VARS, true);
    m_var[VL::CPU_CV_UZ_IN].create_vector(
        m_new, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_CONSTRAINT_NUM_VARS, true);

    m_var[VL::CPU_EV_UZ_IN].create_vector(
        m_new, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_NUM_VARS, true);
    m_var[VL::CPU_EV_UZ_OUT].create_vector(
        m_new, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING, ot::DVEC_LOC::HOST,
        BSSN_NUM_VARS, true);

    ot::dealloc_mpi_ctx<DendroScalar>(m_uiMesh, m_mpi_ctx, BSSN_NUM_VARS,
                                      BSSN_ASYNC_COMM_K);
    ot::alloc_mpi_ctx<DendroScalar>(m_new, m_mpi_ctx, BSSN_NUM_VARS,
                                    BSSN_ASYNC_COMM_K);

    m_uiIsETSSynced        = false;
    // the constraint vectors were just recreated empty on the new mesh
    m_bConstraintsComputed = false;

#ifdef __PROFILE_CTX__
    m_uiCtxpt[ts::CTXPROFILE::GRID_TRASFER].stop();
#endif
    return 0;
}

unsigned int BSSNCtx::compute_lts_ts_offset() {
    const ot::Block* blkList     = m_uiMesh->getLocalBlockList().data();
    const unsigned int numBlocks = m_uiMesh->getLocalBlockList().size();
    const ot::TreeNode* pNodes   = m_uiMesh->getAllElements().data();

    const unsigned int ldiff     = 0;

    unsigned int lmin, lmax;
    m_uiMesh->computeMinMaxLevel(lmin, lmax);
    BSSN_LTS_TS_OFFSET = 0;

    const double dt_min =
        bssn::BSSN_CFL_FACTOR *
        ((bssn::BSSN_COMPD_MAX[0] - bssn::BSSN_COMPD_MIN[0]) *
         ((1u << (m_uiMaxDepth - lmax)) / ((double)bssn::BSSN_ELE_ORDER)) /
         ((double)(1u << (m_uiMaxDepth))));
    const double dt_eta_fac = dt_min * ETA_CONST;

    // DENDRO_LTS_LEVEL_INFO=1 (opt-in print): per level, blocks, elements,
    // smallest block-centre and block-nearest radius, largest eta at both, the
    // CFL step of the level and dt * eta at that step (the full-ladder value
    // the Gamma-driver damping term sees; RK4 is stable to about 2.78).
    static const bool lvl_info = std::getenv("DENDRO_LTS_LEVEL_INFO") != nullptr;
    const double eta_c = bssn::BSSN_LTS_ETA_C;
    const unsigned int nl = m_uiMaxDepth + 1;
    std::vector<double> lv_blk(nl, 0.0), lv_ele(nl, 0.0), lv_rmin(nl, 1e300),
        lv_rnear(nl, 1e300), lv_eta(nl, 0.0), lv_eta_near(nl, 0.0);

    for (unsigned int blk = 0; blk < numBlocks; blk++) {
        const unsigned int blev =
            pNodes[blkList[blk].firstElementID()].getLevel();
        ot::TreeNode blkNode = blkList[blk].getBlockNode();
        const unsigned int szby2 =
            (1u << (m_uiMaxDepth - blkNode.getLevel() - 1));

        Point pt_oct(blkNode.minX() + szby2, blkNode.minY() + szby2,
                     blkNode.minZ() + szby2);
        Point pt_domain;
        m_uiMesh->octCoordToDomainCoord(pt_oct, pt_domain);
        const double r_coord = pt_domain.abs();

        double eta;
        if (bssn::RIT_ETA_FUNCTION == 0) {
            // HAD eta function
            eta = ETA_CONST;
            if (r_coord >= ETA_R0) {
                eta *= pow((ETA_R0 / r_coord), ETA_DAMPING_EXP);
            }
        } else {
            // RIT eta function
            double w   = r_coord / bssn::RIT_ETA_WIDTH;
            double arg = -w * w * w * w;
            eta = (bssn::RIT_ETA_CENTRAL - bssn::RIT_ETA_OUTER) * exp(arg) +
                  bssn::RIT_ETA_OUTER;
        }

        // eta at the point of the block nearest the origin: the largest the
        // damping gets inside the block (eta falls with r), so the bound below
        // uses it. The block centre (eta above) understates it by up to 4x on
        // the level where the profile falls off (q1: level 5, 0.31 vs 1.20).
        double eta_near = eta, r_near_blk = r_coord;
        {
            Point lo_oct(blkNode.minX(), blkNode.minY(), blkNode.minZ());
            Point hi_oct(blkNode.maxX(), blkNode.maxY(), blkNode.maxZ());
            Point lo, hi;
            m_uiMesh->octCoordToDomainCoord(lo_oct, lo);
            m_uiMesh->octCoordToDomainCoord(hi_oct, hi);
            double r2 = 0.0;
            const double lc[3] = {lo.x(), lo.y(), lo.z()};
            const double hc[3] = {hi.x(), hi.y(), hi.z()};
            for (int d = 0; d < 3; d++) {
                const double c = std::max(lc[d], std::min(0.0, hc[d]));
                r2 += c * c;
            }
            const double r_near = std::sqrt(r2);
            r_near_blk          = r_near;
            if (bssn::RIT_ETA_FUNCTION == 0) {
                eta_near = ETA_CONST;
                if (r_near >= ETA_R0)
                    eta_near *= pow((ETA_R0 / r_near), ETA_DAMPING_EXP);
            } else {
                const double w = r_near / bssn::RIT_ETA_WIDTH;
                eta_near = (bssn::RIT_ETA_CENTRAL - bssn::RIT_ETA_OUTER) *
                               exp(-w * w * w * w) +
                           bssn::RIT_ETA_OUTER;
            }
            eta_near = std::max(eta_near, eta);
        }
        const double dt_eta =
            (eta_c > 0) ? (eta_c / eta_near) : dt_eta_fac * (1 / eta);
        const double dt_cfl      = (1u << (lmax - blev)) * dt_min;

        const double dt_feasible = std::min(dt_eta, dt_cfl);

        // DENDRO_LTS_LEVEL_INFO=1: per-level census for the step bound (below)
        if (lvl_info) {
            lv_blk[blev] += 1.0;
            lv_ele[blev] += blkList[blk].numElements();
            lv_rmin[blev]     = std::min(lv_rmin[blev], r_coord);
            lv_rnear[blev]    = std::min(lv_rnear[blev], r_near_blk);
            lv_eta[blev]      = std::max(lv_eta[blev], eta);
            lv_eta_near[blev] = std::max(lv_eta_near[blev], eta_near);
        }

        if (dt_feasible > dt_min) {
            unsigned int lts_offset =
                lmax - blev - std::floor(std::log2(dt_feasible / dt_min));
            if (BSSN_LTS_TS_OFFSET < lts_offset)
                BSSN_LTS_TS_OFFSET = lts_offset;
        }
    }

    unsigned int lts_offset_max = 0;
    par::Mpi_Allreduce(&BSSN_LTS_TS_OFFSET, &lts_offset_max, 1, MPI_MAX,
                       m_uiMesh->getMPIGlobalCommunicator());
    BSSN_LTS_TS_OFFSET = lts_offset_max;

    if (m_uiMesh->isActive() && (!(m_uiMesh->getMPIRankGlobal())))
        std::cout << "LTS offset : " << BSSN_LTS_TS_OFFSET << std::endl;

    if (lvl_info && m_uiMesh->isActive()) {
        MPI_Comm comm = m_uiMesh->getMPICommunicator();
        std::vector<double> g_blk(nl), g_ele(nl), g_rmin(nl), g_rnear(nl),
            g_eta(nl), g_eta_near(nl);
        par::Mpi_Reduce(lv_blk.data(), g_blk.data(), nl, MPI_SUM, 0, comm);
        par::Mpi_Reduce(lv_ele.data(), g_ele.data(), nl, MPI_SUM, 0, comm);
        par::Mpi_Reduce(lv_rmin.data(), g_rmin.data(), nl, MPI_MIN, 0, comm);
        par::Mpi_Reduce(lv_rnear.data(), g_rnear.data(), nl, MPI_MIN, 0, comm);
        par::Mpi_Reduce(lv_eta.data(), g_eta.data(), nl, MPI_MAX, 0, comm);
        par::Mpi_Reduce(lv_eta_near.data(), g_eta_near.data(), nl, MPI_MAX, 0,
                        comm);
        if (!m_uiMesh->getMPIRank()) {
            printf("[lts-level-info] dt_min %.6g eta_c %.4g offset %u\n", dt_min,
                   eta_c, BSSN_LTS_TS_OFFSET);
            printf("[lts-level-info] lev blocks elements r_centre_min "
                   "r_near_min eta_centre_max eta_near_max dt_cfl dt_cfl*eta_near "
                   "fac dt_used*eta_near\n");
            for (unsigned int l = lmin; l <= lmax; l++) {
                if (g_blk[l] == 0.0) continue;
                const double dt_cfl = (1u << (lmax - l)) * dt_min;
                const unsigned int fac = ts::step_ratio(
                    l, lmax, BSSN_LTS_TS_OFFSET,
                    ts::snap_ratio_cap(bssn::BSSN_LTS_RATIO_CAP));
                printf("[lts-level-info] %u %.0f %.0f %.4g %.4g %.4g %.4g %.6g "
                       "%.4g %u %.4g\n",
                       l, g_blk[l], g_ele[l], g_rmin[l], g_rnear[l], g_eta[l],
                       g_eta_near[l], dt_cfl, dt_cfl * g_eta_near[l], fac,
                       fac * dt_min * g_eta_near[l]);
            }
        }
    }

    return BSSN_LTS_TS_OFFSET;
}

void BSSNCtx::lts_track_bh_blk(const DendroScalar* in,
                               unsigned int local_blk_id,
                               DendroScalar blk_time) {
#ifdef BSSN_EXTRACT_BH_LOCATIONS
    // called at the start of a block step, once per stage, with the block's
    // step input: padding synced, all of it at blk_time. take the same Heun
    // update as computeBHLocations from the last update time to blk_time, with
    // the shift read from this block.
    const ot::Block& b       = m_uiMesh->getLocalBlockList()[local_blk_id];
    const Point pt_min(bssn::BSSN_COMPD_MIN[0], bssn::BSSN_COMPD_MIN[1],
                       bssn::BSSN_COMPD_MIN[2]);
    const Point pt_max(bssn::BSSN_COMPD_MAX[0], bssn::BSSN_COMPD_MAX[1],
                       bssn::BSSN_COMPD_MAX[2]);
    const unsigned int PW    = bssn::BSSN_PADDING_WIDTH;
    const unsigned int sz[3] = {b.getAllocationSzX(), b.getAllocationSzY(),
                                b.getAllocationSzZ()};
    const unsigned int NN    = sz[0] * sz[1] * sz[2];
    const double h[3]        = {b.computeDx(pt_min, pt_max),
                                b.computeDy(pt_min, pt_max),
                                b.computeDz(pt_min, pt_max)};
    const double lo[3]       = {GRIDX_TO_X(b.getBlockNode().minX()),
                                GRIDY_TO_Y(b.getBlockNode().minY()),
                                GRIDZ_TO_Z(b.getBlockNode().minZ())};
    const double hi[3]       = {GRIDX_TO_X(b.getBlockNode().maxX()),
                                GRIDY_TO_Y(b.getBlockNode().maxY()),
                                GRIDZ_TO_Z(b.getBlockNode().maxZ())};
    const double mass[2]     = {bssn::BSSN_BH1_MASS, bssn::BSSN_BH2_MASS};
    const double t_eps       = 1e-9 * m_uiTinfo._m_uiTh;

    // element-order Lagrange in each direction on the padded block grid. a
    // point inside the block uses the nodes of the element holding it, which
    // is the interpolant the uniform stepper's tracker uses; a point in the
    // padding uses the nearest full stencil.
    constexpr unsigned int NPMAX = 16;
    const unsigned int NP        = bssn::BSSN_ELE_ORDER + 1;
    assert(NP <= NPMAX);
    auto shift_at = [&](const double* x, double* beta) {
        unsigned int i0[3];
        double w[3][NPMAX];
        for (unsigned int d = 0; d < 3; d++) {
            const double s  = (x[d] - (lo[d] - PW * h[d])) / h[d];
            const int nIn   = (int)sz[d] - 2 * (int)PW - 1;  // interior intervals
            const double si = s - PW;
            int i;
            if (si >= 0 && si <= nIn) {
                int e = (int)std::floor(si / (NP - 1));
                e     = std::max(0, std::min(e, nIn / (int)(NP - 1) - 1));
                i     = (int)PW + e * (int)(NP - 1);
            } else {
                i = (int)std::floor(s) - (int)(NP - 1) / 2;
                i = std::max(0, std::min(i, (int)sz[d] - (int)NP));
            }
            i0[d] = i;
            for (unsigned int a = 0; a < NP; a++) {
                double l = 1.0;
                for (unsigned int c = 0; c < NP; c++)
                    if (c != a) l *= (s - (i + (double)c)) / ((double)a - (double)c);
                w[d][a] = l;
            }
        }
        for (unsigned int v = 0; v < 3; v++) {
            const DendroScalar* u = in + (VAR::U_BETA0 + v) * NN;
            double acc            = 0.0;
            for (unsigned int k = 0; k < NP; k++)
                for (unsigned int j = 0; j < NP; j++)
                    for (unsigned int i = 0; i < NP; i++)
                        acc += w[2][k] * w[1][j] * w[0][i] *
                               u[(i0[2] + k) * sz[1] * sz[0] +
                                 (i0[1] + j) * sz[0] + (i0[0] + i)];
            beta[v] = acc;
        }
    };
    // distance outside the block (0 = inside or on a face), -1 = outside its
    // padding. on a face the padded stencil returns the face values, so a
    // neighbour across the face is as good a source as the block itself.
    auto outside = [&](const double* x) {
        double r = 0.0;
        for (unsigned int d = 0; d < 3; d++) {
            if (x[d] < lo[d] - PW * h[d] || x[d] > hi[d] + PW * h[d]) return -1.0;
            r = std::max(r, std::max(lo[d] - x[d], x[d] - hi[d]));
        }
        return std::max(r, 0.0);
    };
    const double hmax = std::max(h[0], std::max(h[1], h[2]));

    for (unsigned int bh = 0; bh < 2; bh++) {
        if (mass[bh] <= 1.0e-6) continue;  // inert puncture stays pinned
#ifdef DENDRO_HYBRID_OMP
#pragma omp critical(bssn_lts_bh_track)
#endif
        {
            LtsBHTrack& k = m_ltsBH[bh];
            if (!k.init) {
                k      = LtsBHTrack();
                k.init = true;
                k.x[0] = m_uiBHLoc[bh].x(); k.x[1] = m_uiBHLoc[bh].y();
                k.x[2] = m_uiBHLoc[bh].z();
                k.v[0] = m_uiBHVel[bh].x(); k.v[1] = m_uiBHVel[bh].y();
                k.v[2] = m_uiBHVel[bh].z();
                k.t    = m_uiTinfo._m_uiT;
            }
            // a later time is a new update. the same time again (the other
            // stages of this step, or another block) only redoes the update if
            // this block is a better source, so the result does not depend on
            // the order the blocks are visited in.
            const bool fresh = blk_time > k.t + t_eps;
            const bool again = std::fabs(blk_time - k.t) <= t_eps && k.dist >= 0;
            if (fresh || again) {
                const double* x0 = fresh ? k.x : k.px;
                const double* v0 = fresh ? k.v : k.pv;
                const double t0  = fresh ? k.t : k.pt;
                const double dt  = blk_time - t0;
                double pred[3];
                for (unsigned int d = 0; d < 3; d++)
                    pred[d] = m_bBHVelValid ? x0[d] + dt * v0[d] : x0[d];
                const double q = outside(pred);
                const double tol = 1e-6 * hmax;
                // nearer wins; then the finer block; then the lower id
                const bool better =
                    q >= 0 &&
                    (q < k.dist - tol ||
                     (q <= k.dist + tol &&
                      (hmax < k.h * (1 - 1e-9) ||
                       (hmax <= k.h * (1 + 1e-9) && (int)local_blk_id < k.blk))));
                if (q >= 0 && (fresh || better)) {
                    double beta[3], nx[3], nv[3];
                    shift_at(pred, beta);
                    for (unsigned int d = 0; d < 3; d++) {
                        nv[d] = -beta[d];
                        nx[d] = x0[d] + dt * (m_bBHVelValid ? 0.5 * (v0[d] + nv[d])
                                                            : nv[d]);
                    }
                    if (fresh) {
                        k.bad += k.pendBad;
                        for (unsigned int d = 0; d < 3; d++) {
                            k.px[d] = k.x[d];
                            k.pv[d] = k.v[d];
                        }
                        k.pt = k.t;
                    }
                    for (unsigned int d = 0; d < 3; d++) {
                        k.x[d] = nx[d];
                        k.v[d] = nv[d];
                    }
                    k.t       = blk_time;
                    k.dist    = q;
                    k.h       = hmax;
                    k.blk     = (int)local_blk_id;
                    k.pendBad = q > tol ? dt : 0.0;
                }
            }
        }
    }
#endif
}

void BSSNCtx::evolve_bh_loc() {
    dendro::logger::debug("Now evolving BH locations");
#ifdef BSSN_EXTRACT_BH_LOCATIONS
    // early exit if we're at time step zero!
    if (m_bBHEvolved) return;

    // step zero doesn't move the BHs, it only seeds the velocity and history
    // this->compute_constraint_variables();

    // compute how long it's been since the last time we calculatd it, thanks to
    // storing history!
    double dt = this->m_uiTinfo._m_uiStep == 0
                    ? 0.0
                    : m_uiTinfo._m_uiT - m_bhHistory->times().back();
    // already at this time (LTS folds the block tracks in before a checkpoint
    // write, and a restored history ends at the checkpoint time)
    if (m_uiTinfo._m_uiStep != 0 &&
        dt < 1e-14 * (1.0 + std::fabs(m_uiTinfo._m_uiT))) {
        m_bBHEvolved = true;
        return;
    }

    // LTS: each rank tracked the punctures on its own at the block cadence
    // (lts_track_bh_blk). take the rank that got furthest, then the one that
    // spent the least time reading from padding, then the lowest rank, and
    // leave the time it did not cover to the update below. nothing tracked
    // (uniform stepper) leaves dt and the state untouched.
    double ltsCov[2]    = {0, 0};  // time each puncture was tracked by blocks
    const double dtFull = dt;
    if (dt > 0) {
        MPI_Comm gcomm = m_uiMesh->getMPIGlobalCommunicator();
        int grank;
        MPI_Comm_rank(gcomm, &grank);
        const double tPrev = m_uiTinfo._m_uiT - dt;
        double key[2], best[2], snd[14], rcv[14];
        bool any = false;
        if (std::getenv("DENDRO_LTS_BH_DEBUG"))
            for (unsigned int bh = 0; bh < 2; bh++) {
                const LtsBHTrack& k = m_ltsBH[bh];
                printf("[lts-bh] rank %d bh %u init %d dist %.3e blk %d t %.6f "
                       "x %.10f %.10f %.3e bad %.6f\n",
                       grank, bh, (int)k.init, k.dist, k.blk, k.t, k.x[0],
                       k.x[1], k.x[2], k.bad + k.pendBad);
            }
        for (unsigned int pass = 0; pass < 3; pass++) {
            for (unsigned int bh = 0; bh < 2; bh++) {
                const LtsBHTrack& k = m_ltsBH[bh];
                const bool in = k.init && k.dist >= 0 &&
                                (pass == 0 || key[bh] == best[bh]);
                key[bh] = !in ? -1e300
                              : (pass == 0 ? k.t
                                           : (pass == 1 ? -(k.bad + k.pendBad)
                                                        : -(double)grank));
            }
            MPI_Allreduce(key, best, 2, MPI_DOUBLE, MPI_MAX, gcomm);
        }
        for (unsigned int bh = 0; bh < 2; bh++) {
            const bool mine = best[bh] > -1e299 && key[bh] == best[bh];
            const LtsBHTrack& k = m_ltsBH[bh];
            for (unsigned int d = 0; d < 3; d++) {
                snd[7 * bh + d]     = mine ? k.x[d] : 0.0;
                snd[7 * bh + 3 + d] = mine ? k.v[d] : 0.0;
            }
            snd[7 * bh + 6] = mine ? k.bad + k.pendBad : 0.0;
            key[bh]         = mine ? k.t - tPrev : 0.0;
        }
        MPI_Allreduce(snd, rcv, 14, MPI_DOUBLE, MPI_SUM, gcomm);
        MPI_Allreduce(key, ltsCov, 2, MPI_DOUBLE, MPI_SUM, gcomm);
        double covered = dt;
        for (unsigned int bh = 0; bh < 2; bh++) {
            if (best[bh] > -1e299) {
                any           = true;
                m_uiBHLoc[bh] = Point(rcv[7 * bh], rcv[7 * bh + 1], rcv[7 * bh + 2]);
                m_uiBHVel[bh] =
                    Point(rcv[7 * bh + 3], rcv[7 * bh + 4], rcv[7 * bh + 5]);
                if (rcv[7 * bh + 6] > 0)
                    dendro::logger::warn(
                        "[BH] LTS: puncture {} was read from block padding for "
                        "{} of {}",
                        bh, rcv[7 * bh + 6], ltsCov[bh]);
            }
            if ((bh == 0 ? bssn::BSSN_BH1_MASS : bssn::BSSN_BH2_MASS) > 1.0e-6)
                covered = std::min(covered, ltsCov[bh]);
        }
        if (any) {
            dendro::logger::info(
                "[BH] LTS block tracking covered {} and {} of dt = {}",
                ltsCov[0], ltsCov[1], dt);
            m_bBHVelValid = true;
            dt            = std::max(0.0, dt - covered);
        }
    }
    for (unsigned int bh = 0; bh < 2; bh++) m_ltsBH[bh].init = false;

    DVec sIn        = this->get_evolution_vars();

    Point bhLoc[2];
    DendroScalar* evar[bssn::BSSN_NUM_VARS];
    sIn.to_2d(evar);

    // interpolateToCoords reads ghosts, which the RK update never writes.
    if (m_uiMesh->isActive()) {
        m_uiMesh->readFromGhostBegin(evar[VAR::U_BETA0], 3);
        m_uiMesh->readFromGhostEnd(evar[VAR::U_BETA0], 3);
    }

    bssn::computeBHLocations((const ot::Mesh*)m_uiMesh, m_uiBHLoc, bhLoc, evar,
                             dt, m_uiBHVel, m_bBHVelValid);
    // LTS: the update above ran over the longest uncovered time; a puncture
    // the blocks tracked further only gets its own share of that move
    if (dt > 0)
        for (unsigned int bh = 0; bh < 2; bh++) {
            const double f = std::max(0.0, dtFull - ltsCov[bh]) / dt;
            if (f < 1.0)
                bhLoc[bh] = Point(
                    m_uiBHLoc[bh].x() + f * (bhLoc[bh].x() - m_uiBHLoc[bh].x()),
                    m_uiBHLoc[bh].y() + f * (bhLoc[bh].y() - m_uiBHLoc[bh].y()),
                    m_uiBHLoc[bh].z() + f * (bhLoc[bh].z() - m_uiBHLoc[bh].z()));
        }
    // if(!m_uiMesh->getMPIRankGlobal())
    // {
    //     std::cout<<"bh0 "<<bhLoc[0]<<std::endl;
    //     std::cout<<"bh1 "<<bhLoc[1]<<std::endl;

    // }
    // Don't chase an inert (near-massless) puncture: there is no real BH
    // for the extractor to lock onto, so its "tracked" location is noise
    // that would drift into the active BH's region (and pollute the AMR /
    // BH-separation diagnostics). Keep an inactive BH pinned at its initial
    // location. For a real binary both masses are > tol, so both update and
    // this is bit-identical to the two-BH path.
    constexpr double BH_ACTIVE_MASS_TOL = 1.0e-6;
    if (bssn::BSSN_BH1_MASS > BH_ACTIVE_MASS_TOL) m_uiBHLoc[0] = bhLoc[0];
    if (bssn::BSSN_BH2_MASS > BH_ACTIVE_MASS_TOL) m_uiBHLoc[1] = bhLoc[1];

    bssn::BSSN_BH_LOC[0] = m_uiBHLoc[0];
    bssn::BSSN_BH_LOC[1] = m_uiBHLoc[1];

    // append the bssn location points to our history
    this->store_bh_loc_history();

// old bh location extractor.
#if 0
    DendroScalar *evar[bssn::BSSN_NUM_VARS];
    Point bhLoc[2];
    sIn.to_2d(evar);
    bssn::extractBHCoords((const ot::Mesh *)m_uiMesh,(const DendroScalar*)evar[BHLOC::EXTRACTION_VAR_ID],BHLOC::EXTRACTION_TOL,(const Point *) m_uiBHLoc,2,(Point*)bhLoc);
    
    m_uiBHLoc[0] = bhLoc[0];
    m_uiBHLoc[1] = bhLoc[1];
#endif
#endif

    // make sure we know that it's been evolved this time step if we're wanting
    // to evolve it
    m_bBHEvolved = true;

    dendro::logger::info("BH locations evolved!");

    return;
}

void BSSNCtx::store_bh_loc_history() {
    // simple call that stores bh loc history based on bssn::BSSN_BH_LOC
    m_bhHistory->append(bssn::BSSN_BH_LOC[0], bssn::BSSN_BH_LOC[1],
                        m_uiTinfo._m_uiT);
}

int BSSNCtx::aeh_expansion(const Point& origin, aeh::AEH_VARS* m_aeh_vars,
                           DVec& aeh_f, DVec& aeh_h,
                           const DendroScalar* const rlim) {
    const unsigned int cg_sz = m_uiMesh->getDegOfFreedom();
    const unsigned int uz_sz = m_uiMesh->getDegOfFreedomUnZip();

    // temporary unzip storage (using evar unzip vectors)
    DendroScalar* unzip_0    = m_var[VL::CPU_EV_UZ_IN].get_vec_ptr();
    DendroScalar* unzip_1    = m_var[VL::CPU_EV_UZ_OUT].get_vec_ptr();

    DendroScalar* F          = aeh_f.get_vec_ptr();
    DendroScalar* F_uz       = &unzip_1[0 * uz_sz];
    DendroScalar* H_uz       = &unzip_1[1 * uz_sz];

    m_uiMesh->readFromGhostBegin<DendroScalar>(F, 1);
    m_uiMesh->readFromGhostEnd<DendroScalar>(F, 1);
    m_uiMesh->unzip(F, F_uz, 1);

    const DendroScalar* const gt_uz  = m_aeh_vars->gt.get_vec_ptr();
    const DendroScalar* const At_uz  = m_aeh_vars->At.get_vec_ptr();
    const DendroScalar* const chi_uz = m_aeh_vars->chi.get_vec_ptr();
    const DendroScalar* const K_uz   = m_aeh_vars->K.get_vec_ptr();

    const Point pt_min(bssn::BSSN_COMPD_MIN[0], bssn::BSSN_COMPD_MIN[1],
                       bssn::BSSN_COMPD_MIN[2]);
    const Point pt_max(bssn::BSSN_COMPD_MAX[0], bssn::BSSN_COMPD_MAX[1],
                       bssn::BSSN_COMPD_MAX[2]);
    const unsigned int PW        = bssn::BSSN_PADDING_WIDTH;

    const ot::Block* blkList     = m_uiMesh->getLocalBlockList().data();
    const unsigned int numBlocks = m_uiMesh->getLocalBlockList().size();

    const DendroScalar r_min     = 1e-2;

    for (unsigned int blk = 0; blk < numBlocks; blk++) {
        DendroScalar ptmin[3], ptmax[3];
        unsigned int sz[3];

        const unsigned int offset = blkList[blk].getOffset();
        sz[0]                     = blkList[blk].getAllocationSzX();
        sz[1]                     = blkList[blk].getAllocationSzY();
        sz[2]                     = blkList[blk].getAllocationSzZ();

        const unsigned int bflag  = blkList[blk].getBlkNodeFlag();

        const DendroScalar dx     = blkList[blk].computeDx(pt_min, pt_max);
        const DendroScalar dy     = blkList[blk].computeDy(pt_min, pt_max);
        const DendroScalar dz     = blkList[blk].computeDz(pt_min, pt_max);

        ptmin[0] = GRIDX_TO_X(blkList[blk].getBlockNode().minX()) - PW * dx;
        ptmin[1] = GRIDY_TO_Y(blkList[blk].getBlockNode().minY()) - PW * dy;
        ptmin[2] = GRIDZ_TO_Z(blkList[blk].getBlockNode().minZ()) - PW * dz;

        ptmax[0] = GRIDX_TO_X(blkList[blk].getBlockNode().maxX()) + PW * dx;
        ptmax[1] = GRIDY_TO_Y(blkList[blk].getBlockNode().maxY()) + PW * dy;
        ptmax[2] = GRIDZ_TO_Z(blkList[blk].getBlockNode().maxZ()) + PW * dz;

        const DendroScalar xx   = ptmin[0] - origin.x();
        const DendroScalar yy   = ptmin[1] - origin.y();
        const DendroScalar zz   = ptmin[2] - origin.z();

        const DendroScalar lx   = (ptmax[0] - ptmin[0]);
        const DendroScalar ly   = (ptmax[1] - ptmin[1]);
        const DendroScalar lz   = (ptmax[2] - ptmin[2]);

        const DendroScalar ll   = sqrt(lx * lx + ly * ly + lz * lz);

        const DendroScalar p_rr = sqrt(xx * xx + yy * yy + zz * zz);

        if (!((p_rr < (rlim[1] + ll)) && (p_rr > (rlim[0] - ll)))) continue;

        // if(sqrt(ptmax[0] * ptmax[0] + ptmax[1]*ptmax[1] + ptmax[2] *
        // ptmax[2]) > rlim[1])
        //     continue;

        const unsigned int n           = sz[0] * sz[1] * sz[2];
        const unsigned int BLK_SZ      = n;

        const unsigned int nx          = sz[0];
        const unsigned int ny          = sz[1];
        const unsigned int nz          = sz[2];

        const double hx                = (ptmax[0] - ptmin[0]) / (nx - 1);
        const double hy                = (ptmax[1] - ptmin[1]) / (ny - 1);
        const double hz                = (ptmax[2] - ptmin[2]) / (nz - 1);

        DendroScalar* const deriv_base = bssn::BSSN_DERIV_WORKSPACE;

        double* grad_0_F               = deriv_base + 0 * BLK_SZ;
        double* grad_1_F               = deriv_base + 1 * BLK_SZ;
        double* grad_2_F               = deriv_base + 2 * BLK_SZ;

        double* grad2_0_0_F            = deriv_base + 3 * BLK_SZ;
        double* grad2_0_1_F            = deriv_base + 4 * BLK_SZ;
        double* grad2_0_2_F            = deriv_base + 5 * BLK_SZ;

        double* grad2_1_1_F            = deriv_base + 6 * BLK_SZ;
        double* grad2_1_2_F            = deriv_base + 7 * BLK_SZ;
        double* grad2_2_2_F            = deriv_base + 8 * BLK_SZ;

        const double* const F          = &F_uz[offset];
        double* const H                = &H_uz[offset];

        deriv_x(grad_0_F, F, hx, sz, bflag);
        deriv_xx(grad2_0_0_F, F, hx, sz, bflag);

        deriv_y(grad_1_F, F, hy, sz, bflag);
        deriv_yy(grad2_1_1_F, F, hy, sz, bflag);

        deriv_z(grad_2_F, F, hz, sz, bflag);
        deriv_zz(grad2_2_2_F, F, hz, sz, bflag);

        deriv_y(grad2_0_1_F, grad_0_F, hy, sz, bflag);
        deriv_z(grad2_0_2_F, grad_0_F, hz, sz, bflag);
        deriv_z(grad2_1_2_F, grad_1_F, hz, sz, bflag);

        const double* const grad_0_chi =
            &m_aeh_vars->grad_chi.get_vec_ptr()[0 * uz_sz + offset];
        const double* const grad_1_chi =
            &m_aeh_vars->grad_chi.get_vec_ptr()[1 * uz_sz + offset];
        const double* const grad_2_chi =
            &m_aeh_vars->grad_chi.get_vec_ptr()[2 * uz_sz + offset];

        const double* const grad_0_gt0 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[0 * 3 * uz_sz + 0 * uz_sz + offset];
        const double* const grad_1_gt0 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[0 * 3 * uz_sz + 1 * uz_sz + offset];
        const double* const grad_2_gt0 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[0 * 3 * uz_sz + 2 * uz_sz + offset];

        const double* const grad_0_gt1 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[1 * 3 * uz_sz + 0 * uz_sz + offset];
        ;
        const double* const grad_1_gt1 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[1 * 3 * uz_sz + 1 * uz_sz + offset];
        ;
        const double* const grad_2_gt1 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[1 * 3 * uz_sz + 2 * uz_sz + offset];
        ;

        const double* const grad_0_gt2 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[2 * 3 * uz_sz + 0 * uz_sz + offset];
        const double* const grad_1_gt2 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[2 * 3 * uz_sz + 1 * uz_sz + offset];
        const double* const grad_2_gt2 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[2 * 3 * uz_sz + 2 * uz_sz + offset];

        const double* const grad_0_gt3 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[3 * 3 * uz_sz + 0 * uz_sz + offset];
        const double* const grad_1_gt3 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[3 * 3 * uz_sz + 1 * uz_sz + offset];
        const double* const grad_2_gt3 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[3 * 3 * uz_sz + 2 * uz_sz + offset];

        const double* const grad_0_gt4 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[4 * 3 * uz_sz + 0 * uz_sz + offset];
        const double* const grad_1_gt4 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[4 * 3 * uz_sz + 1 * uz_sz + offset];
        const double* const grad_2_gt4 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[4 * 3 * uz_sz + 2 * uz_sz + offset];

        const double* const grad_0_gt5 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[5 * 3 * uz_sz + 0 * uz_sz + offset];
        const double* const grad_1_gt5 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[5 * 3 * uz_sz + 1 * uz_sz + offset];
        const double* const grad_2_gt5 =
            &m_aeh_vars->grad_gt
                 .get_vec_ptr()[5 * 3 * uz_sz + 2 * uz_sz + offset];

        const double* const gt0 = &gt_uz[0 * uz_sz + offset];
        const double* const gt1 = &gt_uz[1 * uz_sz + offset];
        const double* const gt2 = &gt_uz[2 * uz_sz + offset];
        const double* const gt3 = &gt_uz[3 * uz_sz + offset];
        const double* const gt4 = &gt_uz[4 * uz_sz + offset];
        const double* const gt5 = &gt_uz[5 * uz_sz + offset];

        const double* const At0 = &At_uz[0 * uz_sz + offset];
        const double* const At1 = &At_uz[1 * uz_sz + offset];
        const double* const At2 = &At_uz[2 * uz_sz + offset];
        const double* const At3 = &At_uz[3 * uz_sz + offset];
        const double* const At4 = &At_uz[4 * uz_sz + offset];
        const double* const At5 = &At_uz[5 * uz_sz + offset];

        const double* const K   = &K_uz[offset];
        const double* const chi = &chi_uz[offset];

        for (unsigned int k = PW; k < nz - PW; k++) {
            for (unsigned int j = PW; j < ny - PW; j++) {
#ifdef BSSN_ENABLE_AVX
#ifdef __INTEL_COMPILER
#pragma vector vectorlength(__RHS_AVX_SIMD_LEN__) vecremainder
#pragma ivdep
#endif
#endif
                for (unsigned int i = PW; i < nx - PW; i++) {
                    const unsigned int pp = i + nx * (j + ny * k);
                    const double xx       = ptmin[0] + i * hx - origin.x();
                    const double yy       = ptmin[1] + j * hy - origin.y();
                    const double zz       = ptmin[2] + k * hz - origin.z();

                    const double rr       = sqrt(xx * xx + yy * yy + zz * zz);
                    {
#include "expansion_aeh.cpp"
                        // H[pp] *= sqrt(grad_0_F[pp] * grad_0_F[pp] +
                        // grad_1_F[pp] * grad_1_F[pp] + grad_2_F[pp] *
                        // grad_2_F[pp]);
                    }
                }
            }
        }
    }

    m_uiMesh->zip(H_uz, aeh_h.get_vec_ptr());
    return 0;
}

#if 0
void BSSNCtx::lts_smooth(DVec sIn, LTS_SMOOTH_MODE mode) {
    if (mode == LTS_SMOOTH_MODE::KO) {
        this->unzip(sIn, m_uiEUnzip[0], bssn::BSSN_ASYNC_COMM_K);

        DendroScalar** uZipVars;
        DendroScalar** unzipVarsRHS;

        m_uiEUnzip[0].Get2DArray(uZipVars, false);
        m_uiEUnzip[1].Get2DArray(unzipVarsRHS, false);

        const ot::Block* blkList = m_uiMesh->getLocalBlockList().data();
        const unsigned int numBlocks = m_uiMesh->getLocalBlockList().size();

        unsigned int sz[3];
        const Point pt_min(bssn::BSSN_COMPD_MIN[0], bssn::BSSN_COMPD_MIN[1],
                           bssn::BSSN_COMPD_MIN[2]);
        const Point pt_max(bssn::BSSN_COMPD_MAX[0], bssn::BSSN_COMPD_MAX[1],
                           bssn::BSSN_COMPD_MAX[2]);
        double ptmin[3], ptmax[3];
        const unsigned int PW = bssn::BSSN_PADDING_WIDTH;

        mem::memory_pool<double>* __mem_pool = &BSSN_MEM_POOL;

        for (unsigned int blk = 0; blk < numBlocks; blk++) {
            const unsigned int offset = blkList[blk].getOffset();
            sz[0] = blkList[blk].getAllocationSzX();
            sz[1] = blkList[blk].getAllocationSzY();
            sz[2] = blkList[blk].getAllocationSzZ();

            const unsigned int bflag = blkList[blk].getBlkNodeFlag();

            const double dx = blkList[blk].computeDx(pt_min, pt_max);
            const double dy = blkList[blk].computeDy(pt_min, pt_max);
            const double dz = blkList[blk].computeDz(pt_min, pt_max);

            ptmin[0] = GRIDX_TO_X(blkList[blk].getBlockNode().minX()) - PW * dx;
            ptmin[1] = GRIDY_TO_Y(blkList[blk].getBlockNode().minY()) - PW * dy;
            ptmin[2] = GRIDZ_TO_Z(blkList[blk].getBlockNode().minZ()) - PW * dz;

            ptmax[0] = GRIDX_TO_X(blkList[blk].getBlockNode().maxX()) + PW * dx;
            ptmax[1] = GRIDY_TO_Y(blkList[blk].getBlockNode().maxY()) + PW * dy;
            ptmax[2] = GRIDZ_TO_Z(blkList[blk].getBlockNode().maxZ()) + PW * dz;

            const double* alpha = &uZipVars[VAR::U_ALPHA][offset];
            const double* chi = &uZipVars[VAR::U_CHI][offset];
            const double* K = &uZipVars[VAR::U_K][offset];
            const double* gt0 = &uZipVars[VAR::U_SYMGT0][offset];
            const double* gt1 = &uZipVars[VAR::U_SYMGT1][offset];
            const double* gt2 = &uZipVars[VAR::U_SYMGT2][offset];
            const double* gt3 = &uZipVars[VAR::U_SYMGT3][offset];
            const double* gt4 = &uZipVars[VAR::U_SYMGT4][offset];
            const double* gt5 = &uZipVars[VAR::U_SYMGT5][offset];
            const double* beta0 = &uZipVars[VAR::U_BETA0][offset];
            const double* beta1 = &uZipVars[VAR::U_BETA1][offset];
            const double* beta2 = &uZipVars[VAR::U_BETA2][offset];
            const double* At0 = &uZipVars[VAR::U_SYMAT0][offset];
            const double* At1 = &uZipVars[VAR::U_SYMAT1][offset];
            const double* At2 = &uZipVars[VAR::U_SYMAT2][offset];
            const double* At3 = &uZipVars[VAR::U_SYMAT3][offset];
            const double* At4 = &uZipVars[VAR::U_SYMAT4][offset];
            const double* At5 = &uZipVars[VAR::U_SYMAT5][offset];
            const double* Gt0 = &uZipVars[VAR::U_GT0][offset];
            const double* Gt1 = &uZipVars[VAR::U_GT1][offset];
            const double* Gt2 = &uZipVars[VAR::U_GT2][offset];
            const double* B0 = &uZipVars[VAR::U_B0][offset];
            const double* B1 = &uZipVars[VAR::U_B1][offset];
            const double* B2 = &uZipVars[VAR::U_B2][offset];

            double* a_rhs = &unzipVarsRHS[VAR::U_ALPHA][offset];
            double* chi_rhs = &unzipVarsRHS[VAR::U_CHI][offset];
            double* K_rhs = &unzipVarsRHS[VAR::U_K][offset];
            double* gt_rhs00 = &unzipVarsRHS[VAR::U_SYMGT0][offset];
            double* gt_rhs01 = &unzipVarsRHS[VAR::U_SYMGT1][offset];
            double* gt_rhs02 = &unzipVarsRHS[VAR::U_SYMGT2][offset];
            double* gt_rhs11 = &unzipVarsRHS[VAR::U_SYMGT3][offset];
            double* gt_rhs12 = &unzipVarsRHS[VAR::U_SYMGT4][offset];
            double* gt_rhs22 = &unzipVarsRHS[VAR::U_SYMGT5][offset];
            double* b_rhs0 = &unzipVarsRHS[VAR::U_BETA0][offset];
            double* b_rhs1 = &unzipVarsRHS[VAR::U_BETA1][offset];
            double* b_rhs2 = &unzipVarsRHS[VAR::U_BETA2][offset];
            double* At_rhs00 = &unzipVarsRHS[VAR::U_SYMAT0][offset];
            double* At_rhs01 = &unzipVarsRHS[VAR::U_SYMAT1][offset];
            double* At_rhs02 = &unzipVarsRHS[VAR::U_SYMAT2][offset];
            double* At_rhs11 = &unzipVarsRHS[VAR::U_SYMAT3][offset];
            double* At_rhs12 = &unzipVarsRHS[VAR::U_SYMAT4][offset];
            double* At_rhs22 = &unzipVarsRHS[VAR::U_SYMAT5][offset];
            double* Gt_rhs0 = &unzipVarsRHS[VAR::U_GT0][offset];
            double* Gt_rhs1 = &unzipVarsRHS[VAR::U_GT1][offset];
            double* Gt_rhs2 = &unzipVarsRHS[VAR::U_GT2][offset];
            double* B_rhs0 = &unzipVarsRHS[VAR::U_B0][offset];
            double* B_rhs1 = &unzipVarsRHS[VAR::U_B1][offset];
            double* B_rhs2 = &unzipVarsRHS[VAR::U_B2][offset];

            const unsigned int nx = sz[0];
            const unsigned int ny = sz[1];
            const unsigned int nz = sz[2];

            double hx = (ptmax[0] - ptmin[0]) / (nx - 1);
            double hy = (ptmax[1] - ptmin[1]) / (ny - 1);
            double hz = (ptmax[2] - ptmin[2]) / (nz - 1);

// clang-format off
//             const unsigned int n = sz[0] * sz[1] * sz[2];
// #include "bssnrhs_lts_smooth_ko.h"

//             const double sigma = KO_DISS_SIGMA;

//             for (unsigned int k = 3; k < nz - 3; k++) {
//                 for (unsigned int j = 3; j < ny - 3; j++) {
//                     for (unsigned int i = 3; i < nx - 3; i++) {
//                         const unsigned int pp = i + nx * (j + ny * k);

//                         a_rhs[pp] = alpha[pp] + sigma * (grad_0_alpha[pp] +
//                                                          grad_1_alpha[pp] +
//                                                          grad_2_alpha[pp]);
//                         b_rhs0[pp] = beta0[pp] + sigma * (grad_0_beta0[pp] +
//                                                           grad_1_beta0[pp] +
//                                                           grad_2_beta0[pp]);
//                         b_rhs1[pp] = beta1[pp] + sigma * (grad_0_beta1[pp] +
//                                                           grad_1_beta1[pp] +
//                                                           grad_2_beta1[pp]);
//                         b_rhs2[pp] = beta2[pp] + sigma * (grad_0_beta2[pp] +
//                                                           grad_1_beta2[pp] +
//                                                           grad_2_beta2[pp]);

//                         gt_rhs00[pp] =
//                             gt0[pp] + sigma * (grad_0_gt0[pp] + grad_1_gt0[pp] +
//                                                grad_2_gt0[pp]);
//                         gt_rhs01[pp] =
//                             gt1[pp] + sigma * (grad_0_gt1[pp] + grad_1_gt1[pp] +
//                                                grad_2_gt1[pp]);
//                         gt_rhs02[pp] =
//                             gt2[pp] + sigma * (grad_0_gt2[pp] + grad_1_gt2[pp] +
//                                                grad_2_gt2[pp]);
//                         gt_rhs11[pp] =
//                             gt3[pp] + sigma * (grad_0_gt3[pp] + grad_1_gt3[pp] +
//                                                grad_2_gt3[pp]);
//                         gt_rhs12[pp] =
//                             gt4[pp] + sigma * (grad_0_gt4[pp] + grad_1_gt4[pp] +
//                                                grad_2_gt4[pp]);
//                         gt_rhs22[pp] =
//                             gt5[pp] + sigma * (grad_0_gt5[pp] + grad_1_gt5[pp] +
//                                                grad_2_gt5[pp]);

//                         chi_rhs[pp] =
//                             chi[pp] + sigma * (grad_0_chi[pp] + grad_1_chi[pp] +
//                                                grad_2_chi[pp]);

//                         At_rhs00[pp] =
//                             At0[pp] + sigma * (grad_0_At0[pp] + grad_1_At0[pp] +
//                                                grad_2_At0[pp]);
//                         At_rhs01[pp] =
//                             At1[pp] + sigma * (grad_0_At1[pp] + grad_1_At1[pp] +
//                                                grad_2_At1[pp]);
//                         At_rhs02[pp] =
//                             At2[pp] + sigma * (grad_0_At2[pp] + grad_1_At2[pp] +
//                                                grad_2_At2[pp]);
//                         At_rhs11[pp] =
//                             At3[pp] + sigma * (grad_0_At3[pp] + grad_1_At3[pp] +
//                                                grad_2_At3[pp]);
//                         At_rhs12[pp] =
//                             At4[pp] + sigma * (grad_0_At4[pp] + grad_1_At4[pp] +
//                                                grad_2_At4[pp]);
//                         At_rhs22[pp] =
//                             At5[pp] + sigma * (grad_0_At5[pp] + grad_1_At5[pp] +
//                                                grad_2_At5[pp]);

//                         K_rhs[pp] =
//                             K[pp] + sigma * (grad_0_K[pp] + grad_1_K[pp] +
//                                              grad_2_K[pp]);

//                         Gt_rhs0[pp] =
//                             Gt0[pp] + sigma * (grad_0_Gt0[pp] + grad_1_Gt0[pp] +
//                                                grad_2_Gt0[pp]);
//                         Gt_rhs1[pp] =
//                             Gt1[pp] + sigma * (grad_0_Gt1[pp] + grad_1_Gt1[pp] +
//                                                grad_2_Gt1[pp]);
//                         Gt_rhs2[pp] =
//                             Gt2[pp] + sigma * (grad_0_Gt2[pp] + grad_1_Gt2[pp] +
//                                                grad_2_Gt2[pp]);

//                         B_rhs0[pp] =
//                             B0[pp] + sigma * (grad_0_B0[pp] + grad_1_B0[pp] +
//                                               grad_2_B0[pp]);
//                         B_rhs1[pp] =
//                             B1[pp] + sigma * (grad_0_B1[pp] + grad_1_B1[pp] +
//                                               grad_2_B1[pp]);
//                         B_rhs2[pp] =
//                             B2[pp] + sigma * (grad_0_B2[pp] + grad_1_B2[pp] +
//                                               grad_2_B2[pp]);
//                     }
//                 }
//             }
//         }
// clang-format on

        this->zip(m_uiEUnzip[1], sIn, bssn::BSSN_ASYNC_COMM_K);
        delete[] uZipVars;
        delete[] unzipVarsRHS;
    }


}
#endif

}  // end of namespace bssn.
