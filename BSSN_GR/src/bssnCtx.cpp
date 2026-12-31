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

#include <mpi.h>
#include <sys/types.h>

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstdint>
#include <set>

#include "bssnChkptSchema.h"
#include <string>

#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <vector>
#ifdef BSSN_ENABLE_CCE
#include "cceH5Dat.h"
#include "cceWorldtube.h"
#endif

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
// "default" KO filter: dendrolib's order match (KO2/4/6/8 for eO 4/6/8/10),
// but its span-vectorized Simd variant; same result to round-off, ~2x faster.
std::string bssn_postrhs_filter() {
    const std::string& f = bssn::BSSN_DERIV_POSTRHS_FILTER;
    if (f != "default") return f;
    switch (bssn::BSSN_ELE_ORDER) {
        case 4:
            return "KO2Simd";
        case 8:
            return "KO6Simd";
        case 10:
            return "KO8Simd";
        default:
            return "KO4Simd";
    }
}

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
            bssn_postrhs_filter(),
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
    m_uiTinfo._m_uiT    = bssn::BSSN_RK_TIME_BEGIN;
    m_uiTinfo._m_uiTb   = bssn::BSSN_RK_TIME_BEGIN;
    m_uiTinfo._m_uiTe   = bssn::BSSN_RK_TIME_END;
    m_uiTinfo._m_uiTh   = bssn::BSSN_RK45_TIME_STEP_SIZE;

    m_uiElementOrder    = bssn::BSSN_ELE_ORDER;
#ifdef DENDRO_USE_NEW_DERIVS  // the key exists only there
    this->set_zip_average(bssn::BSSN_ZIP_AVERAGE);
#endif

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

#if 0
int BSSNCtx::rhs_blkwise(DVec in, DVec out, const unsigned int* const blkIDs,
                         unsigned int numIds, DendroScalar* blk_time) {
    DendroScalar* unzipIn[BSSN_NUM_VARS];
    DendroScalar* unzipOut[BSSN_NUM_VARS];

    in.to_2d(unzipIn);
    out.to_2d(unzipOut);

    const ot::Block* blkList = m_uiMesh->getLocalBlockList().data();
    const unsigned int numBlocks = m_uiMesh->getLocalBlockList().size();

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

    for (unsigned int i = 0; i < numIds; i++) {
        const unsigned int blk = blkIDs[i];
        assert(blk < numBlocks);

        offset = blkList[blk].getOffset();
        sz[0] = blkList[blk].getAllocationSzX();
        sz[1] = blkList[blk].getAllocationSzY();
        sz[2] = blkList[blk].getAllocationSzZ();

        bflag = blkList[blk].getBlkNodeFlag();

        dx = blkList[blk].computeDx(pt_min, pt_max);
        dy = blkList[blk].computeDy(pt_min, pt_max);
        dz = blkList[blk].computeDz(pt_min, pt_max);

        ptmin[0] = GRIDX_TO_X(blkList[blk].getBlockNode().minX()) - PW * dx;
        ptmin[1] = GRIDY_TO_Y(blkList[blk].getBlockNode().minY()) - PW * dy;
        ptmin[2] = GRIDZ_TO_Z(blkList[blk].getBlockNode().minZ()) - PW * dz;

        ptmax[0] = GRIDX_TO_X(blkList[blk].getBlockNode().maxX()) + PW * dx;
        ptmax[1] = GRIDY_TO_Y(blkList[blk].getBlockNode().maxY()) + PW * dy;
        ptmax[2] = GRIDZ_TO_Z(blkList[blk].getBlockNode().maxZ()) + PW * dz;

#ifdef BSSN_RHS_STAGED_COMP
        bssnrhs_sep(unzipOut, (const double**)unzipIn, offset, ptmin, ptmax, sz,
                    bflag);
#else
        bssnrhs(unzipOut, (const double**)unzipIn, offset, ptmin, ptmax, sz,
                bflag);
#endif
    }

    return 0;
}

int BSSNCtx::rhs_blk(const DendroScalar* in, DendroScalar* out,
                     unsigned int dof, unsigned int local_blk_id,
                     DendroScalar blk_time) {
#ifdef __PROFILE_CTX__
    this->m_uiCtxpt[ts::CTXPROFILE::RHS_BLK].start();
#endif

    DendroScalar* unzipIn[dof];
    DendroScalar* unzipOut[dof];

    const unsigned int blk = local_blk_id;

    const ot::Block* blkList = m_uiMesh->getLocalBlockList().data();
    const unsigned int numBlocks = m_uiMesh->getLocalBlockList().size();
    double ptmin[3], ptmax[3];
    unsigned int sz[3];
    unsigned int bflag;
    double dx, dy, dz;
    const Point pt_min(bssn::BSSN_COMPD_MIN[0], bssn::BSSN_COMPD_MIN[1],
                       bssn::BSSN_COMPD_MIN[2]);
    const Point pt_max(bssn::BSSN_COMPD_MAX[0], bssn::BSSN_COMPD_MAX[1],
                       bssn::BSSN_COMPD_MAX[2]);
    const unsigned int PW = bssn::BSSN_PADDING_WIDTH;

    sz[0] = blkList[blk].getAllocationSzX();
    sz[1] = blkList[blk].getAllocationSzY();
    sz[2] = blkList[blk].getAllocationSzZ();

    const unsigned int NN = sz[0] * sz[1] * sz[2];

    for (unsigned int v = 0; v < dof; v++) {
        unzipIn[v] = (DendroScalar*)(in + v * NN);
        unzipOut[v] = (DendroScalar*)(out + v * NN);
    }

    bflag = blkList[blk].getBlkNodeFlag();
    const unsigned int pw = blkList[blk].get1DPadWidth();

    dx = blkList[blk].computeDx(pt_min, pt_max);
    dy = blkList[blk].computeDy(pt_min, pt_max);
    dz = blkList[blk].computeDz(pt_min, pt_max);

    ptmin[0] = GRIDX_TO_X(blkList[blk].getBlockNode().minX()) - PW * dx;
    ptmin[1] = GRIDY_TO_Y(blkList[blk].getBlockNode().minY()) - PW * dy;
    ptmin[2] = GRIDZ_TO_Z(blkList[blk].getBlockNode().minZ()) - PW * dz;

    ptmax[0] = GRIDX_TO_X(blkList[blk].getBlockNode().maxX()) + PW * dx;
    ptmax[1] = GRIDY_TO_Y(blkList[blk].getBlockNode().maxY()) + PW * dy;
    ptmax[2] = GRIDZ_TO_Z(blkList[blk].getBlockNode().maxZ()) + PW * dz;

#ifdef BSSN_RHS_STAGED_COMP
    bssnrhs_sep(unzipOut, (const DendroScalar**)unzipIn, 0, ptmin, ptmax, sz,
                bflag);
#else
    bssnrhs(unzipOut, (const DendroScalar**)unzipIn, 0, ptmin, ptmax, sz,
            bflag);
#endif

#ifdef __PROFILE_CTX__
    this->m_uiCtxpt[ts::CTXPROFILE::RHS_BLK].stop();
#endif

    return 0;
}

int BSSNCtx::pre_stage_blk(DendroScalar* in, unsigned int dof,
                           unsigned int local_blk_id, DendroScalar blk_time) {
    DendroScalar** unzipIn = new DendroScalar*[dof];
    const unsigned int blk = local_blk_id;

    const ot::Block* blkList = m_uiMesh->getLocalBlockList().data();
    const unsigned int numBlocks = m_uiMesh->getLocalBlockList().size();
    double ptmin[3], ptmax[3];
    unsigned int sz[3];
    unsigned int bflag;
    double dx, dy, dz;
    const Point pt_min(bssn::BSSN_COMPD_MIN[0], bssn::BSSN_COMPD_MIN[1],
                       bssn::BSSN_COMPD_MIN[2]);
    const Point pt_max(bssn::BSSN_COMPD_MAX[0], bssn::BSSN_COMPD_MAX[1],
                       bssn::BSSN_COMPD_MAX[2]);

    sz[0] = blkList[blk].getAllocationSzX();
    sz[1] = blkList[blk].getAllocationSzY();
    sz[2] = blkList[blk].getAllocationSzZ();

    const unsigned int NN = sz[0] * sz[1] * sz[2];

    for (unsigned int v = 0; v < dof; v++) {
        unzipIn[v] = (DendroScalar*)(in + v * NN);
    }

    bflag = blkList[blk].getBlkNodeFlag();
    const unsigned int pw = blkList[blk].get1DPadWidth();

    if (!bflag) {
        for (unsigned int node = 0; node < NN; node++)
            enforce_bssn_constraints(unzipIn, node);

    } else {
        // note that we can apply enforce bssn constraints in the right padd, at
        // the left boundary block, currently we only apply internal parts of
        // the boundary blocks.
        for (unsigned int k = pw; k < sz[2] - pw; k++)
            for (unsigned int j = pw; j < sz[1] - pw; j++)
                for (unsigned int i = pw; i < sz[0] - pw; i++) {
                    const unsigned nid = k * sz[1] * sz[0] + j * sz[0] + i;
                    enforce_bssn_constraints(unzipIn, nid);
                }
    }

    delete[] unzipIn;
    return 0;
}

int BSSNCtx::post_stage_blk(DendroScalar* in, unsigned int dof,
                            unsigned int local_blk_id, DendroScalar blk_time) {
    return 0;
}

int BSSNCtx::pre_timestep_blk(DendroScalar* in, unsigned int dof,
                              unsigned int local_blk_id,
                              DendroScalar blk_time) {
    return 0;
}

int BSSNCtx::post_timestep_blk(DendroScalar* in, unsigned int dof,
                               unsigned int local_blk_id,
                               DendroScalar blk_time) {
    DendroScalar** unzipIn = new DendroScalar*[dof];
    const unsigned int blk = local_blk_id;

    const ot::Block* blkList = m_uiMesh->getLocalBlockList().data();
    const unsigned int numBlocks = m_uiMesh->getLocalBlockList().size();
    double ptmin[3], ptmax[3];
    unsigned int sz[3];
    unsigned int bflag;
    double dx, dy, dz;
    const Point pt_min(bssn::BSSN_COMPD_MIN[0], bssn::BSSN_COMPD_MIN[1],
                       bssn::BSSN_COMPD_MIN[2]);
    const Point pt_max(bssn::BSSN_COMPD_MAX[0], bssn::BSSN_COMPD_MAX[1],
                       bssn::BSSN_COMPD_MAX[2]);

    sz[0] = blkList[blk].getAllocationSzX();
    sz[1] = blkList[blk].getAllocationSzY();
    sz[2] = blkList[blk].getAllocationSzZ();

    const unsigned int NN = sz[0] * sz[1] * sz[2];

    for (unsigned int v = 0; v < dof; v++) {
        unzipIn[v] = (DendroScalar*)(in + v * NN);
    }

    bflag = blkList[blk].getBlkNodeFlag();
    const unsigned int pw = blkList[blk].get1DPadWidth();

    if (!bflag) {
        for (unsigned int node = 0; node < NN; node++)
            enforce_bssn_constraints(unzipIn, node);
        // for(unsigned int k=pw; k < sz[2]-pw; k++)
        // for(unsigned int j=pw; j < sz[1]-pw; j++)
        // for(unsigned int i=pw; i < sz[0]-pw; i++)
        // {
        //     const unsigned nid = k*sz[1]*sz[0] + j*sz[0] + i;
        //     enforce_bssn_constraints(unzipIn,nid);
        // }

    } else {
        // note that we can apply enforce bssn constraints in the right padd, at
        // the left boundary block, currently we only apply internal parts of
        // the boundary blocks.
        for (unsigned int k = pw; k < sz[2] - pw; k++)
            for (unsigned int j = pw; j < sz[1] - pw; j++)
                for (unsigned int i = pw; i < sz[0] - pw; i++) {
                    const unsigned nid = k * sz[1] * sz[0] + j * sz[0] + i;
                    enforce_bssn_constraints(unzipIn, nid);
                }
    }

    delete[] unzipIn;
    return 0;
}
#endif

int BSSNCtx::initialize() {
    if (bssn::BSSN_RESTORE_SOLVER) {
        const int restore_status = this->restore_checkpt();
        // restore_checkpt() brings back the old TIME_END, override it
        // with whatever the par file says now
        m_uiTinfo._m_uiTe = bssn::BSSN_RK_TIME_END;
        if (!restore_status) {
            this->calculate_full_grid_size();
            return 0;
        }
        if (!m_uiMesh->getMPIRankGlobal()) {
            std::cout << "[BSSNCtx : initialization]  Continuing normal "
                         "initialization due to failed checkpoint restoration."
                      << std::endl;
        }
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
        (bssn::min_domain_width() *
         ((1u << (m_uiMaxDepth - lmax)) / ((double)bssn::BSSN_ELE_ORDER)) /
         ((double)(1u << (m_uiMaxDepth))));

    bssn::BSSN_RK45_TIME_STEP_SIZE =
        bssn::BSSN_CFL_FACTOR *
        (bssn::min_domain_width() *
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
            (bssn::min_domain_width() *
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
    if (!rank_global) {
#ifdef DENDRO_USE_NEW_DERIVS
        std::cout << "Derivatives: first " << bssn::BSSN_DERIVTYPE_FIRST
                  << ", second " << bssn::BSSN_DERIVTYPE_SECOND
                  << ", post-RHS filter " << bssn_postrhs_filter()
                  << ", puncture fallback "
                  << bssn::BSSN_DERIV_PUNCTURE_FALLBACK_FIRST << "/"
                  << bssn::BSSN_DERIV_PUNCTURE_FALLBACK_SECOND
                  << ", boundary-block explicit 2nd "
                  << (bssn::BSSN_DERIV_BDY_EXPLICIT_SECOND ? "on" : "off")
                  << " (rows " << bssn::BSSN_DERIV_BDY_EXPLICIT_SECOND_ROWS
                  << ", 0 = whole block), Sommerfeld layers "
                  << bssn::BSSN_SOMMERFELD_LAYERS << std::endl;
#else
        std::cout << "Derivatives: built-in stencils (no DENDRO_USE_NEW_DERIVS)"
                  << std::endl;
#endif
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

    const std::vector<ot::Block>& blkList = m_uiMesh->getLocalBlockList();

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

    // pre-enforcement min since the last write; NaN if nothing was enforced.
    // All ranks: an idle one may hold the minimum, and must not repeat it later
    double minDetGt = std::numeric_limits<double>::max();
    MPI_Allreduce(&m_dMinDetGt, &minDetGt, 1, MPI_DOUBLE, MPI_MIN,
                  m_uiMesh->getMPIGlobalCommunicator());
    if (minDetGt == std::numeric_limits<double>::max())
        minDetGt = std::numeric_limits<double>::quiet_NaN();
    m_dMinDetGt = std::numeric_limits<double>::max();

    bssn::extractConstraints(m_uiMesh, (const DendroScalar**)consVar,
                             evolVar[BHLOC::EXTRACTION_VAR_ID],
                             BHLOC::EXTRACTION_TOL, m_uiTinfo._m_uiStep,
                             m_uiTinfo._m_uiT, minDetGt);

    if (bssn::BSSN_CONSTRAINT_FAR_R > 0.0) write_constraint_norms(consVar);

    dendro::logger::info("Finished extracting constraints!");
    return 0;
}

void BSSNCtx::write_constraint_norms(DendroScalar** consVar) {
    ot::Mesh* mesh = m_uiMesh;
    if (!mesh->isActive()) return;

    const MPI_Comm comm         = mesh->getMPICommunicator();
    const int rank              = mesh->getMPIRank();
    const size_t dof            = mesh->getDegOfFreedom();
    const unsigned int nBeg     = mesh->getNodeLocalBegin();
    const unsigned int nEnd     = mesh->getNodeLocalEnd();
    const unsigned int nPe      = mesh->getNumNodesPerElement();
    const unsigned int eo       = mesh->getElementOrder();
    const unsigned int* e2n_cg  = &(*(mesh->getE2NMapping().begin()));
    const unsigned int* e2n_dg  = &(*(mesh->getE2NMapping_DG().begin()));
    const ot::TreeNode* pNodes  = mesh->getAllElements().data();
    const double farR           = bssn::BSSN_CONSTRAINT_FAR_R;

    // per local node: 1 = outside the BH{1,2}_CONSTRAINT_R balls (the
    // _Constraints.dat mask), 2 = outside the far balls; same node visit
    // order as computeConstraintL2Norm so rms_msk reproduces that file.
    std::vector<uint8_t> seen(dof, 0), inMsk(dof, 0), inFar(dof, 0);
    for (unsigned int e = mesh->getElementLocalBegin();
         e < mesh->getElementLocalEnd(); e++)
        for (unsigned int n = 0; n < nPe; n++) {
            const unsigned int cg = e2n_cg[e * nPe + n];
            if (cg < nBeg || cg >= nEnd || seen[cg]) continue;
            seen[cg] = 1;
            unsigned int owner, ix, jy, kz;
            mesh->dg2eijk(e2n_dg[e * nPe + n], owner, ix, jy, kz);
            const double len =
                (double)(1u << (m_uiMaxDepth - pNodes[owner].getLevel()));
            const Point p(GRIDX_TO_X(pNodes[owner].getX() + ix * len / eo),
                          GRIDY_TO_Y(pNodes[owner].getY() + jy * len / eo),
                          GRIDZ_TO_Z(pNodes[owner].getZ() + kz * len / eo));
            const double d1 = (p - bssn::BSSN_BH_LOC[0]).abs();
            const double d2 = (p - bssn::BSSN_BH_LOC[1]).abs();
            inMsk[cg] = !(d1 < bssn::BSSN_BH1_CONSTRAINT_R ||
                          d2 < bssn::BSSN_BH2_CONSTRAINT_R);
            inFar[cg] = !(d1 < farR || d2 < farR);
        }

    // C_MOM_MAG is |C_MOM| per point; the rest are stored constraints
    const unsigned int conIdx[] = {
        bssn::VAR_CONSTRAINT::C_HAM,  bssn::VAR_CONSTRAINT::C_MOM0,
        bssn::VAR_CONSTRAINT::C_MOM1, bssn::VAR_CONSTRAINT::C_MOM2,
        UINT_MAX,                     bssn::VAR_CONSTRAINT::C_GT0,
        bssn::VAR_CONSTRAINT::C_GT1,  bssn::VAR_CONSTRAINT::C_GT2,
        bssn::VAR_CONSTRAINT::C_GT_MAG};
    const unsigned int nVar = sizeof(conIdx) / sizeof(conIdx[0]);
    std::vector<double> momMag(dof, 0.0);
    for (size_t i = 0; i < dof; i++) {
        const double a = consVar[bssn::VAR_CONSTRAINT::C_MOM0][i];
        const double b = consVar[bssn::VAR_CONSTRAINT::C_MOM1][i];
        const double c = consVar[bssn::VAR_CONSTRAINT::C_MOM2][i];
        momMag[i]      = std::sqrt(a * a + b * b + c * c);
    }

    // volumes of the three regions (integrate a 0/1 field)
    std::vector<double> w(dof, 0.0);
    double vol[3];
    for (int r = 0; r < 3; r++) {
        for (size_t i = 0; i < dof; i++)
            w[i] = (r == 0) ? 1.0 : (r == 1 ? inMsk[i] : inFar[i]);
        vol[r] = integrateScalarFieldOnMesh(mesh, w.data());
    }

    // local sums: npts[3], then per var sumsq[3], min, max, maxabs[3]
    double cnt[3] = {0, 0, 0};
    for (unsigned int i = nBeg; i < nEnd; i++)
        if (seen[i]) {
            cnt[0] += 1;
            cnt[1] += inMsk[i];
            cnt[2] += inFar[i];
        }
    double cntG[3];
    MPI_Allreduce(cnt, cntG, 3, MPI_DOUBLE, MPI_SUM, comm);

    std::vector<double> row;  // per var: min max maxabs[3] rms[3] vol[3]
    for (unsigned int v = 0; v < nVar; v++) {
        const double* c =
            (conIdx[v] == UINT_MAX) ? momMag.data() : consVar[conIdx[v]];
        double ss[3] = {0, 0, 0}, mx[5];
        mx[0] = std::numeric_limits<double>::max();   // min (negated below)
        mx[1] = -std::numeric_limits<double>::max();  // max
        mx[2] = mx[3] = mx[4] = 0.0;                  // maxabs per region
        for (unsigned int i = nBeg; i < nEnd; i++) {
            if (!seen[i]) continue;
            const double x = c[i], x2 = x * x;
            mx[0] = std::min(mx[0], x);
            mx[1] = std::max(mx[1], x);
            ss[0] += x2;
            mx[2] = std::max(mx[2], std::fabs(x));
            if (inMsk[i]) {
                ss[1] += x2;
                mx[3] = std::max(mx[3], std::fabs(x));
            }
            if (inFar[i]) {
                ss[2] += x2;
                mx[4] = std::max(mx[4], std::fabs(x));
            }
        }
        mx[0] = -mx[0];  // one MAX reduction for min and max
        double ssG[3], mxG[5];
        MPI_Allreduce(ss, ssG, 3, MPI_DOUBLE, MPI_SUM, comm);
        MPI_Allreduce(mx, mxG, 5, MPI_DOUBLE, MPI_MAX, comm);

        double vv[3];
        for (int r = 0; r < 3; r++) {
            for (size_t i = 0; i < dof; i++) {
                const double m = (r == 0) ? 1.0 : (r == 1 ? inMsk[i] : inFar[i]);
                w[i]           = c[i] * c[i] * m;
            }
            const double I = integrateScalarFieldOnMesh(mesh, w.data());
            vv[r] = (vol[r] > 0.0) ? std::sqrt(std::max(I, 0.0) / vol[r]) : 0.0;
        }
        row.push_back(-mxG[0]);
        row.push_back(mxG[1]);
        for (int r = 0; r < 3; r++) row.push_back(mxG[2 + r]);
        for (int r = 0; r < 3; r++)
            row.push_back(cntG[r] > 0 ? std::sqrt(ssG[r] / cntG[r]) : 0.0);
        for (int r = 0; r < 3; r++) row.push_back(vv[r]);
    }

    if (rank) return;
    char fName[256];
    snprintf(fName, sizeof(fName), "%s_ConstraintNorms.dat",
             bssn::BSSN_PROFILE_FILE_PREFIX.c_str());
    bool needHeader;
    {
        std::ifstream probe(fName);
        needHeader = !probe.good() || probe.peek() == EOF;
    }
    std::ofstream f(fName, std::ofstream::app);
    if (needHeader) {
        // all = whole mesh, msk = outside BH{1,2}_CONSTRAINT_R (as in
        // _Constraints.dat), far = outside BSSN_CONSTRAINT_FAR_R of both BHs;
        // rms = per-point RMS, vol = sqrt(int C^2 dV / V), maxabs = max |C|
        f << "# BH1_R=" << bssn::BSSN_BH1_CONSTRAINT_R
          << " BH2_R=" << bssn::BSSN_BH2_CONSTRAINT_R << " FAR_R=" << farR
          << "\n";
        f << "TimeStep\ttime\tnpts_all\tnpts_msk\tnpts_far\tV_all\tV_msk\tV_far";
        const char* names[] = {"C_HAM",  "C_MOM0", "C_MOM1",
                               "C_MOM2", "C_MOM_MAG", "C_GT0",
                               "C_GT1",  "C_GT2",  "C_GT_MAG"};
        const char* stats[] = {"min",        "max",        "maxabs_all",
                               "maxabs_msk", "maxabs_far", "rms_all",
                               "rms_msk",    "rms_far",    "vol_all",
                               "vol_msk",    "vol_far"};
        for (unsigned int v = 0; v < nVar; v++)
            for (const char* s : stats) f << "\t" << names[v] << "_" << s;
        f << "\n";
    }
    f << std::setprecision(std::numeric_limits<double>::max_digits10)
      << m_uiTinfo._m_uiStep << "\t" << m_uiTinfo._m_uiT;
    for (int r = 0; r < 3; r++) f << "\t" << cntG[r];
    for (int r = 0; r < 3; r++) f << "\t" << vol[r];
    for (const double x : row) f << "\t" << x;
    f << std::endl;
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

int BSSNCtx::write_checkpt() {
    if (!m_uiMesh->isActive()) return 0;

    // every other checkpoint index should be 0 or 1, this allows "alternate"
    // file writing
    const unsigned int cpIndex =
        m_chkptSlot.next(bssn::BSSN_CHKPT_FILE_PREFIX, m_uiTinfo._m_uiStep,
                         bssn::BSSN_CHECKPT_FREQ,
                         m_uiMesh->getMPICommunicator());

    const bool is_merged =
        ((bssn::BSSN_BH_LOC[0] - bssn::BSSN_BH_LOC[1]).abs() < 0.1);

    // Idle ranks skip the latch, so ranks that rejoin the active comm after
    // the merger would re-write slot 3 alone and desync the collectives.
    // Agree on both flags first.
    int mergeLocal[2]  = {is_merged ? 1 : 0,
                           bssn::BSSN_MERGED_CHKPT_WRITTEN ? 1 : 0};
    int mergeGlobal[2] = {0, 0};
    par::Mpi_Allreduce(mergeLocal, mergeGlobal, 2, MPI_MAX,
                       m_uiMesh->getMPICommunicator());
    bssn::BSSN_MERGED_CHKPT_WRITTEN = (mergeGlobal[1] != 0);

    // Slot 3 is the permanent post-merger snapshot, written ALONGSIDE the
    // normal slot (it used to replace it). Latch first so both files record it.
    if (mergeGlobal[0] && !bssn::BSSN_MERGED_CHKPT_WRITTEN) {
        bssn::BSSN_MERGED_CHKPT_WRITTEN = true;
        dendro::logger::info(
            "BHs merged: writing the permanent post-merger checkpoint to slot "
            "3");
        int snapshot = write_checkpt_to_slot(3);

        // a failed write loses the snapshot: unlatch on every rank, so that the
        // next checkpoint tries again and this one records it as missing
        int snapshotGlobal = 0;
        par::Mpi_Allreduce(&snapshot, &snapshotGlobal, 1, MPI_MAX,
                           m_uiMesh->getMPICommunicator());
        bssn::BSSN_MERGED_CHKPT_WRITTEN = (snapshotGlobal == 0);
        if (snapshotGlobal && !m_uiMesh->getMPIRank())
            std::cout << RED
                      << "[BSSNCtx] the post-merger checkpoint (slot 3) failed "
                         "to write at step "
                      << m_uiTinfo._m_uiStep
                      << "; the next checkpoint will try again" << NRM
                      << std::endl;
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
    if (retGlobal == 0) {
        chkpt_publish_latest(bssn::BSSN_CHKPT_FILE_PREFIX, cpIndex,
                             m_uiTinfo._m_uiStep, m_uiMesh->getMPIRank());
        m_chkptSlot.keep = (int)cpIndex;
    } else if (!m_uiMesh->getMPIRank())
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

    if (!chkpt_withdraw_slot(bssn::BSSN_CHKPT_FILE_PREFIX, cpIndex,
                             m_uiMesh->getMPICommunicator()))
        return 1;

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

    if (!rank) std::cout << "Now checkpointing the AEH solver..." << std::endl;
    std::string aeh_chkpt_file = bssn::BSSN_CHKPT_FILE_PREFIX +
                                 "_aeh_solver_checkpt-cp" +
                                 std::to_string(cpIndex) + ".json";

    status |= AEH::ah_bah->create_checkpoint(m_uiMesh, aeh_chkpt_file);

    // rank 0 writes the global min
    double minDetGt = m_dMinDetGt;
    MPI_Allreduce(&m_dMinDetGt, &minDetGt, 1, MPI_DOUBLE, MPI_MIN,
                  m_uiMesh->getMPICommunicator());

    dendro::logger::debug(
        "Now writing json checkpoint file with current status");
    // last, and only if every rank wrote its files: it marks the slot whole
    int slotStatus = 0;
    MPI_Allreduce(&status, &slotStatus, 1, MPI_INT, MPI_MAX,
                  m_uiMesh->getMPICommunicator());
    if (!rank && !slotStatus) {
        chkpt_fname_step(fName, sizeof(fName), bssn::BSSN_CHKPT_FILE_PREFIX,
                         cpIndex);
        std::cout << "[BSSNCtx] \t writing checkpoint file : " << fName
                  << std::endl;
        // under another name until it is complete
        const std::string tmpName = std::string(fName) + ".tmp";
        std::ofstream outfile(tmpName);
        if (!outfile) {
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
        std::error_code ec;
        if (outfile) std::filesystem::rename(tmpName, fName, ec);
        if (ec) outfile.setstate(std::ios::failbit);
        if (!outfile) {
            std::cout << fName << " file write failed " << std::endl;
            status = 1;
        }

        std::cout << "   ...Finished writing the plain-text checkpoint!"
                  << std::endl;
    }

    if (!rank) {
        std::cout << "Finished AEH solver checkpoint!" << std::endl;
        std::cout << "[BSSNCtx] \t finished writing full checkpoint! "
                  << std::endl;
    }

    dendro::logger::info("Finished writing checkpoint file");

    return status;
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
            if (meta.numVars != BSSN_NUM_VARS) {
                if (!rank)
                    std::cout << "[BSSNCtx] : Checkpoint has " << meta.numVars
                              << " evolution variables, this build has "
                              << BSSN_NUM_VARS << std::endl;
                MPI_Abort(comm, 1);
            }
            if (!rank && (meta.waveletTol != bssn::BSSN_WAVELET_TOL ||
                          meta.loadImbTol != bssn::BSSN_LOAD_IMB_TOL))
                std::cout << YLW << "WARNING: " << NRM
                          << "checkpoint BSSN_WAVELET_TOL = " << meta.waveletTol
                          << " and BSSN_LOAD_IMB_TOL = " << meta.loadImbTol
                          << " override the par file values "
                          << bssn::BSSN_WAVELET_TOL << " and "
                          << bssn::BSSN_LOAD_IMB_TOL << std::endl;
            m_uiElementOrder        = meta.elementOrder;

            bssn::BSSN_WAVELET_TOL  = meta.waveletTol;
            bssn::BSSN_LOAD_IMB_TOL = meta.loadImbTol;

            numVars                 = meta.numVars;
            activeCommSz            = meta.activeCommSz;

            m_uiBHLoc[0] = Point(meta.bh1[0], meta.bh1[1], meta.bh1[2]);
            m_uiBHLoc[1] = Point(meta.bh2[0], meta.bh2[1], meta.bh2[2]);
            m_bBHVelValid = meta.bhVelValid;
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
            restore_bh_history(m_bhHistory.get(), checkPoint);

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

    // an octree written under another BSSN_MAXDEPTH does not span the domain
    unsigned int octExtent = 0;
    for (const auto& oct : octree) {
        if (oct.getLevel() > m_uiMaxDepth) {
            octExtent = UINT_MAX;
            break;
        }
        octExtent = std::max({octExtent, oct.maxX(), oct.maxY(), oct.maxZ()});
    }
    unsigned int octExtentGlobal = 0;
    par::Mpi_Allreduce(&octExtent, &octExtentGlobal, 1, MPI_MAX, comm);
    if (octExtentGlobal != (1u << m_uiMaxDepth)) {
        if (!rank)
            std::cout << "[BSSNCtx] : Checkpoint octree does not match "
                         "BSSN_MAXDEPTH "
                      << m_uiMaxDepth << std::endl;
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
        (bssn::min_domain_width() *
         ((1u << (m_uiMaxDepth - lmax)) / ((double)bssn::BSSN_ELE_ORDER)) /
         ((double)(1u << (m_uiMaxDepth))));

    bssn::BSSN_RK45_TIME_STEP_SIZE = m_uiTinfo._m_uiTh;

    const double cflDt = bssn::BSSN_CFL_FACTOR * bssn::BSSN_CURRENT_MIN_DX;
    if (!rank && bssn::BSSN_RK_ERR_CTRL != 2 &&
        std::fabs(m_uiTinfo._m_uiTh - cflDt) > 1e-12 * cflDt)
        std::cout << YLW << "WARNING: " << NRM << "checkpoint dt "
                  << m_uiTinfo._m_uiTh
                  << " differs from BSSN_CFL_FACTOR * dx = " << cflDt
                  << "; keeping the checkpoint dt until the next remesh"
                  << std::endl;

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
    m_chkptSlot.keep           = (int)restoreFileIndex;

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

#ifdef BSSN_EXTRACT_BH_LOCATIONS
    // Seeding the tracker here, not at the first tracking step, keeps the
    // motion in between.
    if (m_bhHistory->times().empty()) {
        if (!rank)
            std::cout << YLW << "WARNING: " << NRM
                      << "checkpoint has no BH history; its BH locations are "
                         "taken as those at t = "
                      << m_uiTinfo._m_uiT
                      << ", but some older versions saved those of another time."
                      << std::endl;
        this->evolve_bh_loc();
    }
#endif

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

bool BSSNCtx::rk_step_in_rhs(unsigned int ns, const DendroScalar* a,
                             const DendroScalar* b, const DendroScalar* t,
                             DVec& y, DVec& stage, DVec& sum) {
#if defined(DENDRO_HYBRID_OMP) && defined(DENDRO_ZIP_PLAN) && \
    !defined(BSSN_ENABLE_CUDA)
    if (!bssn::BSSN_RK_UPDATE_IN_RHS) return false;

    const std::vector<ot::Block>& blocks = m_uiMesh->getLocalBlockList();
    const unsigned int nBlocks           = blocks.size();
    std::vector<unsigned int> order;
    const bool reorder =
        ot::g_lpt_block_order &&
        ot::computeLptBlockOrder(blocks.data(), nBlocks, order);
    size_t maxBlock = 0;
    for (const ot::Block& blk : blocks)
        maxBlock = std::max(maxBlock, (size_t)blk.getAllocationSzX() *
                                          blk.getAllocationSzY() *
                                          blk.getAllocationSzZ());
    m_uiMesh->prepareZipBlocks();

    DendroScalar *yv[BSSN_NUM_VARS], *stagev[BSSN_NUM_VARS];
    DendroScalar *sumv[BSSN_NUM_VARS], *unzipIn[BSSN_NUM_VARS];
    DendroScalar* cons[BSSN_CONSTRAINT_NUM_VARS];
    y.to_2d(yv);
    stage.to_2d(stagev);
    sum.to_2d(sumv);
    m_var[VL::CPU_EV_UZ_IN].to_2d(unzipIn);
    m_var[VL::CPU_CV_UZ_IN].to_2d(cons);

    const Point ptMin(bssn::BSSN_COMPD_MIN[0], bssn::BSSN_COMPD_MIN[1],
                      bssn::BSSN_COMPD_MIN[2]);
    const Point ptMax(bssn::BSSN_COMPD_MAX[0], bssn::BSSN_COMPD_MAX[1],
                      bssn::BSSN_COMPD_MAX[2]);
    const unsigned int PW = bssn::BSSN_PADDING_WIDTH;

    rk_stage_input(y, 0, nullptr, nullptr, stage);
    for (unsigned int s = 0; s < ns; s++) {
        bssn::timer::t_rkStep.start();
        bssn::timer::t_unzip_sync.start();
        this->unzip(stage, m_var[VL::CPU_EV_UZ_IN], bssn::BSSN_ASYNC_COMM_K);
        bssn::timer::t_unzip_sync.stop();
#ifdef __PROFILE_CTX__
        this->m_uiCtxpt[ts::CTXPROFILE::RHS].start();
#endif
        // the sum starts from y and the last stage writes it back to y; in
        // between y must stay, since every stage input starts from it
        const bool last                = s + 1 == ns;
        DendroScalar* const* sumIn     = s ? sumv : yv;
        DendroScalar* const* sumOut    = last ? yv : sumv;
        DendroScalar** toEnforce       = last ? yv : stagev;
        const DendroScalar bs          = b[s];
        const DendroScalar aNext       = last ? 0.0 : a[s + 1];
        double minDet                  = m_dMinDetGt;
#pragma omp parallel num_threads(bssn::BSSN_HYBRID_NTHREADS) \
    reduction(min : minDet)
        {
            // one block of RHS output per thread, kept between steps
            static thread_local std::vector<DendroScalar> k;
            if (k.size() < maxBlock * BSSN_NUM_VARS)
                k.resize(maxBlock * BSSN_NUM_VARS);
#pragma omp for schedule(runtime)
            for (unsigned int n = 0; n < nBlocks; n++) {
                const unsigned int blk    = reorder ? order[n] : n;
                const ot::Block& block    = blocks[blk];
                const unsigned int offset = block.getOffset();
                const unsigned int sz[3]  = {block.getAllocationSzX(),
                                             block.getAllocationSzY(),
                                             block.getAllocationSzZ()};
                const size_t nPadded      = (size_t)sz[0] * sz[1] * sz[2];
                const double dx           = block.computeDx(ptMin, ptMax);
                const double dy           = block.computeDy(ptMin, ptMax);
                const double dz           = block.computeDz(ptMin, ptMax);
                const ot::TreeNode node   = block.getBlockNode();
                const double lo[3]        = {GRIDX_TO_X(node.minX()) - PW * dx,
                                             GRIDY_TO_Y(node.minY()) - PW * dy,
                                             GRIDZ_TO_Z(node.minZ()) - PW * dz};
                const double hi[3]        = {GRIDX_TO_X(node.maxX()) + PW * dx,
                                             GRIDY_TO_Y(node.maxY()) + PW * dy,
                                             GRIDZ_TO_Z(node.maxZ()) + PW * dz};

                // bssnrhs writes at the block offset, so shift the base back
                DendroScalar *kv[BSSN_NUM_VARS], *kBase[BSSN_NUM_VARS];
                for (unsigned int v = 0; v < BSSN_NUM_VARS; v++) {
                    kv[v]    = k.data() + v * nPadded;
                    kBase[v] = reinterpret_cast<DendroScalar*>(
                        reinterpret_cast<std::uintptr_t>(kv[v]) -
                        offset * sizeof(DendroScalar));
                }
                bssnrhs(kBase, (const DendroScalar**)unzipIn, offset, lo, hi,
                        sz, block.getBlkNodeFlag(), t[s],
                        (const DendroScalar**)cons);

                const DendroIntL* uz;
                const unsigned int* cg;
                const size_t nOwned = m_uiMesh->zipBlockPlan(blk, uz, cg);
                for (unsigned int v = 0; v < BSSN_NUM_VARS; v++) {
                    for (size_t i = 0; i < nOwned; i++) {
                        const DendroScalar ki = kv[v][uz[i] - offset];
                        if (!last)
                            stagev[v][cg[i]] = yv[v][cg[i]] + aNext * ki;
                        sumOut[v][cg[i]] = sumIn[v][cg[i]] + bs * ki;
                    }
                }
                for (size_t i = 0; i < nOwned; i++)
                    minDet = std::min(
                        minDet, enforce_bssn_constraints(toEnforce, cg[i]));
            }
        }
        m_dMinDetGt = minDet;
#ifdef __PROFILE_CTX__
        this->m_uiCtxpt[ts::CTXPROFILE::RHS].stop();
#endif
        bssn::timer::t_rkStep.stop();
    }
    return true;
#else
    return false;
#endif
}
#endif

bool BSSNCtx::is_remesh() {
    bool isRefine         = false;
    // wkb 27 March 2025
    // if pre-merger, use AMR_FAC normally
    double amr_coarse_fac = bssn::BSSN_DENDRO_AMR_FAC;
    // otherwise, use POST_MERGER value if non-zero
    if (m_bIsBHMerged && (bssn::BSSN_DENDRO_AMR_FAC_POST_MERGER > 0)) {
        // overwrite post-merger value
        amr_coarse_fac = bssn::BSSN_DENDRO_AMR_FAC_POST_MERGER;
    }

    if (bssn::BSSN_ENABLE_BLOCK_ADAPTIVITY) return false;

    MPI_Comm comm    = m_uiMesh->getMPIGlobalCommunicator();

    DVec& m_evar     = m_var[VL::CPU_EV];
    DVec& m_evar_unz = m_var[VL::CPU_EV_UZ_IN];

    // BH_LOC refines on the BH positions alone, but the grid transfer that
    // follows reads the ghost nodes, which the unzip otherwise fills
    if (bssn::BSSN_REFINEMENT_MODE != bssn::RefinementMode::BH_LOC) {
        this->unzip(m_evar, m_evar_unz, bssn::BSSN_ASYNC_COMM_K);
    } else if (m_uiMesh->isActive()) {
        m_uiMesh->readFromGhostBegin(m_evar.get_vec_ptr(), m_evar.get_dof());
        m_uiMesh->readFromGhostEnd(m_evar.get_vec_ptr(), m_evar.get_dof());
    }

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
                                      waveletTolFunc, amr_coarse_fac);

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
        (bssn::min_domain_width() *
         ((1u << (m_uiMaxDepth - lmax)) / ((double)bssn::BSSN_ELE_ORDER)) /
         ((double)(1u << (m_uiMaxDepth))));
    const double dt_eta_fac = dt_min * ETA_CONST;

    for (unsigned int blk = 0; blk < numBlocks; blk++) {
        const unsigned int blev =
            pNodes[blkList[blk].getLocalElementBegin()].getLevel();
        ot::TreeNode blkNode = blkList[blk].getBlockNode();
        const unsigned int szby2 =
            (1u << (m_uiMaxDepth - blkNode.getLevel() - 1));

        Point pt_oct(blkNode.minX() + szby2, blkNode.minY() + szby2,
                     blkNode.minZ() + szby2);
        Point pt_domain;
        m_uiMesh->octCoordToDomainCoord(pt_oct, pt_domain);
        const double r_coord = pt_domain.abs();

        const double w   = r_coord / bssn::RIT_ETA_WIDTH;
        const double arg = -w * w * w * w;
        const double eta =
            (bssn::RIT_ETA_CENTRAL - bssn::RIT_ETA_OUTER) * exp(arg) +
            bssn::RIT_ETA_OUTER;

        const double dt_eta      = dt_eta_fac * (1 / eta);
        const double dt_cfl      = (1u << (lmax - blev)) * dt_min;

        const double dt_feasible = std::min(dt_eta, dt_cfl);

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

    return BSSN_LTS_TS_OFFSET;
}

unsigned int BSSNCtx::getBlkTimestepFac(unsigned int blev, unsigned int lmin,
                                        unsigned int lmax) {
    const unsigned int ldiff = BSSN_LTS_TS_OFFSET;
    if ((lmax - blev) <= ldiff)
        return 1;
    else {
        return 1u << (lmax - blev - ldiff);
    }
}

void BSSNCtx::evolve_bh_loc() {
    dendro::logger::debug("Now evolving BH locations");
#ifdef BSSN_EXTRACT_BH_LOCATIONS
    // early exit if we're at time step zero!
    if (m_bBHEvolved) return;
    // a second entry at one time makes the relative velocity 0/0
    if (!m_bhHistory->times().empty() &&
        m_bhHistory->times().back() == m_uiTinfo._m_uiT)
        return;

    // step zero doesn't move the BHs, it only seeds the velocity and history.
    // Same for the call that restore_checkpt() makes without history.
    // this->compute_constraint_variables();

    // compute how long it's been since the last time we calculatd it, thanks to
    // storing history!
    const double dt = this->m_uiTinfo._m_uiStep == 0 ||
                              m_bhHistory->times().empty()
                          ? 0.0
                          : m_uiTinfo._m_uiT - m_bhHistory->times().back();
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

#ifdef BSSN_ENABLE_CCE
// -----------------------------------------------------------------------
// CCE worldtube writer. Mirrors findAH()'s call-site pattern (see
// bssnCtx.h) and compute_constraint_variables()'s block-loop pattern
// (above in this file) for computing derived quantities into a persistent
// unzipped DVec. See Dendro_CCE_v2.0.md for the full design and citations.
//
// KNOWN OPEN VERIFICATION ITEMS (flagged here and in the writeup, not yet
// resolved against a real build/run):
//   1. Whether ot::da::interpolateToCoords already returns a fully
//      populated `out` buffer on every rank, or only fills locally-owned
//      points and needs an explicit MPI_Gatherv step (as
//      AEH_BHaHAHA::interpolate_metric_data does, aeh_bhahaha.cpp lines
//      959-1026) before it's safe to read `out` on rank 0 only, as this
//      function does. NOT verified here -- check daUtils.cpp's
//      implementation before trusting this in a multi-rank run.
//   2. [RESOLVED] The `grid_limits`/`domain_limits` Point arrays passed to
//      interpolateToCoords now use BSSN_OCTREE_MIN/MAX and
//      BSSN_COMPD_MIN/MAX respectively, confirmed directly against how
//      AEH::ah_bah's own grid_limits/domain_limits are constructed in
//      parameters.cpp immediately before the AEH_BHaHAHA constructor
//      call.
//   3. The phi-fastest/theta-slowest SWSH collocation ordering assumed by
//      bssn::cce::collocation_offset() (see cceWorldtube.h) is inferred
//      from SpECTRE source and contradicts one prose passage in
//      SpECTRE's own tutorial doc -- verify empirically (small round-trip
//      test through PreprocessCceWorldtube) before a production run.
// -----------------------------------------------------------------------
void BSSNCtx::writeCceWorldtube() {
    if (!m_uiMesh->isActive()) return;

    static cce_io::H5DatFile* cce_file = nullptr;
    static std::vector<double> cce_theta, cce_phi, cce_domain_coords;
    static bool cce_grid_initialized = false;

    const unsigned int n_pts =
        bssn::cce::num_collocation_points(CCE::CCE_LMAX);

    if (!cce_grid_initialized) {
        bssn::cce::generate_swsh_angles(CCE::CCE_LMAX, cce_theta, cce_phi);
        // worldtube centered on the coordinate origin (standard BBH
        // center-of-mass placement convention used elsewhere in this
        // code, e.g. GW::extractFarFieldPsi4) -- NOT independently
        // verified for the CCE case specifically.
        const Point center(0.0, 0.0, 0.0);
        bssn::cce::build_worldtube_domain_coords(
            cce_theta, cce_phi, CCE::CCE_EXTRACTION_RADIUS, center,
            cce_domain_coords);

        if (!m_uiMesh->getMPIRankGlobal()) {
            const bool restored = bssn::BSSN_RESTORE_SOLVER != 0;
            cce_file = new cce_io::H5DatFile(CCE::CCE_OUTPUT_FILE, restored);
            std::vector<std::string> legend(n_pts + 1);
            legend[0] = "time";
            for (unsigned int i = 0; i < n_pts; i++) {
                legend[i + 1] = std::to_string(i);
            }
            for (const auto& name : bssn::cce::cce_dataset_names()) {
                cce_file->create_dataset(name, legend);
            }
            // rows from this time on are rewritten by this run
            if (restored) cce_file->trim_from(m_uiTinfo._m_uiT);
        }
        cce_grid_initialized = true;
    }

    // 1. Evolved BSSN fields: unzip (needed for the derivative pass below;
    //    the zipped m_evar is what's fed directly to interpolateToCoords
    //    for the 0th-derivative "base" fields, matching findAH()'s usage).
    DVec& m_evar     = m_var[VL::CPU_EV];
    DVec& m_evar_unz = m_var[VL::CPU_EV_UZ_IN];
    m_uiMesh->readFromGhostBegin(m_evar.get_vec_ptr(), m_evar.get_dof());
    m_uiMesh->readFromGhostEnd(m_evar.get_vec_ptr(), m_evar.get_dof());
    this->unzip(m_evar, m_evar_unz, BSSN_ASYNC_COMM_K);

    DendroScalar* evolUnzipVar[bssn::BSSN_NUM_VARS];
    m_evar_unz.to_2d(evolUnzipVar);
    DendroScalar* evolVar[bssn::BSSN_NUM_VARS];
    m_evar.to_2d(evolVar);

    // 2. Cartesian-derivative volume fields (chi, gtd0-5, alpha, beta0-2 --
    //    11 scalars x 3 directions = 33 dof), computed block-by-block
    //    directly into a locally-owned unzipped DVec, using the same
    //    deriv_x/y/z function pointers (global, not members of bssn --
    //    order -- 4th/6th/8th -- this build was configured with, via
    //    set_appropriate_derivs()) that the RHS itself uses. Mirrors
    //    compute_constraint_variables()'s block loop above, but calls
    //    deriv_x/y/z directly instead of physical_constraints().
    DVec cceDerivUnzip;
    cceDerivUnzip.create_vector(m_uiMesh, ot::DVEC_TYPE::OCT_LOCAL_WITH_PADDING,
                               ot::DVEC_LOC::HOST, bssn::cce::NUM_DERIV_DOFS,
                               true);
    DendroScalar* derivUnzip[bssn::cce::NUM_DERIV_DOFS];
    cceDerivUnzip.to_2d(derivUnzip);

    {
        const std::vector<ot::Block> blkList = m_uiMesh->getLocalBlockList();
        unsigned int offset;
        unsigned int sz[3];
        unsigned int bflag;
        double dx, dy, dz;
        const Point pt_min(bssn::BSSN_COMPD_MIN[0], bssn::BSSN_COMPD_MIN[1],
                          bssn::BSSN_COMPD_MIN[2]);
        const Point pt_max(bssn::BSSN_COMPD_MAX[0], bssn::BSSN_COMPD_MAX[1],
                          bssn::BSSN_COMPD_MAX[2]);

        for (unsigned int blk = 0; blk < blkList.size(); blk++) {
            offset = blkList[blk].getOffset();
            sz[0]  = blkList[blk].getAllocationSzX();
            sz[1]  = blkList[blk].getAllocationSzY();
            sz[2]  = blkList[blk].getAllocationSzZ();
            bflag  = blkList[blk].getBlkNodeFlag();
            dx     = blkList[blk].computeDx(pt_min, pt_max);
            dy     = blkList[blk].computeDy(pt_min, pt_max);
            dz     = blkList[blk].computeDz(pt_min, pt_max);

            for (unsigned int s = 0; s < bssn::cce::NUM_DERIV_SCALARS; s++) {
                const double* src =
                    evolUnzipVar[bssn::cce::DERIV_SCALAR_SOURCE_VAR[s]] +
                    offset;
                const auto scalar = static_cast<bssn::cce::DerivScalar>(s);
                // deriv_x/y/z (derivs.h) are global symbols, NOT members of
                // namespace bssn -- confirmed by a real compile error on
                // Marylou (gcc correctly rejected bssn::deriv_x). Unqualified
                // names here resolve via normal scope lookup (bssn ->
                // global), finding the correct global deriv_x/y/z.
                deriv_x(
                    derivUnzip[bssn::cce::deriv_dof(scalar, 0)] + offset,
                    src, dx, sz, bflag);
                deriv_y(
                    derivUnzip[bssn::cce::deriv_dof(scalar, 1)] + offset,
                    src, dy, sz, bflag);
                deriv_z(
                    derivUnzip[bssn::cce::deriv_dof(scalar, 2)] + offset,
                    src, dz, sz, bflag);
            }
        }
    }

    // 3. ot::da::interpolateToCoords needs a ZIPPED vector (daUtils.h doc
    //    comment) -- zip the derivative field back down before
    //    interpolating (mirrors `this->zip(m_cvar_unz, m_cvar)` in
    //    compute_constraint_variables above).
    DVec cceDerivZip;
    cceDerivZip.create_vector(m_uiMesh, ot::DVEC_TYPE::OCT_SHARED_NODES,
                             ot::DVEC_LOC::HOST, bssn::cce::NUM_DERIV_DOFS,
                             true);
    this->zip(cceDerivUnzip, cceDerivZip);
    // DVector::~DVector() is a no-op (dvec.h:166) -- this is NOT an RAII
    // type, create_vector() must be paired with an explicit destroy_vector()
    // or the allocation leaks permanently when the local variable goes out
    // of scope. cceDerivUnzip is done being used as of the zip() call above.
    // Found via a real OOM kill on Marylou after ~25 steps with
    // CCE_OUTPUT_FREQ=1 -- this function allocates two 33-field volume
    // buffers every single call, so without this the leak compounds every
    // timestep.
    cceDerivUnzip.destroy_vector();
    // zip() alone does not cross-rank-sync nodes shared between two MPI
    // ranks' local partitions -- compute_constraint_variables() does an
    // explicit readFromGhostBegin/End on its own freshly-zipped m_cvar for
    // exactly this reason (bssnCtx.cpp:711-713), right after its own zip()
    // call. m_evar (the base BSSN fields we interpolate directly, elsewhere
    // in this function) never needs this because it's kept ghost-synced as
    // an invariant of the normal RK time-stepping -- but cceDerivZip is a
    // brand-new vector computed and zipped fresh on every call, with no such
    // guarantee, and this step was missing. Found from a real artifact on
    // Marylou output: every *derivative* dataset (but not the base fields)
    // showed corrupted/bleeding values exactly near phi=0,pi/2,pi,3pi/2,2pi
    // -- i.e. near x=0 or y=0, which is exactly where Dendro's
    // origin-centered octree puts many block (and so rank-partition)
    // boundaries, so unsynced nodes there fed stale data into
    // interpolateToCoords and its local stencil spread the error into
    // nearby (theta,phi) samples.
    m_uiMesh->readFromGhostBegin(cceDerivZip.get_vec_ptr(),
                                 cceDerivZip.get_dof());
    m_uiMesh->readFromGhostEnd(cceDerivZip.get_vec_ptr(),
                               cceDerivZip.get_dof());
    DendroScalar* derivZip[bssn::cce::NUM_DERIV_DOFS];
    cceDerivZip.to_2d(derivZip);

    // 4. Interpolate every base field and every derivative field onto the
    //    worldtube sphere, one ot::da::interpolateToCoords call per field
    //    (mirrors AEH_BHaHAHA::interpolate_metric_data's per-field loop,
    //    aeh_bhahaha.cpp lines 899-916).
    // Confirmed against how AEH::ah_bah's grid_limits/domain_limits are
    // actually constructed in parameters.cpp (readParamTOMLFile, right
    // before the AEH_BHaHAHA constructor call) -- grid_limits uses
    // BSSN_OCTREE_MIN/MAX, domain_limits uses BSSN_COMPD_MIN/MAX. Resolves
    // KNOWN OPEN VERIFICATION ITEM #2 above (this comment block is no
    // longer a guess).
    const Point grid_limits[2]   = {
        Point(bssn::BSSN_OCTREE_MIN[0], bssn::BSSN_OCTREE_MIN[1],
              bssn::BSSN_OCTREE_MIN[2]),
        Point(bssn::BSSN_OCTREE_MAX[0], bssn::BSSN_OCTREE_MAX[1],
              bssn::BSSN_OCTREE_MAX[2])};
    const Point domain_limits[2] = {
        Point(bssn::BSSN_COMPD_MIN[0], bssn::BSSN_COMPD_MIN[1],
              bssn::BSSN_COMPD_MIN[2]),
        Point(bssn::BSSN_COMPD_MAX[0], bssn::BSSN_COMPD_MAX[1],
              bssn::BSSN_COMPD_MAX[2])};

    std::vector<double> base_buffer(bssn::cce::NUM_BASE_FIELDS * n_pts);
    std::vector<unsigned int> validIndex;
    for (unsigned int f = 0; f < bssn::cce::NUM_BASE_FIELDS; f++) {
        validIndex.clear();
        ot::da::interpolateToCoords(
            m_uiMesh, evolVar[bssn::cce::CCE_BASE_INDICES[f]],
            cce_domain_coords.data(), cce_domain_coords.size(), grid_limits,
            domain_limits, &base_buffer[f * n_pts], validIndex);
    }

    std::vector<double> deriv_buffer(bssn::cce::NUM_DERIV_DOFS * n_pts);
    for (unsigned int d = 0; d < bssn::cce::NUM_DERIV_DOFS; d++) {
        validIndex.clear();
        ot::da::interpolateToCoords(
            m_uiMesh, derivZip[d], cce_domain_coords.data(),
            cce_domain_coords.size(), grid_limits, domain_limits,
            &deriv_buffer[d * n_pts], validIndex);
    }
    // cceDerivZip's last use was in the loop just above -- see the matching
    // cceDerivUnzip.destroy_vector() comment earlier in this function for
    // why this explicit call is required (DVector has no real destructor).
    cceDerivZip.destroy_vector();

    // ot::da::interpolateToCoords only fills the entries owned by the LOCAL
    // rank's octree partition (daUtils.h:65-66,89-90) -- base_buffer/
    // deriv_buffer are otherwise still whatever they were zero-initialized
    // to. This resolves KNOWN OPEN VERIFICATION ITEM #1 (it was an
    // unconfirmed assumption, and a real multi-rank Marylou run falsified
    // it: rank 0's buffer had every g/K/deriv field NaN, from bssn2adm's
    // division by chi=0 at points rank 0 doesn't own). Every worldtube
    // point is owned by exactly one active rank, so a sum-reduce over the
    // active communicator onto rank 0 assembles the global result, mirroring
    // the identical pattern in gwExtract.h (Psi4 extraction) and
    // punctureTracker.h (puncture tracking).
    std::vector<double> base_buffer_g(base_buffer.size(), 0.0);
    std::vector<double> deriv_buffer_g(deriv_buffer.size(), 0.0);
    MPI_Reduce(base_buffer.data(), base_buffer_g.data(), base_buffer.size(),
              MPI_DOUBLE, MPI_SUM, 0, m_uiMesh->getMPICommunicator());
    MPI_Reduce(deriv_buffer.data(), deriv_buffer_g.data(), deriv_buffer.size(),
              MPI_DOUBLE, MPI_SUM, 0, m_uiMesh->getMPICommunicator());

    // 5. BSSN -> ADM conversion + HDF5 row write, on rank 0 only.
    if (!m_uiMesh->getMPIRankGlobal()) {
        std::vector<std::vector<double>> row_values(
            bssn::cce::cce_dataset_names().size(),
            std::vector<double>(n_pts + 1));
        for (auto& row : row_values) row[0] = m_uiTinfo._m_uiT;

        for (unsigned int p = 0; p < n_pts; p++) {
            double base_at_point[bssn::cce::NUM_BASE_FIELDS];
            for (unsigned int f = 0; f < bssn::cce::NUM_BASE_FIELDS; f++) {
                base_at_point[f] = base_buffer_g[f * n_pts + p];
            }
            double deriv_at_point[bssn::cce::NUM_DERIV_DOFS];
            for (unsigned int d = 0; d < bssn::cce::NUM_DERIV_DOFS; d++) {
                deriv_at_point[d] = deriv_buffer_g[d * n_pts + p];
            }
            bssn::cce::bssn_point_to_adm_row(base_at_point, deriv_at_point,
                                            p + 1, row_values);
        }

        const auto& names = bssn::cce::cce_dataset_names();
        for (size_t d = 0; d < names.size(); d++) {
            cce_file->append_row(names[d], row_values[d]);
        }

        // cce_file is a `static` raw pointer, never explicitly `delete`d,
        // so nothing ever calls its destructor (H5Fclose) -- flush after
        // every write so the file stays valid and independently readable
        // no matter how/when the run ends, rather than relying on a clean
        // close that never actually happens. See cceH5Dat.h's flush() doc
        // comment.
        cce_file->flush();
    }
}
#endif  // BSSN_ENABLE_CCE

}  // end of namespace bssn.
