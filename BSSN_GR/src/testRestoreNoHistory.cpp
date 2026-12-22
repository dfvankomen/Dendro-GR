/**
 * @brief A checkpoint without BH history restores, and tracking resumes.
 * Oracle: in a uniform shift beta the punctures move by -beta * dt.
 * Catches a restore that reads the last time of an empty history.
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include "bssnChkptSchema.h"
#include "meshUtils.h"
#include "octUtils.h"
#include "parameters.h"
#ifdef TEST_GPU_CTX
#include "bssnCtxGPU.cuh"
using Ctx = bssn::BSSNCtxGPU;
#else
#include "bssnCtx.h"
using Ctx = bssn::BSSNCtx;
#endif

namespace {

const std::string PREFIX = "testRestoreNoHistory_cp";
const char* HISTORY_KEY  = "DENDRO_BSSN_BH_HISTORY";

constexpr double BETA[3] = {-0.5, 0.25, 0.125};
constexpr double T       = 1.0;
constexpr double DT      = 0.25;
const Point START[2]     = {Point(3.0, 1.0, 2.0), Point(-4.0, 1.0, 2.0)};

int rank                 = 0;
int failures             = 0;

ot::Mesh* newMesh() {
    std::vector<ot::TreeNode> octree;
    createRegularOctree(octree, 3, bssn::BSSN_DIM, m_uiMaxDepth,
                        MPI_COMM_WORLD);
    ot::Mesh* mesh = ot::createMesh(
        octree.data(), octree.size(), bssn::BSSN_ELE_ORDER, MPI_COMM_WORLD, 0,
        ot::SM_TYPE::FDM, bssn::BSSN_DENDRO_GRAIN_SZ);
    mesh->setDomainBounds(Point(bssn::BSSN_GRID_MIN_X, bssn::BSSN_GRID_MIN_Y,
                                bssn::BSSN_GRID_MIN_Z),
                          Point(bssn::BSSN_GRID_MAX_X, bssn::BSSN_GRID_MAX_Y,
                                bssn::BSSN_GRID_MAX_Z));
    return mesh;
}

// a checkpoint is written from the host copy
auto& hostVars(Ctx& ctx) {
#ifdef TEST_GPU_CTX
    return ctx.get_evolution_vars_cpu();
#else
    return ctx.get_evolution_vars();
#endif
}

void withCtx(const std::function<void(Ctx&)>& f) {
    auto* ctx = new Ctx(newMesh());
    f(*ctx);
    ot::Mesh* mesh = ctx->get_mesh();  // a restore replaces the mesh
    delete ctx;
    delete mesh;
}

void writeCheckpoint(Ctx& ctx) {
    DendroScalar* evar[bssn::BSSN_NUM_VARS];
    hostVars(ctx).to_2d(evar);
    const size_t dof = ctx.get_mesh()->getDegOfFreedom();
    for (int d = 0; d < 3; d++)
        std::fill_n(evar[bssn::VAR::U_BETA0 + d], dof, BETA[d]);

    ts::TSInfo ts = ctx.get_ts_info();
    ts._m_uiStep  = 4;
    ts._m_uiT     = T;
    ts._m_uiTh    = DT;
    ctx.set_ts_info(ts);
    ctx.write_checkpt();
}

void editCheckpoint(const std::function<void(json&)>& edit) {
    MPI_Barrier(MPI_COMM_WORLD);
    if (!rank) {
        char name[256];
        chkpt_fname_step(name, sizeof(name), PREFIX, 0);
        json cp;
        std::ifstream(name) >> cp;
        edit(cp);
        std::ofstream(name) << cp << std::endl;
    }
    MPI_Barrier(MPI_COMM_WORLD);
}

// the punctures must have moved for `elapsed` since the checkpoint
void checkMoved(const Ctx& ctx, double elapsed, const char* what) {
    const Point now[2] = {ctx.get_bh0_loc(), ctx.get_bh1_loc()};
    double err         = 0.0;
    for (int bh = 0; bh < 2; bh++) {
        const Point want(START[bh].x() - BETA[0] * elapsed,
                         START[bh].y() - BETA[1] * elapsed,
                         START[bh].z() - BETA[2] * elapsed);
        err = std::max(err, (Point(now[bh]) - want).abs());
    }
    // absolute; interpolating a constant only leaves roundoff
    int bad = err < 1e-12 ? 0 : 1;
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (!bad) return;
    if (!rank)
        std::cout << "FAIL " << what << ": off by " << err << " at elapsed "
                  << elapsed << std::endl;
    failures++;
}

// `age` is how far the checkpointed positions lag the checkpointed time
void checkRestore(double age, const char* what) {
    withCtx([&](Ctx& ctx) {
        if (ctx.restore_checkpt() != 0) {
            std::cout << "FAIL " << what << ": not restored" << std::endl;
            failures++;
            return;
        }
        ctx.evolve_bh_loc();
        checkMoved(ctx, age, what);

        ctx.prepare_for_next_iter();
        ts::TSInfo ts = ctx.get_ts_info();
        ts._m_uiStep += 1;
        ts._m_uiT += DT;
        ctx.set_ts_info(ts);
        ctx.evolve_bh_loc();
        checkMoved(ctx, age + DT, what);
    });
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (argc < 2) {
        if (!rank)
            std::cout << "usage: " << argv[0] << " PARAM_FILE" << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    bssn::readParamFile(argv[1], MPI_COMM_WORLD);
    bssn::BSSN_CHKPT_FILE_PREFIX = PREFIX;
    m_uiMaxDepth                 = bssn::BSSN_MAXDEPTH;
    _InitializeHcurve(bssn::BSSN_DIM);

    withCtx(writeCheckpoint);

    dendro_bh::BHHistory tracked{dendro_bh::BHHistoryConfig{}};
    tracked.append(START[0], START[1], T - DT);
    editCheckpoint([&](json& cp) {
        const char axis[3] = {'X', 'Y', 'Z'};
        for (int bh = 0; bh < 2; bh++) {
            const double x[3] = {START[bh].x(), START[bh].y(), START[bh].z()};
            for (int d = 0; d < 3; d++)
                cp["DENDRO_BH" + std::to_string(bh + 1) + "_" + axis[d]] = x[d];
        }
        cp[HISTORY_KEY] = tracked.encode();
    });
    checkRestore(DT, "history present");

    editCheckpoint([](json& cp) {
        cp[HISTORY_KEY] =
            dendro_bh::BHHistory{dendro_bh::BHHistoryConfig{}}.encode();
    });
    checkRestore(0.0, "history empty");

    editCheckpoint([](json& cp) { cp.erase(HISTORY_KEY); });
    checkRestore(0.0, "history absent");

    if (!rank) {
        for (const auto& f : std::filesystem::directory_iterator("."))
            if (f.path().filename().string().rfind(PREFIX, 0) == 0)
                std::filesystem::remove(f.path());
        std::cout << (failures ? "FAILED" : "PASS")
                  << " testRestoreNoHistory: 3 checkpoints, " << failures
                  << " wrong" << std::endl;
    }
    MPI_Finalize();
    return failures ? 1 : 0;
}
