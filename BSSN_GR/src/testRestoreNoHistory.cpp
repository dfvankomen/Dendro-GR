/** @brief A restored run tracks the punctures as if it had never stopped, also
 * from a checkpoint without BH history or with an older history format.
 * Oracles: in a uniform shift beta the punctures move by -beta * dt, and a run
 * that never stopped. Catches lost motion and wrong or repeated history. */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "bssnChkptSchema.h"
#include "grUtils.h"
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
constexpr double BETA_LATER[3] = {-0.25, 0.5, -0.125};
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

// a run arriving at `step` with a uniform shift
void setState(Ctx& ctx, unsigned int step, double t, const double* beta) {
    DendroScalar* evar[bssn::BSSN_NUM_VARS];
    hostVars(ctx).to_2d(evar);
    const size_t dof = ctx.get_mesh()->getDegOfFreedom();
    for (int d = 0; d < 3; d++)
        std::fill_n(evar[bssn::VAR::U_BETA0 + d], dof, beta[d]);

    ts::TSInfo ts = ctx.get_ts_info();
    ts._m_uiStep  = step;
    ts._m_uiT     = t;
    ts._m_uiTh    = DT;
    ctx.set_ts_info(ts);
    ctx.prepare_for_next_iter();
}

// the next tracking step comes three steps after the checkpoint, as in a GPU
// run that tracks only at its wave output
void trackLater(Ctx& ctx) {
    setState(ctx, 7, T + 3 * DT, BETA_LATER);
    ctx.evolve_bh_loc();
}

Point neverStopped[2];

void writeCheckpointAndGoOn(Ctx& ctx) {
    setState(ctx, 0, 0.0, BETA);
    ctx.evolve_bh_loc();
    setState(ctx, 4, T, BETA);
    ctx.evolve_bh_loc();
    ctx.write_checkpt();
    trackLater(ctx);
    neverStopped[0] = ctx.get_bh0_loc();
    neverStopped[1] = ctx.get_bh1_loc();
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

void checkAt(const Ctx& ctx, const Point (&want)[2], const char* what) {
    // absolute; interpolating a constant only leaves roundoff
    const double err = std::max((Point(ctx.get_bh0_loc()) - want[0]).abs(),
                                (Point(ctx.get_bh1_loc()) - want[1]).abs());
    int bad          = err < 1e-12 ? 0 : 1;
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (!bad) return;
    if (!rank)
        std::cout << "FAIL " << what << ": off by " << err << std::endl;
    failures++;
}

// the punctures must have moved for `elapsed` since the checkpoint
void checkMoved(const Ctx& ctx, double elapsed, const char* what) {
    Point want[2];
    for (int bh = 0; bh < 2; bh++)
        want[bh] = Point(START[bh].x() - BETA[0] * elapsed,
                         START[bh].y() - BETA[1] * elapsed,
                         START[bh].z() - BETA[2] * elapsed);
    checkAt(ctx, want, what);
}

// one entry per time, each body on its own line; it was at START at time `t0`
void checkHistory(const Ctx& ctx, double t0, const char* what) {
    const auto& times = ctx.get_bh_history().times();
    const auto& track = ctx.get_bh_history().body_locations();
    bool ok           = !times.empty();
    for (size_t n = 0; n < times.size(); n++) {
        if (n > 0) ok = ok && times[n] > times[n - 1];
        for (int bh = 0; bh < 2; bh++) {
            const Point want(START[bh].x() - BETA[0] * (times[n] - t0),
                             START[bh].y() - BETA[1] * (times[n] - t0),
                             START[bh].z() - BETA[2] * (times[n] - t0));
            ok = ok && (Point(track[bh][n]) - want).abs() < 1e-12;
        }
    }
    int bad = !ok;
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (!bad) return;
    if (!rank) std::cout << "FAIL " << what << ": wrong history" << std::endl;
    failures++;
}

bool restore(Ctx& ctx, const char* what) {
    if (ctx.restore_checkpt() == 0) return true;
    std::cout << "FAIL " << what << ": not restored" << std::endl;
    failures++;
    return false;
}

void checkNeverStopped(const char* what) {
    withCtx([&](Ctx& ctx) {
        if (!restore(ctx, what)) return;
        trackLater(ctx);
        checkAt(ctx, neverStopped, what);
    });
}

// `age` is how far the checkpointed positions lag the checkpointed time
void checkRestore(double age, const char* what) {
    withCtx([&](Ctx& ctx) {
        if (!restore(ctx, what)) return;
        ctx.evolve_bh_loc();
        checkMoved(ctx, age, what);

        // the GPU driver can take the copy of this step up an iteration later
        ctx.prepare_for_next_iter();
        ctx.evolve_bh_loc();
        checkMoved(ctx, age, what);

        ctx.prepare_for_next_iter();
        ts::TSInfo ts = ctx.get_ts_info();
        ts._m_uiStep += 1;
        ts._m_uiT += DT;
        ctx.set_ts_info(ts);
        ctx.evolve_bh_loc();
        checkMoved(ctx, age + DT, what);
        checkHistory(ctx, T - age, what);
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

    withCtx(writeCheckpointAndGoOn);
    checkNeverStopped("as written");

    editCheckpoint([](json& cp) { cp.erase(HISTORY_KEY); });
    checkNeverStopped("no history");

    editCheckpoint([](json& cp) { cp["DENDRO_BH_VEL_VALID"] = false; });
    checkNeverStopped("no history, no velocity");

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
        cp.erase(HISTORY_KEY);
        std::tie(cp["DENDRO_BSSN_BH_LOC_B1"], cp["DENDRO_BSSN_BH_LOC_B2"],
                 cp["DENDRO_BSSN_BH_LOC_T"]) =
            bssn::encode_bh_locs({{START[0], START[1]}}, {T - DT});
    });
    checkRestore(DT, "older base91 history");

    editCheckpoint([](json& cp) {
        json pair;
        for (int bh = 0; bh < 2; bh++)
            pair["bh" + std::to_string(bh + 1)] = {{"x", START[bh].x()},
                                                   {"y", START[bh].y()},
                                                   {"z", START[bh].z()}};
        for (const char* key : {"DENDRO_BSSN_BH_LOC_B1", "DENDRO_BSSN_BH_LOC_B2",
                                "DENDRO_BSSN_BH_LOC_T"})
            cp.erase(key);
        cp["DENDRO_BSSN_BH_LOC_HISTORY"] = json::array({pair});
        cp["DENDRO_BSSN_BH_LOC_TIMES"]   = {T - DT};
    });
    checkRestore(DT, "oldest per-pair history");

    editCheckpoint([](json& cp) {
        cp.erase("DENDRO_BSSN_BH_LOC_HISTORY");
        cp.erase("DENDRO_BSSN_BH_LOC_TIMES");
        cp[HISTORY_KEY] =
            dendro_bh::BHHistory{dendro_bh::BHHistoryConfig{}}.encode();
    });
    checkRestore(0.0, "history empty");

    editCheckpoint([](json& cp) { cp.erase(HISTORY_KEY); });
    checkRestore(0.0, "history absent");

    bssn::BSSN_RK_TIME_BEGIN = 5.0;
    withCtx([](Ctx& ctx) {
        if (ctx.get_ts_info()._m_uiT == 5.0) return;
        if (!rank)
            std::cout << "FAIL a new run starts at t = "
                      << ctx.get_ts_info()._m_uiT << ", not at 5" << std::endl;
        failures++;
    });

    if (!rank) {
        for (const auto& f : std::filesystem::directory_iterator("."))
            if (f.path().filename().string().rfind(PREFIX, 0) == 0)
                std::filesystem::remove(f.path());
        std::cout << (failures ? "FAILED" : "PASS")
                  << " testRestoreNoHistory: 8 checkpoints, " << failures
                  << " wrong" << std::endl;
    }
    MPI_Finalize();
    return failures ? 1 : 0;
}
