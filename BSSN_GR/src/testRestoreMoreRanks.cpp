/** @brief A checkpoint from 1 to N ranks restores on N ranks, and the next
 * remesh spreads it over all of them. Needs at least 2 ranks.
 * Oracle: a polynomial that interpolation reproduces, set before the
 * checkpoint. Catches a crash when one rank holds the whole restored mesh, and
 * fields lost on the way. */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include "bssnCtx.h"
#include "meshUtils.h"
#include "octUtils.h"
#include "parameters.h"

namespace {

const std::string PREFIX = "testRestoreMoreRanks_cp";

// one polynomial per variable, in octree coordinates scaled to [0, 1]
void exact(double x, double y, double z, double* v) {
    const double L = (double)(1u << m_uiMaxDepth);
    x /= L, y /= L, z /= L;
    for (unsigned int i = 0; i < bssn::BSSN_NUM_VARS; i++)
        v[i] = 1.0 + (i + 1) * x * x - 2.0 * y * z + 0.1 * i * z;
}
const std::function<void(double, double, double, double*)> exactF = exact;

bssn::BSSNCtx* newCtx(MPI_Comm comm) {
    std::vector<ot::TreeNode> octree;
    createRegularOctree(octree, 3, bssn::BSSN_DIM, m_uiMaxDepth, comm);
    ot::Mesh* mesh = ot::createMesh(
        octree.data(), octree.size(), bssn::BSSN_ELE_ORDER, comm, 0,
        ot::SM_TYPE::FDM, bssn::BSSN_DENDRO_GRAIN_SZ);
    mesh->setDomainBounds(Point(bssn::BSSN_GRID_MIN_X, bssn::BSSN_GRID_MIN_Y,
                                bssn::BSSN_GRID_MIN_Z),
                          Point(bssn::BSSN_GRID_MAX_X, bssn::BSSN_GRID_MAX_Y,
                                bssn::BSSN_GRID_MAX_Z));
    return new bssn::BSSNCtx(mesh);
}

void deleteCtx(bssn::BSSNCtx* ctx) {
    ot::Mesh* mesh = ctx->get_mesh();  // a restore replaces the mesh
    delete ctx;
    delete mesh;
}

void writeCheckpoint(MPI_Comm comm) {
    bssn::BSSNCtx* ctx   = newCtx(comm);
    const ot::Mesh* mesh = ctx->get_mesh();
    const size_t n       = mesh->getDegOfFreedom() * bssn::BSSN_NUM_VARS;
    double* want = mesh->createCGVector<double>(exactF, bssn::BSSN_NUM_VARS);
    std::copy_n(want, n, ctx->get_evolution_vars().get_vec_ptr());
    delete[] want;
    ctx->write_checkpt();
    deleteCtx(ctx);
}

// largest error on the owned nodes, over all ranks; NaN counts as infinite
double error(bssn::BSSNCtx& ctx) {
    double err           = 0.0;
    const ot::Mesh* mesh = ctx.get_mesh();
    if (mesh->isActive()) {
        double* want =
            mesh->createCGVector<double>(exactF, bssn::BSSN_NUM_VARS);
        const double* got = ctx.get_evolution_vars().get_vec_ptr();
        const size_t dof  = mesh->getDegOfFreedom();
        for (unsigned int v = 0; v < bssn::BSSN_NUM_VARS; v++)
            for (size_t n = v * dof + mesh->getNodeLocalBegin();
                 n < v * dof + mesh->getNodeLocalEnd(); n++) {
                const double d = std::fabs(got[n] - want[n]);
                err            = std::max(err, std::isfinite(d) ? d : HUGE_VAL);
            }
        delete[] want;
    }
    MPI_Allreduce(MPI_IN_PLACE, &err, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    return err;
}

int activeRanks(bssn::BSSNCtx& ctx) {
    int n = ctx.get_mesh()->isActive();
    MPI_Allreduce(MPI_IN_PLACE, &n, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    return n;
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    MPI_Comm comm = MPI_COMM_WORLD;
    int rank, npes;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &npes);
    if (argc < 2 || npes < 2) {
        if (!rank)
            std::cout << "usage: mpirun -np N " << argv[0]
                      << " PARAM_FILE, with N of 2 or more" << std::endl;
        MPI_Abort(comm, 1);
    }
    bssn::readParamFile(argv[1], comm);
    bssn::BSSN_CHKPT_FILE_PREFIX = PREFIX;
    // refines at the holes, so the remesh has something to do
    bssn::BSSN_REFINEMENT_MODE   = bssn::RefinementMode::BH_LOC;
    // small enough that every rank keeps elements
    bssn::BSSN_DENDRO_GRAIN_SZ   = 10;
    m_uiMaxDepth                 = bssn::BSSN_MAXDEPTH;
    _InitializeHcurve(bssn::BSSN_DIM);

    int failures = 0;
    for (int writers = 1; writers <= npes; writers++) {
        MPI_Comm part;
        MPI_Comm_split(comm, rank < writers, rank, &part);
        if (rank < writers) writeCheckpoint(part);
        MPI_Comm_free(&part);
        MPI_Barrier(comm);

        bssn::BSSNCtx* ctx     = newCtx(comm);
        const int notRestored  = ctx->restore_checkpt();
        const int restoredOn   = activeRanks(*ctx);
        const double restored  = error(*ctx);
        ctx->is_remesh();
        ctx->remesh_and_gridtransfer(bssn::BSSN_DENDRO_GRAIN_SZ,
                                     bssn::BSSN_LOAD_IMB_TOL,
                                     bssn::BSSN_SPLIT_FIX);
        const int remeshedOn  = activeRanks(*ctx);
        const double remeshed = error(*ctx);
        deleteCtx(ctx);

        // the file holds every bit; interpolating a quadratic leaves roundoff
        const bool ok = !notRestored && restoredOn == writers &&
                        restored == 0.0 && remeshedOn == npes &&
                        remeshed < 1e-10;
        if (!ok) failures++;
        if (!rank)
            std::cout << (ok ? "ok   " : "FAIL ") << writers << " -> " << npes
                      << " ranks: restored on " << restoredOn << ", error "
                      << restored << "; remeshed on " << remeshedOn
                      << ", error " << remeshed << std::endl;
    }
    if (!rank) {
        for (const auto& f : std::filesystem::directory_iterator("."))
            if (f.path().filename().string().rfind(PREFIX, 0) == 0)
                std::filesystem::remove(f.path());
        std::cout << (failures ? "FAILED" : "PASS")
                  << " testRestoreMoreRanks: " << failures << " wrong of "
                  << npes << std::endl;
    }
    MPI_Finalize();
    return failures ? 1 : 0;
}
