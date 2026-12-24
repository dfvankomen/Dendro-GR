/**
 * @brief A remesh keeps the evolved fields in every refinement mode.
 * Oracle: a polynomial that interpolation reproduces, set on the owned nodes
 * only: the ghost nodes start as NaN, as stale as a run can make them.
 * Catches a mode that moves the fields to the new mesh without a ghost
 * exchange. Needs at least 2 ranks.
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <limits>
#include <vector>

#include "bssnCtx.h"
#include "meshUtils.h"
#include "octUtils.h"
#include "parameters.h"

namespace {

// one polynomial per variable, in octree coordinates scaled to [0, 1]
void exact(double x, double y, double z, double* v) {
    const double L = (double)(1u << m_uiMaxDepth);
    x /= L, y /= L, z /= L;
    for (unsigned int i = 0; i < bssn::BSSN_NUM_VARS; i++)
        v[i] = 1.0 + (i + 1) * x * x - 2.0 * y * z + 0.1 * i * z;
}

// a level-3 mesh with the polynomial on its owned nodes
bssn::BSSNCtx* newCtx() {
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
    auto* ctx = new bssn::BSSNCtx(mesh);
    if (!mesh->isActive()) return ctx;

    const std::function<void(double, double, double, double*)> f = exact;
    double* want = mesh->createCGVector<double>(f, bssn::BSSN_NUM_VARS);
    DendroScalar* got[bssn::BSSN_NUM_VARS];
    ctx->get_evolution_vars().to_2d(got);
    const size_t dof = mesh->getDegOfFreedom();
    for (unsigned int v = 0; v < bssn::BSSN_NUM_VARS; v++) {
        std::fill_n(got[v], dof, std::numeric_limits<double>::quiet_NaN());
        std::copy(want + v * dof + mesh->getNodeLocalBegin(),
                  want + v * dof + mesh->getNodeLocalEnd(),
                  got[v] + mesh->getNodeLocalBegin());
    }
    delete[] want;
    return ctx;
}

// largest error on the owned nodes, over all ranks; NaN counts as infinite
double error(bssn::BSSNCtx& ctx) {
    double err     = 0.0;
    ot::Mesh* mesh = ctx.get_mesh();
    if (mesh->isActive()) {
        const std::function<void(double, double, double, double*)> f = exact;
        double* want = mesh->createCGVector<double>(f, bssn::BSSN_NUM_VARS);
        DendroScalar* got[bssn::BSSN_NUM_VARS];
        ctx.get_evolution_vars().to_2d(got);
        const size_t dof = mesh->getDegOfFreedom();
        for (unsigned int v = 0; v < bssn::BSSN_NUM_VARS; v++)
            for (size_t n = mesh->getNodeLocalBegin();
                 n < mesh->getNodeLocalEnd(); n++) {
                const double d = std::fabs(got[v][n] - want[v * dof + n]);
                err            = std::max(err, std::isfinite(d) ? d : HUGE_VAL);
            }
        delete[] want;
    }
    MPI_Allreduce(MPI_IN_PLACE, &err, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    return err;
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
    // small enough that every rank keeps elements
    bssn::BSSN_DENDRO_GRAIN_SZ = 10;
    m_uiMaxDepth               = bssn::BSSN_MAXDEPTH;
    _InitializeHcurve(bssn::BSSN_DIM);

    int failures = 0;
    using bssn::RefinementMode;
    for (const auto mode :
         {RefinementMode::WAMR, RefinementMode::EH, RefinementMode::EH_WAMR,
          RefinementMode::BH_LOC, RefinementMode::BH_WAMR}) {
        bssn::BSSN_REFINEMENT_MODE = mode;
        bssn::BSSNCtx* ctx         = newCtx();
        const bool changed         = ctx->is_remesh();
        const DendroIntL before    = ctx->get_mesh()->getNumLocalMeshElements();
        ctx->remesh_and_gridtransfer(bssn::BSSN_DENDRO_GRAIN_SZ,
                                     bssn::BSSN_LOAD_IMB_TOL,
                                     bssn::BSSN_SPLIT_FIX);
        DendroIntL n[2] = {before, ctx->get_mesh()->getNumLocalMeshElements()};
        MPI_Allreduce(MPI_IN_PLACE, n, 2, MPI_LONG_LONG, MPI_SUM, comm);

        const double err = error(*ctx);
        // interpolating a quadratic leaves only roundoff
        const bool ok    = err < 1e-10;
        // a mode that asks for no change moves nothing and tests nothing
        const bool must  = mode == RefinementMode::BH_LOC;
        if (!ok || (must && n[0] == n[1])) failures++;
        if (!rank)
            std::cout << (ok ? "ok   " : "FAIL ") << "mode " << (int)mode
                      << ": remesh " << (changed ? "yes" : "no") << ", " << n[0]
                      << " -> " << n[1] << " elements, error " << err
                      << std::endl;
        ot::Mesh* mesh = ctx->get_mesh();
        delete ctx;
        delete mesh;
    }
    if (!rank)
        std::cout << (failures ? "FAILED" : "PASS")
                  << " testRemeshGhosts: " << failures << " wrong, " << npes
                  << " ranks" << std::endl;
    MPI_Finalize();
    return failures ? 1 : 0;
}
