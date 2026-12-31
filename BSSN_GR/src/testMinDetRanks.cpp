/** @brief MIN_DET_GT covers one write window, whichever ranks are active.
 * Oracle: gt = diag(d, 1, 1) has det d. Needs 2 or more ranks,
 * and 3 or more to test a rank that goes idle.
 * Catches a rank that was idle at a write and reports an old minimum when it
 * joins again, and a minimum lost with a rank that goes idle. */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "bssnCtx.h"
#include "grUtils.h"
#include "meshUtils.h"
#include "octUtils.h"
#include "parameters.h"

namespace {

const std::string PREFIX = "testMinDetRanks_out";

int rank                 = 0;
int failures             = 0;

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

// one enforcement of flat space with det(gt) = det on this rank's nodes
void enforce(bssn::BSSNCtx& ctx, double det) {
    if (!ctx.get_mesh()->isActive()) return;
    DendroScalar* evar[bssn::BSSN_NUM_VARS];
    ctx.get_evolution_vars().to_2d(evar);
    const size_t dof = ctx.get_mesh()->getDegOfFreedom();
    for (unsigned int v = 0; v < bssn::BSSN_NUM_VARS; v++)
        std::fill_n(evar[v], dof, 0.0);
    for (auto v : {bssn::VAR::U_ALPHA, bssn::VAR::U_CHI, bssn::VAR::U_SYMGT3,
                   bssn::VAR::U_SYMGT5})
        std::fill_n(evar[v], dof, 1.0);
    std::fill_n(evar[bssn::VAR::U_SYMGT0], dof, det);
    ctx.post_timestep(ctx.get_evolution_vars());
}

// remesh as the solver does; a large grain size leaves two ranks active
void remesh(bssn::BSSNCtx& ctx, unsigned int grainSz, int wantActive) {
    ctx.is_remesh();
    ctx.remesh_and_gridtransfer(grainSz, bssn::BSSN_LOAD_IMB_TOL,
                                bssn::BSSN_SPLIT_FIX);
    bssn::deallocate_bssn_deriv_workspace();
    bssn::allocate_bssn_deriv_workspace(ctx.get_mesh(), 1);
    ctx.reinit_derivs_pool();

    int active = ctx.get_mesh()->isActive();
    MPI_Allreduce(MPI_IN_PLACE, &active, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (active == wantActive) return;
    if (!rank)
        std::cout << "FAIL remesh: " << active << " ranks active, expected "
                  << wantActive << std::endl;
    failures++;
}

// write a line; MIN_DET_GT is its seventh column
void checkWrite(bssn::BSSNCtx& ctx, double want, const char* what) {
    ctx.extract_constraints();
    if (rank) return;
    std::ifstream in(PREFIX + "_Constraints.dat");
    std::string line, last, col;
    while (std::getline(in, line)) last = line;
    std::istringstream cols(last);
    for (int i = 0; i < 7; i++) cols >> col;
    const double got = std::strtod(col.c_str(), nullptr);
    const bool ok = got == want || (std::isnan(got) && std::isnan(want));
    if (!ok) failures++;
    std::cout << (ok ? "ok   " : "FAIL ") << what << ": MIN_DET_GT " << got
              << ", expected " << want << std::endl;
}

void removeFiles() {
    MPI_Barrier(MPI_COMM_WORLD);
    if (!rank) {
        std::vector<std::filesystem::path> mine;
        for (const auto& f : std::filesystem::directory_iterator("."))
            if (f.path().filename().string().rfind(PREFIX + "_", 0) == 0)
                mine.push_back(f.path());
        for (const auto& f : mine) std::filesystem::remove(f);
    }
    MPI_Barrier(MPI_COMM_WORLD);
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    MPI_Comm comm = MPI_COMM_WORLD;
    int npes;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &npes);
    if (argc < 2 || npes < 2) {
        if (!rank)
            std::cout << "usage: mpirun -np N " << argv[0]
                      << " PARAM_FILE, with N of 2 or more" << std::endl;
        MPI_Abort(comm, 1);
    }
    bssn::readParamFile(argv[1], comm);
    bssn::BSSN_CHKPT_FILE_PREFIX   = PREFIX + "_cp";
    bssn::BSSN_PROFILE_FILE_PREFIX = PREFIX;
    // refines at the holes, so the remesh has something to do
    bssn::BSSN_REFINEMENT_MODE     = bssn::RefinementMode::BH_LOC;
    m_uiMaxDepth                   = bssn::BSSN_MAXDEPTH;
    _InitializeHcurve(bssn::BSSN_DIM);
    removeFiles();

    const unsigned int allRanks = 10;       // elements per rank: all active
    const unsigned int fewRanks = 1000000;  // a remesh keeps at least two
    bssn::BSSN_DENDRO_GRAIN_SZ  = allRanks;

    // one rank enforces and checkpoints before its write
    MPI_Comm part;
    MPI_Comm_split(comm, rank == 0, rank, &part);
    if (!rank) {
        bssn::BSSNCtx* writer = newCtx(part);
        enforce(*writer, 0.5);
        writer->write_checkpt();
        deleteCtx(writer);
    }
    MPI_Comm_free(&part);
    MPI_Barrier(comm);

    bssn::BSSNCtx* ctx = newCtx(comm);
    if (ctx->restore_checkpt()) MPI_Abort(comm, 1);
    checkWrite(*ctx, 0.5, "restored on one rank");

    remesh(*ctx, allRanks, npes);
    enforce(*ctx, 0.75);
    checkWrite(*ctx, 0.75, "idle ranks join after a restore");

    if (npes > 2) {
        const bool goesIdle = !isRankSelected(npes, rank, 2);
        enforce(*ctx, goesIdle ? 0.25 : 0.75);
        remesh(*ctx, fewRanks, 2);
        checkWrite(*ctx, 0.25, "the ranks with the minimum go idle");

        remesh(*ctx, allRanks, npes);
        enforce(*ctx, 0.75);
        checkWrite(*ctx, 0.75, "they join again");
    }

    checkWrite(*ctx, std::numeric_limits<double>::quiet_NaN(),
               "nothing enforced since");
    deleteCtx(ctx);

    MPI_Bcast(&failures, 1, MPI_INT, 0, comm);
    if (!rank)
        std::cout << (failures ? "FAILED" : "PASS") << " testMinDetRanks: "
                  << failures << " wrong, " << npes << " ranks" << std::endl;
    removeFiles();
    MPI_Finalize();
    return failures ? 1 : 0;
}
