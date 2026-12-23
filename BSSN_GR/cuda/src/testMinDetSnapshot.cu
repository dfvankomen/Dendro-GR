/**
 * @brief MIN_DET_GT of a GW write covers the steps up to the copied state.
 * Oracle: gt = diag(0.5, 1, 1) has det 0.5, enforced after the copy is issued.
 * Catches a write that reads the accumulator after later steps have run.
 */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "bssnCtxGPU.cuh"
#include "derivs.h"
#include "grUtils.h"
#include "meshUtils.h"
#include "octUtils.h"
#include "parameters.h"

namespace {

const std::string PREFIX = "testMinDetSnapshot";
constexpr double DET     = 0.5;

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

// flat space, except that det(gt) = DET
void setFields(bssn::BSSNCtxGPU& ctx) {
    DendroScalar* evar[bssn::BSSN_NUM_VARS];
    ctx.get_evolution_vars_cpu().to_2d(evar);
    const size_t dof = ctx.get_mesh()->getDegOfFreedom();
    for (unsigned int v = 0; v < bssn::BSSN_NUM_VARS; v++)
        std::fill_n(evar[v], dof, 0.0);
    for (auto v : {bssn::VAR::U_ALPHA, bssn::VAR::U_CHI, bssn::VAR::U_SYMGT3,
                   bssn::VAR::U_SYMGT5})
        std::fill_n(evar[v], dof, 1.0);
    std::fill_n(evar[bssn::VAR::U_SYMGT0], dof, DET);
    ctx.host_to_device_sync(ctx.get_mesh());
}

// MIN_DET_GT is the seventh column of the last line
double lastMinDet() {
    std::ifstream in(PREFIX + "_Constraints.dat");
    std::string line, last;
    while (std::getline(in, line)) last = line;
    std::istringstream cols(last);
    std::string col;
    for (int i = 0; i < 7; i++) cols >> col;
    return std::stod(col);
}

void check(double want, const char* what) {
    if (rank) return;
    const double got = lastMinDet();
    if (got == want || (std::isnan(got) && std::isnan(want))) return;
    std::cout << "FAIL " << what << ": MIN_DET_GT " << got << ", expected "
              << want << std::endl;
    failures++;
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
    bssn::BSSN_PROFILE_FILE_PREFIX = PREFIX;
    bssn::BSSN_IO_OUTPUT_FREQ      = 0;
    m_uiMaxDepth                   = bssn::BSSN_MAXDEPTH;
    _InitializeHcurve(bssn::BSSN_DIM);

    ot::Mesh* mesh = newMesh();
    auto* ctx      = new bssn::BSSNCtxGPU(mesh);
    // initialize() would do these; the constraints need them
    bssn::allocate_bssn_deriv_workspace(mesh, 1);
    set_appropriate_derivs(bssn::BSSN_PADDING_WIDTH);
    setFields(*ctx);

    cudaStream_t s_gw;
    cudaStreamCreate(&s_gw);
    const auto issue = [&] { ctx->device_to_host_async(s_gw); };
    const auto write = [&] {
        cudaStreamSynchronize(s_gw);
        ctx->write_vtu();
    };

    issue();
    ctx->post_timestep(ctx->get_evolution_vars());
    write();
    check(std::nan(""), "enforced after the copy");

    issue();
    write();
    check(DET, "enforced before the copy");

    write();
    check(std::nan(""), "written again without a new copy");

    // the second copy finds an empty window, the first one still counts
    setFields(*ctx);
    ctx->post_timestep(ctx->get_evolution_vars());
    issue();
    issue();
    write();
    check(DET, "copied twice before the write");

    cudaStreamDestroy(s_gw);
    bssn::deallocate_bssn_deriv_workspace();
    delete ctx;
    delete mesh;

    if (!rank) {
        for (const auto& f : std::filesystem::directory_iterator("."))
            if (f.path().filename().string().rfind(PREFIX + "_", 0) == 0)
                std::filesystem::remove(f.path());
        std::cout << (failures ? "FAILED" : "PASS")
                  << " testMinDetSnapshot: 4 writes, " << failures << " wrong"
                  << std::endl;
    }
    MPI_Bcast(&failures, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Finalize();
    return failures ? 1 : 0;
}
