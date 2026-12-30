/**
 * @brief GPU and CPU start from the same mesh in every refinement mode.
 * Oracle: the element and node counts of BSSNCtx::initialize().
 * Catches a GPU that ignores BSSN_USE_SET_REF_MODE_FOR_INITIAL_CONVERGE.
 */
#include <mpi.h>

#include <iostream>

#include "bssnCtxGPU.cuh"
#include "parameters.h"
#include "testInitGridRefMode.h"

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (argc < 2) {
        if (!rank)
            std::cout << "usage: " << argv[0] << " PARAM_FILE" << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    bssn::readParamFile(argv[1], MPI_COMM_WORLD);
    // puncture data: the CPU context frees the TwoPunctures solution after use
    bssn::BSSN_ID_TYPE                  = 1;
    bssn::BSSN_RESTORE_SOLVER           = false;
    // small enough for one laptop GPU
    bssn::BSSN_MAXDEPTH                 = 7;
    bssn::BSSN_BH1_MAX_LEV              = 7;
    bssn::BSSN_BH2_MAX_LEV              = 7;
    bssn::BSSN_INIT_GRID_ITER           = 10;
    m_uiMaxDepth                        = bssn::BSSN_MAXDEPTH;
    // the punctures ask for more than the wavelets do
    bssn::BSSN_BH1_AMR_R                = 10.0;
    bssn::BSSN_BH2_AMR_R                = 10.0;
    bssn::BSSN_USE_WAVELET_TOL_FUNCTION = 0;
    bssn::BSSN_WAVELET_TOL              = 0.03;
    // readParamFile() set the octree extent from the par file's depth
    for (double& extent : bssn::BSSN_OCTREE_MAX) extent = 1u << m_uiMaxDepth;
    _InitializeHcurve(bssn::BSSN_DIM);

    int failures = 0;
    using bssn::RefinementMode;
    for (const auto mode :
         {RefinementMode::WAMR, RefinementMode::EH, RefinementMode::EH_WAMR,
          RefinementMode::BH_LOC, RefinementMode::BH_WAMR}) {
        bssn::BSSN_REFINEMENT_MODE = mode;
        Counts cpu[2], gpu[2];
        for (const bool key : {false, true}) {
            bssn::BSSN_USE_SET_REF_MODE_FOR_INITIAL_CONVERGE = key;
            cpu[key]                                         = initialGridCpu();
            gpu[key]      = initialGrid<bssn::BSSNCtxGPU>();
            const bool ok = cpu[key] == gpu[key];
            if (!ok) failures++;
            if (!rank)
                std::cout << (ok ? "ok   " : "FAIL ") << "mode " << (int)mode
                          << ", key " << key << ": CPU " << cpu[key] << "; GPU "
                          << gpu[key] << std::endl;
        }
        // where both rules give one mesh, an ignored key would pass unseen
        const bool punctures =
            mode == RefinementMode::BH_LOC || mode == RefinementMode::BH_WAMR;
        if (punctures && cpu[0] == cpu[1]) {
            failures++;
            if (!rank)
                std::cout << "FAIL mode " << (int)mode
                          << ": the key does not change the CPU mesh"
                          << std::endl;
        }
    }
    if (!rank)
        std::cout << (failures ? "FAILED" : "PASS")
                  << " testInitGridRefMode: " << failures << " wrong"
                  << std::endl;
    MPI_Finalize();
    return failures ? 1 : 0;
}
