/**
 * @brief The GPU driver warns about each enabled term its kernels lack.
 * Oracle: the keys set below, and the SSL and CAHD values in q1.par.toml
 * when BSSN_ENABLE_SSL_HD is off.
 * Catches a term that is dropped without a warning, and a false warning.
 */
#include <mpi.h>

#include <iostream>
#include <string>
#include <vector>

#include "grUtils.h"
#include "parameters.h"

namespace {

int failures = 0;

void expect(const char* name, const std::vector<std::string>& want) {
    const std::vector<std::string> got = bssn::gpuIgnoredTerms();
    if (got == want) return;
    failures++;
    std::cout << "FAIL " << name << ": got";
    for (const auto& g : got) std::cout << " [" << g << "]";
    std::cout << std::endl;
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    if (argc < 2) {
        std::cout << "usage: " << argv[0] << " q1.par.toml" << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    bssn::readParamFile(argv[1], MPI_COMM_WORLD);
#ifdef BSSN_ENABLE_SSL_HD
    expect("q1", {});
#else
    expect("q1", {"BSSN_SSL_H = 0.6 (SSL)", "BSSN_CAHD_C = 0.06 (CAHD)"});
#endif

    bssn::BSSN_SSL_H                                        = 0.0;
    bssn::BSSN_CAHD_C                                       = 0.0;
    bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL                  = false;
    bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL_POST_MERGER_ONLY = false;
    expect("none", {});

    bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL = true;
    expect("cako", {"BSSN_KO_SIGMA_SCALE_BY_CONFORMAL = 1 (CAKO)"});

    bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL                  = false;
    bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL_POST_MERGER_ONLY = true;
    expect("cako post-merger",
           {"BSSN_KO_SIGMA_SCALE_BY_CONFORMAL_POST_MERGER_ONLY = 1 (CAKO)"});

    bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL_POST_MERGER_ONLY = false;
    bssn::RIT_ETA_CENTRAL                                   = 1.0;
    bssn::RIT_ETA_WIDTH                                     = 30.0;
    expect("shift damping", {"RIT_ETA_CENTRAL = 1 (kernels use 2)",
                             "RIT_ETA_WIDTH = 30 (kernels use 40)"});

    std::cout << (failures ? "FAILED" : "PASS") << " testGpuIgnoredTerms: 5 "
              << "cases, " << failures << " wrong" << std::endl;
    MPI_Finalize();
    return failures ? 1 : 0;
}
