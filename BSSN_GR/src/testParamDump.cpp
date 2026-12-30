/**
 * @brief The parameter dump must read back to the values it was written from.
 * Oracle: the values set below, all different from the compiled defaults.
 * Catches a run parameter missing from writeParamTOMLFile, and a log file name
 * that gains a second time stamp when the dump is read back.
 */
#include <mpi.h>

#include <cstdio>
#include <cstring>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>

#include "grUtils.h"
#include "parameters.h"

namespace {

int failures = 0;

// Sets `var` to a non-default value, and checks it after the round trip.
template <typename T>
struct Entry {
    const char* key;
    T& var;
    T value;
    T initial;

    Entry(const char* k, T& v, T val) : key(k), var(v), value(val), initial(v) {
        var = value;
    }
    void reset() { var = initial; }
    void check() const {
        if (var != value || value == initial) {
            std::cout << "FAIL " << key << std::endl;
            failures++;
        }
    }
};

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    if (argc < 2) {
        std::cout << "usage: " << argv[0] << " PARAM_FILE" << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    bssn::readParamFile(argv[1], MPI_COMM_WORLD);

    using Str   = std::string;
    using Reals = std::vector<double>;
    using Inds  = std::vector<unsigned int>;

    auto entries = std::make_tuple(
        Entry<double>("BSSN_NOISE_AMP", bssn::BSSN_NOISE_AMP, 0.125),
        Entry<Str>("BSSN_CAHD_FORM", bssn::BSSN_CAHD_FORM, "etienne"),
        Entry<double>("BSSN_CAHD_ETIENNE_C", bssn::BSSN_CAHD_ETIENNE_C, 0.25),
        Entry<bool>("BSSN_BLOCKS_MIRROR_Z", bssn::BSSN_BLOCKS_MIRROR_Z, true),
        Entry<Str>("BSSN_HYBRID_RHS_SCHEDULE", bssn::BSSN_HYBRID_RHS_SCHEDULE,
                   "static,4"),
        Entry<bool>("BSSN_RK_UPDATE_IN_RHS", bssn::BSSN_RK_UPDATE_IN_RHS,
                    true),
        Entry<int>("BSSN_POST_MERGER_LEVEL_OFFSET",
                   bssn::BSSN_POST_MERGER_LEVEL_OFFSET, -1),
        Entry<Inds>("BSSN_TERMINAL_OUTPUT_EVOL_INDICES",
                    bssn::BSSN_TERMINAL_OUTPUT_EVOL_INDICES, Inds{0, 7}),
        Entry<Inds>("BSSN_TERMINAL_OUTPUT_CONST_INDICES",
                    bssn::BSSN_TERMINAL_OUTPUT_CONST_INDICES, Inds{1})
#ifdef DENDRO_USE_NEW_DERIVS
            ,
        Entry<Str>("BSSN_DERIVTYPE_FIRST", bssn::BSSN_DERIVTYPE_FIRST, "JTT6"),
        Entry<Str>("BSSN_DERIVTYPE_SECOND", bssn::BSSN_DERIVTYPE_SECOND,
                   "JTT6"),
        Entry<Str>("BSSN_DERIV_POSTRHS_FILTER",
                   bssn::BSSN_DERIV_POSTRHS_FILTER, "KO2Simd"),
        Entry<Reals>("BSSN_DERIV_FIRST_COEFFS", bssn::BSSN_DERIV_FIRST_COEFFS,
                     Reals{0.5, 0.25}),
        Entry<Reals>("BSSN_DERIV_SECOND_COEFFS",
                     bssn::BSSN_DERIV_SECOND_COEFFS, Reals{0.75}),
        Entry<unsigned int>("BSSN_DERIV_FIRST_MATID",
                            bssn::BSSN_DERIV_FIRST_MATID, 2),
        Entry<unsigned int>("BSSN_DERIV_SECOND_MATID",
                            bssn::BSSN_DERIV_SECOND_MATID, 3),
        Entry<Str>("BSSN_DERIV_INMATFILT_FIRST",
                   bssn::BSSN_DERIV_INMATFILT_FIRST, "filterA"),
        Entry<Str>("BSSN_DERIV_INMATFILT_SECOND",
                   bssn::BSSN_DERIV_INMATFILT_SECOND, "filterB"),
        Entry<Reals>("BSSN_DERIV_INMATFILT_FIRST_COEFFS",
                     bssn::BSSN_DERIV_INMATFILT_FIRST_COEFFS, Reals{0.375}),
        Entry<Reals>("BSSN_DERIV_INMATFILT_SECOND_COEFFS",
                     bssn::BSSN_DERIV_INMATFILT_SECOND_COEFFS, Reals{0.625}),
        Entry<unsigned int>("BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS",
                            bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS, 5),
        Entry<double>("BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS",
                      bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS, 0.375),
        Entry<bool>("BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT",
                    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT, true),
        Entry<double>("BSSN_DERIV_PUNCTURE_CORE_POINTS",
                      bssn::BSSN_DERIV_PUNCTURE_CORE_POINTS, 30.5),
        Entry<double>("BSSN_DERIV_PUNCTURE_RAMP_POINTS",
                      bssn::BSSN_DERIV_PUNCTURE_RAMP_POINTS, 24.5),
        Entry<bool>("BSSN_ZIP_AVERAGE", bssn::BSSN_ZIP_AVERAGE, true),
        Entry<Str>("BSSN_DERIV_PUNCTURE_FALLBACK_FIRST",
                   bssn::BSSN_DERIV_PUNCTURE_FALLBACK_FIRST, "E4"),
        Entry<Str>("BSSN_DERIV_PUNCTURE_FALLBACK_SECOND",
                   bssn::BSSN_DERIV_PUNCTURE_FALLBACK_SECOND, "E4"),
        Entry<bool>("BSSN_DERIV_BDY_EXPLICIT_SECOND",
                    bssn::BSSN_DERIV_BDY_EXPLICIT_SECOND, true)
#endif
    );

    const std::string log = bssn::DENDRO_LOG_FILE;

    const char* dump = "testParamDump.toml";
    bssn::writeParamTOMLFile(dump, MPI_COMM_WORLD);

    std::apply([](auto&... e) { (e.reset(), ...); }, entries);
    bssn::readParamFile(dump, MPI_COMM_WORLD);
    std::apply([](const auto&... e) { (e.check(), ...); }, entries);
    std::remove(dump);

    // the reader hands the block rule to dendrolib
    if (!octree2BlockMirrorZ()) {
        std::cout << "FAIL BSSN_BLOCKS_MIRROR_Z not set in dendrolib"
                  << std::endl;
        failures++;
    }

    // the reader stamps the name each time, so only the stamps may differ
    const std::string& logBack = bssn::DENDRO_LOG_FILE;
    const size_t nameLen = log.size() - std::strlen("_YYYY-MM-DD_HH-MM-SS.log");
    if (logBack.size() != log.size() ||
        logBack.compare(0, nameLen, log, 0, nameLen)) {
        std::cout << "FAIL DENDRO_LOG_FILE " << log << " read back as "
                  << logBack << std::endl;
        failures++;
    }

    std::cout << (failures ? "FAILED" : "PASS") << " testParamDump: "
              << std::tuple_size<decltype(entries)>::value + 1 << " keys, "
              << failures << " lost" << std::endl;
    MPI_Finalize();
    return failures ? 1 : 0;
}
