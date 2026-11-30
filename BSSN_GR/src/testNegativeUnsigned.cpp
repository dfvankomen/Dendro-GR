/**
 * @brief A negative value for an unsigned par key is an error naming the key.
 * Oracle: the par file given, which must read, with one value changed.
 * Catches a negative value that wraps to a huge unsigned one.
 */
#include <mpi.h>

#include <cstdio>
#include <exception>
#include <fstream>
#include <iostream>
#include <string>
#include <toml.hpp>

#include "parameters.h"

namespace {

// Reads the par file with `key` set to `value`; returns the error, or "".
std::string readWith(const char* par, const char* key, std::int64_t value) {
    const char* changed = "testNegativeUnsigned.toml";
    toml::value root    = toml::parse(par);
    // a fresh value: assigning an integer keeps the old `5_000` format
    root[key]           = toml::value(value);
    std::ofstream(changed) << root;

    std::string error;
    try {
        bssn::readParamTOMLFile(changed, MPI_COMM_WORLD);
    } catch (const std::exception& e) {
        error = e.what();
    }
    std::remove(changed);
    return error;
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    if (argc < 2) {
        std::cout << "usage: " << argv[0] << " PARAM_FILE" << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    const char* key = "BSSN_CHECKPT_FREQ";
    int wrong       = 0;

    // 0 turns a frequency off, so it must still read
    for (const std::int64_t ok : {5000, 0}) {
        const std::string error = readWith(argv[1], key, ok);
        if (!error.empty() || bssn::BSSN_CHECKPT_FREQ != ok) {
            std::cout << "FAIL " << key << " = " << ok << ": " << error
                      << std::endl;
            wrong++;
        }
    }

    const std::string error = readWith(argv[1], key, -1);
    if (error.find(key) == std::string::npos ||
        error.find("must not be negative") == std::string::npos) {
        std::cout << "FAIL " << key << " = -1 was read as "
                  << bssn::BSSN_CHECKPT_FREQ << ", error: \"" << error << "\""
                  << std::endl;
        wrong++;
    }

    std::cout << (wrong ? "FAILED" : "PASS")
              << " testNegativeUnsigned: 3 values, " << wrong << " wrong"
              << std::endl;
    MPI_Finalize();
    return wrong ? 1 : 0;
}
