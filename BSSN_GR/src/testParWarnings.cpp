/**
 * @brief What the par reader says about keys that do not do what they ask for.
 * Oracle: the par file given, which must read, with the changes listed below.
 * Catches a gauge key the evolution ignores or an unknown key that is not
 * reported, a false report, and a constraint damping form that is not applied.
 */
#include <mpi.h>

#include <cstdio>
#include <exception>
#include <fstream>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <toml.hpp>
#include <vector>

#include "parameters.h"

namespace {

int checks = 0, failures = 0;

void check(const std::string& what, bool ok, const std::string& got = "") {
    checks++;
    if (ok) return;
    failures++;
    std::cout << "FAIL " << what << (got.empty() ? "" : ": got ") << got
              << std::endl;
}

using Change = std::function<void(toml::value&)>;

struct Result {
    std::string log, error;
    // times `key` is listed in a warning
    int listed(const std::string& key) const {
        const std::string item = "\t -- " + key;
        int n                  = 0;
        for (size_t at = log.find(item); at != std::string::npos;
             at        = log.find(item, at + 1)) {
            const size_t end = at + item.size();
            n += end == log.size() || log[end] == '\n' || log[end] == ' ';
        }
        return n;
    }
};

// Reads the par file after `change`. The keys a par file may leave out start
// from their compiled defaults.
Result readWith(const char* par, const Change& change) {
    const char* changed       = "testParWarnings.toml";
    bssn::BSSN_CAHD_FORM      = "";
    bssn::BSSN_CAHD_ETIENNE_C = -1.0;
    bssn::RIT_ETA_CENTRAL     = 2.0;
    bssn::RIT_ETA_OUTER       = 0.25;
    bssn::RIT_ETA_WIDTH       = 40.0;

    toml::value root          = toml::parse(par);
    change(root);
    std::ofstream(changed) << root;

    Result r;
    std::ostringstream log;
    std::streambuf* old = std::cout.rdbuf(log.rdbuf());
    try {
        bssn::readParamTOMLFile(changed, MPI_COMM_WORLD);
    } catch (const std::exception& e) {
        r.error = e.what();
    }
    std::cout.rdbuf(old);
    r.log = log.str();
    std::remove(changed);
    return r;
}

const std::vector<std::string> gauge_keys = {
    "ETA_CONST",   "ETA_R0",         "ETA_DAMPING", "ETA_DAMPING_EXP",
    "BSSN_ETA_R0", "BSSN_ETA_POWER", "BSSN_XI",     "BSSN_TRK0"};

void dropGaugeKeys(toml::value& p) {
    for (const auto& key : gauge_keys) p.as_table().erase(key);
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    if (argc < 2) {
        std::cout << "usage: " << argv[0] << " PARAM_FILE" << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    const char* par = argv[1];

#if !defined(BSSN_ENABLE_CUDA) && \
    (defined(BSSN_ENABLE_SSL_HD) || \
     !(defined(USE_ROCHESTER_GAUGE) || defined(USE_ETA_FUNC)))
    {
        const Result r = readWith(par, dropGaugeKeys);
        check("a par file without the ignored gauge keys reads",
              r.error.empty(), r.error);
        for (const auto& key : gauge_keys)
            check(key + " absent, not reported", r.listed(key) == 0);
        check("no profile line without an ignored key",
              r.log.find("damp the shift") == std::string::npos);
    }
    {
        const Result r = readWith(par, [](toml::value& p) {
            dropGaugeKeys(p);
            p["ETA_CONST"] = 2.0;
            p["ETA_R0"]    = 40.0;
            p["BSSN_XI"]   = std::vector<int>{0, 0, 0};
            p["BSSN_TRK0"] = 0.0;
        });
        check("a par file with those values reads", r.error.empty(), r.error);
        for (const auto& key : gauge_keys)
            check(key + " equal to what the run uses, not reported",
                  r.listed(key) == 0);
    }
    {
        const Result r = readWith(par, [](toml::value& p) {
            p["ETA_CONST"]       = 3.0;
            p["ETA_R0"]          = 30.0;
            p["ETA_DAMPING"]     = 1.0;
            p["ETA_DAMPING_EXP"] = 1.0;
            p["BSSN_ETA_R0"]     = 1.31;
            p["BSSN_ETA_POWER"]  = std::vector<double>{2.0, 2.0};
            p["BSSN_XI"]         = std::vector<int>{0, 1, 0};
            p["BSSN_TRK0"]       = 0.5;
            p["RIT_ETA_OUTER"]   = 0.5;
        });
        for (const auto& key : gauge_keys)
            check(key + " reported once", r.listed(key) == 1, r.error);
        check("the ignored value is given",
              r.log.find("ETA_CONST = 3") != std::string::npos);
        check("the profile used is given",
              r.log.find("eta = 0.5 + 1.5 exp(-(r/40)^4)") !=
                  std::string::npos);
    }
#endif

    {
        const Result r = readWith(par, [](toml::value& p) {
            p["NO_SUCH_KEY"]              = 1;
            p["CFL_FACTOR"]               = 0.2;
            p["BSSN_BH1"]["MAS"]          = 1.0;
            p["BSSN_BH2"]["SPIN_THETTA"]  = 1.0;
            p["TPID_CENTER_OFFSET"]["W"]  = 1.0;
            p["AEH_PARAMS"]["MAX_ITER"]   = 1;
            p["CCE_PARAMS"]               = toml::table{};
            p["CCE_PARAMS"]["CCE_ENABLED"]    = false;
            p["CCE_PARAMS"]["CCE_OUTPUT_FRQ"] = 5;
        });
        // CFL_FACTOR is a key of [AEH_PARAMS], not of the top level
        for (const char* key :
             {"NO_SUCH_KEY", "CFL_FACTOR", "BSSN_BH1.MAS",
              "BSSN_BH2.SPIN_THETTA", "TPID_CENTER_OFFSET.W",
              "AEH_PARAMS.MAX_ITER", "CCE_PARAMS.CCE_OUTPUT_FRQ"})
            check(std::string(key) + " reported once", r.listed(key) == 1,
                  r.error);
        for (const char* key : {"BSSN_BH1.MASS", "TPID_CENTER_OFFSET.X",
                                "CCE_PARAMS.CCE_ENABLED", "BSSN_DIM"})
            check(std::string(key) + " is known, not reported",
                  r.listed(key) == 0);
    }

    auto cahd = [&](const char* form, double c, double c_etienne) {
        return readWith(par, [=](toml::value& p) {
            if (*form) p["BSSN_CAHD_FORM"] = form;
            p["BSSN_CAHD_C"]     = c;
            p["BSSN_CFL_FACTOR"] = 0.25;
            if (c_etienne >= 0) p["BSSN_CAHD_ETIENNE_C"] = c_etienne;
        });
    };
    for (const char* form : {"", "production"}) {
        const Result r = cahd(form, 0.06, -1);
        check(std::string("BSSN_CAHD_FORM \"") + form + "\" is the production form",
              r.error.empty() && !bssn::BSSN_CAHD_ETIENNE &&
                  bssn::BSSN_CAHD_C == 0.06,
              r.error);
    }
    {
        const Result r = cahd("etienne", 0.06, 0.2);
        check("etienne with its own coefficient",
              r.error.empty() && bssn::BSSN_CAHD_ETIENNE &&
                  bssn::BSSN_CAHD_C == 0.2,
              r.error);
        check("BSSN_CAHD_FORM is known", r.listed("BSSN_CAHD_FORM") == 0);
    }
    {
        const Result r = cahd("etienne", 0.0625, -1);
        check("etienne from the production coefficient, C / CFL^2",
              r.error.empty() && bssn::BSSN_CAHD_ETIENNE &&
                  bssn::BSSN_CAHD_C == 1.0,
              r.error);
    }
    auto refused = [&](const char* what, const Result& r, const char* key) {
        check(std::string(what) + " is an error naming " + key,
              r.error.find(key) != std::string::npos, "\"" + r.error + "\"");
    };
    refused("an unknown form", cahd("ettienne", 0.06, -1), "BSSN_CAHD_FORM");
    refused("an Etienne coefficient without the form", cahd("", 0.06, 0.2),
            "BSSN_CAHD_ETIENNE_C");
    refused("an Etienne-scale BSSN_CAHD_C", cahd("etienne", 0.96, -1),
            "BSSN_CAHD_C");
    refused("local time stepping", readWith(par, [](toml::value& p) {
                p["BSSN_TIME_STEPPER"] = "lts";
            }), "BSSN_TIME_STEPPER");
    {
        const Result r = readWith(
            par, [](toml::value& p) { p["BSSN_TIME_STEPPER"] = "global"; });
        check("the global stepper is accepted",
              r.error.empty() && r.listed("BSSN_TIME_STEPPER") == 0, r.error);
    }

    std::cout << (failures ? "FAILED" : "PASS") << " testParWarnings: "
              << checks << " checks, " << failures << " wrong" << std::endl;
    MPI_Finalize();
    return failures ? 1 : 0;
}
