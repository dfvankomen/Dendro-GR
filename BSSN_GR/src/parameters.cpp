//
// Created by milinda on 8/23/17.
/**
 *@author Milinda Fernando
 *School of Computing, University of Utah
 *@brief
 */
//

#include "parameters.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <unordered_set>

#include "logger.h"

namespace bssn {

mem::memory_pool<double> BSSN_MEM_POOL = mem::memory_pool<double>(0, 16);
unsigned int BSSN_ELE_ORDER            = 6;
unsigned int BSSN_PADDING_WIDTH        = BSSN_ELE_ORDER >> 1u;

unsigned int BSSN_IO_OUTPUT_FREQ       = 10;
unsigned int BSSN_TIME_STEP_OUTPUT_FREQ = 25;

double BSSN_BH_MERGE_TIME          = std::numeric_limits<double>::max();
unsigned int BSSN_BH_MERGE_STEP    = std::numeric_limits<unsigned int>::max();

unsigned int BSSN_GW_EXTRACT_FREQ  = std::numeric_limits<unsigned int>::max();

unsigned int BSSN_REMESH_TEST_FREQ = 10;

unsigned int BSSN_REMESH_TEST_FREQ_AFTER_MERGER        = 10;
unsigned int BSSN_MAX_MESH_ELEMENTS                    = 0;
unsigned int BSSN_GW_EXTRACT_FREQ_AFTER_MERGER         = 10;

unsigned int BSSN_USE_WAVELET_TOL_FUNCTION             = 0;
double BSSN_WAVELET_TOL                                = 0.0001;
double BSSN_GW_REFINE_WTOL                             = 1e-4;
double BSSN_WAVELET_TOL_MAX                            = 0.001;
double BSSN_WAVELET_TOL_FUNCTION_R0                    = 10.0;
double BSSN_WAVELET_TOL_FUNCTION_R1                    = 50.0;

double BSSN_CFL_FACTOR                                 = 0.1;

bool BSSN_KO_SIGMA_SCALE_BY_CONFORMAL                  = false;
bool BSSN_KO_SIGMA_SCALE_BY_CONFORMAL_POST_MERGER_ONLY = false;
double BSSN_EPSILON_CAKO_GAUGE                         = 0.99;
double BSSN_EPSILON_CAKO_OTHER                         = 0.3;
bool BSSN_CAKO_ENABLED                                 = false;
double BSSN_CAHD_C                                     = 0.0;
std::string BSSN_CAHD_FORM                             = "";
double BSSN_CAHD_ETIENNE_C                             = -1.0;
bool BSSN_CAHD_ETIENNE                                 = false;

double BSSN_LOAD_IMB_TOL                               = 0.1;
unsigned int BSSN_SPLIT_FIX                            = 2;
unsigned int BSSN_ASYNC_COMM_K                         = 4;
double BSSN_RK_TIME_BEGIN                              = 0;
double BSSN_RK_TIME_END                                = 10;

double BSSN_RK45_DESIRED_TOL                           = 1e-6;

unsigned int BSSN_RK_ERR_CTRL                          = 0;

unsigned int BSSN_RK_TYPE;

unsigned int BSSN_CHECKPT_FREQ            = 10;
unsigned int BSSN_RESTORE_SOLVER          = 0;
int BSSN_RESTORE_CHECKPT_SLOT             = -1;
unsigned int BSSN_ENABLE_BLOCK_ADAPTIVITY = 0;

double BSSN_ETA_R0                        = 1.31;
double BSSN_ETA_POWER[]                   = {2.0, 2.0};

std::string BSSN_VTU_FILE_PREFIX          = "bssn_gr";
std::string BSSN_VIS_FORMAT               = "vtu";
unsigned int BSSN_VTKHDF_COMPRESSION      = 0;
std::string BSSN_CHKPT_FILE_PREFIX        = "bssn_cp";
std::string BSSN_PROFILE_FILE_PREFIX      = "bssn_prof";

double BSSN_BH1_AMR_R                     = 2.0;
double BSSN_BH2_AMR_R                     = 2.0;
// ratio for the near to far portion, was originally 2.5
double BSSN_AMR_R_RATIO                   = 2.0;

double BSSN_BH1_CONSTRAINT_R              = 5.0;
double BSSN_BH2_CONSTRAINT_R              = 5.0;
double BSSN_CONSTRAINT_FAR_R              = 0.0;

double BSSN_BH1_MASS;
double BSSN_BH2_MASS;

unsigned int BSSN_BH1_MAX_LEV    = std::numeric_limits<unsigned int>::max();
unsigned int BSSN_BH2_MAX_LEV    = std::numeric_limits<unsigned int>::max();

unsigned int BSSN_INIT_GRID_ITER = 10;

BH BH1;
BH BH2;
Point BSSN_BH_LOC[2];
unsigned int BSSN_DIM      = 3;
unsigned int BSSN_MAXDEPTH = 8;
unsigned int BSSN_MINDEPTH = 3;

unsigned int BSSN_ID_TYPE  = 0;

// matches the value noiseData() used to hard-code
double BSSN_NOISE_AMP      = 1.0e-8;

double BSSN_GRID_MIN_X     = -50.0;
double BSSN_GRID_MAX_X     = 50.0;
double BSSN_GRID_MIN_Y     = -50.0;
double BSSN_GRID_MAX_Y     = 50.0;
double BSSN_GRID_MIN_Z     = -50.0;
double BSSN_GRID_MAX_Z     = 50.0;

double BSSN_BLK_MIN_X      = -6.0;
double BSSN_BLK_MIN_Y      = -6.0;
double BSSN_BLK_MIN_Z      = -6.0;

double BSSN_BLK_MAX_X      = 6.0;
double BSSN_BLK_MAX_Y      = 6.0;
double BSSN_BLK_MAX_Z      = 6.0;

double BSSN_COMPD_MIN[3]  = {BSSN_GRID_MIN_X, BSSN_GRID_MIN_Y, BSSN_GRID_MIN_Z};
double BSSN_COMPD_MAX[3]  = {BSSN_GRID_MAX_X, BSSN_GRID_MAX_Y, BSSN_GRID_MAX_Z};

double BSSN_OCTREE_MIN[3] = {0.0, 0.0, 0.0};
double BSSN_OCTREE_MAX[3] = {(double)(1u << BSSN_MAXDEPTH),
                             (double)(1u << BSSN_MAXDEPTH),
                             (double)(1u << BSSN_MAXDEPTH)};

double BSSN_RK45_TIME_STEP_SIZE = BSSN_CFL_FACTOR *
                                  bssn::min_domain_width() *
                                  (1.0 / (double)(1u << BSSN_MAXDEPTH));

// calculate the minimum dx
double BSSN_CURRENT_MIN_DX = bssn::min_domain_width() *
                             (1.0 / (double)(1u << BSSN_MAXDEPTH));

unsigned int BSSN_LAMBDA[4]                              = {1, 1, 1, 1};
double BSSN_LAMBDA_F[2]                                  = {1.0, 0.0};
double BSSN_TRK0                                         = 0.0;
double ETA_CONST                                         = 2.0;
double ETA_R0                                            = 50.0;
double ETA_DAMPING                                       = 1.0;
double ETA_DAMPING_EXP                                   = 1.0;
double CHI_FLOOR                                         = 0.1;
double KO_DISS_SIGMA                                     = 0.01;

#ifdef DENDRO_USE_NEW_DERIVS
// Defaults reproduce the legacy central-difference behavior at eO=6.
std::string BSSN_DERIVTYPE_FIRST                         = "E6";
std::string BSSN_DERIVTYPE_SECOND                        = "E6";
std::string BSSN_DERIV_POSTRHS_FILTER                    = "default";
std::vector<double> BSSN_DERIV_FIRST_COEFFS              = {};
std::vector<double> BSSN_DERIV_SECOND_COEFFS             = {};
unsigned int BSSN_DERIV_FIRST_MATID                      = 0;
unsigned int BSSN_DERIV_SECOND_MATID                     = 0;
std::string BSSN_DERIV_INMATFILT_FIRST                   = "none";
std::string BSSN_DERIV_INMATFILT_SECOND                  = "none";
std::vector<double> BSSN_DERIV_INMATFILT_FIRST_COEFFS    = {};
std::vector<double> BSSN_DERIV_INMATFILT_SECOND_COEFFS   = {};
std::vector<dendroderivs::DendroDerivatives*> BSSN_DERIVS_POOL;
// Puncture-block explicit fallback (default ON, just the containing blocks).
unsigned int BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS       = 1;
double BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS              = 0.0;
bool BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT             = false;
double BSSN_DERIV_PUNCTURE_CORE_POINTS                  = 0.0;
double BSSN_DERIV_PUNCTURE_RAMP_POINTS                  = 0.0;
bool BSSN_ZIP_AVERAGE                                   = false;
std::string BSSN_DERIV_PUNCTURE_FALLBACK_FIRST          = "auto";
std::string BSSN_DERIV_PUNCTURE_FALLBACK_SECOND         = "auto";
// Explicit 2nd derivs on physical-boundary (bflag != 0) blocks (default off).
bool BSSN_DERIV_BDY_EXPLICIT_SECOND                     = false;
unsigned int BSSN_DERIV_BDY_EXPLICIT_SECOND_ROWS        = 0;
#endif
bool BSSN_BLOCKS_MIRROR_Z                               = false;

unsigned int BSSN_SOMMERFELD_LAYERS                      = 1;

double RIT_ETA_OUTER                                     = 0.25;
double RIT_ETA_CENTRAL                                   = 2.0;
double RIT_ETA_WIDTH                                     = 40.0;

unsigned int BSSN_DENDRO_GRAIN_SZ                        = 1000;

double BSSN_DENDRO_AMR_FAC                               = 0.1;
double BSSN_DENDRO_AMR_FAC_POST_MERGER                   = 0.0;

unsigned int BSSN_NUM_REFINE_VARS                        = 1;
unsigned int BSSN_REFINE_VARIABLE_INDICES[BSSN_NUM_VARS] = {
    0,  1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11,
    12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23};

unsigned int BSSN_NUM_EVOL_VARS_VTU_OUTPUT               = 1;
unsigned int BSSN_NUM_CONST_VARS_VTU_OUTPUT              = 1;
unsigned int BSSN_VTU_OUTPUT_EVOL_INDICES[BSSN_NUM_VARS] = {
    0,  1,  2,  3,  4,  5,  6,  7,  8,  9,  10, 11,
    12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23};
unsigned int BSSN_VTU_OUTPUT_CONST_INDICES[BSSN_CONSTRAINT_NUM_VARS] = {
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9};

unsigned int BSSN_XI[3]                         = {0, 0, 0};

unsigned int BSSN_DISSIPATION_NC                = 0;

unsigned int BSSN_DISSIPATION_S                 = 10;

double BSSN_EH_REFINE_VAL                       = 0.3;
double BSSN_EH_COARSEN_VAL                      = 0.4;

// by default use WAMR refinement.
RefinementMode BSSN_REFINEMENT_MODE             = RefinementMode::WAMR;

bool BSSN_USE_SET_REF_MODE_FOR_INITIAL_CONVERGE = false;

bool BSSN_VTU_Z_SLICE_ONLY                      = true;
bool BSSN_VTU_X_SLICE                           = false;
bool BSSN_VTU_Y_SLICE                           = false;

unsigned int BSSN_LTS_TS_OFFSET                 = 4;

bool BSSN_MERGED_CHKPT_WRITTEN                  = false;

double BSSN_CURRENT_RK_COORD_TIME               = 0;
unsigned int BSSN_CURRENT_RK_STEP               = 0;

// which spherical harmonic m-mode to aim to resolve
unsigned int BSSN_NYQUIST_M                     = 0;
int BSSN_POST_MERGER_LEVEL_OFFSET               = 0;

bool BSSN_SCALE_VTU_AND_GW_EXTRACTION           = false;

// which variables terminal_output computes RMS-deviation-from-flat norms for
// (matches the CCZ4 dump). Just list the indices in the par ([] = off); the
// count is the list length. Each selected var costs one ghost exchange.
std::vector<unsigned int> BSSN_TERMINAL_OUTPUT_EVOL_INDICES  = {};
std::vector<unsigned int> BSSN_TERMINAL_OUTPUT_CONST_INDICES = {};

unsigned int BSSN_GW_EXTRACT_FREQ_TRUE          = 0;

unsigned int BSSN_IO_OUTPUT_FREQ_TRUE           = 0;

// SSL strength (Gaussian height) units [1/M]
double BSSN_SSL_H                               = 0.6;
// SSL duration (Gaussian width) units [M]
double BSSN_SSL_SIGMA                           = 20.0;

/***@brief: derivs workspace*/
double* BSSN_DERIV_WORKSPACE                    = nullptr;
size_t BSSN_DERIV_WORKSPACE_STRIDE             = 0;
unsigned int BSSN_HYBRID_NTHREADS               = 1;
// "" => honor OMP_SCHEDULE env / historical dynamic,1 default (bit-identical to
// the old hardcoded schedule). See bssn::set_rhs_omp_schedule().
std::string BSSN_HYBRID_RHS_SCHEDULE            = "";
bool BSSN_RK_UPDATE_IN_RHS                      = false;

////    log file parameters    /////////////////////////////////////////
// dendro log file output filename base
std::string DENDRO_LOG_FILE                     = "logfile";
// DENDRO_LOG_FILE before the time stamp, which is what a dump must carry
static std::string log_file_par_name            = DENDRO_LOG_FILE;

// logging levels:
//  0 - trace (all steps)
//  1 - debug
//  2 - info
//  3 - warnings
//  4 - errors
//  5 - (none)

// output to dendro output log file
int DENDRO_LOG_FILE_LEVEL                       = 2;

// output to console (slurm log)
int DENDRO_LOG_CONSOLE_LEVEL                    = 3;

// "last resort" to flush/save log file to disc on each write (avoid!)
bool DENDRO_LOG_FORCE_FILE_FLUSH                = false;

////////////////////////////////////////////////////////////////////////
// empty struct to signify that the parameter should just use its intiail value
// on optional parameters
struct UseInitialValue_t {};
constexpr UseInitialValue_t UseInitialValue;

struct ParameterInformation {
    // simple struct that lets us identify what variables are identified by and
    // where they should go
    std::string key;
    std::any value_reference;
    std::optional<std::any> default_value;

    template <typename T>
    ParameterInformation(std::string name, T& var)
        : key(std::move(name)),
          value_reference(std::ref(var)),
          default_value() {}

    // vector type
    template <typename T, typename U>
    ParameterInformation(std::string name, T& var, U default_val)
        : key(std::move(name)),
          value_reference(std::ref(var)),
          default_value(default_val) {}

    template <typename T>
    ParameterInformation(std::string name, T& var, UseInitialValue_t)
        : key(std::move(name)),
          value_reference(std::ref(var)),
          default_value(var) {}
};

// Sets BSSN_CAHD_ETIENNE and, for that form, puts its coefficient in
// BSSN_CAHD_C.
// CITE: Etienne 2024, arXiv:2404.01137
static void resolve_cahd_form() {
    BSSN_CAHD_ETIENNE = false;
    if (BSSN_CAHD_FORM != "etienne") {
        if (!BSSN_CAHD_FORM.empty() && BSSN_CAHD_FORM != "production")
            throw std::runtime_error(
                "BSSN_CAHD_FORM must be \"etienne\" or \"production\", not \"" +
                BSSN_CAHD_FORM + "\"");
        if (BSSN_CAHD_ETIENNE_C >= 0)
            throw std::runtime_error(
                "BSSN_CAHD_ETIENNE_C needs BSSN_CAHD_FORM = \"etienne\"");
        return;
    }
#if !defined(BSSN_ENABLE_SSL_HD) || defined(BSSN_USE_CASCADE) || \
    defined(BSSN_USE_NAIVE) || defined(BSSN_ENABLE_CUDA)
    throw std::runtime_error(
        "BSSN_CAHD_FORM = \"etienne\": this build's right-hand side has no "
        "such damping");
#endif
    if (BSSN_CAHD_ETIENNE_C < 0) {
        // C is a production-form value: an Etienne-scale one (0.96 for 0.06 at
        // CFL 0.25) in that key would be divided by CFL^2 again
        if (BSSN_CAHD_C > 0.2)
            throw std::runtime_error(
                "BSSN_CAHD_C = " + std::to_string(BSSN_CAHD_C) +
                " looks like an Etienne-form coefficient; set "
                "BSSN_CAHD_ETIENNE_C for that form");
        // the same damping as the production form on the finest level
        BSSN_CAHD_ETIENNE_C =
            std::max(BSSN_CAHD_C, 0.0) / (BSSN_CFL_FACTOR * BSSN_CFL_FACTOR);
    }
    BSSN_CAHD_C       = BSSN_CAHD_ETIENNE_C;
    BSSN_CAHD_ETIENNE = true;
}

void readParamTOMLFile(const char* fName, MPI_Comm comm) {
    int rank, npes;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &npes);

    auto parFile = toml::parse(fName);
    std::unordered_set<std::string> used_params;
    std::vector<std::string> unused_section_params;
    auto list_unknown = [&](const std::string& section,
                            const std::unordered_set<std::string>& known) {
        for (const auto& [key, _] : parFile[section].as_table())
            if (!known.count(key))
                unused_section_params.push_back(section + "." + key);
    };

    // BSSN_RK_TYPE may be given as a method-name string (e.g. "RK6_TSRK");
    // normalize it to its integer id so the generic reader below is unchanged.
    if (parFile.contains("BSSN_RK_TYPE") &&
        parFile["BSSN_RK_TYPE"].is_string()) {
        const std::string name = parFile["BSSN_RK_TYPE"].as_string();
        const int id           = rk_type_from_string(name);
        if (id < 0)
            throw std::runtime_error("Unknown BSSN_RK_TYPE '" + name + "'");
        parFile["BSSN_RK_TYPE"] = static_cast<std::int64_t>(id);
    }

#ifndef DENDRO_USE_NEW_DERIVS
    // Without the new-derivs engine the BSSN_DERIV* keys are never read and
    // the run silently uses the built-in stencils; refuse a parfile that asks
    // for anything else.
    {
#if defined(BSSN_USE_4TH_ORDER_DERIVS)
        const std::string ord = "4", ko = "KO2";
#elif defined(BSSN_USE_8TH_ORDER_DERIVS)
        const std::string ord = "8", ko = "KO6";
#else
        const std::string ord = "6", ko = "KO4";
#endif
        auto require = [&](const char* key,
                           std::initializer_list<std::string> builtin) {
            if (!parFile.contains(key) || !parFile[key].is_string()) return;
            const std::string v = parFile[key].as_string();
            for (const auto& b : builtin)
                if (v == b) return;
            throw std::runtime_error(
                std::string(key) + " = \"" + v +
                "\" needs a build with -DDENDRO_USE_NEW_DERIVS=ON; this "
                "build always uses E" + ord + " + " + ko);
        };
        require("BSSN_DERIVTYPE_FIRST", {"E" + ord});
        require("BSSN_DERIVTYPE_SECOND", {"E" + ord});
        require("BSSN_DERIV_POSTRHS_FILTER", {"default", ko, ko + "Simd"});
        require("BSSN_DERIV_INMATFILT_FIRST", {"none", ""});
        require("BSSN_DERIV_INMATFILT_SECOND", {"none", ""});
    }
#endif

    auto set_param = [&](auto& pardata, const ParameterInformation& param) {
        // so, if it has the key then we set it, if not we print a warning
        if (pardata.contains(param.key)) {
            // a section's keys are checked by list_unknown
            if (&pardata == &parFile) used_params.insert(param.key);
            if (auto* p =
                    std::any_cast<std::reference_wrapper<std::vector<int>>>(
                        &param.value_reference)) {
                p->get() = toml::find<std::vector<int>>(pardata, param.key);
            } else if (auto* p = std::any_cast<
                           std::reference_wrapper<std::vector<unsigned int>>>(
                           &param.value_reference)) {
                std::vector<int> vals_tmp;
                vals_tmp = toml::find<std::vector<int>>(pardata, param.key);
                std::vector<unsigned int> vals_tmp_convert(vals_tmp.begin(),
                                                           vals_tmp.end());
                p->get() = vals_tmp_convert;
            } else if (auto* p = std::any_cast<
                           std::reference_wrapper<std::vector<double>>>(
                           &param.value_reference)) {
                p->get() = toml::find<std::vector<double>>(pardata, param.key);
            } else if (auto* p = std::any_cast<std::reference_wrapper<int>>(
                           &param.value_reference)) {
                p->get() = pardata[param.key].as_integer();
            } else if (auto* p =
                           std::any_cast<std::reference_wrapper<unsigned int>>(
                               &param.value_reference)) {
                const std::int64_t value = pardata[param.key].as_integer();
                if (value < 0)
                    throw std::runtime_error(param.key + " = " +
                                             std::to_string(value) +
                                             " must not be negative");
                p->get() = value;
            } else if (auto* p =
                           std::any_cast<std::reference_wrapper<std::string>>(
                               &param.value_reference)) {
                p->get() = pardata[param.key].as_string();
            } else if (auto* p = std::any_cast<std::reference_wrapper<double>>(
                           &param.value_reference)) {
                p->get() = pardata[param.key].as_floating();
            } else if (auto* p = std::any_cast<std::reference_wrapper<float>>(
                           &param.value_reference)) {
                p->get() = pardata[param.key].as_floating();
            } else if (auto* p = std::any_cast<std::reference_wrapper<bool>>(
                           &param.value_reference)) {
                p->get() = pardata[param.key].as_boolean();
            } else {
                throw std::runtime_error("Unsupported parameter type: " +
                                         param.key);
            }
        } else {
            // key not found in toml file, apply default value
            if (param.default_value.has_value()) {
                const auto& def_val = param.default_value.value();

                // vector types:
                if (auto* p =
                        std::any_cast<std::reference_wrapper<std::vector<int>>>(
                            &param.value_reference)) {
                    p->get() = std::any_cast<std::vector<int>>(def_val);
                } else if (auto* p = std::any_cast<std::reference_wrapper<
                               std::vector<unsigned int>>>(
                               &param.value_reference)) {
                    p->get() =
                        std::any_cast<std::vector<unsigned int>>(def_val);
                } else if (auto* p = std::any_cast<
                               std::reference_wrapper<std::vector<double>>>(
                               &param.value_reference)) {
                    p->get() = std::any_cast<std::vector<double>>(def_val);
                }

                // scalar types:
                else if (auto* p = std::any_cast<std::reference_wrapper<int>>(
                             &param.value_reference)) {
                    p->get() = std::any_cast<int>(def_val);
                } else if (auto* p = std::any_cast<
                               std::reference_wrapper<unsigned int>>(
                               &param.value_reference)) {
                    p->get() = std::any_cast<unsigned int>(def_val);
                } else if (auto* p = std::any_cast<
                               std::reference_wrapper<std::string>>(
                               &param.value_reference)) {
                    p->get() = std::any_cast<std::string>(def_val);
                } else if (auto* p =
                               std::any_cast<std::reference_wrapper<double>>(
                                   &param.value_reference)) {
                    p->get() = std::any_cast<double>(def_val);
                } else if (auto* p =
                               std::any_cast<std::reference_wrapper<float>>(
                                   &param.value_reference)) {
                    p->get() = std::any_cast<float>(def_val);
                } else if (auto* p =
                               std::any_cast<std::reference_wrapper<bool>>(
                                   &param.value_reference)) {
                    p->get() = std::any_cast<bool>(def_val);

                } else {
                    throw std::runtime_error(
                        "Unsupported parameter type for default values: " +
                        param.key);
                }

                if (rank == 0) {
                    std::cout << YLW << "\tOPTIONAL PARAMETER '" << param.key
                              << "' wasn't found! Using default!" << NRM
                              << std::endl;
                }
            } else {
                throw std::runtime_error("Missing required parameter: " +
                                         param.key);
            }
        }
    };

    std::vector<ParameterInformation> requiredParsList = {
        {"BSSN_IO_OUTPUT_FREQ", bssn::BSSN_IO_OUTPUT_FREQ},
        {"BSSN_REMESH_TEST_FREQ", bssn::BSSN_REMESH_TEST_FREQ},
        {"BSSN_CHECKPT_FREQ", bssn::BSSN_CHECKPT_FREQ},
        {"BSSN_VTU_FILE_PREFIX", bssn::BSSN_VTU_FILE_PREFIX},
        {"BSSN_CHKPT_FILE_PREFIX", bssn::BSSN_CHKPT_FILE_PREFIX},
        {"BSSN_PROFILE_FILE_PREFIX", bssn::BSSN_PROFILE_FILE_PREFIX},
        {"BSSN_RESTORE_SOLVER", bssn::BSSN_RESTORE_SOLVER},
        {"BSSN_ID_TYPE", bssn::BSSN_ID_TYPE},
        {"BSSN_ENABLE_BLOCK_ADAPTIVITY", bssn::BSSN_ENABLE_BLOCK_ADAPTIVITY},
        {"BSSN_BLK_MIN_X", bssn::BSSN_BLK_MIN_X},
        {"BSSN_BLK_MIN_Y", bssn::BSSN_BLK_MIN_Y},
        {"BSSN_BLK_MIN_Z", bssn::BSSN_BLK_MIN_Z},
        {"BSSN_BLK_MAX_X", bssn::BSSN_BLK_MAX_X},
        {"BSSN_BLK_MAX_Y", bssn::BSSN_BLK_MAX_Y},
        {"BSSN_BLK_MAX_Z", bssn::BSSN_BLK_MAX_Z},
        {"BSSN_DENDRO_GRAIN_SZ", bssn::BSSN_DENDRO_GRAIN_SZ},
        {"BSSN_ASYNC_COMM_K", bssn::BSSN_ASYNC_COMM_K},
        {"BSSN_DENDRO_AMR_FAC", bssn::BSSN_DENDRO_AMR_FAC},
        {"BSSN_LOAD_IMB_TOL", bssn::BSSN_LOAD_IMB_TOL},
        {"BSSN_RK_TIME_BEGIN", bssn::BSSN_RK_TIME_BEGIN},
        {"BSSN_RK_TIME_END", bssn::BSSN_RK_TIME_END},
        {"BSSN_RK_TYPE", bssn::BSSN_RK_TYPE},
        {"BSSN_RK45_TIME_STEP_SIZE", bssn::BSSN_RK45_TIME_STEP_SIZE},
        {"BSSN_RK45_DESIRED_TOL", bssn::BSSN_RK45_DESIRED_TOL},
        {"BSSN_RK_ERR_CTRL", bssn::BSSN_RK_ERR_CTRL, UseInitialValue},
        {"BSSN_DIM", bssn::BSSN_DIM},
        {"BSSN_MAXDEPTH", bssn::BSSN_MAXDEPTH},
        {"BSSN_GRID_MIN_X", bssn::BSSN_GRID_MIN_X},
        {"BSSN_GRID_MIN_Y", bssn::BSSN_GRID_MIN_Y},
        {"BSSN_GRID_MIN_Z", bssn::BSSN_GRID_MIN_Z},
        {"BSSN_GRID_MAX_X", bssn::BSSN_GRID_MAX_X},
        {"BSSN_GRID_MAX_Y", bssn::BSSN_GRID_MAX_Y},
        {"BSSN_GRID_MAX_Z", bssn::BSSN_GRID_MAX_Z},
        {"CHI_FLOOR", bssn::CHI_FLOOR},
        {"KO_DISS_SIGMA", bssn::KO_DISS_SIGMA},
        {"BSSN_NOISE_AMP", bssn::BSSN_NOISE_AMP, UseInitialValue},
#ifdef DENDRO_USE_NEW_DERIVS
        {"BSSN_DERIVTYPE_FIRST", bssn::BSSN_DERIVTYPE_FIRST, UseInitialValue},
        {"BSSN_DERIVTYPE_SECOND", bssn::BSSN_DERIVTYPE_SECOND, UseInitialValue},
        {"BSSN_DERIV_POSTRHS_FILTER", bssn::BSSN_DERIV_POSTRHS_FILTER,
         UseInitialValue},
        {"BSSN_DERIV_FIRST_COEFFS", bssn::BSSN_DERIV_FIRST_COEFFS,
         UseInitialValue},
        {"BSSN_DERIV_SECOND_COEFFS", bssn::BSSN_DERIV_SECOND_COEFFS,
         UseInitialValue},
        {"BSSN_DERIV_FIRST_MATID", bssn::BSSN_DERIV_FIRST_MATID,
         UseInitialValue},
        {"BSSN_DERIV_SECOND_MATID", bssn::BSSN_DERIV_SECOND_MATID,
         UseInitialValue},
        {"BSSN_DERIV_INMATFILT_FIRST", bssn::BSSN_DERIV_INMATFILT_FIRST,
         UseInitialValue},
        {"BSSN_DERIV_INMATFILT_SECOND", bssn::BSSN_DERIV_INMATFILT_SECOND,
         UseInitialValue},
        {"BSSN_DERIV_INMATFILT_FIRST_COEFFS",
         bssn::BSSN_DERIV_INMATFILT_FIRST_COEFFS, UseInitialValue},
        {"BSSN_DERIV_INMATFILT_SECOND_COEFFS",
         bssn::BSSN_DERIV_INMATFILT_SECOND_COEFFS, UseInitialValue},
        {"BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS",
         bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS, UseInitialValue},
        {"BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS",
         bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS, UseInitialValue},
        {"BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT",
         bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT, UseInitialValue},
        {"BSSN_DERIV_PUNCTURE_CORE_POINTS",
         bssn::BSSN_DERIV_PUNCTURE_CORE_POINTS, UseInitialValue},
        {"BSSN_DERIV_PUNCTURE_RAMP_POINTS",
         bssn::BSSN_DERIV_PUNCTURE_RAMP_POINTS, UseInitialValue},
        {"BSSN_ZIP_AVERAGE", bssn::BSSN_ZIP_AVERAGE, UseInitialValue},
        {"BSSN_DERIV_PUNCTURE_FALLBACK_FIRST",
         bssn::BSSN_DERIV_PUNCTURE_FALLBACK_FIRST, UseInitialValue},
        {"BSSN_DERIV_PUNCTURE_FALLBACK_SECOND",
         bssn::BSSN_DERIV_PUNCTURE_FALLBACK_SECOND, UseInitialValue},
        {"BSSN_DERIV_BDY_EXPLICIT_SECOND",
         bssn::BSSN_DERIV_BDY_EXPLICIT_SECOND, UseInitialValue},
        {"BSSN_DERIV_BDY_EXPLICIT_SECOND_ROWS",
         bssn::BSSN_DERIV_BDY_EXPLICIT_SECOND_ROWS, UseInitialValue},
#endif
        {"BSSN_BLOCKS_MIRROR_Z", bssn::BSSN_BLOCKS_MIRROR_Z, UseInitialValue},
        {"BSSN_SOMMERFELD_LAYERS", bssn::BSSN_SOMMERFELD_LAYERS,
         UseInitialValue},
        // eta power 0 is added later
        {"BSSN_USE_WAVELET_TOL_FUNCTION", bssn::BSSN_USE_WAVELET_TOL_FUNCTION},
        {"BSSN_WAVELET_TOL", bssn::BSSN_WAVELET_TOL},
        {"BSSN_WAVELET_TOL_MAX", bssn::BSSN_WAVELET_TOL_MAX},
        {
            "BSSN_WAVELET_TOL_FUNCTION_R0",
            bssn::BSSN_WAVELET_TOL_FUNCTION_R0,
        },
        {"BSSN_WAVELET_TOL_FUNCTION_R1", bssn::BSSN_WAVELET_TOL_FUNCTION_R1},
        // these arrays are read in below
        {"BSSN_NUM_REFINE_VARS", bssn::BSSN_NUM_REFINE_VARS},
        {"BSSN_NUM_EVOL_VARS_VTU_OUTPUT", bssn::BSSN_NUM_EVOL_VARS_VTU_OUTPUT},
        {"BSSN_NUM_CONST_VARS_VTU_OUTPUT",
         bssn::BSSN_NUM_CONST_VARS_VTU_OUTPUT},
        // GW_EXTRACT_FREQ is set later because it's optional and needs to
        // be set to something different

        // TPID parameters
        {"TPID_TARGET_M_PLUS", TPID::target_M_plus},
        {"TPID_TARGET_M_MINUS", TPID::target_M_minus},
        {"TPID_PAR_B", TPID::par_b},
        {"TPID_INITIAL_LAPSE_PSI_EXPONENT", TPID::initial_lapse_psi_exponent},
        {"TPID_NPOINTS_A", TPID::npoints_A},
        {"TPID_NPOINTS_B", TPID::npoints_B},
        {"TPID_NPOINTS_PHI", TPID::npoints_phi},
        {"TPID_GIVE_BARE_MASS", TPID::give_bare_mass},
        {"INITIAL_LAPSE", TPID::initial_lapse},
        {"TPID_SOLVE_MOMENTUM_CONSTRAINT", TPID::solve_momentum_constraint},
        {"TPID_GRID_SETUP_METHOD", TPID::grid_setup_method},
        {"TPID_VERBOSE", TPID::verbose},
        {"TPID_ADM_TOL", TPID::adm_tol},
        {"TPID_NEWTON_TOL", TPID::Newton_tol},

        // wave extraction parameters
        {"BSSN_GW_NUM_RADAII", GW::BSSN_GW_NUM_RADAII},
        {"BSSN_GW_NUM_LMODES", GW::BSSN_GW_NUM_LMODES},

        // ONE required AH parameter:
        {"AEH_SOLVER_FREQ", AEH::AEH_SOLVER_FREQ},

        // formerly derived from other parameters -- see the note below
        {"BSSN_GW_EXTRACT_FREQ", bssn::BSSN_GW_EXTRACT_FREQ},
        {"BSSN_BH1_MAX_LEV", bssn::BSSN_BH1_MAX_LEV},
        {"BSSN_BH2_MAX_LEV", bssn::BSSN_BH2_MAX_LEV},
    };

    // then load the REQUIRED parameters
    for (const auto& param : requiredParsList) {
        set_param(parFile, param);
    }

    std::vector<ParameterInformation> optionalParsList = {
        {"BSSN_REMESH_TEST_FREQ_AFTER_MERGER",
         bssn::BSSN_REMESH_TEST_FREQ_AFTER_MERGER, UseInitialValue},
        {"BSSN_MAX_MESH_ELEMENTS", bssn::BSSN_MAX_MESH_ELEMENTS,
         UseInitialValue},
        {"BSSN_GW_EXTRACT_FREQ_AFTER_MERGER",
         bssn::BSSN_GW_EXTRACT_FREQ_AFTER_MERGER, UseInitialValue},
        {"RIT_ETA_OUTER", bssn::RIT_ETA_OUTER, UseInitialValue},
        {"RIT_ETA_CENTRAL", bssn::RIT_ETA_CENTRAL, UseInitialValue},
        {"RIT_ETA_WIDTH", bssn::RIT_ETA_WIDTH, UseInitialValue},
        // the evolution ignores these (see ignored_keys below)
        {"ETA_CONST", bssn::ETA_CONST, UseInitialValue},
        {"ETA_R0", bssn::ETA_R0, UseInitialValue},
        {"ETA_DAMPING", bssn::ETA_DAMPING, UseInitialValue},
        {"ETA_DAMPING_EXP", bssn::ETA_DAMPING_EXP, UseInitialValue},
        {"BSSN_ETA_R0", bssn::BSSN_ETA_R0, UseInitialValue},
        {"BSSN_TRK0", bssn::BSSN_TRK0, UseInitialValue},
        {"BSSN_KO_SIGMA_SCALE_BY_CONFORMAL",
         bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL, UseInitialValue},
        {"BSSN_KO_SIGMA_SCALE_BY_CONFORMAL_POST_MERGER_ONLY",
         bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL_POST_MERGER_ONLY,
         UseInitialValue},
        {"BSSN_EPSILON_CAKO_GAUGE", bssn::BSSN_EPSILON_CAKO_GAUGE,
         UseInitialValue},
        {"BSSN_EPSILON_CAKO_OTHER", bssn::BSSN_EPSILON_CAKO_OTHER,
         UseInitialValue},
        {"BSSN_CAHD_C", bssn::BSSN_CAHD_C, UseInitialValue},
        {"BSSN_CAHD_FORM", bssn::BSSN_CAHD_FORM, UseInitialValue},
        {"BSSN_CAHD_ETIENNE_C", bssn::BSSN_CAHD_ETIENNE_C, UseInitialValue},
        // lambda and xi are added later
        {"BSSN_ELE_ORDER", bssn::BSSN_ELE_ORDER, UseInitialValue},
        {"BSSN_HYBRID_RHS_SCHEDULE", bssn::BSSN_HYBRID_RHS_SCHEDULE,
         UseInitialValue},
        {"BSSN_RK_UPDATE_IN_RHS", bssn::BSSN_RK_UPDATE_IN_RHS,
         UseInitialValue},
        {"BSSN_CFL_FACTOR", bssn::BSSN_CFL_FACTOR, UseInitialValue},
        {"BSSN_VTU_Z_SLICE_ONLY", bssn::BSSN_VTU_Z_SLICE_ONLY, UseInitialValue},
        {"BSSN_VTU_X_SLICE", bssn::BSSN_VTU_X_SLICE, UseInitialValue},
        {"BSSN_VTU_Y_SLICE", bssn::BSSN_VTU_Y_SLICE, UseInitialValue},
        {"BSSN_VIS_FORMAT", bssn::BSSN_VIS_FORMAT, UseInitialValue},
        {"BSSN_VTKHDF_COMPRESSION", bssn::BSSN_VTKHDF_COMPRESSION,
         UseInitialValue},
        {"BSSN_BH1_AMR_R", bssn::BSSN_BH1_AMR_R, UseInitialValue},
        {"BSSN_BH2_AMR_R", bssn::BSSN_BH2_AMR_R, UseInitialValue},
        {"BSSN_AMR_R_RATIO", bssn::BSSN_AMR_R_RATIO, UseInitialValue},
        {"BSSN_DENDRO_AMR_FAC_POST_MERGER",
         bssn::BSSN_DENDRO_AMR_FAC_POST_MERGER, UseInitialValue},
        {"BSSN_INIT_GRID_ITER", bssn::BSSN_INIT_GRID_ITER, UseInitialValue},
        {"BSSN_GW_REFINE_WTOL", bssn::BSSN_GW_REFINE_WTOL, UseInitialValue},
        {"BSSN_MINDEPTH", bssn::BSSN_MINDEPTH, UseInitialValue},
        {"BSSN_BH1_CONSTRAINT_R", bssn::BSSN_BH1_CONSTRAINT_R, UseInitialValue},
        {"BSSN_BH2_CONSTRAINT_R", bssn::BSSN_BH2_CONSTRAINT_R, UseInitialValue},
        {"BSSN_CONSTRAINT_FAR_R", bssn::BSSN_CONSTRAINT_FAR_R, UseInitialValue},
        {"BSSN_USE_SET_REF_MODE_FOR_INITIAL_CONVERGE",
         bssn::BSSN_USE_SET_REF_MODE_FOR_INITIAL_CONVERGE, UseInitialValue},
        {"BSSN_NYQUIST_M", bssn::BSSN_NYQUIST_M, UseInitialValue},
        {"BSSN_POST_MERGER_LEVEL_OFFSET", bssn::BSSN_POST_MERGER_LEVEL_OFFSET,
         UseInitialValue},
        {"BSSN_SCALE_VTU_AND_GW_EXTRACTION",
         bssn::BSSN_SCALE_VTU_AND_GW_EXTRACTION, UseInitialValue},
        {"BSSN_SSL_SIGMA", bssn::BSSN_SSL_SIGMA, UseInitialValue},
        {"BSSN_SSL_H", bssn::BSSN_SSL_H, UseInitialValue},
        {"BSSN_EH_COARSEN_VAL", bssn::BSSN_EH_COARSEN_VAL, UseInitialValue},
        {"BSSN_EH_REFINE_VAL", bssn::BSSN_EH_REFINE_VAL, UseInitialValue},

        // TPID optional parameter
        {"TPID_FILEPREFIX", TPID::FILE_PREFIX, UseInitialValue},
        {"TPID_REPLACE_LAPSE_WITH_SQRT_CHI", TPID::replace_lapse_with_sqrt_chi,
         UseInitialValue},

        // wave extraction optional parameter
        {"EXTRACTION_VAR_ID", BHLOC::EXTRACTION_VAR_ID, UseInitialValue},
        {"EXTRACTION_TOL", BHLOC::EXTRACTION_TOL, UseInitialValue},

        // dendro logging parameters
        {"DENDRO_LOG_FILE", bssn::DENDRO_LOG_FILE, UseInitialValue},
        {"DENDRO_LOG_CONSOLE_LEVEL", bssn::DENDRO_LOG_CONSOLE_LEVEL,
         UseInitialValue},
        {"DENDRO_LOG_FILE_LEVEL", bssn::DENDRO_LOG_FILE_LEVEL, UseInitialValue},
        {"DENDRO_LOG_FORCE_FILE_FLUSH", bssn::DENDRO_LOG_FORCE_FILE_FLUSH,
         UseInitialValue},

        {"BSSN_RESTORE_CHECKPT_SLOT", bssn::BSSN_RESTORE_CHECKPT_SLOT,
         UseInitialValue},

        // legacy AEH solver knobs (bssnAEH.cpp), formerly readable only from
        // the deleted JSON parameter reader. Distinct from the BHaHAHA solver's
        // nested [AEH_PARAMS] table below.
        {"AEH_LMAX", AEH::AEH_LMAX, UseInitialValue},
        {"AEH_Q_THETA", AEH::AEH_Q_THETA, UseInitialValue},
        {"AEH_Q_PHI", AEH::AEH_Q_PHI, UseInitialValue},
        {"AEH_MAXITER", AEH::AEH_MAXITER, UseInitialValue},
        {"AEH_ATOL", AEH::AEH_ATOL, UseInitialValue},
        {"AEH_RTOL", AEH::AEH_RTOL, UseInitialValue},
        {"AEH_ALPHA", AEH::AEH_ALPHA, UseInitialValue},
        {"AEH_BETA", AEH::AEH_BETA, UseInitialValue},

        // NOTE: BSSN_GW_EXTRACT_FREQ, BSSN_TIME_STEP_OUTPUT_FREQ and
        // BSSN_BH{1,2}_MAX_LEV used to be derived here -- from IO_OUTPUT_FREQ,
        // from each other, and from MAXDEPTH. Setting one knob silently moved
        // three others, and their compiled fallbacks are UINT_MAX sentinels
        // that only ever worked because the derivation overwrote them.
        // GW_EXTRACT_FREQ and BH{1,2}_MAX_LEV are required now: they change
        // what the run produces, so they live in the par file, visibly.
        // TIME_STEP_OUTPUT_FREQ is console-only, so it gets a plain literal
        // default (25) instead -- never a derived one. Keep it nonzero: the
        // checkpoint-chain scripts parse the terminal output for progress.
        {"BSSN_TIME_STEP_OUTPUT_FREQ", bssn::BSSN_TIME_STEP_OUTPUT_FREQ,
         UseInitialValue},
    };

    // then load the OPTIONAL parameters
    for (const auto& param : optionalParsList) {
        set_param(parFile, param);
    }

    // append .log and a time stamp to the log file
    const auto now       = std::chrono::system_clock::now();
    const auto in_time_t = std::chrono::system_clock::to_time_t(now);
    std::stringstream ss;
    ss << std::put_time(std::localtime(&in_time_t), "%Y-%m-%d_%H-%M-%S");
    const std::string timestamp = ss.str();
    log_file_par_name     = bssn::DENDRO_LOG_FILE;
    bssn::DENDRO_LOG_FILE = bssn::DENDRO_LOG_FILE + "_" + timestamp + ".log";

    // any optionals requiring other optionals need to be processed here

    bssn::BH1             = BH(parFile["BSSN_BH1"]["MASS"].as_floating(),
                               parFile["BSSN_BH1"]["X"].as_floating(),
                               parFile["BSSN_BH1"]["Y"].as_floating(),
                               parFile["BSSN_BH1"]["Z"].as_floating(),
                               parFile["BSSN_BH1"]["V_X"].as_floating(),
                               parFile["BSSN_BH1"]["V_Y"].as_floating(),
                               parFile["BSSN_BH1"]["V_Z"].as_floating(),
                               parFile["BSSN_BH1"]["SPIN"].as_floating(),
                               parFile["BSSN_BH1"]["SPIN_THETA"].as_floating(),
                               parFile["BSSN_BH1"]["SPIN_PHI"].as_floating());
    bssn::BH2             = BH(parFile["BSSN_BH2"]["MASS"].as_floating(),
                               parFile["BSSN_BH2"]["X"].as_floating(),
                               parFile["BSSN_BH2"]["Y"].as_floating(),
                               parFile["BSSN_BH2"]["Z"].as_floating(),
                               parFile["BSSN_BH2"]["V_X"].as_floating(),
                               parFile["BSSN_BH2"]["V_Y"].as_floating(),
                               parFile["BSSN_BH2"]["V_Z"].as_floating(),
                               parFile["BSSN_BH2"]["SPIN"].as_floating(),
                               parFile["BSSN_BH2"]["SPIN_THETA"].as_floating(),
                               parFile["BSSN_BH2"]["SPIN_PHI"].as_floating());
    used_params.insert("BSSN_BH1");
    used_params.insert("BSSN_BH2");
    for (const char* bh : {"BSSN_BH1", "BSSN_BH2"})
        list_unknown(bh, {"MASS", "X", "Y", "Z", "V_X", "V_Y", "V_Z", "SPIN",
                          "SPIN_THETA", "SPIN_PHI"});

    resolve_cahd_form();
    if (parFile.contains("BSSN_TIME_STEPPER")) {
        const std::string stepper = parFile["BSSN_TIME_STEPPER"].as_string();
        if (stepper != "global")
            throw std::runtime_error("BSSN_TIME_STEPPER = \"" + stepper +
                                     "\": this build has only \"global\"");
        used_params.insert("BSSN_TIME_STEPPER");
    }

    // update some values based on the ONLY param
    if (bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL_POST_MERGER_ONLY) {
        bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL = false;
    }
    if (bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL) {
        bssn::BSSN_CAKO_ENABLED = true;
    }

    // per-BH refinement is capped by the global octree depth, so a BH max level
    // deeper than BSSN_MAXDEPTH can never actually be reached. Warn (don't
    // error) -- easy to bump the BH levels and forget to raise the global one.
    if (!rank && (bssn::BSSN_BH1_MAX_LEV > bssn::BSSN_MAXDEPTH ||
                  bssn::BSSN_BH2_MAX_LEV > bssn::BSSN_MAXDEPTH)) {
        std::cout << YLW
                  << "WARNING: a per-BH max refinement level is deeper than the "
                     "global BSSN_MAXDEPTH ("
                  << bssn::BSSN_MAXDEPTH
                  << "): BSSN_BH1_MAX_LEV=" << bssn::BSSN_BH1_MAX_LEV
                  << ", BSSN_BH2_MAX_LEV=" << bssn::BSSN_BH2_MAX_LEV
                  << ". Refinement is capped at BSSN_MAXDEPTH -- did you forget "
                     "to also raise BSSN_MAXDEPTH?"
                  << NRM << std::endl;
    }

    // these ones are a bit trickier than set_param, and require indexing into
    // required dicts
    bssn::BSSN_LAMBDA[0]   = parFile["BSSN_LAMBDA"][0].as_integer();
    bssn::BSSN_LAMBDA[1]   = parFile["BSSN_LAMBDA"][1].as_integer();
    bssn::BSSN_LAMBDA[2]   = parFile["BSSN_LAMBDA"][2].as_integer();
    bssn::BSSN_LAMBDA[3]   = parFile["BSSN_LAMBDA"][3].as_integer();
    bssn::BSSN_LAMBDA_F[0] = parFile["BSSN_LAMBDA_F"][0].as_floating();
    bssn::BSSN_LAMBDA_F[1] = parFile["BSSN_LAMBDA_F"][1].as_floating();
    used_params.insert("BSSN_LAMBDA");
    used_params.insert("BSSN_LAMBDA_F");

    if (parFile.contains("BSSN_XI")) {
        bssn::BSSN_XI[0] = (unsigned int)parFile["BSSN_XI"][0].as_integer();
        bssn::BSSN_XI[1] = (unsigned int)parFile["BSSN_XI"][1].as_integer();
        bssn::BSSN_XI[2] = (unsigned int)parFile["BSSN_XI"][2].as_integer();
        used_params.insert("BSSN_XI");
    }

    if (parFile.contains("BSSN_ETA_POWER")) {
        bssn::BSSN_ETA_POWER[0] = parFile["BSSN_ETA_POWER"][0].as_floating();
        bssn::BSSN_ETA_POWER[1] = parFile["BSSN_ETA_POWER"][1].as_floating();
        used_params.insert("BSSN_ETA_POWER");
    }

    if (BSSN_NUM_REFINE_VARS > BSSN_NUM_VARS) {
        std::cout << "Error[parameter file]: Number of refine variables should "
                     "be less than number of BSSN_NUM_VARS"
                  << std::endl;
        MPI_Abort(comm, 1);
    }
    if (BSSN_NUM_EVOL_VARS_VTU_OUTPUT > BSSN_NUM_VARS) {
        std::cout << "Error[parameter file]: Number of evolution VTU variables "
                     "should be less than number of BSSN_NUM_VARS"
                  << std::endl;
        MPI_Abort(comm, 1);
    }
    if (BSSN_NUM_CONST_VARS_VTU_OUTPUT > BSSN_CONSTRAINT_NUM_VARS) {
        std::cout
            << "Error[parameter file]: Number of constraint VTU variables "
               "should be less than number of BSSN_CONSTRAINT_NUM_VARS"
            << std::endl;
        MPI_Abort(comm, 1);
    }
    if (BSSN_RK_ERR_CTRL > 2) {
        throw std::runtime_error(
            "BSSN_RK_ERR_CTRL must be 0 (off), 1 (estimate) or 2 (adaptive)");
    }
    if (BSSN_NUM_REFINE_VARS == 0 || BSSN_NUM_EVOL_VARS_VTU_OUTPUT == 0 ||
        BSSN_NUM_CONST_VARS_VTU_OUTPUT == 0) {
        throw std::runtime_error(
            "BSSN_NUM_REFINE_VARS, BSSN_NUM_EVOL_VARS_VTU_OUTPUT and "
            "BSSN_NUM_CONST_VARS_VTU_OUTPUT must be at least 1");
    }

    // every listed entry must exist and name a variable
    auto read_indices = [&](const char* key, unsigned int* out,
                            unsigned int count, unsigned int num_vars) {
        const auto& list = parFile[key].as_array();
        if (list.size() < count) {
            throw std::runtime_error(std::string(key) + " has " +
                                     std::to_string(list.size()) +
                                     " entries, expected " +
                                     std::to_string(count));
        }
        for (unsigned int i = 0; i < count; i++) {
            const auto v = list[i].as_integer();
            if (v < 0 || v >= num_vars) {
                throw std::runtime_error(std::string(key) +
                                         " entries must be between 0 and " +
                                         std::to_string(num_vars - 1));
            }
            out[i] = v;
        }
        used_params.insert(key);
    };
    read_indices("BSSN_REFINE_VARIABLE_INDICES",
                 bssn::BSSN_REFINE_VARIABLE_INDICES, bssn::BSSN_NUM_REFINE_VARS,
                 BSSN_NUM_VARS);
    read_indices("BSSN_VTU_OUTPUT_EVOL_INDICES",
                 bssn::BSSN_VTU_OUTPUT_EVOL_INDICES,
                 bssn::BSSN_NUM_EVOL_VARS_VTU_OUTPUT, BSSN_NUM_VARS);
    read_indices("BSSN_VTU_OUTPUT_CONST_INDICES",
                 bssn::BSSN_VTU_OUTPUT_CONST_INDICES,
                 bssn::BSSN_NUM_CONST_VARS_VTU_OUTPUT,
                 BSSN_CONSTRAINT_NUM_VARS);

    // terminal_output norm selection: list of indices (count = list length)
    if (parFile.contains("BSSN_TERMINAL_OUTPUT_EVOL_INDICES")) {
        bssn::BSSN_TERMINAL_OUTPUT_EVOL_INDICES =
            toml::find<std::vector<unsigned int>>(
                parFile, "BSSN_TERMINAL_OUTPUT_EVOL_INDICES");
        used_params.insert("BSSN_TERMINAL_OUTPUT_EVOL_INDICES");
    }
    if (parFile.contains("BSSN_TERMINAL_OUTPUT_CONST_INDICES")) {
        bssn::BSSN_TERMINAL_OUTPUT_CONST_INDICES =
            toml::find<std::vector<unsigned int>>(
                parFile, "BSSN_TERMINAL_OUTPUT_CONST_INDICES");
        used_params.insert("BSSN_TERMINAL_OUTPUT_CONST_INDICES");
    }

    bssn::BSSN_IO_OUTPUT_FREQ_TRUE  = bssn::BSSN_IO_OUTPUT_FREQ;
    bssn::BSSN_GW_EXTRACT_FREQ_TRUE = bssn::BSSN_GW_EXTRACT_FREQ;

    /* Setting remainder Parameters for TPID */
    TPID::par_m_plus                = TPID::target_M_plus;
    TPID::par_m_minus               = TPID::target_M_minus;

    TPID::par_P_plus[0] =
        bssn::BH1.getVx();  // parFile["TPID_PAR_P_PLUS"]["X"];
    TPID::par_P_plus[1] =
        bssn::BH1.getVy();  // parFile["TPID_PAR_P_PLUS"]["Y"];
    TPID::par_P_plus[2] =
        bssn::BH1.getVz();  // parFile["TPID_PAR_P_PLUS"]["Z"];

    TPID::par_P_minus[0] =
        bssn::BH2.getVx();  // parFile["TPID_PAR_P_MINUS"]["X"];
    TPID::par_P_minus[1] =
        bssn::BH2.getVy();  // parFile["TPID_PAR_P_MINUS"]["Y"];
    TPID::par_P_minus[2] =
        bssn::BH2.getVz();  // parFile["TPID_PAR_P_MINUS"]["Z"];

    TPID::par_S_plus[0] =
        bssn::BH1.getBHSpin() * sin(bssn::BH1.getBHSpinTheta()) *
        cos(bssn::BH1.getBHSpinPhi());  // parFile["TPID_PAR_S_PLUS"]["X"];
    TPID::par_S_plus[1] =
        bssn::BH1.getBHSpin() * sin(bssn::BH1.getBHSpinTheta()) *
        sin(bssn::BH1.getBHSpinPhi());  // parFile["TPID_PAR_S_PLUS"]["Y"];
    TPID::par_S_plus[2] =
        bssn::BH1.getBHSpin() *
        cos(bssn::BH1.getBHSpinTheta());  // parFile["TPID_PAR_S_PLUS"]["Z"];

    TPID::par_S_minus[0] =
        bssn::BH2.getBHSpin() * sin(bssn::BH2.getBHSpinTheta()) *
        cos(bssn::BH2.getBHSpinPhi());  // parFile["TPID_PAR_S_MINUS"]["X"];
    TPID::par_S_minus[1] =
        bssn::BH2.getBHSpin() * sin(bssn::BH2.getBHSpinTheta()) *
        sin(bssn::BH2.getBHSpinPhi());  // parFile["TPID_PAR_S_MINUS"]["Y"];
    TPID::par_S_minus[2] =
        bssn::BH2.getBHSpin() *
        cos(bssn::BH2.getBHSpinTheta());  // parFile["TPID_PAR_S_MINUS"]["Z"];

    TPID::center_offset[0] = parFile["TPID_CENTER_OFFSET"]["X"].as_floating();
    TPID::center_offset[1] = parFile["TPID_CENTER_OFFSET"]["Y"].as_floating();
    TPID::center_offset[2] = parFile["TPID_CENTER_OFFSET"]["Z"].as_floating();
    used_params.insert("TPID_CENTER_OFFSET");
    list_unknown("TPID_CENTER_OFFSET", {"X", "Y", "Z"});

    // extractio parameters that need to be read separately
    if (GW::BSSN_GW_NUM_RADAII == 0 ||
        GW::BSSN_GW_NUM_RADAII > GW::BSSN_GW_MAX_RADAII) {
        throw std::runtime_error("BSSN_GW_NUM_RADAII must be between 1 and " +
                                 std::to_string(GW::BSSN_GW_MAX_RADAII));
    }
    if (GW::BSSN_GW_NUM_LMODES == 0 ||
        GW::BSSN_GW_NUM_LMODES > GW::BSSN_GW_MAX_LMODES) {
        throw std::runtime_error("BSSN_GW_NUM_LMODES must be between 1 and " +
                                 std::to_string(GW::BSSN_GW_MAX_LMODES));
    }
    if (parFile["BSSN_GW_RADAII"].as_array().size() < GW::BSSN_GW_NUM_RADAII ||
        parFile["BSSN_GW_L_MODES"].as_array().size() < GW::BSSN_GW_NUM_LMODES) {
        throw std::runtime_error(
            "BSSN_GW_RADAII and BSSN_GW_L_MODES need at least "
            "BSSN_GW_NUM_RADAII and BSSN_GW_NUM_LMODES entries");
    }
    for (unsigned int i = 0; i < GW::BSSN_GW_NUM_RADAII; i++)
        GW::BSSN_GW_RADAII[i] = parFile["BSSN_GW_RADAII"][i].as_floating();
    used_params.insert("BSSN_GW_RADAII");

    for (unsigned int i = 0; i < GW::BSSN_GW_NUM_LMODES; i++) {
        const auto l = parFile["BSSN_GW_L_MODES"][i].as_integer();
        // spin weight -2 has no modes below l = 2, the table stops at MAX_L
        if (l < 2 || l > GW::BSSN_GW_MAX_L) {
            throw std::runtime_error(
                "BSSN_GW_L_MODES entries must be between 2 and " +
                std::to_string(GW::BSSN_GW_MAX_L));
        }
        GW::BSSN_GW_L_MODES[i] = l;
    }
    used_params.insert("BSSN_GW_L_MODES");

    if (parFile.contains("BSSN_REFINEMENT_MODE"))
        bssn::BSSN_REFINEMENT_MODE = static_cast<bssn::RefinementMode>(
            parFile["BSSN_REFINEMENT_MODE"].as_integer());
    used_params.insert("BSSN_REFINEMENT_MODE");

    BSSN_OCTREE_MAX[0] = (double)(1u << bssn::BSSN_MAXDEPTH);
    BSSN_OCTREE_MAX[1] = (double)(1u << bssn::BSSN_MAXDEPTH);
    BSSN_OCTREE_MAX[2] = (double)(1u << bssn::BSSN_MAXDEPTH);

    BSSN_COMPD_MIN[0]  = bssn::BSSN_GRID_MIN_X;
    BSSN_COMPD_MIN[1]  = bssn::BSSN_GRID_MIN_Y;
    BSSN_COMPD_MIN[2]  = bssn::BSSN_GRID_MIN_Z;

    BSSN_COMPD_MAX[0]  = bssn::BSSN_GRID_MAX_X;
    BSSN_COMPD_MAX[1]  = bssn::BSSN_GRID_MAX_Y;
    BSSN_COMPD_MAX[2]  = bssn::BSSN_GRID_MAX_Z;

    for (const double r : {BSSN_BH1_CONSTRAINT_R, BSSN_BH2_CONSTRAINT_R}) {
        if (!(r >= 0.0) || std::isinf(r)) {
            throw std::runtime_error(
                "BSSN_BH1_CONSTRAINT_R and BSSN_BH2_CONSTRAINT_R must be "
                "finite and nonnegative");
        }
    }
    if (!(BSSN_CONSTRAINT_FAR_R >= 0.0) || std::isinf(BSSN_CONSTRAINT_FAR_R))
        throw std::runtime_error(
            "BSSN_CONSTRAINT_FAR_R must be finite and nonnegative");
#ifdef DENDRO_USE_NEW_DERIVS
    if (BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT &&
        !(BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS > 0.0) &&
        !(BSSN_DERIV_PUNCTURE_CORE_POINTS > 0.0))
        throw std::runtime_error(
            "BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT needs "
            "BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS or "
            "BSSN_DERIV_PUNCTURE_CORE_POINTS > 0");
    for (const double p :
         {BSSN_DERIV_PUNCTURE_CORE_POINTS, BSSN_DERIV_PUNCTURE_RAMP_POINTS})
        if (!(p >= 0.0) || std::isinf(p) ||
            (p > 0.0 && !BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT))
            throw std::runtime_error(
                "BSSN_DERIV_PUNCTURE_CORE_POINTS and "
                "BSSN_DERIV_PUNCTURE_RAMP_POINTS must be finite, nonnegative, "
                "and used with BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT");
#if defined(BSSN_USE_CASCADE_AVX512_FUSED) ||    \
    defined(BSSN_USE_CASCADE_IR_AVX512_FUSED) || \
    defined(BSSN_USE_CASCADE_IR_AVX_FUSED) || defined(BSSN_USE_CASCADE_AVX_FUSED)
    if (BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT)
        throw std::runtime_error(
            "BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT is untested with the fused "
            "cascade kernels");
#endif
#endif

    BSSN_PADDING_WIDTH = BSSN_ELE_ORDER >> 1u;
    bssn::BSSN_BH_LOC[0] =
        Point(BH1.getBHCoordX(), BH1.getBHCoordY(), BH1.getBHCoordZ());
    bssn::BSSN_BH_LOC[1] =
        Point(BH2.getBHCoordX(), BH2.getBHCoordY(), BH2.getBHCoordZ());
    bssn::BSSN_BH1_MASS = BH1.getBHMass();
    bssn::BSSN_BH2_MASS = BH2.getBHMass();

    // NOTE: BSSN_IO_OUTPUT_FREQ used to be required to be a multiple of
    // AEH_SOLVER_FREQ. Nothing at IO cadence reads horizon data -- write_vtu
    // touches none of it, BHaHAHA writes its own diagnostics on its own
    // schedule, and the one QoI consumer (the rBH_lim HOOK in dataUtils.cpp) is
    // commented out and would key off BSSN_REMESH_TEST_FREQ anyway. Both
    // drivers now gate the AH solve independently, so the two are unrelated.

    // if the parFile has the AEH "dictionary"
    if (parFile.contains("AEH_PARAMS")) {
        auto aeh_pars                                 = parFile["AEH_PARAMS"];

        std::vector<ParameterInformation> aehParsList = {
            {"N_HORIZONS", AEH::N_HORIZONS, UseInitialValue},
            {"N_RESOLUTIONS_MULTIGRID", AEH::N_RESOLUTIONS_MULTIGRID,
             UseInitialValue},

            {"MAX_ITERATIONS", AEH::MAX_ITERATIONS, UseInitialValue},
            {"INITIAL_X_CENTER", AEH::INITIAL_X_CENTER, UseInitialValue},
            {"INITIAL_Y_CENTER", AEH::INITIAL_Y_CENTER, UseInitialValue},
            {"INITIAL_Z_CENTER", AEH::INITIAL_Z_CENTER, UseInitialValue},
            {"M_SCALE", AEH::M_SCALE, UseInitialValue},
            {"CFL_FACTOR", AEH::CFL_FACTOR, UseInitialValue},
            {"THETA_L2_M_TOL", AEH::THETA_L2_M_TOL, UseInitialValue},
            {"THETA_LINF_M_TOL", AEH::THETA_LINF_M_TOL, UseInitialValue},
            {"ETA_DAMP_M", AEH::ETA_DAMP_M, UseInitialValue},
            {"KO_STRENGTH", AEH::KO_STRENGTH, UseInitialValue},
            {"MAX_SEARCH_RADIUS", AEH::MAX_SEARCH_RADIUS, UseInitialValue},
            {"NR_INTERP_MAX", AEH::NR_INTERP_MAX, UseInitialValue},
            {"NPHI_MAX", AEH::NPHI_MAX, UseInitialValue},
            {"NTHETA_MAX", AEH::NTHETA_MAX, UseInitialValue},
            {"AEH_SAVE_DIR", AEH::AEH_SAVE_DIR, UseInitialValue},
            {"NUM_RESOLUTIONS_AFTER_FIND", AEH::NUM_RESOLUTIONS_AFTER_FIND,
             UseInitialValue},
            {"NTHETA_ARRAY", AEH::NTHETA_ARRAY, UseInitialValue},
            {"NPHI_ARRAY", AEH::NPHI_ARRAY, UseInitialValue},
            {"ENABLE_ETA_VARYING_ALG", AEH::ENABLE_ETA_VARYING_ALG,
             UseInitialValue},
            {"VERBOSITY_LEVEL", AEH::VERBOSITY_LEVEL, UseInitialValue}};

        // then load the parameters
        for (const auto& param : aehParsList) {
            set_param(aeh_pars, param);
        }

        std::unordered_set<std::string> known;
        for (const auto& param : aehParsList) known.insert(param.key);
        list_unknown("AEH_PARAMS", known);

        used_params.insert("AEH_PARAMS");
    }

    // Derived default for CCE_EXTRACTION_RADIUS: max of GW::BSSN_GW_RADAII
    // (assumes GW::BSSN_GW_RADAII/BSSN_GW_NUM_RADAII have already been
    // parsed by this point in the function -- true as of this writing
    // since the GW block is parsed earlier, but NOT re-verified after
    // this edit; if that ordering ever changes this default silently
    // falls back to the placeholder 100.0 set in the CCE namespace
    // defaults above instead of erroring, which is worth double-checking
    // at build/first-run time).
    if (GW::BSSN_GW_NUM_RADAII > 0) {
        CCE::CCE_EXTRACTION_RADIUS = GW::BSSN_GW_RADAII[0];
        for (unsigned int i = 1; i < GW::BSSN_GW_NUM_RADAII; i++) {
            if (GW::BSSN_GW_RADAII[i] > CCE::CCE_EXTRACTION_RADIUS) {
                CCE::CCE_EXTRACTION_RADIUS = GW::BSSN_GW_RADAII[i];
            }
        }
    }

    // if the parFile has the CCE "dictionary" -- mirrors the AEH_PARAMS
    // block above exactly. CCE_EXTRACTION_RADIUS is parsed here too (with
    // UseInitialValue, i.e. it can override the max-of-GW-radii default
    // computed just above, per the project's note that an explicit
    // override should remain possible).
    if (parFile.contains("CCE_PARAMS")) {
        auto cce_pars                                 = parFile["CCE_PARAMS"];

        std::vector<ParameterInformation> cceParsList = {
            {"CCE_ENABLED", CCE::CCE_ENABLED, UseInitialValue},
            {"CCE_OUTPUT_FREQ", CCE::CCE_OUTPUT_FREQ, UseInitialValue},
            {"CCE_OUTPUT_FILE", CCE::CCE_OUTPUT_FILE, UseInitialValue},
            {"CCE_LMAX", CCE::CCE_LMAX, UseInitialValue},
            {"CCE_FILTER_LMAX", CCE::CCE_FILTER_LMAX, UseInitialValue},
            {"CCE_EXTRACTION_RADIUS", CCE::CCE_EXTRACTION_RADIUS,
             UseInitialValue}};

        for (const auto& param : cceParsList) {
            set_param(cce_pars, param);
        }

        std::unordered_set<std::string> known;
        for (const auto& param : cceParsList) known.insert(param.key);
        list_unknown("CCE_PARAMS", known);

        used_params.insert("CCE_PARAMS");
    }

    bool is_bbh_temp = false;
    std::vector<dendro_aeh::SimpleBlackHoleData> simpleBHData;
    if (BSSN_ID_TYPE == 0 || BSSN_ID_TYPE == 1) {
        is_bbh_temp  = true;
        simpleBHData = {dendro_aeh::SimpleBlackHoleData(
                            bssn::BH1.getBHCoordX(), bssn::BH1.getBHCoordY(),
                            bssn::BH1.getBHCoordZ(), bssn::BH1.getBHMass()),
                        dendro_aeh::SimpleBlackHoleData(
                            bssn::BH2.getBHCoordX(), bssn::BH2.getBHCoordY(),
                            bssn::BH2.getBHCoordZ(), bssn::BH2.getBHMass())};
    }

    // this is the function that will convert our inputs of chi, trK, at,
    // and Gt into the standard metric variables of Gd and Kd
    auto transform = [](const std::vector<double>& inputs) {
        // do the transformation here

        // so this is the transformation that'll be applied at each point,
        // it expects 12 outputs in this order: gd00, gd01, gd02, gd11,
        // gd12, gd22, Kd00, Kd01, Kd02, Kd11, Kd12, Kd22
        std::vector<double> output(12, 0.0);

        // the input follow aeh::AEH_INDICES, which are "constant"
        constexpr int chi_idx  = 0;
        constexpr int trK_idx  = 1;
        constexpr int at00_idx = 2;
        constexpr int at01_idx = 3;
        constexpr int at02_idx = 4;
        constexpr int at11_idx = 5;
        constexpr int at12_idx = 6;
        constexpr int at22_idx = 7;
        constexpr int Gt00_idx = 8;
        constexpr int Gt01_idx = 9;
        constexpr int Gt02_idx = 10;
        constexpr int Gt11_idx = 11;
        constexpr int Gt12_idx = 12;
        constexpr int Gt22_idx = 13;

        constexpr int gd00     = 0;
        constexpr int gd01     = 1;
        constexpr int gd02     = 2;
        constexpr int gd11     = 3;
        constexpr int gd12     = 4;
        constexpr int gd22     = 5;
        constexpr int Kd00     = 6;
        constexpr int Kd01     = 7;
        constexpr int Kd02     = 8;
        constexpr int Kd11     = 9;
        constexpr int Kd12     = 10;
        constexpr int Kd22     = 11;

        // chi = idetgd^(1/3)
        double idetgd          = pow(inputs[chi_idx], -3.0);
        // detgd = 1 / idetgd
        double detgd           = 1.0 / idetgd;

        double inv_chi         = 1.0 / inputs[chi_idx];
        double trK_third       = (1.0 / 3.0) * inputs[trK_idx];

        // calculate local gd
        output[gd00]           = inputs[Gt00_idx] * inv_chi;
        output[gd01]           = inputs[Gt01_idx] * inv_chi;
        output[gd02]           = inputs[Gt02_idx] * inv_chi;
        output[gd11]           = inputs[Gt11_idx] * inv_chi;
        output[gd12]           = inputs[Gt12_idx] * inv_chi;
        output[gd22]           = inputs[Gt22_idx] * inv_chi;

        // fill in Kd values
        // basically: Atd[i,j] / chi + (1/3) * gd[i,j] * trK
        output[Kd00] = inputs[at00_idx] * inv_chi + output[gd00] * trK_third;
        output[Kd01] = inputs[at01_idx] * inv_chi + output[gd01] * trK_third;
        output[Kd02] = inputs[at02_idx] * inv_chi + output[gd02] * trK_third;
        output[Kd11] = inputs[at11_idx] * inv_chi + output[gd11] * trK_third;
        output[Kd12] = inputs[at12_idx] * inv_chi + output[gd12] * trK_third;
        output[Kd22] = inputs[at22_idx] * inv_chi + output[gd22] * trK_third;

        return output;
    };

    Point grid_limits[2];
    Point domain_limits[2];

    grid_limits[0]   = Point(bssn::BSSN_OCTREE_MIN[0], bssn::BSSN_OCTREE_MIN[1],
                             bssn::BSSN_OCTREE_MIN[2]);
    grid_limits[1]   = Point(bssn::BSSN_OCTREE_MAX[0], bssn::BSSN_OCTREE_MAX[1],
                             bssn::BSSN_OCTREE_MAX[2]);

    domain_limits[0] = Point(bssn::BSSN_COMPD_MIN[0], bssn::BSSN_COMPD_MIN[1],
                             bssn::BSSN_COMPD_MIN[2]);
    domain_limits[1] = Point(bssn::BSSN_COMPD_MAX[0], bssn::BSSN_COMPD_MAX[1],
                             bssn::BSSN_COMPD_MAX[2]);

    // now we build up the aeh solver
    AEH::ah_bah      = std::make_unique<dendro_aeh::AEH_BHaHAHA>(
        AEH::N_HORIZONS, is_bbh_temp, AEH::INITIAL_X_CENTER,
        AEH::INITIAL_Y_CENTER, AEH::INITIAL_Z_CENTER,
        AEH::N_RESOLUTIONS_MULTIGRID, AEH::M_SCALE, AEH::CFL_FACTOR,
        AEH::MAX_ITERATIONS, AEH::THETA_L2_M_TOL, AEH::THETA_LINF_M_TOL,
        AEH::ETA_DAMP_M, AEH::KO_STRENGTH, AEH::MAX_SEARCH_RADIUS,
        AEH::NR_INTERP_MAX, AEH::NTHETA_MAX, AEH::NPHI_MAX, AEH::AEH_SAVE_DIR,
        simpleBHData, AEH::AEH_INDICES, transform, grid_limits, domain_limits,
        AEH::AEH_SOLVER_FREQ, AEH::NUM_RESOLUTIONS_AFTER_FIND,
        AEH::NTHETA_ARRAY, AEH::NPHI_ARRAY, AEH::ENABLE_ETA_VARYING_ALG,
        AEH::VERBOSITY_LEVEL);

    // check on the unused parameters to see what we didn't use
    std::unordered_set<std::string> all_params_in_parfile;
    for (const auto& [key, _] : parFile.as_table()) {
        all_params_in_parfile.insert(key);
    }

    if (parFile.contains("RIT_ETA_FUNCTION")) {
        used_params.insert("RIT_ETA_FUNCTION");
        if (rank == 0) {
            std::cout << YLW
                      << "WARNING: RIT_ETA_FUNCTION is ignored; the eta "
                         "damping function is selected at compile time."
                      << NRM << std::endl;
        }
    }

#if !defined(BSSN_ENABLE_CUDA) && \
    (defined(BSSN_ENABLE_SSL_HD) || \
     !(defined(USE_ROCHESTER_GAUGE) || defined(USE_ETA_FUNC)))
    // gauge keys that no right-hand side of this build reads. ETA_CONST also
    // scales compute_lts_ts_offset, which only the ExplicitNUTS stepper calls
    std::vector<std::string> ignored_keys;
    auto check_ignored = [&](const char* key, bool matches_run) {
        if (parFile.contains(key) && !matches_run)
            ignored_keys.push_back(std::string(key) + " = " +
                                   toml::format(parFile[key]));
    };
    check_ignored("ETA_CONST", bssn::ETA_CONST == bssn::RIT_ETA_CENTRAL);
    check_ignored("ETA_R0", bssn::ETA_R0 == bssn::RIT_ETA_WIDTH);
    for (const char* key :
         {"ETA_DAMPING", "ETA_DAMPING_EXP", "BSSN_ETA_R0", "BSSN_ETA_POWER"})
        check_ignored(key, false);
    check_ignored("BSSN_XI", !bssn::BSSN_XI[0] && !bssn::BSSN_XI[1] &&
                                 !bssn::BSSN_XI[2]);
    check_ignored("BSSN_TRK0", bssn::BSSN_TRK0 == 0.0);
    if (!ignored_keys.empty() && rank == 0) {
        std::cout << YLW
                  << "WARNING: the evolution ignores these gauge keys of the "
                     "TOML file:"
                  << std::endl;
        for (const auto& key : ignored_keys)
            std::cout << "\t -- " << key << std::endl;
        std::cout << "\tThe CPU kernels damp the shift with eta = " << bssn::RIT_ETA_OUTER
                  << " + " << bssn::RIT_ETA_CENTRAL - bssn::RIT_ETA_OUTER
                  << " exp(-(r/" << bssn::RIT_ETA_WIDTH
                  << ")^4), set by RIT_ETA_OUTER, RIT_ETA_CENTRAL and "
                     "RIT_ETA_WIDTH; the GPU kernels have 0.25, 2 and 40 "
                     "compiled in."
                  << NRM << std::endl;
    }
#endif

    // find the unused ones
    std::vector<std::string> unused_params = unused_section_params;
    for (const auto& key : all_params_in_parfile) {
        if (used_params.find(key) == used_params.end()) {
            unused_params.push_back(key);
        }
    }

    // warn about parameters that are in the TOML file that we don't
    // actually need
    if (!unused_params.empty() && rank == 0) {
        std::cout << YLW
                  << "WARNING: Unused parameters in TOML file:" << std::endl;

        for (const auto& key : unused_params) {
            std::cout << "\t -- " << key << std::endl;
        }
        std::cout << NRM << std::endl;
    }

    MPI_Barrier(comm);
}

template <typename T, typename U>
std::vector<T> to_toml_vec(const std::vector<U>& input) {
    std::vector<T> output(input.size());
    for (size_t i = 0; i < input.size(); ++i) {
        output[i] = static_cast<T>(input[i]);
    }
    return output;
}

void writeParamTOMLFile(const char* fName, MPI_Comm comm) {
    int rank;
    MPI_Comm_rank(comm, &rank);

    // only rank 0 should write to disk
    if (rank == 0) {
        toml::value root = toml::table{};

        // this is the *reverse* of our other function's helper
        auto add_param   = [&](toml::value& data,
                             const ParameterInformation& param) {
            try {
                if (auto* p =
                        std::any_cast<std::reference_wrapper<std::vector<int>>>(
                            &param.value_reference)) {
                    data[param.key] = to_toml_vec<std::int64_t>(p->get());
                } else if (auto* p = std::any_cast<std::reference_wrapper<
                                 std::vector<unsigned int>>>(
                               &param.value_reference)) {
                    data[param.key] = to_toml_vec<std::int64_t>(p->get());
                } else if (auto* p = std::any_cast<
                                 std::reference_wrapper<std::vector<double>>>(
                               &param.value_reference)) {
                    data[param.key] = p->get();
                }

                // scalars, vectors above
                else if (auto* p = std::any_cast<std::reference_wrapper<int>>(
                             &param.value_reference)) {
                    data[param.key] = static_cast<std::int64_t>(p->get());
                } else if (auto* p = std::any_cast<
                                 std::reference_wrapper<unsigned int>>(
                               &param.value_reference)) {
                    data[param.key] = static_cast<std::int64_t>(p->get());
                } else if (auto* p = std::any_cast<
                                 std::reference_wrapper<std::string>>(
                               &param.value_reference)) {
                    data[param.key] = p->get();
                } else if (auto* p =
                               std::any_cast<std::reference_wrapper<double>>(
                                   &param.value_reference)) {
                    data[param.key] = p->get();
                } else if (auto* p =
                               std::any_cast<std::reference_wrapper<float>>(
                                   &param.value_reference)) {
                    data[param.key] = static_cast<double>(p->get());
                } else if (auto* p =
                               std::any_cast<std::reference_wrapper<bool>>(
                                   &param.value_reference)) {
                    data[param.key] = p->get();
                } else {
                    std::cerr
                        << "[WriteTOML] Warning: Unknown type for parameter "
                        << param.key << "\n";
                }
            } catch (const std::bad_any_cast& e) {
                std::cerr << "[WriteTOML] Error casting parameter " << param.key
                          << ": " << e.what() << "\n";
            }
        };

        std::vector<ParameterInformation> parsList = {
            {"BSSN_IO_OUTPUT_FREQ", bssn::BSSN_IO_OUTPUT_FREQ},
            {"BSSN_REMESH_TEST_FREQ", bssn::BSSN_REMESH_TEST_FREQ},
            {"BSSN_MAX_MESH_ELEMENTS", bssn::BSSN_MAX_MESH_ELEMENTS},
            {"BSSN_CHECKPT_FREQ", bssn::BSSN_CHECKPT_FREQ},
            {"BSSN_VTU_FILE_PREFIX", bssn::BSSN_VTU_FILE_PREFIX},
            {"BSSN_CHKPT_FILE_PREFIX", bssn::BSSN_CHKPT_FILE_PREFIX},
            {"BSSN_PROFILE_FILE_PREFIX", bssn::BSSN_PROFILE_FILE_PREFIX},
            {"BSSN_RESTORE_SOLVER", bssn::BSSN_RESTORE_SOLVER},
            {"BSSN_RESTORE_CHECKPT_SLOT", bssn::BSSN_RESTORE_CHECKPT_SLOT},
            {"BSSN_ID_TYPE", bssn::BSSN_ID_TYPE},
            {"BSSN_ENABLE_BLOCK_ADAPTIVITY",
             bssn::BSSN_ENABLE_BLOCK_ADAPTIVITY},
            {"BSSN_BLK_MIN_X", bssn::BSSN_BLK_MIN_X},
            {"BSSN_BLK_MIN_Y", bssn::BSSN_BLK_MIN_Y},
            {"BSSN_BLK_MIN_Z", bssn::BSSN_BLK_MIN_Z},
            {"BSSN_BLK_MAX_X", bssn::BSSN_BLK_MAX_X},
            {"BSSN_BLK_MAX_Y", bssn::BSSN_BLK_MAX_Y},
            {"BSSN_BLK_MAX_Z", bssn::BSSN_BLK_MAX_Z},
            {"BSSN_DENDRO_GRAIN_SZ", bssn::BSSN_DENDRO_GRAIN_SZ},
            {"BSSN_ASYNC_COMM_K", bssn::BSSN_ASYNC_COMM_K},
            {"BSSN_DENDRO_AMR_FAC", bssn::BSSN_DENDRO_AMR_FAC},
            {"BSSN_LOAD_IMB_TOL", bssn::BSSN_LOAD_IMB_TOL},
            {"BSSN_RK_TIME_BEGIN", bssn::BSSN_RK_TIME_BEGIN},
            {"BSSN_RK_TIME_END", bssn::BSSN_RK_TIME_END},
            {"BSSN_RK_TYPE", bssn::BSSN_RK_TYPE},
            {"BSSN_RK45_TIME_STEP_SIZE", bssn::BSSN_RK45_TIME_STEP_SIZE},
            {"BSSN_RK45_DESIRED_TOL", bssn::BSSN_RK45_DESIRED_TOL},
            {"BSSN_RK_ERR_CTRL", bssn::BSSN_RK_ERR_CTRL},
            {"BSSN_DIM", bssn::BSSN_DIM},
            {"BSSN_MAXDEPTH", bssn::BSSN_MAXDEPTH},
            {"BSSN_GRID_MIN_X", bssn::BSSN_GRID_MIN_X},
            {"BSSN_GRID_MIN_Y", bssn::BSSN_GRID_MIN_Y},
            {"BSSN_GRID_MIN_Z", bssn::BSSN_GRID_MIN_Z},
            {"BSSN_GRID_MAX_X", bssn::BSSN_GRID_MAX_X},
            {"BSSN_GRID_MAX_Y", bssn::BSSN_GRID_MAX_Y},
            {"BSSN_GRID_MAX_Z", bssn::BSSN_GRID_MAX_Z},
            {"ETA_CONST", bssn::ETA_CONST},
            {"ETA_R0", bssn::ETA_R0},
            {"ETA_DAMPING", bssn::ETA_DAMPING},
            {"ETA_DAMPING_EXP", bssn::ETA_DAMPING_EXP},
            {"CHI_FLOOR", bssn::CHI_FLOOR},
            {"BSSN_TRK0", bssn::BSSN_TRK0},
            {"KO_DISS_SIGMA", bssn::KO_DISS_SIGMA},
            {"BSSN_NOISE_AMP", bssn::BSSN_NOISE_AMP},
            {"BSSN_HYBRID_RHS_SCHEDULE", bssn::BSSN_HYBRID_RHS_SCHEDULE},
            {"BSSN_RK_UPDATE_IN_RHS", bssn::BSSN_RK_UPDATE_IN_RHS},
#ifdef DENDRO_USE_NEW_DERIVS
            {"BSSN_DERIVTYPE_FIRST", bssn::BSSN_DERIVTYPE_FIRST},
            {"BSSN_DERIVTYPE_SECOND", bssn::BSSN_DERIVTYPE_SECOND},
            {"BSSN_DERIV_POSTRHS_FILTER", bssn::BSSN_DERIV_POSTRHS_FILTER},
            {"BSSN_DERIV_FIRST_COEFFS", bssn::BSSN_DERIV_FIRST_COEFFS},
            {"BSSN_DERIV_SECOND_COEFFS", bssn::BSSN_DERIV_SECOND_COEFFS},
            {"BSSN_DERIV_FIRST_MATID", bssn::BSSN_DERIV_FIRST_MATID},
            {"BSSN_DERIV_SECOND_MATID", bssn::BSSN_DERIV_SECOND_MATID},
            {"BSSN_DERIV_INMATFILT_FIRST", bssn::BSSN_DERIV_INMATFILT_FIRST},
            {"BSSN_DERIV_INMATFILT_SECOND", bssn::BSSN_DERIV_INMATFILT_SECOND},
            {"BSSN_DERIV_INMATFILT_FIRST_COEFFS",
             bssn::BSSN_DERIV_INMATFILT_FIRST_COEFFS},
            {"BSSN_DERIV_INMATFILT_SECOND_COEFFS",
             bssn::BSSN_DERIV_INMATFILT_SECOND_COEFFS},
            {"BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS",
             bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS},
            {"BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS",
             bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS},
            {"BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT",
             bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT},
            {"BSSN_DERIV_PUNCTURE_CORE_POINTS",
             bssn::BSSN_DERIV_PUNCTURE_CORE_POINTS},
            {"BSSN_DERIV_PUNCTURE_RAMP_POINTS",
             bssn::BSSN_DERIV_PUNCTURE_RAMP_POINTS},
            {"BSSN_ZIP_AVERAGE", bssn::BSSN_ZIP_AVERAGE},
            {"BSSN_DERIV_PUNCTURE_FALLBACK_FIRST",
             bssn::BSSN_DERIV_PUNCTURE_FALLBACK_FIRST},
            {"BSSN_DERIV_PUNCTURE_FALLBACK_SECOND",
             bssn::BSSN_DERIV_PUNCTURE_FALLBACK_SECOND},
            {"BSSN_DERIV_BDY_EXPLICIT_SECOND",
             bssn::BSSN_DERIV_BDY_EXPLICIT_SECOND},
#endif
            {"BSSN_BLOCKS_MIRROR_Z", bssn::BSSN_BLOCKS_MIRROR_Z},
            {"BSSN_ETA_R0", bssn::BSSN_ETA_R0},
            {"BSSN_USE_WAVELET_TOL_FUNCTION",
             bssn::BSSN_USE_WAVELET_TOL_FUNCTION},
            {"BSSN_WAVELET_TOL", bssn::BSSN_WAVELET_TOL},
            {"BSSN_WAVELET_TOL_MAX", bssn::BSSN_WAVELET_TOL_MAX},
            {"BSSN_WAVELET_TOL_FUNCTION_R0",
             bssn::BSSN_WAVELET_TOL_FUNCTION_R0},
            {"BSSN_WAVELET_TOL_FUNCTION_R1",
             bssn::BSSN_WAVELET_TOL_FUNCTION_R1},
            {"BSSN_NUM_REFINE_VARS", bssn::BSSN_NUM_REFINE_VARS},
            {"BSSN_NUM_EVOL_VARS_VTU_OUTPUT",
             bssn::BSSN_NUM_EVOL_VARS_VTU_OUTPUT},
            {"BSSN_NUM_CONST_VARS_VTU_OUTPUT",
             bssn::BSSN_NUM_CONST_VARS_VTU_OUTPUT},

            // TPID
            {"TPID_TARGET_M_PLUS", TPID::target_M_plus},
            {"TPID_TARGET_M_MINUS", TPID::target_M_minus},
            {"TPID_PAR_B", TPID::par_b},
            {"TPID_INITIAL_LAPSE_PSI_EXPONENT",
             TPID::initial_lapse_psi_exponent},
            {"TPID_NPOINTS_A", TPID::npoints_A},
            {"TPID_NPOINTS_B", TPID::npoints_B},
            {"TPID_NPOINTS_PHI", TPID::npoints_phi},
            {"TPID_GIVE_BARE_MASS", TPID::give_bare_mass},
            {"INITIAL_LAPSE", TPID::initial_lapse},
            {"TPID_SOLVE_MOMENTUM_CONSTRAINT", TPID::solve_momentum_constraint},
            {"TPID_GRID_SETUP_METHOD", TPID::grid_setup_method},
            {"TPID_VERBOSE", TPID::verbose},
            {"TPID_ADM_TOL", TPID::adm_tol},
            {"TPID_NEWTON_TOL", TPID::Newton_tol},

            // Wave Extraction
            {"BSSN_GW_NUM_RADAII", GW::BSSN_GW_NUM_RADAII},
            {"BSSN_GW_NUM_LMODES", GW::BSSN_GW_NUM_LMODES},
            {"AEH_SOLVER_FREQ", AEH::AEH_SOLVER_FREQ},
            {"AEH_LMAX", AEH::AEH_LMAX},
            {"AEH_Q_THETA", AEH::AEH_Q_THETA},
            {"AEH_Q_PHI", AEH::AEH_Q_PHI},
            {"AEH_MAXITER", AEH::AEH_MAXITER},
            {"AEH_ATOL", AEH::AEH_ATOL},
            {"AEH_RTOL", AEH::AEH_RTOL},
            {"AEH_ALPHA", AEH::AEH_ALPHA},
            {"AEH_BETA", AEH::AEH_BETA},

            // Optionals That should be Saved for Sanity Sake
            {"BSSN_REMESH_TEST_FREQ_AFTER_MERGER",
             bssn::BSSN_REMESH_TEST_FREQ_AFTER_MERGER},
            {"BSSN_GW_EXTRACT_FREQ_AFTER_MERGER",
             bssn::BSSN_GW_EXTRACT_FREQ_AFTER_MERGER},
            {"RIT_ETA_OUTER", bssn::RIT_ETA_OUTER},
            {"RIT_ETA_CENTRAL", bssn::RIT_ETA_CENTRAL},
            {"RIT_ETA_WIDTH", bssn::RIT_ETA_WIDTH},
            {"BSSN_KO_SIGMA_SCALE_BY_CONFORMAL",
             bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL},
            {"BSSN_KO_SIGMA_SCALE_BY_CONFORMAL_POST_MERGER_ONLY",
             bssn::BSSN_KO_SIGMA_SCALE_BY_CONFORMAL_POST_MERGER_ONLY},
            {"BSSN_EPSILON_CAKO_GAUGE", bssn::BSSN_EPSILON_CAKO_GAUGE},
            {"BSSN_EPSILON_CAKO_OTHER", bssn::BSSN_EPSILON_CAKO_OTHER},
            {"BSSN_CAHD_C", bssn::BSSN_CAHD_C},
            {"BSSN_CAHD_FORM", bssn::BSSN_CAHD_FORM},
            {"BSSN_CAHD_ETIENNE_C", bssn::BSSN_CAHD_ETIENNE_C},
            {"BSSN_ELE_ORDER", bssn::BSSN_ELE_ORDER},
            {"BSSN_CFL_FACTOR", bssn::BSSN_CFL_FACTOR},
            {"BSSN_VTU_Z_SLICE_ONLY", bssn::BSSN_VTU_Z_SLICE_ONLY},
            {"BSSN_VTU_X_SLICE", bssn::BSSN_VTU_X_SLICE},
            {"BSSN_VTU_Y_SLICE", bssn::BSSN_VTU_Y_SLICE},
            {"BSSN_VIS_FORMAT", bssn::BSSN_VIS_FORMAT},
            {"BSSN_VTKHDF_COMPRESSION", bssn::BSSN_VTKHDF_COMPRESSION},
            {"BSSN_BH1_AMR_R", bssn::BSSN_BH1_AMR_R},
            {"BSSN_BH2_AMR_R", bssn::BSSN_BH2_AMR_R},
            {"BSSN_AMR_R_RATIO", bssn::BSSN_AMR_R_RATIO},
            {"BSSN_DENDRO_AMR_FAC_POST_MERGER",
             bssn::BSSN_DENDRO_AMR_FAC_POST_MERGER},
            {"BSSN_INIT_GRID_ITER", bssn::BSSN_INIT_GRID_ITER},
            {"BSSN_GW_REFINE_WTOL", bssn::BSSN_GW_REFINE_WTOL},
            {"BSSN_MINDEPTH", bssn::BSSN_MINDEPTH},
            {"BSSN_BH1_CONSTRAINT_R", bssn::BSSN_BH1_CONSTRAINT_R},
            {"BSSN_BH2_CONSTRAINT_R", bssn::BSSN_BH2_CONSTRAINT_R},
            {"BSSN_CONSTRAINT_FAR_R", bssn::BSSN_CONSTRAINT_FAR_R},
            {"BSSN_USE_SET_REF_MODE_FOR_INITIAL_CONVERGE",
             bssn::BSSN_USE_SET_REF_MODE_FOR_INITIAL_CONVERGE},
            {"BSSN_NYQUIST_M", bssn::BSSN_NYQUIST_M},
            {"BSSN_POST_MERGER_LEVEL_OFFSET",
             bssn::BSSN_POST_MERGER_LEVEL_OFFSET},
            {"BSSN_SCALE_VTU_AND_GW_EXTRACTION",
             bssn::BSSN_SCALE_VTU_AND_GW_EXTRACTION},
            {"BSSN_SSL_SIGMA", bssn::BSSN_SSL_SIGMA},
            {"BSSN_SSL_H", bssn::BSSN_SSL_H},
            {"BSSN_EH_COARSEN_VAL", bssn::BSSN_EH_COARSEN_VAL},
            {"BSSN_EH_REFINE_VAL", bssn::BSSN_EH_REFINE_VAL},
            {"TPID_FILEPREFIX", TPID::FILE_PREFIX},
            {"TPID_REPLACE_LAPSE_WITH_SQRT_CHI",
             TPID::replace_lapse_with_sqrt_chi},
            {"EXTRACTION_VAR_ID", BHLOC::EXTRACTION_VAR_ID},
            {"EXTRACTION_TOL", BHLOC::EXTRACTION_TOL},
            {"DENDRO_LOG_FILE", log_file_par_name},
            {"DENDRO_LOG_CONSOLE_LEVEL", bssn::DENDRO_LOG_CONSOLE_LEVEL},
            {"DENDRO_LOG_FILE_LEVEL", bssn::DENDRO_LOG_FILE_LEVEL},
            {"DENDRO_LOG_FORCE_FILE_FLUSH", bssn::DENDRO_LOG_FORCE_FILE_FLUSH},
            // CALCULATED optionals just for convenience
            {"BSSN_GW_EXTRACT_FREQ", bssn::BSSN_GW_EXTRACT_FREQ},
            {"BSSN_TIME_STEP_OUTPUT_FREQ", bssn::BSSN_TIME_STEP_OUTPUT_FREQ},
            {"BSSN_TERMINAL_OUTPUT_EVOL_INDICES",
             bssn::BSSN_TERMINAL_OUTPUT_EVOL_INDICES},
            {"BSSN_TERMINAL_OUTPUT_CONST_INDICES",
             bssn::BSSN_TERMINAL_OUTPUT_CONST_INDICES},
            {"BSSN_BH1_MAX_LEV", bssn::BSSN_BH1_MAX_LEV},
            {"BSSN_BH2_MAX_LEV", bssn::BSSN_BH2_MAX_LEV}};

        // populate the root with the basic parameters:
        for (const auto& param : parsList) {
            add_param(root, param);
        }

        // then we have to handle nested tables, like the black hole:
        auto create_bh_table = [](const bssn::BH& bh) -> toml::value {
            toml::value v   = toml::table{};
            v["MASS"]       = bh.getBHMass();
            v["X"]          = bh.getBHCoordX();
            v["Y"]          = bh.getBHCoordY();
            v["Z"]          = bh.getBHCoordZ();
            v["V_X"]        = bh.getVx();
            v["V_Y"]        = bh.getVy();
            v["V_Z"]        = bh.getVz();
            v["SPIN"]       = bh.getBHSpin();
            v["SPIN_THETA"] = bh.getBHSpinTheta();
            v["SPIN_PHI"]   = bh.getBHSpinPhi();
            return v;
        };

        root["BSSN_BH1"]      = create_bh_table(bssn::BH1);
        root["BSSN_BH2"]      = create_bh_table(bssn::BH2);

        // these need to be converted to vectors
        root["BSSN_LAMBDA"]   = to_toml_vec<std::int64_t>(std::vector<int>(
            std::begin(bssn::BSSN_LAMBDA), std::end(bssn::BSSN_LAMBDA)));
        root["BSSN_LAMBDA_F"] = std::vector<double>(
            std::begin(bssn::BSSN_LAMBDA_F), std::end(bssn::BSSN_LAMBDA_F));
        root["BSSN_ETA_POWER"] = std::vector<double>(
            std::begin(bssn::BSSN_ETA_POWER), std::end(bssn::BSSN_ETA_POWER));

        std::vector<unsigned int> xi_vec(std::begin(bssn::BSSN_XI),
                                         std::end(bssn::BSSN_XI));
        root["BSSN_XI"]               = xi_vec;

        toml::value center_offset_tmp = toml::table{};
        center_offset_tmp["X"]        = TPID::center_offset[0];
        center_offset_tmp["Y"]        = TPID::center_offset[1];
        center_offset_tmp["Z"]        = TPID::center_offset[2];
        root["TPID_CENTER_OFFSET"]    = center_offset_tmp;

        // special handling needs to be done to make sure all of the vectors are
        // in proper formatting for toml
        std::vector<int> refine_vars;
        for (unsigned int i = 0; i < bssn::BSSN_NUM_REFINE_VARS; i++)
            refine_vars.push_back(bssn::BSSN_REFINE_VARIABLE_INDICES[i]);
        root["BSSN_REFINE_VARIABLE_INDICES"] =
            to_toml_vec<std::int64_t>(refine_vars);

        std::vector<int> vtu_evol;
        for (unsigned int i = 0; i < bssn::BSSN_NUM_EVOL_VARS_VTU_OUTPUT; i++)
            vtu_evol.push_back(bssn::BSSN_VTU_OUTPUT_EVOL_INDICES[i]);
        root["BSSN_VTU_OUTPUT_EVOL_INDICES"] = vtu_evol;

        std::vector<int> vtu_const;
        for (unsigned int i = 0; i < bssn::BSSN_NUM_CONST_VARS_VTU_OUTPUT; i++)
            vtu_const.push_back(bssn::BSSN_VTU_OUTPUT_CONST_INDICES[i]);
        root["BSSN_VTU_OUTPUT_CONST_INDICES"] = vtu_const;

        std::vector<double> gw_radii;
        for (unsigned int i = 0; i < GW::BSSN_GW_NUM_RADAII; i++)
            gw_radii.push_back(GW::BSSN_GW_RADAII[i]);
        root["BSSN_GW_RADAII"] = gw_radii;

        std::vector<int> gw_modes;
        for (unsigned int i = 0; i < GW::BSSN_GW_NUM_LMODES; i++)
            gw_modes.push_back(GW::BSSN_GW_L_MODES[i]);
        root["BSSN_GW_L_MODES"] = gw_modes;

        root["BSSN_REFINEMENT_MODE"] =
            static_cast<std::int64_t>(bssn::BSSN_REFINEMENT_MODE);

        if (AEH::N_HORIZONS > 0) {
            toml::value aeh_root;
            std::vector<ParameterInformation> aehParsList = {
                {"N_HORIZONS", AEH::N_HORIZONS},
                {"N_RESOLUTIONS_MULTIGRID", AEH::N_RESOLUTIONS_MULTIGRID},
                {"MAX_ITERATIONS", AEH::MAX_ITERATIONS},
                {"INITIAL_X_CENTER", AEH::INITIAL_X_CENTER},
                {"INITIAL_Y_CENTER", AEH::INITIAL_Y_CENTER},
                {"INITIAL_Z_CENTER", AEH::INITIAL_Z_CENTER},
                {"M_SCALE", AEH::M_SCALE},
                {"CFL_FACTOR", AEH::CFL_FACTOR},
                {"THETA_L2_M_TOL", AEH::THETA_L2_M_TOL},
                {"THETA_LINF_M_TOL", AEH::THETA_LINF_M_TOL},
                {"ETA_DAMP_M", AEH::ETA_DAMP_M},
                {"KO_STRENGTH", AEH::KO_STRENGTH},
                {"MAX_SEARCH_RADIUS", AEH::MAX_SEARCH_RADIUS},
                {"NR_INTERP_MAX", AEH::NR_INTERP_MAX},
                {"NPHI_MAX", AEH::NPHI_MAX},
                {"NTHETA_MAX", AEH::NTHETA_MAX},
                {"AEH_SAVE_DIR", AEH::AEH_SAVE_DIR},
                {"NUM_RESOLUTIONS_AFTER_FIND", AEH::NUM_RESOLUTIONS_AFTER_FIND},
                {"NTHETA_ARRAY", AEH::NTHETA_ARRAY},
                {"NPHI_ARRAY", AEH::NPHI_ARRAY},
                {"ENABLE_ETA_VARYING_ALG", AEH::ENABLE_ETA_VARYING_ALG},
                {"VERBOSITY_LEVEL", AEH::VERBOSITY_LEVEL}};
            for (const auto& param : aehParsList) {
                add_param(aeh_root, param);
            }
            root["AEH_PARAMS"] = aeh_root;
        }

        if (CCE::CCE_ENABLED) {
            toml::value cce_root;
            std::vector<ParameterInformation> cceParsList = {
                {"CCE_ENABLED", CCE::CCE_ENABLED},
                {"CCE_OUTPUT_FREQ", CCE::CCE_OUTPUT_FREQ},
                {"CCE_OUTPUT_FILE", CCE::CCE_OUTPUT_FILE},
                {"CCE_LMAX", CCE::CCE_LMAX},
                {"CCE_FILTER_LMAX", CCE::CCE_FILTER_LMAX},
                {"CCE_EXTRACTION_RADIUS", CCE::CCE_EXTRACTION_RADIUS}};
            for (const auto& param : cceParsList) {
                add_param(cce_root, param);
            }
            root["CCE_PARAMS"] = cce_root;
        }

        std::ofstream ofs(fName);
        if (!ofs.is_open()) {
            std::cerr << "Error: Could not open file " << fName
                      << " for writing.\n";
        } else {
            ofs << root;
            ofs.close();
            std::cout << "Wrote configuration backup to: " << fName
                      << std::endl;
        }
    }

    MPI_Barrier(comm);
}

}  // namespace bssn

namespace TPID {
double target_M_plus              = 1.0;
double target_M_minus             = 1.0;
double par_m_plus                 = 1.0;
double par_m_minus                = 1.0;
double par_b                      = 4.0;
double par_P_plus[3]              = {0.0, 0.0, 0.0};
double par_P_minus[3]             = {0.0, 0.0, 0.0};
double par_S_plus[3]              = {0.0, 0.0, 0.0};
double par_S_minus[3]             = {0.0, 0.0, 0.0};
double center_offset[3]           = {0.0, 0.0, 0.00014142135623730951};
double initial_lapse_psi_exponent = -2;
int npoints_A                     = 30;
int npoints_B                     = 30;
int npoints_phi                   = 16;
int give_bare_mass                = 0;
int initial_lapse                 = 2;
int solve_momentum_constraint     = 1;
int grid_setup_method             = 1;
int verbose                       = 1;
double adm_tol                    = 1.0e-10;
double Newton_tol                 = 1.0e-10;
std::string FILE_PREFIX           = "tpid";
bool replace_lapse_with_sqrt_chi  = false;
}  // namespace TPID

namespace BHLOC {
unsigned int EXTRACTION_VAR_ID = bssn::VAR::U_ALPHA;
double EXTRACTION_TOL          = 0.3;
}  // namespace BHLOC

namespace GW {

unsigned int BSSN_GW_NUM_RADAII;

unsigned int BSSN_GW_NUM_LMODES;

double BSSN_GW_RADAII[BSSN_GW_MAX_RADAII];

unsigned int BSSN_GW_SPIN = 2;

unsigned int BSSN_GW_L_MODES[BSSN_GW_MAX_LMODES];
}  // namespace GW

namespace AEH {

std::unique_ptr<dendro_aeh::AEH_BHaHAHA> ah_bah = nullptr;

unsigned int N_HORIZONS                         = 3;
unsigned int N_RESOLUTIONS_MULTIGRID            = 3;
std::vector<int> MAX_ITERATIONS                 = {10000, 10000, 10000};
std::vector<double> INITIAL_X_CENTER            = {0.0, 0.0, 0.0};
std::vector<double> INITIAL_Y_CENTER            = {0.0, 0.0, 0.0};
std::vector<double> INITIAL_Z_CENTER            = {0.0, 0.0, 0.0};
std::vector<double> M_SCALE                     = {0.0, 0.0, 0.0};
std::vector<double> CFL_FACTOR                  = {1.0, 1.0, 1.0};
std::vector<double> THETA_L2_M_TOL              = {1.e-5, 1.e-5, 1.e-5};
std::vector<double> THETA_LINF_M_TOL            = {1.e-2, 1.e-2, 1.e-2};
std::vector<double> ETA_DAMP_M                  = {7.0, 7.0, 7.0};
std::vector<double> KO_STRENGTH                 = {0.0, 0.0, 0.0};
std::vector<double> MAX_SEARCH_RADIUS           = {1.5, 1.5, 1.5};
std::vector<int> NR_INTERP_MAX                  = {48, 48, 48};
int NTHETA_MAX                                  = 32;
int NPHI_MAX                                    = 64;
std::string AEH_SAVE_DIR                        = "";
int NUM_RESOLUTIONS_AFTER_FIND                  = 3;
std::vector<int> NTHETA_ARRAY                   = {8, 16, 32};
std::vector<int> NPHI_ARRAY                     = {16, 32, 64};
int ENABLE_ETA_VARYING_ALG                      = 0;
int VERBOSITY_LEVEL                             = 1;

unsigned int AEH_LMAX                           = 6;
unsigned int AEH_Q_THETA                        = 32;
unsigned int AEH_Q_PHI                          = 32;
unsigned int AEH_MAXITER                        = 50;
double AEH_ATOL                                 = 1e-8;
double AEH_RTOL                                 = 1e-8;
unsigned int AEH_SOLVER_FREQ                    = 0;

double AEH_ALPHA                                = 1.0;
double AEH_BETA                                 = 0.1;

}  // namespace AEH

namespace CCE {

bool CCE_ENABLED                 = false;
unsigned int CCE_OUTPUT_FREQ     = 1;
std::string CCE_OUTPUT_FILE      = "cce_worldtube.h5";
unsigned int CCE_LMAX            = 20;
unsigned int CCE_FILTER_LMAX     = 18;
// Real default is computed from GW::BSSN_GW_RADAII once that array has
// itself been parsed -- see the CCE_PARAMS block below. This compiled-in
// value is only a placeholder in case that computation is somehow skipped.
double CCE_EXTRACTION_RADIUS     = 100.0;

}  // namespace CCE
