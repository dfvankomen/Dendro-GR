/** @brief BSSN_RK_UPDATE_IN_RHS changes the evolved state by roundoff only.
 * Oracle: the same steps through the plain stage loop, from the same puncture
 * data on an adaptive mesh. Catches a node skipped or updated twice, a wrong
 * stage weight or time, and a missing constraint enforcement. */
#include <mpi.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "bssnCtx.h"
#include "ets.h"
#include "grUtils.h"
#include "meshUtils.h"
#include "octUtils.h"
#include "parameters.h"

namespace {

constexpr unsigned int STEPS = 3;
// largest difference of a variable, relative to its largest value; the two
// paths may round each of the 12 updates of a node differently
constexpr double TOL         = 1e-13;

int rank                     = 0;
int failures                 = 0;

struct CountingCtx : public bssn::BSSNCtx {
    using bssn::BSSNCtx::BSSNCtx;
    unsigned int stepsInRhs = 0;

    template <typename... Args>
    bool rk_step_in_rhs(Args&&... args) {
        const bool done =
            bssn::BSSNCtx::rk_step_in_rhs(std::forward<Args>(args)...);
        stepsInRhs += done;
        return done;
    }
};

// collective: every rank must agree that `ok` holds
bool check(bool ok, const std::string& what) {
    int bad = ok ? 0 : 1;
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (!bad) return true;
    if (!rank)
        std::cout << "FAIL " << what << " (" << bad << " ranks)" << std::endl;
    failures++;
    return false;
}

ot::Mesh* newMesh() {
    std::function<void(double, double, double, double*)> data =
        [](double x, double y, double z, double* var) {
            bssn::punctureData(x, y, z, var);
        };
    std::vector<unsigned int> vars(bssn::BSSN_NUM_VARS);
    for (unsigned int v = 0; v < vars.size(); v++) vars[v] = v;
    std::vector<ot::TreeNode> octree;
    function2Octree(data, vars.size(), vars.data(), vars.size(), octree, 6,
                    1e-3, bssn::BSSN_ELE_ORDER, MPI_COMM_WORLD);
    ot::Mesh* mesh = ot::createMesh(
        octree.data(), octree.size(), bssn::BSSN_ELE_ORDER, MPI_COMM_WORLD, 1,
        ot::SM_TYPE::FDM, bssn::BSSN_DENDRO_GRAIN_SZ);
    mesh->setDomainBounds(Point(bssn::BSSN_GRID_MIN_X, bssn::BSSN_GRID_MIN_Y,
                                bssn::BSSN_GRID_MIN_Z),
                          Point(bssn::BSSN_GRID_MAX_X, bssn::BSSN_GRID_MAX_Y,
                                bssn::BSSN_GRID_MAX_Z));
    return mesh;
}

// the state after STEPS steps, owned nodes of all variables in a row
std::vector<double> evolve(bool inRhs, const std::string& schedule) {
    bssn::BSSN_RK_UPDATE_IN_RHS    = inRhs;
    bssn::BSSN_HYBRID_RHS_SCHEDULE = schedule;
    bssn::set_rhs_omp_schedule();

    ot::Mesh* mesh = newMesh();
    unsigned int lmin, lmax;
    mesh->computeMinMaxLevel(lmin, lmax);
    check(lmax > lmin, "the mesh has several levels");

    std::vector<double> state;
    {
        CountingCtx ctx(mesh);
        ts::ETS<DendroScalar, CountingCtx> ets(&ctx);
        ets.set_ets_coefficients(ts::ETSType::RK4);
        ets.init();
        ts::TSInfo ts = ctx.get_ts_info();
        ts._m_uiTh    = bssn::BSSN_CFL_FACTOR *
                     (bssn::BSSN_GRID_MAX_X - bssn::BSSN_GRID_MIN_X) /
                     ((1u << lmax) * bssn::BSSN_ELE_ORDER);
        ctx.set_ts_info(ts);
        for (unsigned int s = 0; s < STEPS; s++) ets.evolve();
        check(!mesh->isActive() || ctx.stepsInRhs == (inRhs ? STEPS : 0),
              "the intended path ran");

        DendroScalar* var[bssn::BSSN_NUM_VARS];
        ctx.get_evolution_vars().to_2d(var);
        if (mesh->isActive())
            for (auto* v : var)
                state.insert(state.end(), v + mesh->getNodeLocalBegin(),
                             v + mesh->getNodeLocalEnd());
    }
    delete mesh;
    return state;
}

void compare(const std::vector<double>& want, const std::vector<double>& got,
             const std::string& what) {
    if (!check(got.size() == want.size(), what + ": same number of nodes"))
        return;
    const size_t n = want.size() / bssn::BSSN_NUM_VARS;
    std::vector<double> diff(bssn::BSSN_NUM_VARS), size(bssn::BSSN_NUM_VARS);
    bool finite = true;
    for (size_t i = 0; i < want.size(); i++) {
        diff[i / n] = std::max(diff[i / n], std::abs(got[i] - want[i]));
        size[i / n] = std::max(size[i / n], std::abs(want[i]));
        finite      = finite && std::isfinite(got[i]) && std::isfinite(want[i]);
    }
    check(finite, what + ": finite");
    for (auto* v : {&diff, &size})
        MPI_Allreduce(MPI_IN_PLACE, v->data(), v->size(), MPI_DOUBLE, MPI_MAX,
                      MPI_COMM_WORLD);
    double worst = 0.0;
    for (size_t v = 0; v < diff.size(); v++) {
        check(size[v] > 0.0, what + ": variable " + std::to_string(v) +
                                 " is not zero everywhere");
        worst = std::max(worst, diff[v] / size[v]);
    }
    check(worst < TOL, what + ": state differs");
    if (!rank)
        std::cout << what << ": largest relative difference " << worst
                  << std::endl;
}

}  // namespace

int main(int argc, char** argv) {
    int provided = 0;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    if (argc < 2) {
        if (!rank)
            std::cout << "usage: " << argv[0] << " PARAM_FILE" << std::endl;
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    bssn::readParamFile(argv[1], MPI_COMM_WORLD);
    // keep the mesh as built: no refinement when the context initializes
    bssn::BSSN_ENABLE_BLOCK_ADAPTIVITY = 1;
    m_uiMaxDepth                       = bssn::BSSN_MAXDEPTH;
    _InitializeHcurve(bssn::BSSN_DIM);

    const std::vector<double> plain = evolve(false, "dynamic,1");
    compare(plain, evolve(true, "dynamic,1"), "dynamic");
    compare(plain, evolve(true, "lpt"), "largest block first");

    if (!rank)
        std::cout << (failures ? "FAILED" : "PASS")
                  << " testRkUpdateInRhs: " << failures << " wrong, "
                  << bssn::BSSN_HYBRID_NTHREADS << " threads per rank"
                  << std::endl;
    MPI_Finalize();
    return failures ? 1 : 0;
}
