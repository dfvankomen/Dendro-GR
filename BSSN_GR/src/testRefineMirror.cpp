/**
 * @brief Elements that mirror each other refine alike.
 * Oracle: symmetry. The mesh, the field and the holes are symmetric about the
 * orbital plane z = 0, so the wavelet tolerance and the refinement flags must
 * be too. Catches a tolerance or a radius measured from an element's corner.
 */
#include <mpi.h>

#include <cmath>
#include <functional>
#include <iostream>
#include <map>
#include <tuple>
#include <vector>

#include "dataUtils.h"
#include "grUtils.h"
#include "gwExtract.h"
#include "meshUtils.h"
#include "octUtils.h"
#include "parameters.h"

namespace {

constexpr unsigned int LEV = 4;
constexpr double L         = 50.0;  // half the box

int failures               = 0;

void setParameters() {
    m_uiMaxDepth                       = 9;
    bssn::BSSN_ELE_ORDER               = 6;
    bssn::BSSN_MINDEPTH                = 1;
    bssn::BSSN_MAX_MESH_ELEMENTS       = 0;
    bssn::BSSN_WAVELET_TOL             = 1e-5;
    bssn::BSSN_GW_REFINE_WTOL          = 1e-4;
    bssn::BSSN_WAVELET_TOL_MAX         = 1e-3;
    bssn::BSSN_WAVELET_TOL_FUNCTION_R0 = 3.0;
    bssn::BSSN_WAVELET_TOL_FUNCTION_R1 = 12.0;
    bssn::BSSN_BH1_MASS                = 0.667;
    bssn::BSSN_BH2_MASS                = 0.333;
    bssn::BSSN_BH_LOC[0]               = Point(2.0, 0.0, 0.0);
    bssn::BSSN_BH_LOC[1]               = Point(-4.0, 0.0, 0.0);
    bssn::BH1              = bssn::BH(0.667, 2.0, 0.0, 0.0, 0, 0, 0, 0, 0, 0);
    bssn::BH2              = bssn::BH(0.333, -4.0, 0.0, 0.0, 0, 0, 0, 0, 0, 0);
    GW::BSSN_GW_NUM_RADAII = 6;
    for (unsigned int i = 0; i < GW::BSSN_GW_NUM_RADAII; i++)
        GW::BSSN_GW_RADAII[i] = 50.0 + 10.0 * i;
}

// every tolerance function, at a time when it varies in space
void checkTolerance() {
    const double size = 2 * L / (1u << LEV);
    double hx[3]      = {size / 6, size / 6, size / 6};
    for (unsigned int fn = 1; fn <= 6; fn++) {
        bssn::BSSN_USE_WAVELET_TOL_FUNCTION = fn;
        int bad                             = 0;
        double lo = HUGE_VAL, hi = 0.0;
        for (int i = 0; i < 16; i++)
            for (int j = 0; j < 16; j++)
                for (int k = 8; k < 16; k++) {
                    const double x = i * size - L, y = j * size - L,
                                 z  = k * size - L;
                    const double up = bssn::computeWTolDCoords(x, y, z, hx);
                    const double down =
                        bssn::computeWTolDCoords(x, y, -z - size, hx);
                    if (std::fabs(up - down) > 1e-12 * up) bad++;
                    lo = std::min(lo, up), hi = std::max(hi, up);
                }
        const bool ok = !bad && lo < hi;
        if (!ok) failures++;
        std::cerr << (ok ? "ok   " : "FAIL ") << "tolerance function " << fn
                  << ": " << bad << " of 2048 pairs differ, range " << lo
                  << " to " << hi << std::endl;
    }
}

// a coarse element with a corner in a hole gets the finest tolerance, though
// its center is far from both holes
void checkCoarseAtHole() {
    bssn::BSSN_USE_WAVELET_TOL_FUNCTION = 1;
    const double size                   = 48.0;
    const Point hole                    = bssn::BSSN_BH_LOC[0];
    int bad                             = 0;
    for (int oct = 0; oct < 8; oct++) {
        double h[3] = {size / 6, size / 6, size / 6};
        if (bssn::computeWTolDCoords(hole.x() - (oct & 1 ? size : 0),
                                     hole.y() - (oct & 2 ? size : 0),
                                     hole.z() - (oct & 4 ? size : 0),
                                     h) != bssn::BSSN_WAVELET_TOL)
            bad++;
    }
    if (bad) failures++;
    std::cerr << (bad ? "FAIL " : "ok   ")
              << "coarse element at a hole: " << bad
              << " of 8 octants miss the finest tolerance" << std::endl;
}

// elements whose flag differs from that of their mirror image
int mismatches(ot::Mesh* mesh, unsigned int& nSplit) {
    const auto flags = mesh->getAllRefinementFlags();
    const ot::TreeNode* node =
        mesh->getAllElements().data() + mesh->getElementLocalBegin();
    const unsigned int size = 1u << (m_uiMaxDepth - LEV);
    std::map<std::tuple<unsigned, unsigned, unsigned>, unsigned int> at;
    for (size_t e = 0; e < flags.size(); e++)
        at[{node[e].getX(), node[e].getY(), node[e].getZ()}] = flags[e];
    int bad = 0;
    nSplit  = 0;
    for (const auto& [p, flag] : at) {
        const auto [x, y, z] = p;
        if (flag == OCT_SPLIT) nSplit++;
        if (at.at({x, y, (1u << m_uiMaxDepth) - z - size}) != flag) bad++;
    }
    return bad;
}

void checkFlags(ot::Mesh* mesh, double amrRadius, double amp) {
    bssn::BSSN_BH1_AMR_R = bssn::BSSN_BH2_AMR_R = amrRadius;
    const std::function<void(double, double, double, double*)> field =
        [amp](double x, double y, double z, double* v) {
            const double r2 = x * x + y * y + z * z;
            v[0] = amp * std::cos(0.55 * std::sqrt(r2)) * std::exp(-r2 / 900);
        };
    double* u  = mesh->createCGVector<double>(field, 1);
    double* uz = mesh->createUnZippedVector<double>(1);
    mesh->readFromGhostBegin(u, 1);
    mesh->readFromGhostEnd(u, 1);
    mesh->unzip(u, uz, 1);

    const double* vars[1]   = {uz};
    const unsigned int id[] = {0};
    const std::function<double(double, double, double, double*)> tol =
        bssn::computeWTolDCoords;
    unsigned int nPlain = 0;  // splits without the cutoff at the holes
    for (const bool add : {false, true}) {
        if (add) {
            std::vector<unsigned int> none(mesh->getNumLocalMeshElements(),
                                           OCT_NO_CHANGE);
            mesh->setMeshRefinementFlags(none);
            bssn::addRemeshWAMR(mesh, vars, id, 1, tol, 0.2);
        } else {
            bssn::isReMeshWAMR(mesh, vars, id, 1, tol, 0.2);
        }
        unsigned int nSplit = 0;
        const int bad       = mismatches(mesh, nSplit);
        // a wide hole radius must keep some elements from splitting
        const bool cut      = !add || amrRadius < 10.0 || nSplit < nPlain;
        if (!add) nPlain = nSplit;
        const bool ok = !bad && nSplit > 0 && cut;
        if (!ok) failures++;
        std::cerr << (ok ? "ok   " : "FAIL ")
                  << (add ? "addRemeshWAMR" : "isReMeshWAMR") << ", amplitude "
                  << amp << ", AMR radius " << amrRadius << ": " << bad
                  << " flags differ from the mirror image, " << nSplit
                  << " splits" << std::endl;
    }
    delete[] u;
    delete[] uz;
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    std::cout.setstate(std::ios::failbit);  // the mesh code is chatty
    setParameters();
    _InitializeHcurve(m_uiDim);
    bssn::BSSN_BH1_AMR_R = bssn::BSSN_BH2_AMR_R = 1.0;

    bssn::BSSN_CURRENT_RK_COORD_TIME            = 1000.0;
    checkTolerance();
    checkCoarseAtHole();

    std::vector<ot::TreeNode> octree;
    createRegularOctree(octree, LEV, m_uiDim, m_uiMaxDepth, MPI_COMM_SELF);
    ot::Mesh* mesh =
        ot::createMesh(octree.data(), octree.size(), 6, MPI_COMM_SELF, 0,
                       ot::SM_TYPE::FDM, 1, 0.1, 2);
    mesh->setDomainBounds(Point(-L, -L, -L), Point(L, L, L));
    // function 6 varies in space late, and is one number early
    bssn::BSSN_USE_WAVELET_TOL_FUNCTION = 6;
    checkFlags(mesh, 1.0, 1e-2);
    bssn::BSSN_CURRENT_RK_COORD_TIME = 0.0;
    checkFlags(mesh, 15.0, 3e-1);
    delete mesh;

    std::cerr << (failures ? "FAILED" : "PASS")
              << " testRefineMirror: " << failures << " wrong" << std::endl;
    MPI_Finalize();
    return failures ? 1 : 0;
}
