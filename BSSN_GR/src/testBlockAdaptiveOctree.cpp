/**
 * @brief blockAdaptiveOctree fills exactly the box it is given.
 * Oracle: the box corners in octree units, and the node count they imply.
 * Catches an axis that takes its range from another axis.
 */
#include <mpi.h>

#include <algorithm>
#include <iostream>
#include <vector>

#include "grUtils.h"
#include "parameters.h"

namespace {

constexpr unsigned int MAX_DEPTH = 6;
constexpr unsigned int REG_LEV   = 4;
constexpr unsigned int STEP      = 1u << (MAX_DEPTH - REG_LEV);
// the domain is [-8, 8]^3, so one unit of length is 4 octree units
constexpr double HALF_WIDTH      = 8.0;

// half-widths and center
int checkBox(double hx, double hy, double hz, double cx = 0, double cy = 0,
             double cz = 0) {
    std::vector<ot::TreeNode> nodes;
    bssn::blockAdaptiveOctree(nodes, Point(cx - hx, cy - hy, cz - hz),
                              Point(cx + hx, cy + hy, cz + hz),
                              REG_LEV, MAX_DEPTH, MPI_COMM_SELF);

    unsigned int lo[3] = {~0u, ~0u, ~0u}, hi[3] = {0, 0, 0};
    for (const auto& n : nodes) {
        const unsigned int c[3] = {n.getX(), n.getY(), n.getZ()};
        for (int d = 0; d < 3; d++) {
            lo[d] = std::min(lo[d], c[d]);
            hi[d] = std::max(hi[d], c[d] + STEP);
        }
    }

    int wrong           = 0;
    size_t count        = 1;
    const double half[] = {hx, hy, hz}, mid[] = {cx, cy, cz};
    for (int d = 0; d < 3; d++) {
        const unsigned int wantLo = 4 * (HALF_WIDTH + mid[d] - half[d]);
        const unsigned int wantHi = 4 * (HALF_WIDTH + mid[d] + half[d]);
        count *= (wantHi - wantLo) / STEP;
        if (lo[d] != wantLo || hi[d] != wantHi) {
            std::cout << "FAIL box (" << hx << ", " << hy << ", " << hz
                      << ") axis " << d << ": [" << lo[d] << ", " << hi[d]
                      << "], expected [" << wantLo << ", " << wantHi << "]"
                      << std::endl;
            wrong++;
        }
    }
    if (nodes.size() != count) {
        std::cout << "FAIL box (" << hx << ", " << hy << ", " << hz << "): "
                  << nodes.size() << " nodes, expected " << count << std::endl;
        wrong++;
    }
    return wrong;
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    m_uiMaxDepth        = MAX_DEPTH;
    bssn::BSSN_MAXDEPTH = MAX_DEPTH;
    for (int d = 0; d < 3; d++) {
        bssn::BSSN_COMPD_MIN[d]  = -HALF_WIDTH;
        bssn::BSSN_COMPD_MAX[d]  = HALF_WIDTH;
        bssn::BSSN_OCTREE_MIN[d] = 0.0;
        bssn::BSSN_OCTREE_MAX[d] = 1u << MAX_DEPTH;
    }
    _InitializeHcurve(3);

    // cubic, wider in x, wider in y, off the origin
    const int wrong =
        checkBox(4, 4, 4) + checkBox(6, 3, 1) + checkBox(3, 6, 1) +
        checkBox(3, 2, 1, 1, -2, 3);

    std::cout << (wrong ? "FAILED" : "PASS")
              << " testBlockAdaptiveOctree: 4 boxes, " << wrong << " wrong"
              << std::endl;
    MPI_Finalize();
    return wrong ? 1 : 0;
}
