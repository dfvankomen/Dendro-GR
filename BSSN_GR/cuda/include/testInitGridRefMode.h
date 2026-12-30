/**
 * @brief Shared by the CPU and GPU halves of testInitGridRefMode. The two
 * context headers both define bssn::VL, so no file can include both.
 */
#pragma once

#include <mpi.h>

#include <ostream>
#include <vector>

#include "meshUtils.h"
#include "octUtils.h"
#include "parameters.h"

struct Counts {
    DendroIntL elements, nodes;
    bool operator==(const Counts& o) const {
        return elements == o.elements && nodes == o.nodes;
    }
};

inline std::ostream& operator<<(std::ostream& out, const Counts& c) {
    return out << c.elements << " elements, " << c.nodes << " nodes";
}

/** @brief Global counts after Ctx::initialize() from a level-3 mesh. */
template <typename Ctx>
Counts initialGrid() {
    std::vector<ot::TreeNode> octree;
    createRegularOctree(octree, 3, bssn::BSSN_DIM, m_uiMaxDepth,
                        MPI_COMM_WORLD);
    ot::Mesh* mesh = ot::createMesh(
        octree.data(), octree.size(), bssn::BSSN_ELE_ORDER, MPI_COMM_WORLD, 1,
        ot::SM_TYPE::FDM, bssn::BSSN_DENDRO_GRAIN_SZ);
    mesh->setDomainBounds(Point(bssn::BSSN_GRID_MIN_X, bssn::BSSN_GRID_MIN_Y,
                                bssn::BSSN_GRID_MIN_Z),
                          Point(bssn::BSSN_GRID_MAX_X, bssn::BSSN_GRID_MAX_Y,
                                bssn::BSSN_GRID_MAX_Z));
    Ctx* ctx = new Ctx(mesh);
    ctx->initialize();
    mesh            = ctx->get_mesh();  // initialize() replaces the mesh
    DendroIntL n[2] = {mesh->getNumLocalMeshElements(),
                       mesh->getNumLocalMeshNodes()};
    MPI_Allreduce(MPI_IN_PLACE, n, 2, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    delete ctx;
    delete mesh;
    return {n[0], n[1]};
}

/** @brief initialGrid() with the CPU context. */
Counts initialGridCpu();
