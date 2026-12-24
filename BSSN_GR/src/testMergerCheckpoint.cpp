/**
 * @brief The post-merger checkpoint (slot 3) is recorded only once it is whole.
 * Oracle: the files on disk, with one of them made impossible to open.
 * Catches a run that loses the snapshot and still records it as written.
 */
#include <mpi.h>

#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <string>
#include <vector>

#include "bssnChkptSchema.h"
#include "bssnCtx.h"
#include "meshUtils.h"
#include "octUtils.h"
#include "parameters.h"

namespace {

const std::string PREFIX = "testMergerCheckpoint_cp";

int rank                 = 0;
int failures             = 0;

// collective: every rank must agree that `ok` holds
void check(bool ok, const std::string& what) {
    int bad = ok ? 0 : 1;
    MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (!bad) return;
    if (!rank)
        std::cout << "FAIL " << what << " (" << bad << " ranks)" << std::endl;
    failures++;
}

std::string stepFile(unsigned int slot) {
    char name[256];
    chkpt_fname_step(name, sizeof(name), PREFIX, slot);
    return name;
}

std::string varFile(unsigned int slot, unsigned int r) {
    char name[256];
    chkpt_fname_var(name, sizeof(name), PREFIX, slot, r);
    return name;
}

// what the slot's step file says of the snapshot: "yes", "no" or "no file"
std::string recorded(unsigned int slot) {
    if (!std::filesystem::is_regular_file(stepFile(slot))) return "no file";
    json cp;
    std::ifstream(stepFile(slot)) >> cp;
    return cp.at("DENDRO_BSSN_MERGED_CHKPT_WRITTEN").get<bool>() ? "yes" : "no";
}

// the slot of the last normal checkpoint: they alternate, also at one step
unsigned int newest() {
    unsigned int slot = 9;
    chkpt_read_latest(PREFIX, slot);
    return slot;
}

void onRoot(const std::function<void()>& f) {
    MPI_Barrier(MPI_COMM_WORLD);
    if (!rank) f();
    MPI_Barrier(MPI_COMM_WORLD);
}

// a directory in the file's place cannot be opened for writing, even by root
void checkBlocked(bssn::BSSNCtx& ctx, const std::string& blocked) {
    bssn::BSSN_MERGED_CHKPT_WRITTEN = false;
    onRoot([&] {
        std::filesystem::remove(blocked);
        std::filesystem::create_directory(blocked);
    });

    check(ctx.write_checkpt() == 0, "normal slot, " + blocked + " blocked");
    check(!bssn::BSSN_MERGED_CHKPT_WRITTEN, "not latched, " + blocked);
    check(recorded(newest()) == "no",
          "the normal slot says not written, " + blocked);

    onRoot([&] { std::filesystem::remove(blocked); });
    check(ctx.write_checkpt() == 0, "normal slot, " + blocked + " writable");
    check(bssn::BSSN_MERGED_CHKPT_WRITTEN, "latched on retry, " + blocked);
    check(std::filesystem::is_regular_file(blocked), "written, " + blocked);
    check(recorded(newest()) == "yes" && recorded(3) == "yes",
          "both slots say written, " + blocked);

    onRoot([&] { std::filesystem::remove(blocked); });
    ctx.write_checkpt();
    check(!std::filesystem::exists(blocked), "written once, " + blocked);
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    MPI_Comm comm = MPI_COMM_WORLD;
    int npes      = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &npes);
    if (argc < 2) {
        if (!rank)
            std::cout << "usage: " << argv[0] << " PARAM_FILE" << std::endl;
        MPI_Abort(comm, 1);
    }
    bssn::readParamFile(argv[1], comm);
    bssn::BSSN_CHKPT_FILE_PREFIX = PREFIX;

    m_uiMaxDepth                 = bssn::BSSN_MAXDEPTH;
    _InitializeHcurve(bssn::BSSN_DIM);
    std::vector<ot::TreeNode> octree;
    createRegularOctree(octree, 3, bssn::BSSN_DIM, m_uiMaxDepth, comm);
    ot::Mesh* mesh =
        ot::createMesh(octree.data(), octree.size(), bssn::BSSN_ELE_ORDER, comm,
                       0, ot::SM_TYPE::FDM, bssn::BSSN_DENDRO_GRAIN_SZ);

    {
        bssn::BSSNCtx ctx(mesh);
        bssn::BSSN_BH_LOC[0] = Point(0.04, 0.0, 0.0);
        bssn::BSSN_BH_LOC[1] = Point(-0.04, 0.0, 0.0);

        checkBlocked(ctx, stepFile(3));
        // a failure that only the last rank sees
        checkBlocked(ctx, varFile(3, npes - 1));
    }
    delete mesh;

    onRoot([] {
        for (const auto& f : std::filesystem::directory_iterator("."))
            if (f.path().filename().string().rfind(PREFIX, 0) == 0)
                std::filesystem::remove(f.path());
    });
    if (!rank)
        std::cout << (failures ? "FAILED" : "PASS")
                  << " testMergerCheckpoint: " << failures << " wrong, " << npes
                  << " ranks" << std::endl;
    MPI_Finalize();
    return failures ? 1 : 0;
}
