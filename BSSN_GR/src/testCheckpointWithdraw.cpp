/**
 * @brief A killed or failed checkpoint write never costs the last whole one.
 * Oracle: the step file, which marks a slot whole, is looked up while the last
 * rank still writes its fields, held there by a pipe in the file's place; the
 * files a kill leaves at that moment must restore an earlier step exactly.
 */
#include <fcntl.h>
#include <mpi.h>
#include <poll.h>
#include <sys/stat.h>
#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

#include "bssnChkptSchema.h"
#include "bssnCtx.h"
#include "meshUtils.h"
#include "octUtils.h"
#include "parameters.h"

namespace {

namespace fs             = std::filesystem;
const std::string PREFIX = "testCheckpointWithdraw_cp";

int rank                 = 0;
int npes                 = 1;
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

void onRoot(const std::function<void()>& f) {
    MPI_Barrier(MPI_COMM_WORLD);
    if (!rank) f();
    MPI_Barrier(MPI_COMM_WORLD);
}

std::string stepFile(unsigned int slot, bool legacyName = false) {
    char name[256];
    (legacyName ? chkpt_fname_step_legacy_gpu : chkpt_fname_step)(
        name, sizeof(name), PREFIX, slot);
    return name;
}

ot::Mesh* newMesh() {
    std::vector<ot::TreeNode> octree;
    createRegularOctree(octree, 3, bssn::BSSN_DIM, m_uiMaxDepth,
                        MPI_COMM_WORLD);
    return ot::createMesh(octree.data(), octree.size(), bssn::BSSN_ELE_ORDER,
                          MPI_COMM_WORLD, 0, ot::SM_TYPE::FDM,
                          bssn::BSSN_DENDRO_GRAIN_SZ);
}

// a run at `step`, every field equal to the step number
int writeAt(bssn::BSSNCtx& ctx, unsigned int step) {
    DendroScalar* evar[bssn::BSSN_NUM_VARS];
    ctx.get_evolution_vars().to_2d(evar);
    for (auto* v : evar)
        std::fill_n(v, ctx.get_mesh()->getDegOfFreedom(), (double)step);
    ts::TSInfo ts = ctx.get_ts_info();
    ts._m_uiStep  = step;
    ctx.set_ts_info(ts);
    return ctx.write_checkpt();
}

std::string lastVar(unsigned int slot) {
    char name[256];
    chkpt_fname_var(name, sizeof(name), PREFIX, slot, npes - 1);
    return name;
}

// write a checkpoint and leave the files as a kill would while the last rank
// writes its fields: new fields, and the step files of that moment. Whichever
// slot it picks, a pipe is there. Returns true if the slot had a step file
// then.
bool killedWrite(bssn::BSSNCtx& ctx, unsigned int step) {
    const std::vector<std::string> marks = {stepFile(0), stepFile(0, true),
                                            stepFile(1), stepFile(1, true),
                                            PREFIX + ".latest"};
    int slot                             = -1;
    bool seen                            = false;
    std::vector<char> written;
    std::thread reader;
    pollfd pipes[2];
    if (rank == npes - 1) {
        for (int n = 0; n < 2; n++) {
            fs::rename(lastVar(n), lastVar(n) + ".before");
            if (mkfifo(lastVar(n).c_str(), 0600)) MPI_Abort(MPI_COMM_WORLD, 2);
            pipes[n] = {open(lastVar(n).c_str(), O_RDONLY | O_NONBLOCK), POLLIN,
                        0};
        }
        reader = std::thread([&] {
            // the first data shows the slot; the writer then waits for us
            if (poll(pipes, 2, 60000) < 1) MPI_Abort(MPI_COMM_WORLD, 3);
            slot = pipes[0].revents ? 0 : 1;
            // time for rank 0 to write a step file it should not
            std::this_thread::sleep_for(std::chrono::milliseconds(500));
            seen =
                fs::exists(marks[2 * slot]) || fs::exists(marks[2 * slot + 1]);
            for (const auto& f : marks)
                if (fs::exists(f)) fs::copy_file(f, f + ".then");
            std::vector<char> buf(1 << 20);
            while (poll(&pipes[slot], 1, 60000) == 1) {
                const ssize_t n = read(pipes[slot].fd, buf.data(), buf.size());
                if (n <= 0) break;
                written.insert(written.end(), buf.begin(), buf.begin() + n);
            }
        });
    }
    MPI_Barrier(MPI_COMM_WORLD);
    writeAt(ctx, step);
    if (reader.joinable()) {
        reader.join();
        for (int n = 0; n < 2; n++) {
            close(pipes[n].fd);
            fs::remove(lastVar(n));
            fs::rename(lastVar(n) + ".before", lastVar(n));
        }
        std::ofstream(lastVar(slot), std::ios::binary)
            .write(written.data(), written.size());
        for (const auto& f : marks) {
            fs::remove(f);
            if (fs::exists(f + ".then")) fs::rename(f + ".then", f);
        }
    }
    MPI_Allreduce(MPI_IN_PLACE, &seen, 1, MPI_CXX_BOOL, MPI_LOR,
                  MPI_COMM_WORLD);
    return seen;
}

// the state is that of `step`, in the step count and in every field
void checkState(bssn::BSSNCtx& ctx, unsigned int step) {
    check(ctx.get_ts_info()._m_uiStep == step,
          "restored step " + std::to_string(step));
    DendroScalar* evar[bssn::BSSN_NUM_VARS];
    ctx.get_evolution_vars().to_2d(evar);
    ot::Mesh* mesh = ctx.get_mesh();
    bool same      = true;
    for (const auto* v : evar)
        for (size_t n = mesh->getNodeLocalBegin(); n < mesh->getNodeLocalEnd();
             n++)
            same = same && v[n] == (double)step;
    check(same, "restored the fields of step " + std::to_string(step));
}

// the step a slot's step file names, or -1; the same on all ranks
int stepIn(unsigned int slot) {
    int step = -1;
    if (!rank && fs::exists(stepFile(slot))) {
        json cp;
        std::ifstream(stepFile(slot)) >> cp;
        step = cp.at("DENDRO_TS_STEP_CURRENT").get<int>();
    }
    MPI_Bcast(&step, 1, MPI_INT, 0, MPI_COMM_WORLD);
    return step;
}

}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    MPI_Comm comm = MPI_COMM_WORLD;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &npes);
    if (argc < 2) {
        if (!rank)
            std::cout << "usage: " << argv[0] << " PARAM_FILE" << std::endl;
        MPI_Abort(comm, 1);
    }
    bssn::readParamFile(argv[1], comm);
    bssn::BSSN_CHKPT_FILE_PREFIX = PREFIX;
    // small enough that every rank keeps elements and writes
    bssn::BSSN_DENDRO_GRAIN_SZ   = 10;
    m_uiMaxDepth                 = bssn::BSSN_MAXDEPTH;
    _InitializeHcurve(bssn::BSSN_DIM);

    auto* ctx               = new bssn::BSSNCtx(newMesh());

    // steps 10 and 20 at frequency 10 fill slots 1 and 0. At frequency 12 the
    // step count alone would send step 24 to slot 0, the newest.
    bssn::BSSN_CHECKPT_FREQ = 10;
    check(writeAt(*ctx, 10) == 0 && writeAt(*ctx, 20) == 0, "two checkpoints");
    check(stepIn(1) == 10 && stepIn(0) == 20, "steps 10 and 20 in the slots");
    // a slot left by an old GPU run has its step file under another name
    onRoot([] { fs::copy_file(stepFile(1), stepFile(1, true)); });
    bssn::BSSN_CHECKPT_FREQ = 12;
    check(!killedWrite(*ctx, 24),
          "no step file while the slot's fields are being written");
    check(ctx->restore_checkpt() == 0, "restore after the kill");
    checkState(*ctx, 20);

    check(writeAt(*ctx, 24) == 0 && stepIn(0) == 20 && stepIn(1) == 24,
          "the first write after a restore keeps the restored slot");

    // writes that fail leave their slot unmarked and the whole one alone, each
    // time: a folder is where the last rank's fields, then the horizons, go
    const std::string blocked[] = {lastVar(0),
                                   PREFIX + "_aeh_solver_checkpt-cp0.json"};
    unsigned int step           = 24;
    for (const auto& file : blocked) {
        onRoot([&] { fs::remove(file), fs::create_directory(file); });
        for (int n = 0; n < 2; n++)
            check(writeAt(*ctx, step += 12) != 0 && stepIn(0) == -1 &&
                      stepIn(1) == 24,
                  "a failed write of " + file + " keeps step 24");
        onRoot([&] { fs::remove(file); });
    }
    check(ctx->restore_checkpt() == 0, "restore after failed writes");
    checkState(*ctx, 24);
    check(writeAt(*ctx, 84) == 0 && stepIn(0) == 84 && stepIn(1) == 24,
          "a good write goes to the other slot");
    check(ctx->restore_checkpt() == 0, "restore the newest");
    checkState(*ctx, 84);
    ot::Mesh* mesh = ctx->get_mesh();
    delete ctx;
    delete mesh;

    onRoot([] {
        for (const auto& f : fs::directory_iterator("."))
            if (f.path().filename().string().rfind(PREFIX, 0) == 0)
                fs::remove(f.path());
    });
    if (!rank)
        std::cout << (failures ? "FAILED" : "PASS")
                  << " testCheckpointWithdraw: " << failures << " wrong, "
                  << npes << " ranks" << std::endl;
    MPI_Finalize();
    return failures ? 1 : 0;
}
