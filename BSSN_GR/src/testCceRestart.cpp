/** @brief A worldtube file continued after a kill and a restore equals one
 * written without stopping, in every dataset, byte for byte.
 * Oracle: the uninterrupted file. Catches a restart that erases the file,
 * repeats rows from after the checkpoint, or keeps a row torn by the kill.
 * Serial, no MPI; files are named by process id, so copies may run at once. */
#include <hdf5.h>
#include <signal.h>
#include <sys/wait.h>
#include <unistd.h>

#include <cmath>
#include <cstdio>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "cceH5Dat.h"
#include "cceWorldtube.h"

namespace {

constexpr unsigned int NUM_STEPS = 12;
constexpr unsigned int NUM_COLS  = 6;  // time and 5 points

double time_of(const unsigned int step) { return 0.1017 * step; }

std::vector<std::string> legend() {
    std::vector<std::string> l{"time"};
    for (unsigned int i = 1; i < NUM_COLS; i++) l.push_back(std::to_string(i));
    return l;
}

const std::vector<std::string>& names() {
    return bssn::cce::cce_dataset_names();
}

std::vector<double> row_of(const unsigned int dataset, const unsigned int step) {
    std::vector<double> row{time_of(step)};
    for (unsigned int c = 1; c < NUM_COLS; c++)
        row.push_back(std::sin(1.0 + dataset + 0.37 * c * step));
    return row;
}

void write_step(cce_io::H5DatFile& f, const unsigned int step) {
    for (unsigned int d = 0; d < names().size(); d++)
        f.append_row(names()[d], row_of(d, step));
    f.flush();
}

void declare(cce_io::H5DatFile& f) {
    for (const auto& name : names()) f.create_dataset(name, legend());
}

// Runs `work` in a child that then dies by SIGKILL, so nothing closes the file.
void run_and_kill(const std::function<void()>& work) {
    const pid_t pid = fork();
    if (pid == 0) {
        try {
            work();
        } catch (const std::exception& e) {
            std::cerr << e.what() << std::endl;
            _exit(3);
        }
        raise(SIGKILL);
    }
    int status = 0;
    waitpid(pid, &status, 0);
    if (!WIFSIGNALED(status) || WTERMSIG(status) != SIGKILL)
        throw std::runtime_error("the writer child did not die by SIGKILL");
}

// A run restored at step `restore` (0: a fresh run), killed after writing
// steps [restore, last).
void killed_run(const std::string& path, const unsigned int restore,
                const unsigned int last) {
    run_and_kill([&] {
        const bool continued = restore > 0 || std::filesystem::exists(path);
        cce_io::H5DatFile f(path, continued);
        declare(f);
        if (continued) f.trim_from(time_of(restore));
        for (unsigned int s = restore; s < last; s++) write_step(f, s);
    });
}

// The restarted run: restored at step `restore`, writes from the first row
// trimmed to the end and closes.
hsize_t finish(const std::string& path, const unsigned int restore) {
    cce_io::H5DatFile f(path, true);
    declare(f);
    const hsize_t kept = f.trim_from(time_of(restore));
    for (unsigned int s = kept; s < NUM_STEPS; s++) write_step(f, s);
    return kept;
}

// The row of `step` torn by a kill: only the first `torn` datasets get it,
// dataset d with time `time_of_dataset(d)`.
void torn_step(const std::string& path, const unsigned int step,
               const unsigned int torn,
               const std::function<double(unsigned int)>& time_of_dataset) {
    run_and_kill([&] {
        cce_io::H5DatFile f(path, true);
        declare(f);
        f.trim_from(time_of(step + 1));
        for (unsigned int d = 0; d < torn; d++) {
            std::vector<double> row = row_of(d, step);
            row[0]                  = time_of_dataset(d);
            f.append_row(names()[d], row);
        }
        f.flush();
    });
}

std::vector<double> read_all(hid_t file, const std::string& name,
                             hsize_t dims[2]) {
    const hid_t ds = H5Dopen2(file, (name + ".dat").c_str(), H5P_DEFAULT);
    if (ds < 0) throw std::runtime_error("cannot open dataset " + name);
    const hid_t sp = H5Dget_space(ds);
    H5Sget_simple_extent_dims(sp, dims, nullptr);
    std::vector<double> data(dims[0] * dims[1]);
    if (!data.empty())
        if (H5Dread(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT,
                    data.data()) < 0)
            throw std::runtime_error("cannot read dataset " + name);
    H5Sclose(sp);
    H5Dclose(ds);
    return data;
}

// Datasets of `path` that differ from those of `reference`, in shape or bytes.
unsigned int differing_datasets(const std::string& path,
                                const std::string& reference) {
    const hid_t a = H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    const hid_t b = H5Fopen(reference.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT);
    if (a < 0 || b < 0) return names().size();
    unsigned int differ = 0;
    for (const auto& name : names()) {
        hsize_t da[2], db[2];
        const std::vector<double> x = read_all(a, name, da);
        const std::vector<double> y = read_all(b, name, db);
        const bool same = da[0] == db[0] && da[1] == db[1] &&
                          (x.empty() || std::memcmp(x.data(), y.data(),
                                                    x.size() * sizeof(double)) == 0);
        if (!same) differ++;
    }
    H5Fclose(a);
    H5Fclose(b);
    return differ;
}

}  // namespace

int main() {
    const std::string tag = "testCceRestart_" + std::to_string(getpid());
    const std::string straight = tag + "_straight.h5";
    const std::string path     = tag + "_restarted.h5";
    const double nan           = std::numeric_limits<double>::quiet_NaN();
    int failures               = 0;

    auto check = [&](const char* what, const hsize_t kept,
                     const hsize_t expected_kept) {
        const unsigned int differ = differing_datasets(path, straight);
        const bool ok             = differ == 0 && kept == expected_kept;
        std::cout << (ok ? "ok   " : "FAIL ") << what << ": kept " << kept
                  << " rows (expected " << expected_kept << "), " << differ
                  << " of " << names().size() << " datasets differ"
                  << std::endl;
        if (!ok) failures++;
        std::remove(path.c_str());
    };

    try {
        run_and_kill([&] {
            cce_io::H5DatFile f(straight);
            declare(f);
            for (unsigned int s = 0; s < NUM_STEPS; s++) write_step(f, s);
        });

        // rows to 8 written, killed, restored at 5; then restored at 3 and 6
        // with kills, and at 9 to finish
        killed_run(path, 0, 8);
        check("killed past the checkpoint", finish(path, 5), 5);

        killed_run(path, 0, 8);
        killed_run(path, 3, 7);
        killed_run(path, 6, 11);
        check("restarted three times", finish(path, 9), 9);

        // a torn row is the last one; restoring past it shows it is caught
        const unsigned int all = names().size();
        killed_run(path, 0, 8);
        torn_step(path, 8, 20, time_of);
        check("torn row, in 20 datasets only", finish(path, 10), 8);

        killed_run(path, 0, 8);
        torn_step(path, 8, all, [](unsigned int) { return 0.0; });
        check("torn row, time not increasing", finish(path, 10), 8);

        killed_run(path, 0, 8);
        torn_step(path, 8, all, [&](unsigned int d) {
            return d + 1 == all ? nan : time_of(8);
        });
        check("torn row, time NaN in the last dataset", finish(path, 10), 8);

        killed_run(path, 0, 8);
        torn_step(path, 8, all, [&](unsigned int d) {
            return d + 1 == all ? time_of(7) + 0.01 : time_of(8);
        });
        check("torn row, time differs in the last dataset", finish(path, 10),
              8);

        check("file missing on restore", finish(path, 5), 0);

        run_and_kill([&] {
            cce_io::H5DatFile f(path);
            declare(f);
        });
        check("restore before the first output, empty file", finish(path, 0),
              0);

        killed_run(path, 0, 8);
        check("restore at the first output", finish(path, 0), 0);

        // a restart with another CCE_LMAX has another number of points
        killed_run(path, 0, 8);
        bool mismatch = false;
        try {
            cce_io::H5DatFile f(path, true);
            std::vector<std::string> longer = legend();
            longer.push_back("extra");
            f.create_dataset(names()[0], longer);
        } catch (const std::runtime_error&) {
            mismatch = true;
        }
        std::cout << (mismatch ? "ok   " : "FAIL ")
                  << "other number of columns is refused" << std::endl;
        if (!mismatch) failures++;
        check("rows kept after the refusal", finish(path, 8), 8);

        std::ofstream(path) << "not an HDF5 file";
        bool refused = false;
        try {
            cce_io::H5DatFile f(path, true);
        } catch (const std::runtime_error&) {
            refused = true;
        }
        std::ifstream in(path);
        const std::string left((std::istreambuf_iterator<char>(in)), {});
        const bool ok = refused && left == "not an HDF5 file";
        std::cout << (ok ? "ok   " : "FAIL ")
                  << "unreadable file is refused and left as it is" << std::endl;
        if (!ok) failures++;
        std::remove(path.c_str());
    } catch (const std::exception& e) {
        std::cout << "FAIL " << e.what() << std::endl;
        failures++;
    }
    std::remove(straight.c_str());
    std::cout << (failures ? "FAIL" : "PASS") << " testCceRestart" << std::endl;
    return failures ? 1 : 0;
}
