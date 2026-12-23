// testPunctureCore: which blocks is_puncture_block marks explicit. Blocks are
// unit cubes (interior [k, k+1] per axis, 3 padding points of 13). Exits nonzero on fail.
#include <mpi.h>

#include <cmath>
#include <cstdio>

#include "derivs.h"
#include "parameters.h"

namespace {
constexpr unsigned int PW     = 3;
constexpr unsigned int SZ[3]  = {13, 13, 13};
constexpr double H            = 1.0 / 6.0;  // interior of 7 points spans 1

// Block whose interior is [i, i+1] x [j, j+1] x [k, k+1].
bool marked(int i, int j, int k) {
    const double pmin[3] = {i - PW * H, j - PW * H, k - PW * H};
    const double pmax[3] = {i + 1 + PW * H, j + 1 + PW * H, k + 1 + PW * H};
    return is_puncture_block(pmin, pmax, SZ, PW);
}

// Number of marked blocks among the 64 with i, j, k in -2..1.
int count_marked() {
    int n = 0;
    for (int i = -2; i <= 1; ++i)
        for (int j = -2; j <= 1; ++j)
            for (int k = -2; k <= 1; ++k) n += marked(i, j, k);
    return n;
}

int fails = 0;
void expect(const char* what, int got, int want) {
    if (got != want) ++fails;
    std::printf("%-58s marked %2d, want %2d %s\n", what, got, want,
                got == want ? "ok" : "FAIL");
}

void place(double x, double y, double z) {
    bssn::BSSN_BH_LOC[0] = Point(x, y, z);
    bssn::BSSN_BH_LOC[1] = Point(100.0, 100.0, 100.0);  // far away
}
}  // namespace

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    const double eps = 1e-12;

    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS = 0.0;
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS = 1;
    place(0.5, 0.5, 0.5);
    expect("NBLOCKS 1, puncture inside a block", count_marked(), 1);
    place(0.5, 0.5, 0.0);
    expect("NBLOCKS 1, puncture exactly on a face", count_marked(), 2);
    place(0.5, 0.5, -eps);
    expect("NBLOCKS 1, puncture 1e-12 below a face (one-sided)", count_marked(), 1);
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS = 0;
    expect("NBLOCKS 0, radius 0: nothing", count_marked(), 0);

    // Radius alone (NBLOCKS 0) and on top of NBLOCKS 1 give the same sets here.
    for (unsigned int nb = 0; nb <= 1; ++nb) {
        bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS = nb;
        bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS  = 0.25;
        place(0.5, 0.5, -eps);
        expect(nb ? "NBLOCKS 1 + radius 0.25, 1e-12 below a face"
                  : "NBLOCKS 0 + radius 0.25, 1e-12 below a face",
               count_marked(), 2);
        place(eps, -eps, 0.5);
        expect("radius 0.25, 1e-12 off an edge", count_marked(), 4);
        place(-eps, eps, -eps);
        expect("radius 0.25, 1e-12 off a corner", count_marked(), 8);
        place(0.5, 0.5, 0.5);
        expect("radius 0.25, block center (0.5 from every face)", count_marked(), 1);
        place(0.5, 0.5, 0.8);
        expect("radius 0.25, 0.2 below the top face", count_marked(), 2);
    }
    // The face distance is to the interior, not to the padded box: 0.26 away is out.
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS = 1;
    place(0.5, 0.5, 0.74);
    expect("radius 0.25, 0.26 below the top face", count_marked(), 1);

    std::printf("%s\n", fails ? "testPunctureCore: FAIL" : "testPunctureCore: pass");
    MPI_Finalize();
    return fails ? 1 : 0;
}
