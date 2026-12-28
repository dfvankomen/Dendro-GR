// testPunctureCore: which blocks is_puncture_block marks explicit (unit cubes,
// 3 padding points of 13), and which points the per-point core makes explicit
// when the same cubes are grouped into blocks differently above and below the
// plane. Oracle: the exact grad_*_explicit / compact values; catches a scheme
// that follows the block grouping instead of the position. With a ramp, the
// oracle is the blend of those two values by position. Exits nonzero on fail.
#include <mpi.h>

#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <vector>

#include "derivatives.h"
#include "derivs.h"
#include "parameters.h"

namespace {
constexpr unsigned int PW     = 3;
constexpr unsigned int SZ[3]  = {13, 13, 13};
constexpr double H            = 1.0 / 6.0;  // interior of 7 points spans 1

// Block with interior corner (x, y, z) and the given interior width.
bool marked(double x, double y, double z, double width = 1.0) {
    const double pad     = PW * H * width;
    const double pmin[3] = {x - pad, y - pad, z - pad};
    const double pmax[3] = {x + width + pad, y + width + pad, z + width + pad};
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

// Mirror grouping: the region [0, 2W]^2 x [-2W, 2W] of octants W wide (6
// intervals each) is one 2x2x2-octant block above z = 0 and eight one-octant
// blocks below. A puncture just off the y = 0 face, on the plane, with a 0.5
// core: the old rule makes the whole upper block explicit but leaves the
// lower corner octant (0.535 away) compact (the 49.4M remesh of the q=2 run).
constexpr double W     = 0.390625;
constexpr double HM    = W / 6.0;
constexpr double PX    = 0.025;
constexpr double PY    = -1e-10;
constexpr double R_PT  = 0.5;
using Lattice          = std::array<long, 3>;  // point / HM, integers
enum Scheme { COMPACT = 0, EXPLICIT = 1, AMBIGUOUS = 2 };

double field(double x, double y, double z) {  // even in z
    return std::exp(-(x * x + y * y + z * z)) * (1.0 + 0.3 * std::sin(5 * x + 3 * y)) +
           0.2 * std::cos(4 * z);
}

// One block with interior corner (x, y, z), n octants wide: record, for every
// interior point, whether deriv(D) took the explicit or the compact value.
template <class Deriv, class Ex, class Cp>
void classify_block(double x, double y, double z, unsigned int n, Deriv deriv,
                    Ex explicit_fn, Cp compact_fn, std::map<Lattice, int>& out) {
    const unsigned int s  = 6 * n + 1 + 2 * PW;
    const unsigned int sz[3] = {s, s, s};
    const double pmin[3] = {x - PW * HM, y - PW * HM, z - PW * HM};
    const double pmax[3] = {pmin[0] + (s - 1) * HM, pmin[1] + (s - 1) * HM,
                            pmin[2] + (s - 1) * HM};
    const size_t N       = (size_t)s * s * s;
    std::vector<double> u(N), d(N), e(N), c(N);
    for (unsigned int k = 0; k < s; ++k)
        for (unsigned int j = 0; j < s; ++j)
            for (unsigned int i = 0; i < s; ++i)
                u[i + s * (j + s * k)] = field(pmin[0] + i * HM, pmin[1] + j * HM,
                                               pmin[2] + k * HM);
    const bool core = begin_puncture_block(pmin, pmax, sz, PW);
    deriv(d.data(), u.data(), HM, sz, 0);
    if (core) end_puncture_block();
    explicit_fn(e.data(), u.data(), HM, sz, 0);
    compact_fn(c.data(), u.data(), HM, sz, 0);
    const long i0 = std::lround(x / HM), j0 = std::lround(y / HM),
               k0 = std::lround(z / HM);
    for (unsigned int k = PW; k < s - PW; ++k)
        for (unsigned int j = PW; j < s - PW; ++j)
            for (unsigned int i = PW; i < s - PW; ++i) {
                const size_t pp = i + s * (j + s * k);
                const int sch   = (d[pp] == e[pp] && d[pp] != c[pp])   ? EXPLICIT
                                  : (d[pp] == c[pp] && d[pp] != e[pp]) ? COMPACT
                                                                       : AMBIGUOUS;
                out[{i0 + i - PW, j0 + j - PW, k0 + k - PW}] = sch;
            }
}

struct MirrorCount {
    int asymmetric = 0, off_rule = 0, ambiguous = 0;
};

// Classify every point of both groupings; compare mirror points with each
// other and with the per-point rule |x - puncture| <= R_PT.
template <class Deriv, class Ex, class Cp>
MirrorCount mirror_count(Deriv deriv, Ex explicit_fn, Cp compact_fn) {
    std::map<Lattice, int> up, down;
    classify_block(0.0, 0.0, 0.0, 2, deriv, explicit_fn, compact_fn, up);
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b)
            for (int c = 0; c < 2; ++c)
                classify_block(a * W, b * W, -(c + 1) * W, 1, deriv, explicit_fn,
                               compact_fn, down);
    MirrorCount m;
    for (const auto& [p, sch] : up) {
        const int mir = down.at({p[0], p[1], -p[2]});
        const double dx = p[0] * HM - PX, dy = p[1] * HM - PY, dz = p[2] * HM;
        const int want  = dx * dx + dy * dy + dz * dz <= R_PT * R_PT ? EXPLICIT : COMPACT;
        m.asymmetric += sch != mir;
        m.off_rule += (sch != want) + (mir != want);
        m.ambiguous += (sch == AMBIGUOUS) + (mir == AMBIGUOUS);
    }
    return m;
}

#ifdef BSSN_DERIV_TRIM
// deriv_mixed_set (the constraints) against the chain of wrappers the RHS
// runs (bssnrhs_derivs.h), on the mixed upper block: bitwise equal.
int mixed_set_mismatches() {
    const unsigned int s     = 6 * 2 + 1 + 2 * PW;
    const unsigned int sz[3] = {s, s, s};
    const double pmin[3] = {-(PW * HM), -(PW * HM), -(PW * HM)};
    const double pmax[3] = {pmin[0] + (s - 1) * HM, pmin[1] + (s - 1) * HM,
                            pmin[2] + (s - 1) * HM};
    const size_t N       = (size_t)s * s * s;
    std::vector<double> u(N), set[5], chain[5];
    for (auto& v : set) v.assign(N, 0.0);
    for (auto& v : chain) v.assign(N, 0.0);
    for (unsigned int k = 0; k < s; ++k)
        for (unsigned int j = 0; j < s; ++j)
            for (unsigned int i = 0; i < s; ++i)
                u[i + s * (j + s * k)] = field(pmin[0] + i * HM, pmin[1] + j * HM,
                                               pmin[2] + k * HM);
    if (!begin_puncture_block(pmin, pmax, sz, PW)) return -1;
    deriv_mixed_set(set[0].data(), set[1].data(), set[2].data(), set[3].data(),
                    set[4].data(), u.data(), HM, HM, HM, sz, 0);
    deriv_x(chain[3].data(), u.data(), HM, sz, 0);
    deriv_y(chain[4].data(), u.data(), HM, sz, 0);
    deriv_y(chain[0].data(), chain[3].data(), HM, sz, 0);
    deriv_z(chain[1].data(), chain[3].data(), HM, sz, 0);
    deriv_z(chain[2].data(), chain[4].data(), HM, sz, 0);
    end_puncture_block();
    int bad = 0;  // xy, xz, yz on the interior
    for (int a = 0; a < 3; ++a)
        for (unsigned int k = PW; k < s - PW; ++k)
            for (unsigned int j = PW; j < s - PW; ++j)
                for (unsigned int i = PW; i < s - PW; ++i) {
                    const size_t pp = i + s * (j + s * k);
                    bad += set[a][pp] != chain[a][pp];
                }
    return bad;
}
#endif

// Largest departure, relative to max |compact|, of a wrapper's derivative from
// (1 - w) explicit + w compact on the interior of one n-octant block with corner
// (x, y, z). w is the product over the punctures of 1 - (1-s)^3 (1 + 3s + 6s^2),
// s = (|x - P| - R) / ramp clipped to [0, 1]. Core points and points beyond the
// ramp must match one scheme exactly; kinds counts {core, ramp, outside}.
struct RampCheck {
    double worst = 0.0;
    int inexact = 0;
    std::array<int, 3> kinds{};
};
template <class Deriv, class Ex, class Cp>
void check_ramp_block(double x, double y, double z, unsigned int n, double R,
                      double ramp, Deriv deriv, Ex explicit_fn, Cp compact_fn,
                      RampCheck& out) {
    const unsigned int s     = 6 * n + 1 + 2 * PW;
    const unsigned int sz[3] = {s, s, s};
    const double pmin[3] = {x - PW * HM, y - PW * HM, z - PW * HM};
    const double pmax[3] = {pmin[0] + (s - 1) * HM, pmin[1] + (s - 1) * HM,
                            pmin[2] + (s - 1) * HM};
    const size_t N       = (size_t)s * s * s;
    std::vector<double> u(N), d(N), e(N), c(N);
    for (unsigned int k = 0; k < s; ++k)
        for (unsigned int j = 0; j < s; ++j)
            for (unsigned int i = 0; i < s; ++i)
                u[i + s * (j + s * k)] = field(pmin[0] + i * HM, pmin[1] + j * HM,
                                               pmin[2] + k * HM);
    const bool core = begin_puncture_block(pmin, pmax, sz, PW);
    deriv(d.data(), u.data(), HM, sz, 0);
    if (core) end_puncture_block();
    explicit_fn(e.data(), u.data(), HM, sz, 0);
    compact_fn(c.data(), u.data(), HM, sz, 0);
    double scale = 0.0, worst = 0.0;
    for (unsigned int k = PW; k < s - PW; ++k)
        for (unsigned int j = PW; j < s - PW; ++j)
            for (unsigned int i = PW; i < s - PW; ++i) {
                const size_t pp = i + s * (j + s * k);
                double w        = 1.0;
                for (const Point& P : bssn::BSSN_BH_LOC) {
                    const double r = std::hypot(pmin[0] + i * HM - P.x(),
                                                pmin[1] + j * HM - P.y(),
                                                pmin[2] + k * HM - P.z());
                    const double q = 1.0 - std::fmin(std::fmax((r - R) / ramp, 0.0), 1.0);
                    const double t = 1.0 - q;
                    w *= 1.0 - q * q * q * (1.0 + 3.0 * t + 6.0 * t * t);
                }
                scale = std::fmax(scale, std::fabs(c[pp]));
                worst = std::fmax(worst, std::fabs(d[pp] - ((1.0 - w) * e[pp] + w * c[pp])));
                out.inexact += (w == 0.0 && d[pp] != e[pp]) || (w == 1.0 && d[pp] != c[pp]);
                ++out.kinds[w == 0.0 ? 0 : w == 1.0 ? 2 : 1];
            }
    out.worst = std::fmax(out.worst, worst / scale);
}

// The mirror grouping on the configured A6 pair with its E6 fallback, through
// the deriv_x and deriv_zz wrappers the RHS calls.
void check_mirror_grouping() {
    bssn::BSSN_DERIVTYPE_FIRST  = "BYU_A6_1ST_R070_OP15";
    bssn::BSSN_DERIVTYPE_SECOND = "BYU_A6_2ND_R065_OP1";
    static dendroderivs::DendroDerivatives a6(
        bssn::BSSN_DERIVTYPE_FIRST, bssn::BSSN_DERIVTYPE_SECOND, 2 * PW);
    a6.set_maximum_block_size(25 * 25 * 25);
    bssn::BSSN_DERIVS_POOL = {&a6};
    set_appropriate_derivs(PW);
    place(PX, PY, 0.0);
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS = 1;
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS  = R_PT;
    auto ex_x  = [](double* du, const double* u, double h, const unsigned int* sz,
                   unsigned bf) { a6.grad_x_explicit(du, u, h, sz, bf); };
    auto cp_x  = [](double* du, const double* u, double h, const unsigned int* sz,
                   unsigned bf) { a6.grad_x(du, u, h, sz, bf); };
    auto ex_zz = [](double* du, const double* u, double h, const unsigned int* sz,
                    unsigned bf) { a6.grad_zz_explicit(du, u, h, sz, bf); };
    auto cp_zz = [](double* du, const double* u, double h, const unsigned int* sz,
                    unsigned bf) { a6.grad_zz(du, u, h, sz, bf); };
    for (const bool per_point : {false, true}) {
        bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT = per_point;
        const MirrorCount mx  = mirror_count(deriv_x, ex_x, cp_x);
        const MirrorCount mzz = mirror_count(deriv_zz, ex_zz, cp_zz);
        const char* tag = per_point ? "per point" : "per block";
        std::printf("mirror grouping, %s: x %d/%d/%d, zz %d/%d/%d "
                    "(asymmetric/off rule/ambiguous)\n",
                    tag, mx.asymmetric, mx.off_rule, mx.ambiguous,
                    mzz.asymmetric, mzz.off_rule, mzz.ambiguous);
        expect("mirror grouping: points no scheme tells apart", mx.ambiguous + mzz.ambiguous, 0);
        if (per_point) {
            expect("per point: mirror points that differ", mx.asymmetric + mzz.asymmetric, 0);
            expect("per point: points off |x - P| <= R", mx.off_rule + mzz.off_rule, 0);
#ifdef BSSN_DERIV_TRIM
            expect("per point: deriv_mixed_set off the wrapper chain",
                   mixed_set_mismatches(), 0);
#endif
        } else {  // the fixture reproduces the fault
            expect("per block: some mirror points differ",
                   mx.asymmetric > 0 && mzz.asymmetric > 0, 1);
        }
    }

    // the same core given in points of the finest spacing, over a RADIUS that
    // would fail the rule
    bssn::BSSN_CURRENT_MIN_DX                 = HM / 2;
    bssn::BSSN_DERIV_PUNCTURE_CORE_POINTS     = R_PT / (HM / 2);
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS = 2 * R_PT;
    const MirrorCount mp = mirror_count(deriv_x, ex_x, cp_x);
    expect("core in points: points off |x - P| <= R", mp.asymmetric + mp.off_rule, 0);

    // a ramp of 6 points of the blocks' own spacing, one puncture and then two
    // with overlapping ramps
    bssn::BSSN_DERIV_PUNCTURE_RAMP_POINTS = 12.0;
    for (const bool two : {false, true}) {
        if (two) bssn::BSSN_BH_LOC[1] = Point(PX + 1.1, PY, 0.0);
        RampCheck r;
        auto both = [&](double x, double y, double z, unsigned int n) {
            check_ramp_block(x, y, z, n, R_PT, 6 * HM, deriv_x, ex_x, cp_x, r);
            check_ramp_block(x, y, z, n, R_PT, 6 * HM, deriv_zz, ex_zz, cp_zz, r);
        };
        both(0.0, 0.0, 0.0, 2);
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) both(a * W, b * W, -W, 1);
        both(0.0, 0.0, 2 * W, 1);  // reaches the ramp but not the core
        std::printf("ramp, %d puncture(s): off the blend by %.1e of max; %d core, "
                    "%d ramp, %d outside\n",
                    two ? 2 : 1, r.worst, r.kinds[0], r.kinds[1], r.kinds[2]);
        // relative to max |compact|; roundoff of the weight times |e - c|
        expect("ramp: derivative off the blend", r.worst > 1e-14, 0);
        expect("ramp: core or outside points not exactly one scheme", r.inexact, 0);
        expect("ramp: all three kinds of point present",
               r.kinds[0] > 0 && r.kinds[1] > 0 && r.kinds[2] > 0, 1);
#ifdef BSSN_DERIV_TRIM
        expect("ramp: deriv_mixed_set off the wrapper chain", mixed_set_mismatches(), 0);
#endif
    }
    bssn::BSSN_DERIV_PUNCTURE_CORE_POINTS        = 0.0;
    bssn::BSSN_DERIV_PUNCTURE_RAMP_POINTS        = 0.0;
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_PER_POINT = false;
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

    // NBLOCKS 2 and a radius: a block is explicit if either rule marks it.
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS = 2;
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS  = 0.0;
    place(0.5, 0.5, 0.5);
    expect("NBLOCKS 2, radius 0: the block and its 26 neighbors", count_marked(), 27);
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS = 0.7;  // alone: 7
    expect("NBLOCKS 2 + radius 0.7 keeps all 27", count_marked(), 27);
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS = 1.55;  // 3 blocks two away
    expect("NBLOCKS 2 + radius 1.55 adds 3", count_marked(), 30);

    // A block 40 wide, 30 from the puncture: NBLOCKS 2 reaches it, a radius does not.
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS = 0.0;
    expect("NBLOCKS 2, wide block 30 away", marked(30.5, 0.0, 0.0, 40.0), 1);
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_NBLOCKS = 1;
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS  = 1.0;
    expect("radius 1.0, wide block 30 away", marked(30.5, 0.0, 0.0, 40.0), 0);

    // The second puncture counts too.
    bssn::BSSN_DERIV_PUNCTURE_EXPLICIT_RADIUS = 0.25;
    bssn::BSSN_BH_LOC[1] = Point(-1.5, 0.5, 0.5);
    expect("radius 0.25, two punctures in two blocks", count_marked(), 2);

    check_mirror_grouping();

    std::printf("%s\n", fails ? "testPunctureCore: FAIL" : "testPunctureCore: pass");
    MPI_Finalize();
    return fails ? 1 : 0;
}
