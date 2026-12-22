// ufca_ik in C++: all inverse kinematics solutions of a general 6R manipulator.
// Real arithmetic only, with no dependencies beyond the C++ standard library.
//
//   FK:  T = B Rz(q1) F1 Rz(q2) F2 ... Rz(q6) F6        4x4 matrices, row-major double[16]
//
//   ufcaik_init(B, Fs, robot)                 once per robot
//   ufcaik_solve(robot, T, Q, info)           all solutions found; returns their number, Q[i*6 + j]; -1 if T is not a rigid transform
//   ufcaik_solve_ex(robot, T, Q, info, include_near_singular, mask, filtered)   0 leaves near-singular rows out
//   ufcaik_target(T, P)                       the target as it is solved: T with its rotation part made orthonormal; 0 if T is rejected
//   ufcaik_near_singular(robot, Q, n, mask)   optional check of the n returned configurations, one byte per row
//   ufcaik_order(robot, Q, n)                 n joint vectors put into the form and order of ufcaik_solve; returns how many lie inside the limits
//   ufcaik_bench(robot, Ts, n, reps, nsol)    seconds for reps * n solves (timed inside)
//   ufcaik_solve_batch(robot, Ts, n, Q, cnt, nthreads)   many targets on several threads
//   ufcaik_curves(robot, T, step, counts)      optional, separately owned point/curve result (see below)
//   ufcaik_family_build(robot, T, counts)     unrestricted algebraic family handle, counts[9]
//   ufcaik_family_query(robot,T,Q,counts,clip)  direct regular points or a family handle
//   ufcaik_family_copy(h, points, pending, forms)   copy points and formula descriptors
//   ufcaik_family_many(h, j, params, n, output)    evaluate loop j at n phases in [0,1)
//   ufcaik_family_singular_pencil(h)          query the elimination status
//   ufcaik_family_regular(h)                  whether the solve behind the family reported the target as regular
//   The points of a family can include postures with a singular Jacobian that lie within 1e-3 rad of one of its curves
//   (around a point of the curve at which the Jacobian loses a second rank).  ik_with_curves of the Python wrapper
//   counts them as points of the curve; a caller of the C functions gets them as points.
//   ufcaik_family_free(h)                     release the family handle
//   ufcaik_settle(robot)                      fixes which set of retained joints is tried first (see below); optional
//   ufcaik_relink(B, Fs, robot)               new links for a robot that was initialized, what was learned is kept
//
// The loop  z1 g1 z2 g2 ... z6 g6 = 1  is written in dual quaternions: z is the rotation of a joint about its z axis, g a
// constant link, and the target sits in the link between the joints 6 and 1.  A target is solved in one of three ways, by the
// geometry of the arm and of the target (dq_cases.h).  info[4] tells which.
//   1. Special group (info[4] = 2 or 4).  Three neighbouring joints whose axes pass through one point or are all parallel make
//      poses that fill a four-dimensional linear space.  The three other joints then satisfy four linear equations: a 4 x 4
//      problem in the half angle of the middle one, with at most four roots (info[4] is the degree found).  Anything uncertain
//      rejects the result, a singular or near-singular solution included, and the target goes to 3.
//   2. Skew pair (info[4] = 16, info[1] = 4).  Two neighbouring joints with skew axes are eliminated linearly, which leaves
//      four equations in the four other joints.  One of these is hidden; the Dixon matrix of the three others is 6 x 6 of
//      degree 4 in the hidden unknown, and its roots other than the eight at +-i are the eigenvalues of a 16 x 16 matrix.  At
//      each root the three angles are read from the null vectors of the Dixon matrix and the eliminated pair from the span
//      of its poses: linear steps, no iteration.  A root that two solutions share has two null vectors on each side, and a
//      quadratic equation separates the two solutions.  A root at which neither applies is read from the eight equations
//      of 3.  A pair is used only if the mutual moment of its axes (distance
//      times sine of the angle, in units of the arm) is at least 1e-4, the three unknown joints are at least that far from a
//      special group, and the leading matrix has a condition number of at most 1e5 for the target.  The pair of the joints
//      6 and 1 is joined by the target, so its moment is that of the target.  An arm with a special group is not solved this
//      way: its problem has fewer than 16 solutions, and the other roots of the Dixon determinant, which belong to no posture,
//      can be real.
//   3. Eight equations (info[4] = 16, or 24 for the fallback).  Three neighbouring joints are retained, and the pose of the
//      three others gives eight equations of degree one in (1, cos, sin) of each retained angle.  The middle angle is hidden:
//      a 16 x 16 problem.  The two outer angles are read from a linear system or, if that does not decide them, from a 6 x 6
//      problem, and the three other angles follow in closed form.
// Every solution is refined by Gauss-Newton steps on the pose, and its pose is checked.  No roots or coefficients are reused
// across targets.
//
// Sets and certification (2 and 3).  There are six sets of retained joints (kept triples); the hidden joint of a set is its
// middle joint, and each set has two loops with a pair to eliminate and that joint hidden.  Nothing is tested at construction
// beyond the geometry of the links.  For a target, ONE set is solved first, by a Dixon loop if one of its two can be used and
// by its eight equations otherwise.  That set is certified for the target if the number of its roots that count as real, with
// multiplicity, equals the number of solutions it returns: every such root has then given its solution.  Its solutions are
// returned, and info[0] (regular) is 1.  This is the case for nearly all targets of an ordinary arm, and nothing more is
// computed.  Otherwise the other sets are tried in turn until one is certified.  A solution can be lost where several
// solutions share the hidden angle or nearly do, and another set, which has another hidden joint, separates them.  If no set
// is certified, the solutions of all sets that were solved are returned together, with those of the 24 x 24 fallback if the
// eight equations of the first set fail their rank test (those of the 24 x 24 problems of all six sets if none passes it),
// and info[0] is 0.  A solution close to a singular configuration is therefore not lost without a sign.  A set is not
// certified either if a complex root lies so close to the real axis that it may be a real one within the accuracy of the
// problem: two nearly equal real roots can be computed as a complex pair, and the count would then hold with both solutions
// missing.  The distance allowed for is the error of a double root, 4 sqrt(eps c) by the QZ algorithm and 4 c sqrt(eps)
// otherwise, c being the condition number of the leading matrix.
// The 16 x 16 problem of the eight equations.  Its roots are the eigenvalues of the pencil (R', P): those of the matrix
// P^-1 R' when the condition number of P is at most 1e6; above that the entries of P^-1 R' are large and its eigenvalues are
// inaccurate, and the QZ algorithm takes them from R' and P without an inverse.
// The curve functions read the equations of 3 in the form of two write-ups of the loop, with their reduction to a quadratic
// or quartic where an arm allows it.
// Which set is tried first is decided from what the solves have seen: the passes and the failures of each set are counted,
// and old counts fade.  A pass is counted for the set that is certified, and a failure for the set tried first if another one
// is certified.  The set tried first is the first one, in a fixed order, that seldom fails (the sets with a Dixon loop that can
// be used for the target stand first in that order); a set that keeps failing gives way to the next one, and when the targets
// change, the choice follows.  A target for which no set is certified, one with a
// continuum of solutions for example, says nothing about the sets and is not counted.  The counts only decide the order of
// the tries.  The solutions are returned in a fixed order, so that the same target gives the same list whichever set has
// solved it.
//
// Order of the solutions and joint limits.  Without joint limits (ufcaik_set_limits not called) the solutions are ordered by the
// first joint angle, then the second, and so on.  With joint limits, every angle of a joint that has a limit is given in the
// turn that lies nearest to the middle of its range; the margin of a solution is the distance of its angle from the nearer
// limit, as a share of the range, for the joint where this is smallest; the solutions are ordered by this margin, the largest
// first.  Solutions outside the limits have a negative margin: they are returned as well, after the others.  info[6] is the
// number of solutions inside the limits, and ufcaik_margins gives the margin of each returned solution.
// ufcaik_settle makes the first counts with random targets of the arm itself (optional).  ufcaik_solve_batch learns from its
// first targets one after the other and then tries the same set for all the others, so that its result does not depend on
// the number of threads or on their timing.  A robot may be shared between threads at any time: the counts are atomic.
//
// Lengths must be in meters and angles in radians.  The computation is made with all lengths divided by the size of the arm,
// the sum of the lengths of its six link offsets, so that no test depends on the unit of length or on the size of the arm
// (the near-singular flag included: its Jacobian has lengths in units of the size of the arm).
// A sum of the six link offset lengths above 50 m disables
// the robot until a valid init or relink. The void functions warn on stderr. The corresponding ufcaik_try_init
// and ufcaik_try_relink return 1 on success or 0 for callers that report errors themselves. Two joint vectors closer than
// 1e-5 rad (norm of the six joint differences) are one solution and are returned once.  Two solutions at which the Jacobian
// is singular (sixth singular value below about 1e-10 of the first) are one solution when they are closer than 1e-3 rad:
// around such a solution the pose is flat, and postures up to that distance meet it.
//
// The target.  A rotation part that is orthonormal to 1e-14 is used as given.  One that differs from a rotation matrix by
// rounding (a pose read from a file, a float32 matrix) is replaced by the nearest rotation matrix, and the solutions reach
// that target.  A target that is not a rigid transform is rejected: an entry that is not finite, a last row other than
// (0, 0, 0, 1), a determinant of the rotation part that is not positive, or an entry of R^T R - I above 1e-2.
//
// Build (MinGW):  g++ -O3 -march=native -ffp-contract=off -Wa,-muse-unaligned-vector-move -std=c++17 -shared -static -o ufca_ik.dll ufca_ik.cpp
// MinGW does not align the stack to 32 bytes, which the aligned vector moves of AVX need.  With -march=native and without the
// assembler option above, the curve functions can end in an access violation.  -O3 alone (as in the wheels) needs no option.
// -ffp-contract=off: a product and a sum are not merged into one fused operation.  The results are then the same for every
// build, that of the wheels included, and they do not change when the compiler arranges the code differently.  Merging gives no
// measurable gain in speed here, and on targets close to a singular configuration it moves the solutions in their last digits.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <chrono>
#include <algorithm>
#include <array>
#include <atomic>
#include <limits>
#include <new>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef UFCA_IK_EMBEDDED
// Keep the private solver in a host library separate from the standalone C ABI.
namespace ufca_ik_embedded {
#define API [[maybe_unused]] static
#elif defined(_WIN32)
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C"
#endif

namespace {
const double PI = 3.14159265358979323846;
const int MAXR = 28;                       // rows of the merged system (12 in general, more when a right side loses rank)
const int MAXSOL = 64;                     // pairs (q3, q5) read at one root q4
const int MAXC = 640;                      // candidates of one target: 24 roots q4 x 13 pairs x 2 values of q2 at most
const double DELTAS[4] = {0.6435, 2.2143, -1.3101, -2.8274};
const double ROOT_TOL = 2e-3, SING_TOL = 1e-3;   // loose: every candidate is refined and its pose is checked
int g_stage = 99;                         // for profiling: stop after this step
int g_fast = 1;                            // (q3, q5) from the linear system where it applies
int g_path = 16;                           // 16: projected 16 x 16 problem first, 24 x 24 as the fallback;  24: always 24 x 24
int g_keep_red = 0;                        // 1: a relink keeps what is known about the reduction (for experiments)
const double DIXON_LIMIT = 1e5;            // largest condition number of the leading matrix for which the roots of a Dixon matrix are used
const double FIT_MIN = 1e-4;               // a pair is eliminated by a Dixon loop only if the mutual moment of its axes is at least this, and
                                           // the three unknown joints of the loop are at least this far from a special group
const int RED_PROBE = 3;
int g_kept = -1;                           // -1: kept triples as chosen at init;  0..5: this triple only (for experiments)
const int KORDER[6] = {0, 5, 4, 1, 3, 2};  // kept triples in order of cost: no / one / two left sides depend on the target
inline bool constA(int k) { return k == 0 || k == 4 || k == 5; }
inline bool constB(int k) { return k == 0 || k == 1 || k == 5; }

struct Robot {
    double size;                           // the size of the arm: the sum of the lengths of its six link offsets
    double B[16], Bi[16], F[6][16], Fi[6][16];   // the links, with lengths in units of the size of the arm
    mutable std::atomic<int> np[6], nf[6];     // passes and failures of the 16 x 16 problem of each kept triple, as counted so far
    mutable std::atomic<int> stale;            // solves for which no triple qualified, since the counts were last cleared
    mutable std::atomic<int> reduced_order;    // last successful cyclic ordering (-1 if none), independent of 16x16 counts
    mutable std::atomic<int> red_miss[4];      // per class of target (axes of joints 6 and 1 skew, meeting, parallel, on one line):
                                               // -1: the reduction has worked; else the solves on which it was tried without success
    double G[12 * 2 * MAXR], G3[3 * MAXR]; // fixed generic matrices for the compression to square
    double CG[3], SG[3], D3[9];
    double gF[6][8];                       // the unit dual quaternions of the links F
    unsigned char pair_kind[5];            // the axes of the joints p + 1 and p + 2, p = 0 .. 4: 0 skew, 1 meeting, 2 parallel, 3 on one line
    double pair_mu[5];                     // their mutual moment (distance times the sine of the angle), in units of the size of the arm: 0 if coplanar
    double group_tau[4];                   // the joints g + 1, g + 2, g + 3, g = 0 .. 3: how far they are from a special group (0 if they are one)
    bool special[6];                       // set k = 1 .. 4, whose eliminated joints the target does not enter: they are a special group
    bool any_special;                      // one of these four groups is special
    double tol;                            // largest pose residual of a returned solution
    double lo[6], hi[6]; int nlim;         // joint limits [rad]; joint c has one if lo[c] < hi[c]; nlim: how many joints have one
    bool valid;                            // false after a rejected init or relink
};

// ---------------------------------------------------------------- 4x4 helpers
inline void mul44(const double* a, const double* b, double* c) {
    double t[16];
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++)
        t[i * 4 + j] = a[i * 4] * b[j] + a[i * 4 + 1] * b[4 + j] + a[i * 4 + 2] * b[8 + j] + a[i * 4 + 3] * b[12 + j];
    std::memcpy(c, t, sizeof t);
}
inline void inv_rigid(const double* a, double* o) {
    double t[16] = {a[0], a[4], a[8], 0, a[1], a[5], a[9], 0, a[2], a[6], a[10], 0, 0, 0, 0, 1};
    for (int i = 0; i < 3; i++) t[i * 4 + 3] = -(t[i * 4] * a[3] + t[i * 4 + 1] * a[7] + t[i * 4 + 2] * a[11]);
    std::memcpy(o, t, sizeof t);
}
inline void rz_left(double c, double s, const double* m, double* o) {      // o = Rz * m
    for (int j = 0; j < 4; j++) { double x = m[j], y = m[4 + j]; o[j] = c * x - s * y; o[4 + j] = s * x + c * y; o[8 + j] = m[8 + j]; o[12 + j] = m[12 + j]; }
}
inline void q14(const double* m, double* o) {                                // the 14 quantities of columns 3 and 4
    double u0 = m[2], u1 = m[6], u2 = m[10], p0 = m[3], p1 = m[7], p2 = m[11];
    double pp = p0 * p0 + p1 * p1 + p2 * p2, pu = p0 * u0 + p1 * u1 + p2 * u2;
    o[0] = u0; o[1] = u1; o[2] = u2; o[3] = p0; o[4] = p1; o[5] = p2; o[6] = pp; o[7] = pu;
    o[8] = p1 * u2 - p2 * u1; o[9] = p2 * u0 - p0 * u2; o[10] = p0 * u1 - p1 * u0;
    o[11] = pp * u0 - 2 * pu * p0; o[12] = pp * u1 - 2 * pu * p1; o[13] = pp * u2 - 2 * pu * p2;
}
inline double wrap(double a) { a = std::fmod(a + PI, 2 * PI); if (a < 0) a += 2 * PI; return a - PI; }

// ---------------------------------------------------------------- dual quaternions: real part (w, x, y, z), dual part
inline void qmul(const double* a, const double* b, double* c) {
    c[0] = a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3];
    c[1] = a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2];
    c[2] = a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1];
    c[3] = a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0];
}
inline void dqmul(const double* a, const double* b, double* c) {
    double t1[4], t2[4]; qmul(a, b, c); qmul(a, b + 4, t1); qmul(a + 4, b, t2);
    for (int i = 0; i < 4; i++) c[4 + i] = t1[i] + t2[i];
}
inline void dq_kright(const double* a, double sg, double* c) {                 // sg * a * k
    for (int h = 0; h < 8; h += 4) { c[h] = -sg * a[h + 3]; c[h + 1] = sg * a[h + 2]; c[h + 2] = -sg * a[h + 1]; c[h + 3] = sg * a[h]; }
}
inline void dq_kleft(const double* a, double sg, double* c) {                  // sg * k * a
    for (int h = 0; h < 8; h += 4) { c[h] = -sg * a[h + 3]; c[h + 1] = -sg * a[h + 2]; c[h + 2] = sg * a[h + 1]; c[h + 3] = sg * a[h]; }
}
inline void dq_conj(const double* a, double* c) {                              // the inverse of a unit dual quaternion
    for (int h = 0; h < 8; h += 4) { c[h] = a[h]; c[h + 1] = -a[h + 1]; c[h + 2] = -a[h + 2]; c[h + 3] = -a[h + 3]; }
}
inline void dq_from44(const double* R, double* g) {                            // the unit dual quaternion of a rigid transform
    double q[4]; const double tr = R[0] + R[5] + R[10];
    if (tr > 0) { const double s = std::sqrt(tr + 1.0) * 2; q[0] = 0.25 * s; q[1] = (R[9] - R[6]) / s; q[2] = (R[2] - R[8]) / s; q[3] = (R[4] - R[1]) / s; }
    else if (R[0] > R[5] && R[0] > R[10]) { const double s = std::sqrt(1.0 + R[0] - R[5] - R[10]) * 2; q[0] = (R[9] - R[6]) / s; q[1] = 0.25 * s; q[2] = (R[1] + R[4]) / s; q[3] = (R[2] + R[8]) / s; }
    else if (R[5] > R[10]) { const double s = std::sqrt(1.0 + R[5] - R[0] - R[10]) * 2; q[0] = (R[2] - R[8]) / s; q[1] = (R[1] + R[4]) / s; q[2] = 0.25 * s; q[3] = (R[6] + R[9]) / s; }
    else { const double s = std::sqrt(1.0 + R[10] - R[0] - R[5]) * 2; q[0] = (R[4] - R[1]) / s; q[1] = (R[2] + R[8]) / s; q[2] = (R[6] + R[9]) / s; q[3] = 0.25 * s; }
    const double t[4] = {0, R[3], R[7], R[11]}; double d[4]; qmul(t, q, d);
    for (int i = 0; i < 4; i++) { g[i] = q[i]; g[4 + i] = 0.5 * d[i]; }
}

// ---------------------------------------------------------------- eigenvalues of a real matrix (EISPACK balanc, elmhes, hqr)
#define A_(i, j) a[((i) - 1) * n + ((j) - 1)]
void balanc(double* a, int n) {
    const double RADIX = 2.0, sqrdx = 4.0; bool last = false;
    while (!last) {
        last = true;
        for (int i = 1; i <= n; i++) {
            double r = 0, c = 0;
            for (int j = 1; j <= n; j++) if (j != i) { c += std::fabs(A_(j, i)); r += std::fabs(A_(i, j)); }
            if (c != 0 && r != 0) {
                double g = r / RADIX, f = 1, s = c + r;
                while (c < g) { f *= RADIX; c *= sqrdx; }
                g = r * RADIX;
                while (c > g) { f /= RADIX; c /= sqrdx; }
                if ((c + r) / f < 0.95 * s) {
                    last = false; g = 1 / f;
                    for (int j = 1; j <= n; j++) A_(i, j) *= g;
                    for (int j = 1; j <= n; j++) A_(j, i) *= f;
                }
            }
        }
    }
}
void elmhes(double* a, int n) {
    for (int m = 2; m < n; m++) {
        double x = 0; int i = m;
        for (int j = m; j <= n; j++) if (std::fabs(A_(j, m - 1)) > std::fabs(x)) { x = A_(j, m - 1); i = j; }
        if (i != m) {
            for (int j = m - 1; j <= n; j++) std::swap(A_(i, j), A_(m, j));
            for (int j = 1; j <= n; j++) std::swap(A_(j, i), A_(j, m));
        }
        if (x != 0) {
            for (i = m + 1; i <= n; i++) {
                double y = A_(i, m - 1);
                if (y != 0) {
                    y /= x; A_(i, m - 1) = y;
                    for (int j = m; j <= n; j++) A_(i, j) -= y * A_(m, j);
                    for (int j = 1; j <= n; j++) A_(j, m) += y * A_(j, i);
                }
            }
        }
    }
    for (int i = 3; i <= n; i++) for (int j = 1; j <= i - 2; j++) A_(i, j) = 0;
}
inline double sign_(double a, double b) { return b >= 0 ? std::fabs(a) : -std::fabs(a); }
bool hqr(double* a, int n, double* wr, double* wi) {                           // wr, wi 0-based; false if no convergence
    int nn = n, l, m, its; double z = 0, y, x, w, v, u, t = 0, s, r = 0, q = 0, p = 0, anorm = 0;
    for (int i = 1; i <= n; i++) for (int j = std::max(i - 1, 1); j <= n; j++) anorm += std::fabs(A_(i, j));
    while (nn >= 1) {
        its = 0;
        do {
            for (l = nn; l >= 2; l--) {
                s = std::fabs(A_(l - 1, l - 1)) + std::fabs(A_(l, l));
                if (s == 0) s = anorm;
                if (std::fabs(A_(l, l - 1)) + s == s) { A_(l, l - 1) = 0; break; }
            }
            x = A_(nn, nn);
            if (l == nn) { wr[nn - 1] = x + t; wi[nn - 1] = 0; nn--; }
            else {
                y = A_(nn - 1, nn - 1); w = A_(nn, nn - 1) * A_(nn - 1, nn);
                if (l == nn - 1) {
                    p = 0.5 * (y - x); q = p * p + w; z = std::sqrt(std::fabs(q)); x += t;
                    if (q >= 0) {
                        z = p + sign_(z, p); wr[nn - 2] = wr[nn - 1] = x + z;
                        if (z != 0) wr[nn - 1] = x - w / z;
                        wi[nn - 2] = wi[nn - 1] = 0;
                    } else { wr[nn - 2] = wr[nn - 1] = x + p; wi[nn - 1] = z; wi[nn - 2] = -z; }
                    nn -= 2;
                } else {
                    if (its == 30 * n) return false;                    // LAPACK allows 30 n iterations in total
                    if (its > 0 && its % 10 == 0) {                         // exceptional shift
                        t += x;
                        for (int i = 1; i <= nn; i++) A_(i, i) -= x;
                        s = std::fabs(A_(nn, nn - 1)) + std::fabs(A_(nn - 1, nn - 2));
                        y = x = 0.75 * s; w = -0.4375 * s * s;
                    }
                    ++its;
                    for (m = nn - 2; m >= l; m--) {
                        z = A_(m, m); r = x - z; s = y - z;
                        p = (r * s - w) / A_(m + 1, m) + A_(m, m + 1);
                        q = A_(m + 1, m + 1) - z - r - s;
                        r = A_(m + 2, m + 1);
                        s = std::fabs(p) + std::fabs(q) + std::fabs(r);
                        p /= s; q /= s; r /= s;
                        if (m == l) break;
                        u = std::fabs(A_(m, m - 1)) * (std::fabs(q) + std::fabs(r));
                        v = std::fabs(p) * (std::fabs(A_(m - 1, m - 1)) + std::fabs(z) + std::fabs(A_(m + 1, m + 1)));
                        if (u + v == v) break;
                    }
                    for (int i = m + 2; i <= nn; i++) { A_(i, i - 2) = 0; if (i != m + 2) A_(i, i - 3) = 0; }
                    for (int k = m; k <= nn - 1; k++) {
                        if (k != m) {
                            p = A_(k, k - 1); q = A_(k + 1, k - 1); r = 0;
                            if (k != nn - 1) r = A_(k + 2, k - 1);
                            if ((x = std::fabs(p) + std::fabs(q) + std::fabs(r)) != 0) { p /= x; q /= x; r /= x; }
                        }
                        if ((s = sign_(std::sqrt(p * p + q * q + r * r), p)) != 0) {
                            if (k == m) { if (l != m) A_(k, k - 1) = -A_(k, k - 1); }
                            else A_(k, k - 1) = -s * x;
                            p += s; x = p / s; y = q / s; z = r / s; q /= p; r /= p;
                            for (int j = k; j <= nn; j++) {
                                p = A_(k, j) + q * A_(k + 1, j);
                                if (k != nn - 1) { p += r * A_(k + 2, j); A_(k + 2, j) -= p * z; }
                                A_(k + 1, j) -= p * y; A_(k, j) -= p * x;
                            }
                            int mmin = nn < k + 3 ? nn : k + 3;
                            for (int i = l; i <= mmin; i++) {
                                p = x * A_(i, k) + y * A_(i, k + 1);
                                if (k != nn - 1) { p += z * A_(i, k + 2); A_(i, k + 2) -= p * r; }
                                A_(i, k + 1) -= p * q; A_(i, k) -= p;
                            }
                        }
                    }
                }
            }
        } while (l < nn - 1);
    }
    return true;
}
#undef A_

// LU with partial pivoting of a (n x n, destroyed), nb right-hand sides b (n x nb, overwritten by the solution).
// Returns min |pivot| / max |pivot| (0 if singular).
double lu_solve(double* a, int n, double* b, int nb) {
    double pmin = 1e300, pmax = 0;
    for (int k = 0; k < n; k++) {
        int piv = k; double big = std::fabs(a[k * n + k]);
        for (int i = k + 1; i < n; i++) if (std::fabs(a[i * n + k]) > big) { big = std::fabs(a[i * n + k]); piv = i; }
        if (big == 0) return 0;
        if (piv != k) {
            for (int j = 0; j < n; j++) std::swap(a[k * n + j], a[piv * n + j]);
            for (int j = 0; j < nb; j++) std::swap(b[k * nb + j], b[piv * nb + j]);
        }
        pmin = std::min(pmin, big); pmax = std::max(pmax, big);
        double d = 1 / a[k * n + k];
        for (int i = k + 1; i < n; i++) {
            double f = a[i * n + k] * d;
            if (f != 0) {
                for (int j = k + 1; j < n; j++) a[i * n + j] -= f * a[k * n + j];
                for (int j = 0; j < nb; j++) b[i * nb + j] -= f * b[k * nb + j];
            }
        }
    }
    for (int k = n - 1; k >= 0; k--) {
        double d = 1 / a[k * n + k];
        for (int j = 0; j < nb; j++) {
            double s = b[k * nb + j];
            for (int i = k + 1; i < n; i++) s -= a[k * n + i] * b[i * nb + j];
            b[k * nb + j] = s * d;
        }
    }
    return pmin / pmax;
}

// a^-1 b for nb right-hand sides and the 1-norm condition number of a.  b must have nb + n columns, the last n holding the
// identity on entry (they return a^-1).  The condition number decides which reference angle is used, as cond() does in
// ufca_ik.py (there in the 2-norm; the two differ by at most a factor n).
double solve_cond(double* a, int n, double* b, int nb) {
    double anorm = 0, inorm = 0; const int w = nb + n;
    for (int j = 0; j < n; j++) { double c = 0; for (int i = 0; i < n; i++) c += std::fabs(a[i * n + j]); anorm = std::max(anorm, c); }
    if (lu_solve(a, n, b, w) == 0) return 1e300;
    for (int j = 0; j < n; j++) { double c = 0; for (int i = 0; i < n; i++) c += std::fabs(b[i * w + nb + j]); inorm = std::max(inorm, c); }
    double c = anorm * inorm; return std::isfinite(c) ? c : 1e300;
}

// The eigenvalues of the real pencil A - lambda B of order n <= 16 by the QZ algorithm (Moler and Stewart), which transforms A
// and B by orthogonal matrices only and never forms B^-1 A:  lambda_i = (ar[i] + i ai[i]) / be[i].  A and B are destroyed.
// False if the iteration does not converge.  B must not be singular to working precision.
bool qz_eigvals(double* A, double* B, int n, double* ar, double* ai, double* be) {
    auto a = [&](int i, int j) -> double& { return A[i * n + j]; };
    auto b = [&](int i, int j) -> double& { return B[i * n + j]; };
    // v and beta of the reflection I - beta v v^T that maps x (m entries) to a multiple of the first unit vector; beta = 0 if x = 0
    auto reflect = [](const double* x, int m, double* v) {
        double s = 0; for (int i = 0; i < m; i++) s += x[i] * x[i];
        s = std::sqrt(s);
        if (s == 0) return 0.0;
        for (int i = 0; i < m; i++) v[i] = x[i];
        v[0] += x[0] >= 0 ? s : -s;
        double vv = 0; for (int i = 0; i < m; i++) vv += v[i] * v[i];
        return 2 / vv;
    };
    for (int k = 0; k < n - 1; k++) {                                          // B to upper triangular form
        double x[16], v[16];
        for (int i = k; i < n; i++) x[i - k] = b(i, k);
        const double beta = reflect(x, n - k, v);
        if (beta != 0) {
            for (int j = k; j < n; j++) { double d = 0; for (int i = k; i < n; i++) d += v[i - k] * b(i, j); d *= beta; for (int i = k; i < n; i++) b(i, j) -= d * v[i - k]; }
            for (int j = 0; j < n; j++) { double d = 0; for (int i = k; i < n; i++) d += v[i - k] * a(i, j); d *= beta; for (int i = k; i < n; i++) a(i, j) -= d * v[i - k]; }
        }
        for (int i = k + 1; i < n; i++) b(i, k) = 0;
    }
    for (int k = 0; k < n - 2; k++) for (int l = n - 1; l > k + 1; l--) {       // A to upper Hessenberg form, B stays triangular
        double x = a(l - 1, k), y = a(l, k);
        if (y != 0) {                                                          // rows l-1, l: A[l, k] becomes zero
            const double r = std::hypot(x, y), c = x / r, sn = y / r;
            for (int j = k; j < n; j++) { const double u = a(l - 1, j), w = a(l, j); a(l - 1, j) = c * u + sn * w; a(l, j) = c * w - sn * u; }
            for (int j = l - 1; j < n; j++) { const double u = b(l - 1, j), w = b(l, j); b(l - 1, j) = c * u + sn * w; b(l, j) = c * w - sn * u; }
            a(l, k) = 0;
        }
        x = b(l, l); y = b(l, l - 1);
        if (y != 0) {                                                          // columns l-1, l: B[l, l-1] becomes zero
            const double r = std::hypot(x, y), c = x / r, sn = y / r;
            for (int i = 0; i <= l; i++) { const double u = b(i, l - 1), w = b(i, l); b(i, l - 1) = c * u - sn * w; b(i, l) = sn * u + c * w; }
            for (int i = 0; i < n; i++) { const double u = a(i, l - 1), w = a(i, l); a(i, l - 1) = c * u - sn * w; a(i, l) = sn * u + c * w; }
            b(l, l - 1) = 0;
        }
    }
    // QZ steps with two shifts on the active block [l, en]: only that block is updated, which is enough for the eigenvalues
    const double EPS = std::numeric_limits<double>::epsilon();
    double epsa = 0, epsb = 0;
    for (int i = 0; i < n; i++) { double ra = 0, rb_ = 0; for (int j = 0; j < n; j++) { ra += std::fabs(a(i, j)); rb_ += std::fabs(b(i, j)); } epsa = std::max(epsa, ra); epsb = std::max(epsb, rb_); }
    epsa *= EPS; epsb *= EPS;
    auto safe = [&](double v) { return std::fabs(v) >= epsb ? v : (v >= 0 ? epsb : -epsb); };
    int en = n - 1, its = 0, total = 0;
    while (en >= 0) {
        int l = en;
        while (l > 0 && std::fabs(a(l, l - 1)) > epsa) l--;
        if (l > 0) a(l, l - 1) = 0;
        if (l >= en - 1) { en = l - 1; its = 0; continue; }                    // a block of order 1 or 2 has split off
        if (total == 30 * n) return false;
        its++; total++;
        const double b11 = safe(b(l, l)), b22 = safe(b(l + 1, l + 1)), b33 = safe(b(en - 1, en - 1)), b44 = safe(b(en, en));
        const double a11 = a(l, l) / b11, a12 = a(l, l + 1) / b22, a21 = a(l + 1, l) / b11, a22 = a(l + 1, l + 1) / b22;
        const double a33 = a(en - 1, en - 1) / b33, a34 = a(en - 1, en) / b44, a43 = a(en, en - 1) / b33, a44 = a(en, en) / b44;
        const double b12 = b(l, l + 1) / b22, b34 = b(en - 1, en) / b44;
        // the shifts are the eigenvalues of the trailing block of order 2 of A B^-1: their sum and their product
        double ssum = a33 + a44 - a43 * b34, sprod = a33 * a44 - a34 * a43;
        if (its % 10 == 0) {
            // exceptional shifts: a pair next to the last diagonal entry, at a distance of the size of the entries below the
            // diagonal, so that the progress made so far is kept
            const double e = std::fabs(a43) + std::fabs(a(en - 1, en - 2) / safe(b(en - 2, en - 2)));
            ssum = 2 * a44 + 1.5 * e; sprod = a44 * a44 + 1.5 * e * a44 + e * e;
        }
        // first column of (A B^-1 - s1)(A B^-1 - s2), divided by a21
        double x[3] = {(a11 * a11 - ssum * a11 + sprod) / a21 + a12 - a11 * b12, a11 + a22 - a21 * b12 - ssum, a(l + 2, l + 1) / b22};
        for (int k = l; k < en; k++) {
            const int m = std::min(3, en - k + 1), c0 = std::max(k - 1, l), r1 = std::min(k + 3, en) + 1;   // m rows and columns: 3, and 2 in the last step
            double v[3]; double beta = reflect(x, m, v);                       // rows k .. k+m-1: the entries below A[k, k-1] become zero
            if (beta != 0) {
                for (int j = c0; j <= en; j++) { double d = 0; for (int i = 0; i < m; i++) d += v[i] * a(k + i, j); d *= beta; for (int i = 0; i < m; i++) a(k + i, j) -= d * v[i]; }
                for (int j = k; j <= en; j++) { double d = 0; for (int i = 0; i < m; i++) d += v[i] * b(k + i, j); d *= beta; for (int i = 0; i < m; i++) b(k + i, j) -= d * v[i]; }
            }
            if (k > l) for (int i = 1; i < m; i++) a(k + i, k - 1) = 0;
            for (int j = m; j > 1; j--) {                                      // columns k .. k+j-1: B[k+j-1, k .. k+j-2] becomes zero
                double xr[3], vr[3];
                for (int i = 0; i < j; i++) xr[i] = b(k + j - 1, k + j - 1 - i);
                beta = reflect(xr, j, vr);
                if (beta != 0) {
                    for (int i = l; i < r1; i++) { double d = 0; for (int t = 0; t < j; t++) d += a(i, k + t) * vr[j - 1 - t]; d *= beta; for (int t = 0; t < j; t++) a(i, k + t) -= d * vr[j - 1 - t]; }
                    for (int i = l; i < k + j; i++) { double d = 0; for (int t = 0; t < j; t++) d += b(i, k + t) * vr[j - 1 - t]; d *= beta; for (int t = 0; t < j; t++) b(i, k + t) -= d * vr[j - 1 - t]; }
                }
                for (int t = 0; t < j - 1; t++) b(k + j - 1, k + t) = 0;
            }
            for (int i = 0; i < 3 && k + 1 + i <= en; i++) x[i] = a(k + 1 + i, k);
        }
    }
    for (int i = 0; i < n;) {                                                  // the eigenvalues of the diagonal blocks of order 1 and 2
        if (i == n - 1 || a(i + 1, i) == 0) { ar[i] = a(i, i); ai[i] = 0; be[i] = b(i, i); i++; continue; }
        const double p2 = b(i, i) * b(i + 1, i + 1);                           // p2 lambda^2 + p1 lambda + p0 = 0
        const double p1 = -(a(i, i) * b(i + 1, i + 1) + a(i + 1, i + 1) * b(i, i) - a(i + 1, i) * b(i, i + 1));
        const double p0 = a(i, i) * a(i + 1, i + 1) - a(i, i + 1) * a(i + 1, i);
        const double disc = p1 * p1 - 4 * p2 * p0;
        if (disc >= 0) {                                                       // two real eigenvalues, q / p2 and p0 / q
            const double q = -0.5 * (p1 + (p1 >= 0 ? std::sqrt(disc) : -std::sqrt(disc)));
            ar[i] = q; be[i] = p2; ai[i] = ai[i + 1] = 0;
            if (q != 0) { ar[i + 1] = p0; be[i + 1] = q; } else { ar[i + 1] = 0; be[i + 1] = 1; }
        } else {
            ar[i] = ar[i + 1] = -0.5 * p1; ai[i] = 0.5 * std::sqrt(-disc); ai[i + 1] = -ai[i]; be[i] = be[i + 1] = p2;
        }
        i += 2;
    }
    return true;
}

// Jacobi eigen-decomposition of a symmetric 3x3: eigenvalues ascending in w, eigenvectors in the columns of V
void eig3(const double* S, double* w, double* V) {
    double a[9]; std::memcpy(a, S, sizeof a);
    double v[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    for (int sweep = 0; sweep < 30; sweep++) {
        double off = std::fabs(a[1]) + std::fabs(a[2]) + std::fabs(a[5]);
        if (off < 1e-300 || off < 1e-17 * (std::fabs(a[0]) + std::fabs(a[4]) + std::fabs(a[8]))) break;
        for (int p = 0; p < 2; p++) for (int q = p + 1; q < 3; q++) {
            double apq = a[p * 3 + q];
            if (apq == 0) continue;
            double th = (a[q * 3 + q] - a[p * 3 + p]) / (2 * apq);
            double t = sign_(1.0, th) / (std::fabs(th) + std::sqrt(th * th + 1)), c = 1 / std::sqrt(t * t + 1), s = t * c;
            for (int k = 0; k < 3; k++) { double x = a[k * 3 + p], y = a[k * 3 + q]; a[k * 3 + p] = c * x - s * y; a[k * 3 + q] = s * x + c * y; }
            for (int k = 0; k < 3; k++) { double x = a[p * 3 + k], y = a[q * 3 + k]; a[p * 3 + k] = c * x - s * y; a[q * 3 + k] = s * x + c * y; }
            for (int k = 0; k < 3; k++) { double x = v[k * 3 + p], y = v[k * 3 + q]; v[k * 3 + p] = c * x - s * y; v[k * 3 + q] = s * x + c * y; }
        }
    }
    int idx[3] = {0, 1, 2}; double d[3] = {a[0], a[4], a[8]};
    std::sort(idx, idx + 3, [&](int i, int j) { return d[i] < d[j]; });
    for (int k = 0; k < 3; k++) { w[k] = d[idx[k]]; for (int i = 0; i < 3; i++) V[i * 3 + k] = v[i * 3 + idx[k]]; }
}

// real angles t with det(K0 + Kc cos t + Ks sin t) = 0, n x n (n <= 12).  t = delta + phi, mu = cot(phi / 2):
// (K0 + Kc') mu^2 + 2 Ks' mu + (K0 - Kc') = 0  ->  real eigenvalues of the 2n x 2n companion matrix.
int mobius_roots(const double* K0, const double* Kc, const double* Ks, int n, double* th, bool* regular, double* cond = nullptr) {
    double Q0[144], X[12 * 36], bX[12 * 24]; double best = 1e300, bd = 0; const int w = 3 * n;
    for (int t = 0; t < 4; t++) {
        double cd = std::cos(DELTAS[t]), sd = std::sin(DELTAS[t]);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            double kc = Kc[i * n + j] * cd + Ks[i * n + j] * sd, ks = Ks[i * n + j] * cd - Kc[i * n + j] * sd, k0 = K0[i * n + j];
            Q0[i * n + j] = k0 + kc; X[i * w + j] = k0 - kc; X[i * w + n + j] = 2 * ks; X[i * w + 2 * n + j] = i == j ? 1.0 : 0.0;
        }
        double cnd = solve_cond(Q0, n, X, 2 * n);
        if (cnd < best) { best = cnd; bd = DELTAS[t]; for (int i = 0; i < n; i++) std::memcpy(bX + i * 2 * n, X + i * w, sizeof(double) * 2 * n); }
        if (cnd < 1e7) break;
    }
    *regular = best <= 1e13;
    if (cond) *cond = best;
    if (!*regular) return 0;
    int N = 2 * n; double C[576], wr[24], wi[24];
    std::memset(C, 0, sizeof(double) * N * N);
    for (int i = 0; i < n; i++) {
        C[i * N + n + i] = 1;
        for (int j = 0; j < N; j++) C[(n + i) * N + j] = -bX[i * N + j];
    }
    balanc(C, N); elmhes(C, N);
    if (!hqr(C, N, wr, wi)) { *regular = false; return 0; }
    int k = 0;
    for (int i = 0; i < N; i++)
        if (std::fabs(wi[i]) <= ROOT_TOL * (1 + wr[i] * wr[i]) / 2) th[k++] = wrap(bd + 2 * std::atan2(1.0, wr[i]));
    return k;
}

// Householder QR with column pivoting of Q (14 x 8, row-major, destroyed); the reflectors are applied to L (14 x nc).
// Returns the rank; rows rank .. 13 of L are then the combinations free of the eliminated products.
int null_apply(double* Q, double* L, int nc) {
    const int m = 14, n = 8; int rank = 0; double r00 = 0;
    for (int k = 0; k < n; k++) {
        int piv = k; double big = -1;
        for (int j = k; j < n; j++) { double s = 0; for (int i = k; i < m; i++) s += Q[i * n + j] * Q[i * n + j]; if (s > big) { big = s; piv = j; } }
        if (piv != k) for (int i = 0; i < m; i++) std::swap(Q[i * n + k], Q[i * n + piv]);
        double nrm = std::sqrt(big);
        if (k == 0) r00 = nrm;
        if (nrm <= 1e-9 * r00 || nrm == 0) break;
        rank++;
        double v[14], alpha = Q[k * n + k] >= 0 ? -nrm : nrm;
        for (int i = k; i < m; i++) v[i] = Q[i * n + k];
        v[k] -= alpha;
        double vv = 0; for (int i = k; i < m; i++) vv += v[i] * v[i];
        if (vv == 0) continue;
        double beta = 2 / vv;
        for (int j = k; j < n; j++) { double s = 0; for (int i = k; i < m; i++) s += v[i] * Q[i * n + j]; s *= beta; for (int i = k; i < m; i++) Q[i * n + j] -= s * v[i]; }
        for (int j = 0; j < nc; j++) { double s = 0; for (int i = k; i < m; i++) s += v[i] * L[i * nc + j]; s *= beta; for (int i = k; i < m; i++) L[i * nc + j] -= s * v[i]; }
    }
    return rank;
}

struct Work { double R[MAXR * 27]; int n; double W[16]; int path; };

// The loop Rz(q1) F1 ... Rz(q6) F6 (T^-1 B) = I started at joint k + 1: link transforms G[0..5] of a chain of the same form
// whose joints 3, 4, 5 are the kept joints (original joints k+3, k+4, k+5, cyclically).  The target sits in G[5 - k].
struct Chain { double G[6][16], Gi[6][16]; double g[6][8]; int k; };
void make_chain(const Robot& rb, int k, const double* T, Chain& ch) {
    ch.k = k;
    for (int i = 0; i < 6; i++) {
        int j = k + i;
        if (j == 5) { double Ti[16], t[16]; inv_rigid(T, Ti); mul44(rb.F[5], Ti, t); mul44(t, rb.B, ch.G[i]); inv_rigid(ch.G[i], ch.Gi[i]); dq_from44(ch.G[i], ch.g[i]); }
        else { j = j < 5 ? j : j - 6; std::memcpy(ch.G[i], rb.F[j], sizeof ch.G[i]); std::memcpy(ch.Gi[i], rb.Fi[j], sizeof ch.Gi[i]); std::memcpy(ch.g[i], rb.gF[j], sizeof ch.g[i]); }
    }
}

// values on the 3 x 3 x 3 grid -> coefficients of (1, cos, sin)^3, one axis at a time
void dft3(const Robot& rb, const double (*V)[14], double* L) {
    double t1[27][14], t2[27][14];
    for (int x = 0; x < 3; x++) for (int b = 0; b < 3; b++) for (int c = 0; c < 3; c++) for (int k = 0; k < 14; k++)
        t1[x * 9 + b * 3 + c][k] = rb.D3[x * 3] * V[b * 3 + c][k] + rb.D3[x * 3 + 1] * V[9 + b * 3 + c][k] + rb.D3[x * 3 + 2] * V[18 + b * 3 + c][k];
    for (int x = 0; x < 3; x++) for (int y = 0; y < 3; y++) for (int c = 0; c < 3; c++) for (int k = 0; k < 14; k++)
        t2[x * 9 + y * 3 + c][k] = rb.D3[y * 3] * t1[x * 9 + c][k] + rb.D3[y * 3 + 1] * t1[x * 9 + 3 + c][k] + rb.D3[y * 3 + 2] * t1[x * 9 + 6 + c][k];
    for (int x = 0; x < 3; x++) for (int y = 0; y < 3; y++) for (int z = 0; z < 3; z++) for (int k = 0; k < 14; k++)
        L[(x * 9 + y * 3 + z) * 14 + k] = rb.D3[z * 3] * t2[x * 9 + y * 3][k] + rb.D3[z * 3 + 1] * t2[x * 9 + y * 3 + 1][k] + rb.D3[z * 3 + 2] * t2[x * 9 + y * 3 + 2][k];
}
void left_A(const Robot& rb, const double (*G)[16], double* L) {             // Rz(q3) G3 Rz(q4) G4 Rz(q5) G5
    double V[27][14], X[16], t[16], Y[3][16];
    for (int c = 0; c < 3; c++) rz_left(rb.CG[c], rb.SG[c], G[4], Y[c]);
    for (int b = 0; b < 3; b++) for (int c = 0; c < 3; c++) {
        mul44(G[3], Y[c], t); rz_left(rb.CG[b], rb.SG[b], t, X); mul44(G[2], X, t);
        for (int a = 0; a < 3; a++) { rz_left(rb.CG[a], rb.SG[a], t, X); q14(X, V[a * 9 + b * 3 + c]); }
    }
    dft3(rb, V, L);
}
void left_B(const Robot& rb, const double (*Gi)[16], double* L) {            // Rz(-q5) G4^-1 Rz(-q4) G3^-1 Rz(-q3) G2^-1
    double V[27][14], X[16], t[16], Y[3][16];
    for (int a = 0; a < 3; a++) rz_left(rb.CG[a], -rb.SG[a], Gi[1], Y[a]);
    for (int b = 0; b < 3; b++) for (int a = 0; a < 3; a++) {
        mul44(Gi[2], Y[a], t); rz_left(rb.CG[b], -rb.SG[b], t, X); mul44(Gi[3], X, t);
        for (int c = 0; c < 3; c++) { rz_left(rb.CG[c], -rb.SG[c], t, X); q14(X, V[a * 9 + b * 3 + c]); }
    }
    dft3(rb, V, L);
}

// The equations by the two write-ups A and B (about twelve rows of rank 8, six or more from each write-up).  The reduction to a
// quadratic or quartic and the curve search read this form.  The left sides are computed here, nothing is stored for them.
void equations_routes(const Robot& rb, const Chain& ch, Work& wk) {
    const double* W = ch.Gi[5]; const double* Wi = ch.G[5]; double tmp[16], P[3][16], X[16], Y[9][14], Lt[27 * 14];
    std::memcpy(wk.W, W, sizeof wk.W);
    wk.n = 0;
    for (int route = 0; route < 2; route++) {
        for (int a = 0; a < 3; a++) {
            if (route == 0) { rz_left(rb.CG[a], -rb.SG[a], W, tmp); mul44(ch.Gi[0], tmp, P[a]); }          // G1^-1 Rz(-q1) W
            else { rz_left(rb.CG[a], rb.SG[a], ch.G[0], tmp); mul44(Wi, tmp, P[a]); }                       // W^-1 Rz(q1) G1
        }
        for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) {
            if (route == 0) { rz_left(rb.CG[b], -rb.SG[b], P[a], tmp); mul44(ch.Gi[1], tmp, X); }           // G2^-1 Rz(-q2) ...
            else { rz_left(rb.CG[b], rb.SG[b], P[a], tmp); mul44(ch.G[4], tmp, X); }                        // G5 Rz(q6) ...
            q14(X, Y[a * 3 + b]);
        }
        double c[9][14];                                                       // c[x*3 + y][k]
        for (int x = 0; x < 3; x++) for (int y = 0; y < 3; y++) for (int k = 0; k < 14; k++) {
            double s = 0;
            for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) s += rb.D3[x * 3 + a] * rb.D3[y * 3 + b] * Y[a * 3 + b][k];
            c[x * 3 + y][k] = s;
        }
        if (route == 0) left_A(rb, ch.G, Lt); else left_B(rb, ch.Gi, Lt);
        const double* Ls = Lt;
        double Q8[14 * 8], L[14 * 27];
        for (int k = 0; k < 14; k++) {
            for (int j = 0; j < 8; j++) Q8[k * 8 + j] = c[j + 1][k];
            for (int j = 0; j < 27; j++) L[k * 27 + j] = Ls[j * 14 + k];
            L[k * 27] -= c[0][k];
        }
        int r = null_apply(Q8, L, 27); double mx = 0;
        for (int i = r; i < 14; i++) for (int j = 0; j < 27; j++) mx = std::max(mx, std::fabs(L[i * 27 + j]));
        if (mx == 0) mx = 1;
        for (int i = r; i < 14 && wk.n < MAXR; i++, wk.n++) for (int j = 0; j < 27; j++) wk.R[wk.n * 27 + j] = L[i * 27 + j] / mx;
    }
}

// step 1: the equations R[row][a3*9 + a4*3 + a5] of the chain, written directly from the loop in dual quaternions.
// With the kept joints 3, 4, 5 on the left,   z3 g3 z4 g4 z5 = lambda g2* z2* g1* z1* g6* z6* g5*,   z = cos(q/2) + sin(q/2) k.
// Left = L t, t = u3 x u4 x u5; right = Rm s, s = u2 x u1 x u6 (u = (cos(q/2), sin(q/2)); L, Rm are 8 x 8).  The kept joints
// solve the loop exactly when  y = Rm^-1 L t  is a product of three 2-vectors, i.e. when the 2 x 2 minors of the three
// flattenings of the 2 x 2 x 2 array y vanish.  Nine minors span them all (one combination is identically zero, so the rank
// is 8).  A minor y_a y_b - y_c y_d is of degree 2 in every u, hence linear in (1, cos q, sin q) of every kept joint.
void equations(const Chain& ch, Work& wk) {
    std::memcpy(wk.W, ch.Gi[5], sizeof wk.W);
    const double* g1 = ch.g[0]; const double* g2 = ch.g[1]; const double* g3 = ch.g[2];
    const double* g4 = ch.g[3]; const double* g5 = ch.g[4]; const double* g6 = ch.g[5];
    double A[8][16];                                                           // [Rm | L], rows = the 8 components
    {   // L: column 4a + 2b + c = e_a g3 e_b g4 e_c, e = 1 or k
        double v[2][8], u[8], m[8], km[8];
        std::memcpy(v[0], g4, sizeof v[0]); dq_kright(g4, 1, v[1]);
        for (int b = 0; b < 2; b++) for (int c = 0; c < 2; c++) {
            if (b) dq_kleft(v[c], 1, u); else std::memcpy(u, v[c], sizeof u);
            dqmul(g3, u, m); dq_kleft(m, 1, km);
            for (int i = 0; i < 8; i++) { A[i][8 + 2 * b + c] = m[i]; A[i][8 + 4 + 2 * b + c] = km[i]; }
        }
        // Rm: column 4d + 2e + f = g2* e'_d g1* e'_e g6* e'_f g5*, e' = 1 or -k
        double c1[8], c2[8], c5[8], c6[8], p[8], q[2][8], r[8], sv[8], col[8], a2[2][8];
        dq_conj(g1, c1); dq_conj(g2, c2); dq_conj(g5, c5); dq_conj(g6, c6);
        std::memcpy(a2[0], c2, sizeof a2[0]); dq_kright(c2, -1, a2[1]);        // g2*, g2* (-k)
        dqmul(c6, c5, q[0]); dq_kleft(c5, -1, p); dqmul(c6, p, q[1]);
        for (int e = 0; e < 2; e++) for (int f = 0; f < 2; f++) {
            if (e) dq_kleft(q[f], -1, r); else std::memcpy(r, q[f], sizeof r);
            dqmul(c1, r, sv);
            for (int d = 0; d < 2; d++) {
                dqmul(a2[d], sv, col);
                for (int i = 0; i < 8; i++) A[i][4 * d + 2 * e + f] = col[i];
            }
        }
    }
    // Y = Rm^-1 L by elimination with row pivoting; Y[a][j] = A[a][8 + j] afterwards
    double amax = 0;
    for (int r = 0; r < 8; r++) for (int c = 0; c < 8; c++) amax = std::max(amax, std::fabs(A[r][c]));
    for (int c = 0; c < 8; c++) {
        int p = c; for (int r = c + 1; r < 8; r++) if (std::fabs(A[r][c]) > std::fabs(A[p][c])) p = r;
        if (p != c) for (int j = c; j < 16; j++) std::swap(A[p][j], A[c][j]);
        if (!(std::fabs(A[c][c]) > 1e-10 * amax)) { wk.n = 0; return; }       // the three eliminated joints are a special group
        const double inv = 1 / A[c][c];
        for (int j = c + 1; j < 16; j++) A[c][j] *= inv;
        for (int r = 0; r < 8; r++) if (r != c) { const double f = A[r][c]; if (f != 0) for (int j = c + 1; j < 16; j++) A[r][j] -= f * A[c][j]; }
    }
    // the sixteen products y_a y_b that the nine minors use, in the (1, cos, sin)^3 form (times 8)
    static const unsigned char PA[16] = {0, 1, 0, 2, 0, 3, 1, 2, 1, 3, 2, 3, 0, 1, 4, 5}, PB[16] = {5, 4, 6, 4, 7, 4, 6, 5, 7, 5, 7, 6, 3, 2, 7, 6};
    static const unsigned char MP[9] = {0, 2, 4, 6, 8, 10, 12, 4, 14}, MN[9] = {1, 3, 5, 7, 9, 11, 13, 7, 15};
    double F[16][27];
    for (int n = 0; n < 16; n++) {
        const double* a = A[PA[n]] + 8; const double* b = A[PB[n]] + 8; double O[8][8], P1[4][4][3], P2[2][2][9];
        for (int i = 0; i < 8; i++) for (int j = 0; j < 8; j++) O[i][j] = a[i] * b[j];
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) {                 // joint 5: the last bit
            const double o00 = O[2 * i][2 * j], o01 = O[2 * i][2 * j + 1], o10 = O[2 * i + 1][2 * j], o11 = O[2 * i + 1][2 * j + 1];
            P1[i][j][0] = o00 + o11; P1[i][j][1] = o00 - o11; P1[i][j][2] = o01 + o10;
        }
        for (int i = 0; i < 2; i++) for (int j = 0; j < 2; j++) for (int z = 0; z < 3; z++) {   // joint 4
            const double o00 = P1[2 * i][2 * j][z], o01 = P1[2 * i][2 * j + 1][z], o10 = P1[2 * i + 1][2 * j][z], o11 = P1[2 * i + 1][2 * j + 1][z];
            P2[i][j][z] = o00 + o11; P2[i][j][3 + z] = o00 - o11; P2[i][j][6 + z] = o01 + o10;
        }
        for (int yz = 0; yz < 9; yz++) {                                          // joint 3
            const double o00 = P2[0][0][yz], o01 = P2[0][1][yz], o10 = P2[1][0][yz], o11 = P2[1][1][yz];
            F[n][yz] = o00 + o11; F[n][9 + yz] = o00 - o11; F[n][18 + yz] = o01 + o10;
        }
    }
    double mx = 0;
    for (int e = 0; e < 9; e++) for (int j = 0; j < 27; j++) { const double v = F[MP[e]][j] - F[MN[e]][j]; wk.R[e * 27 + j] = v; mx = std::max(mx, std::fabs(v)); }
    if (mx == 0) mx = 1;
    for (int j = 0; j < 9 * 27; j++) wk.R[j] /= mx;
    wk.n = 9;
}

// The class of a target: the axis of joint 6, which the target fixes, against the axis of joint 1.  0: skew, 1: the axes meet,
// 2: parallel, 3: on one line.  Whether the equations reduce to a quadratic or quartic depends on the arm and on this class.
// mu (may be null): the mutual moment of the two axes, distance times the sine of their angle (lengths in units of the arm).
inline int target_class(const Robot& rb, const double* T, double* mu = nullptr) {
    double Ti[16], t[16], G[16]; inv_rigid(T, Ti); mul44(rb.F[5], Ti, t); mul44(t, rb.B, G);     // from the frame of joint 6 to that of joint 1
    const double cx = -G[6], cy = G[2], c2 = cx * cx + cy * cy;                                   // z x (axis of joint 1 seen from joint 6)
    if (mu) *mu = 0;
    if (c2 < 1e-18) return G[3] * G[3] + G[7] * G[7] < 1e-18 ? 3 : 2;
    const double d = cx * G[3] + cy * G[7], len = std::sqrt(G[3] * G[3] + G[7] * G[7] + G[11] * G[11]);
    if (mu) *mu = std::fabs(d);
    return std::fabs(d) < 1e-9 * std::max(1.0, len) ? 1 : 0;
}

thread_local bool t_routes = false;                // true while a curve query runs: it reads the equations of the two write-ups
// The equations of a set: written directly from the loop; by the two write-ups if the three eliminated joints are a special
// group, for which the direct form does not exist.
inline void build_equations(const Robot& rb, const Chain& ch, Work& wk) {
    if (t_routes) { equations_routes(rb, ch, wk); return; }
    equations(ch, wk);
    if (wk.n == 0) equations_routes(rb, ch, wk);
}

// step 2: the hidden angle q4
int roots_q4(const Robot& rb, const Work& wk, double* th, bool* regular, double* cond = nullptr) {
    int n = wk.n, m2 = 2 * n; double S[3][144];
    for (int b = 0; b < 3; b++) {
        double M[2 * MAXR * 12];
        for (int r = 0; r < n; r++) for (int g = 0; g < 3; g++) {
            double a0 = wk.R[r * 27 + b * 3 + g], a1 = wk.R[r * 27 + 9 + b * 3 + g], a2 = wk.R[r * 27 + 18 + b * 3 + g];
            double* c = M + r * 12; double* s = M + (n + r) * 12;
            c[g] = a0 + 0.5 * a1; c[3 + g] = 0.5 * a2; c[6 + g] = 0.5 * a1; c[9 + g] = 0.5 * a2;          // times cos(q3/2)
            s[g] = 0.5 * a2; s[3 + g] = a0 - 0.5 * a1; s[6 + g] = -0.5 * a2; s[9 + g] = 0.5 * a1;         // times sin(q3/2)
        }
        for (int i = 0; i < 12; i++) for (int j = 0; j < 12; j++) {
            double acc = 0; const double* g = rb.G + i * 2 * MAXR;
            for (int k = 0; k < m2; k++) acc += g[k] * M[k * 12 + j];
            S[b][i * 12 + j] = acc;
        }
    }
    int k = mobius_roots(S[0], S[1], S[2], 12, th, regular, cond);
    std::sort(th, th + k);
    int u = 0;
    for (int i = 0; i < k; i++) if (u == 0 || th[i] - th[u - 1] > 1e-9) th[u++] = th[i];
    return u;
}

// step 2, main path: 8 orthonormal combinations of the equations times the FOUR multipliers {cos, sin}(q3/2) x {cos, sin}(q5/2)
// are linear in 16 unknowns {C1, S1, C3, S3}(q3) x {C1, S1, C3, S3}(q5):  M(q4) = M0 + Mc cos q4 + Ms sin q4, 32 x 16.
// Projected on the left null space of M(q*), S(q4) = N*^T M(q4) is 16 x 16 and vanishes at q*:
//   S = 2 sin(psi) (cos(psi) R' - sin(psi) P),  psi = (q4 - q*) / 2,
// so the roots are the real eigenvalues tan(psi) of the 16 x 16 pencil (R', P): no root is added by the construction.
const double PCd[3][4] = {{1, 0, 0, 0}, {0.5, 0, 0.5, 0}, {0, 0.5, 0, 0.5}}, PSd[3][4] = {{0, 1, 0, 0}, {0, -0.5, 0, 0.5}, {0.5, 0, -0.5, 0}};
// m orthonormal rows E (m x 27) that span the n rows of R (27 entries each): Gram-Schmidt with the largest remaining row first,
// each new row orthogonalized twice.  False if the rows of R span fewer than m dimensions.
bool row_basis(const double* R, int n, double* E, int m = 8) {
    double A[MAXR * 27], top = 0;
    std::memcpy(A, R, sizeof(double) * n * 27);
    for (int e = 0; e < m; e++) {
        int piv = 0; double big = -1;
        for (int i = 0; i < n; i++) { double s = 0; const double* r = A + i * 27; for (int j = 0; j < 27; j++) s += r[j] * r[j]; if (s > big) { big = s; piv = i; } }
        if (e == 0) top = big;
        if (!(big > 1e-20 * top)) return false;
        double* v = E + e * 27; const double inv = 1 / std::sqrt(big); double s = 0;
        for (int j = 0; j < 27; j++) v[j] = A[piv * 27 + j] * inv;
        for (int f = 0; f < e; f++) { const double* u = E + f * 27; double d = 0; for (int j = 0; j < 27; j++) d += u[j] * v[j]; for (int j = 0; j < 27; j++) v[j] -= d * u[j]; }
        for (int j = 0; j < 27; j++) s += v[j] * v[j];
        s = 1 / std::sqrt(s);
        for (int j = 0; j < 27; j++) v[j] *= s;
        for (int i = 0; i < n; i++) { double* r = A + i * 27; double d = 0; for (int j = 0; j < 27; j++) d += r[j] * v[j]; for (int j = 0; j < 27; j++) r[j] -= d * v[j]; }
    }
    return true;
}

// nreal (may be null): the number of eigenvalues that count as real, with multiplicity (roots closer than 1e-9 are returned once).
// It is -1 if a complex eigenvalue lies so close to the real band that it may be a real one: the triple is then not certified.
int roots_q4_16(const Work& wk, double* th, bool* regular, int* nreal = nullptr) {
    const int n = wk.n; double R8[8 * 27], M[3][32 * 16];
    if (nreal) *nreal = 0;
    if (!row_basis(wk.R, n, R8)) { *regular = false; return 0; }               // 8 orthonormal equations
    for (int b = 0; b < 3; b++) for (int e = 0; e < 8; e++) {
        double X[2][3][4];                                                     // contraction with the q5 pattern
        for (int a = 0; a < 3; a++) for (int l = 0; l < 4; l++) {
            const double* r = R8 + e * 27 + a * 9 + b * 3;
            X[0][a][l] = r[0] * PCd[0][l] + r[1] * PCd[1][l] + r[2] * PCd[2][l];
            X[1][a][l] = r[0] * PSd[0][l] + r[1] * PSd[1][l] + r[2] * PSd[2][l];
        }
        for (int m3 = 0; m3 < 2; m3++) for (int m5 = 0; m5 < 2; m5++) {
            const double (*P3)[4] = m3 == 0 ? PCd : PSd; double* row = M[b] + ((m3 * 2 + m5) * 8 + e) * 16;
            for (int k = 0; k < 4; k++) for (int l = 0; l < 4; l++) row[k * 4 + l] = P3[0][k] * X[m5][0][l] + P3[1][k] * X[m5][1][l] + P3[2][k] * X[m5][2][l];
        }
    }
    double best = 1e300, bX[256], bP[256], bR[256], bts = 0;
    for (int t = 0; t < 4; t++) {
        double ts = DELTAS[t] + PI, cs = std::cos(ts), sn = std::sin(ts);
        double A[32 * 16], C[32 * 32];                                         // A = M(q*),  C = [Mc | Ms]
        for (int i = 0; i < 32; i++) for (int j = 0; j < 16; j++) { A[i * 16 + j] = M[0][i * 16 + j] + M[1][i * 16 + j] * cs + M[2][i * 16 + j] * sn; C[i * 32 + j] = M[1][i * 16 + j]; C[i * 32 + 16 + j] = M[2][i * 16 + j]; }
        double dmin = 1e300, dmax = 0;
        for (int k = 0; k < 16; k++) {                                         // Householder QR of A, applied to C
            double nrm = 0; for (int i = k; i < 32; i++) nrm += A[i * 16 + k] * A[i * 16 + k];
            nrm = std::sqrt(nrm); dmin = std::min(dmin, nrm); dmax = std::max(dmax, nrm);
            if (nrm == 0) { dmin = 0; break; }
            double v[32], alpha = A[k * 16 + k] >= 0 ? -nrm : nrm;
            for (int i = k; i < 32; i++) v[i] = A[i * 16 + k];
            v[k] -= alpha; double vv = 0; for (int i = k; i < 32; i++) vv += v[i] * v[i];
            double beta = 2 / vv;
            for (int j = k + 1; j < 16; j++) { double sum = 0; for (int i = k; i < 32; i++) sum += v[i] * A[i * 16 + j]; sum *= beta; for (int i = k; i < 32; i++) A[i * 16 + j] -= sum * v[i]; }
            double w[32];
            for (int j = 0; j < 32; j++) w[j] = 0;
            for (int i = k; i < 32; i++) { const double vi = v[i]; const double* c = C + i * 32; for (int j = 0; j < 32; j++) w[j] += vi * c[j]; }
            for (int i = k; i < 32; i++) { const double vi = v[i] * beta; double* c = C + i * 32; for (int j = 0; j < 32; j++) c[j] -= vi * w[j]; }
        }
        if (dmin <= 1e-10 * dmax) continue;                                    // q* is (close to) a root, or the 32 rows are dependent
        double P[256], X[16 * 32], P0[256];                                    // right-hand sides: R' and the identity
        for (int i = 0; i < 16; i++) for (int j = 0; j < 16; j++) {
            double sc = C[(16 + i) * 32 + j], ss = C[(16 + i) * 32 + 16 + j];
            P[i * 16 + j] = P0[i * 16 + j] = sc * cs + ss * sn; X[i * 32 + j] = -sc * sn + ss * cs; X[i * 32 + 16 + j] = i == j ? 1.0 : 0.0;
        }
        double Rp[256];
        for (int i = 0; i < 16; i++) std::memcpy(Rp + i * 16, X + i * 32, sizeof(double) * 16);
        double cnd = solve_cond(P, 16, X, 16);
        if (cnd < best) {
            best = cnd; bts = ts; std::memcpy(bP, P0, sizeof bP); std::memcpy(bR, Rp, sizeof bR);
            for (int i = 0; i < 16; i++) std::memcpy(bX + i * 16, X + i * 32, sizeof(double) * 16);
        }
        if (cnd < 1e6) break;
    }
    *regular = best <= 1e7;
    if (!*regular) return 0;
    // The eigenvalues tan(psi) = wr / wb (+ i wi / wb).  P^-1 R' has entries of the size of the condition number of P, and its
    // eigenvalues are found with an error that grows with these entries.  Above 1e6 the eigenvalues are therefore taken from
    // the pencil (R', P) itself.  slack: the error of a double root, in radians.
    const double EPS = std::numeric_limits<double>::epsilon();
    double wr[16], wi[16], wb[16];
    const bool qz = best > 1e6 && qz_eigvals(bR, bP, 16, wr, wi, wb);
    if (!qz) {
        balanc(bX, 16); elmhes(bX, 16);
        if (!hqr(bX, 16, wr, wi)) { *regular = false; return 0; }
        for (int i = 0; i < 16; i++) wb[i] = 1;
    }
    const double slack = qz ? 4 * std::sqrt(EPS * best) : 4 * best * std::sqrt(EPS);
    int k = 0; bool doubt = false;
    for (int i = 0; i < 16; i++) {
        const double im = 2 * std::fabs(wi[i] * wb[i]) / (wb[i] * wb[i] + wr[i] * wr[i]);   // imaginary part of the angle, to first order
        if (im <= ROOT_TOL) th[k++] = wrap(bts + 2 * std::atan2(wr[i], wb[i]));
        else if (im <= ROOT_TOL + slack) doubt = true;
    }
    if (nreal) *nreal = doubt ? -1 : k;
    std::sort(th, th + k);
    int u = 0;
    for (int i = 0; i < k; i++) if (u == 0 || th[i] - th[u - 1] > 1e-9) th[u++] = th[i];
    return u;
}

// Optional reduction of the merged equations. No trial poses or robot-family tests.
// A negative root/pair count means the small problem was inconclusive.
namespace reduction {
struct Z {
    double x, y;
    Z operator-(Z b) const { return {x - b.x, y - b.y}; }
    Z operator*(Z b) const { return {x * b.x - y * b.y, x * b.y + y * b.x}; }
    double n() const { return x * x + y * y; }
};
// Use four merged rows from one closure route. Combine coefficients of
// cos(t3) and sin(t3) as a complex pair, then take each sign of the t4
// harmonic. Rev exchanges t3 and t5 for the other route. The ranks of
// the three harmonic columns and the augmented fourth column only predict
// the ordering. The actual elimination below must pass its own tests.
template <bool Rev, int S = 1> static int route(const double* R) {
    constexpr int a = Rev ? 1 : 9, c = Rev ? 9 : 1;
    // P = cos(t3) coefficient + i sin(t3) coefficient. Q takes the
    // analogous coefficient in t4. Retain only four initial rows.
    Z M[4][4];
    double scale = 0., m = 0.;
    int u = 0, v = 0;
    for (int i = 0; i < 4; ++i) {
        const double* p = R + 27 * i;
        for (int j = 0; j < 3; ++j) {
            const double* q = p + j * c;
            Z z = {q[a + 3] - S * q[2 * a + 6], q[2 * a + 3] + S * q[a + 6]};
            M[i][j] = z;
            if (z.n() > m) {
                m = z.n();
                u = i;
                v = j;
            }
        }
        M[i][3] = {p[a] + p[a + c] - p[a + 6 + 2 * c] + p[a + 3 + c],
                   p[2 * a] + p[2 * a + c] - p[2 * a + 6 + 2 * c] + p[2 * a + 3 + c]};
        scale = std::max(scale, M[i][3].n());
    }
    scale = std::max(scale, m);
    if (!(m > 1.e-22 * scale)) {
        if constexpr (S == 1) return route<Rev, -1>(R);
        return 1;
    }
    const Z z = M[u][v];
    int c0 = (v + 1) % 3, c1 = (v + 2) % 3;
    Z X[3][3];
    double next = 0.;
    int r = 0, t = 0;
    for (int i = 0; i < 3; ++i) {
        int l = i + (i >= u);
        X[i][0] = M[l][c0] * z - M[l][v] * M[u][c0];
        X[i][1] = M[l][c1] * z - M[l][v] * M[u][c1];
        X[i][2] = M[l][3] * z - M[l][v] * M[u][3];
        for (int j = 0; j < 2; ++j)
            if (X[i][j].n() > next) {
                next = X[i][j].n();
                r = i;
                t = j;
            }
    }
    if (next <= 1.e-19 * m * scale) {
        if constexpr (S == 1) return route<Rev, -1>(R);
        return 1;
    } // rank Q <= 1
    Z p = X[r][t], Y[2][2];
    double mx = 0.;
    for (int i = 0; i < 2; ++i) {
        int l = i + (i >= r);
        for (int j = 0; j < 2; ++j) {
            int col = j ? 2 : 1 - t;
            Y[i][j] = X[l][col] * p - X[l][t] * X[r][col];
            mx = std::max(mx, Y[i][j].n());
        }
    }
    if (mx <= 1.e-18 * next * m * scale) return 2;
    if ((Y[0][0] * Y[1][1] - Y[0][1] * Y[1][0]).n() <= 1.e-18 * mx * next * m * scale) return 3;
    return 4;
}
static bool dependent_minor(const double* R) {
    constexpr int J[8] = {0, 1, 3, 9, 5, 15, 19, 25};
    double h[12][8];
    for (int i = 0; i < 12; i++)
        for (int j = 0; j < 8; j++) h[i][j] = R[27 * i + J[j]];
    for (int l = 0; l < 7; l++) {
        int r = l, c = l;
        double best = 0.;
        for (int i = l; i < 12; i++)
            for (int j = l; j < 8; j++) {
                double x = std::abs(h[i][j]);
                if (x > best) {
                    r = i;
                    c = j;
                    best = x;
                }
            }
        if (best < 1.e-9) return true;
        for (int j = l; j < 8; j++) std::swap(h[l][j], h[r][j]);
        for (int i = l; i < 12; i++) std::swap(h[i][l], h[i][c]);
        for (int i = l + 1; i < 12; i++) {
            double f = h[i][l] / h[l][l];
            for (int j = l + 1; j < 8; j++) h[i][j] -= f * h[l][j];
        }
    }
    return false;
}

struct Plan {
    int k;
    bool transpose;
};
static Plan predict(const Work& wk, int k) {
    // Each route contributes at least six rows. Additional rows encode
    // dependencies already found by the two QR eliminations.
    if (wk.n == 22) return route<true>(wk.R + 18 * 27) == 1 ? Plan{(k + 1) % 6, false} : Plan{(k + 5) % 6, true};
    if (wk.n > 12) return {(k + 3) % 6, false};
    if (wk.n != 12) return {-1, false};
    const int a = route<false>(wk.R), b = route<true>(wk.R + 6 * 27);
    if (a == 2) return {k, true};
    if (b == 2) return {k, false};
    if (a == 1) return {(k + 3) % 6, true};
    if (b == 1) return {(k + 3) % 6, false};
    if (a == 3 && b == 3 && dependent_minor(wk.R)) return {(k + 4) % 6, false};
    return {-1, false};
}

static double dot(const double* x, const double* y) { return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]; }
static double cross(const double* x, const double* y, double* p) {
    p[0] = x[1] * y[2] - x[2] * y[1];
    p[1] = x[2] * y[0] - x[0] * y[2];
    p[2] = x[0] * y[1] - x[1] * y[0];
    return dot(p, p);
}
// All exits returning -1 below request a new solve with the full system.
static int circle(const double* n, double (&roots)[2][3]) {
    double r = n[1] * n[1] + n[2] * n[2], d = r - n[0] * n[0];
    if (d < -1.e-6 * dot(n, n)) return 0;
    if (!(d > 1.e-10 * r)) return -1;
    double a = -n[0] / r, b = std::sqrt(d) / r;
    for (auto& q : roots) {
        q[0] = 1.;
        q[1] = a * n[1] - b * n[2];
        q[2] = a * n[2] + b * n[1];
        b = -b;
    }
    return 2;
}
static bool unpack(const double* x, double& t3, double& t5) {
    double a = x[0];
    if (!(std::abs(a) > 1.e-12)) return false;
    double c = x[3] / a, s = x[6] / a, C = x[1] / a, S = x[2] / a;
    double err = std::max(std::abs(c * c + s * s - 1), std::abs(C * C + S * S - 1));
    err = std::max(err, std::max(std::abs(c * C - x[4] / a), std::abs(c * S - x[5] / a)));
    err = std::max(err, std::max(std::abs(s * C - x[7] / a), std::abs(s * S - x[8] / a)));
    if (!(err < 1.e-6)) return false;
    t3 = std::atan2(s, c);
    t5 = std::atan2(S, C);
    return true;
}
// A projective line cuts one of the two circle quadrics in at most two points.
static int pair(const double* u, const double* v, double* t3, double* t5) {
    double a = 0., b = 0., c = 0., best = 0.;
    for (int i : {1, 3}) {
        double A = u[0] * u[0] - u[i] * u[i] - u[2 * i] * u[2 * i];
        double B = u[0] * v[0] - u[i] * v[i] - u[2 * i] * v[2 * i];
        double C = v[0] * v[0] - v[i] * v[i] - v[2 * i] * v[2 * i];
        double norm = A * A + 2 * B * B + C * C;
        if (norm > best) {
            a = A;
            b = B;
            c = C;
            best = norm;
        }
    }
    if (!(best > 1.e-14)) return -1;
    const double d = b * b - a * c;
    if (d < -1.e-6 * best) return 0;
    if (!(d > 1.e-11 * best)) return -1;
    const double h = -b - std::copysign(std::sqrt(d), b);
    double x[9], y[9];
    for (int i = 0; i < 9; i++) {
        x[i] = c * u[i] + h * v[i];
        y[i] = h * u[i] + a * v[i];
    }
    if (!unpack(x, t3[0], t5[0]) || !unpack(y, t3[1], t5[1])) return -1;
    return 2;
}
// For valid X the first column is proportional to (1,cos t3,sin t3).
// The first row gives the analogous constraint on t5. A rank-two image
// bounds the first angle. Contracting the pivot rows then bounds the other.
static int planes(const double (&v)[4][9], int k, const double* H, const int* cp, bool swap, double* t3, double* t5) {
    double f[4][3], n[3] = {};
    int u = 0, step = swap ? 1 : 3;
    for (int r = 0; r < 9 - k; r++) {
        for (int i = 0; i < 3; i++) f[r][i] = v[r][i * step];
        if (dot(f[r], f[r]) > dot(f[u], f[u])) u = r;
    }
    double best = 0., scale = dot(f[u], f[u]);
    for (int r = 0; r < 9 - k; r++) {
        double p[3], m = cross(f[u], f[r], p);
        if (m > best) {
            best = m;
            std::copy_n(p, 3, n);
        }
    }
    if (!(best > 1e-13 * scale * scale)) return -1;
    for (int r = 0; r < 9 - k; r++) {
        double res = dot(f[r], n);
        if (!(res * res < 1.e-14 * best * scale)) return -1;
    }
    double first[2][3];
    int count = circle(n, first);
    if (count < 2) return count;
    int nr = 0;
    for (const auto& a : first) {
        double K[7][3] = {};
        int h = 0;
        for (int i = 0; i < k; i++) {
            for (int j = i; j < 9; j++) {
                int l = cp[j] / 3, r = cp[j] % 3;
                K[i][swap ? l : r] += H[i * 9 + j] * a[swap ? r : l];
            }
            if (dot(K[i], K[i]) > dot(K[h], K[h])) h = i;
        }
        double maxlen = dot(K[h], K[h]), len = 0., vec[3] = {};
        for (int i = 0; i < k; i++) {
            double p[3], m = cross(K[h], K[i], p);
            if (m > len) {
                len = m;
                std::copy_n(p, 3, vec);
            }
        }
        double other[2][3];
        int cnt = 0;
        if (len < 1.e-14 * maxlen * maxlen) {
            cnt = circle(K[h], other);
            if (cnt < 0) return -1;
        } else if (len > 1.e-10 * maxlen * maxlen && std::abs(vec[0]) > 1.e-9 * maxlen) {
            for (int j = 0; j < 3; j++) other[0][j] = vec[j] / vec[0];
            if (!(std::abs(dot(other[0], other[0]) - 2.) < 1.e-6)) return -1;
            cnt = 1;
        } else
            return -1;
        for (int l = 0; l < cnt; l++) {
            for (int i = 0; i < k; i++) {
                double r = dot(K[i], other[l]);
                if (!(r * r < 1.e-12 * maxlen)) return -1;
            }
            (swap ? t5 : t3)[nr] = std::atan2(a[2], a[1]);
            (swap ? t3 : t5)[nr] = std::atan2(other[l][2], other[l][1]);
            nr++;
        }
    }
    return nr;
}
// H has already undergone k complete pivot steps in fast_linear.
// Recover all pairs sharing this hidden angle, or -1 when uncertain.
static int recover(int k, const double* H, const int* cp, double* t3, double* t5) {
    if (k < 5 || k > 7) return -1;
    double v[4][9];
    for (int b = k; b < 9; ++b) {
        double x[9] = {};
        x[b] = 1.;
        for (int i = k - 1; i >= 0; --i) {
            double sum = H[9 * i + b];
            for (int j = i + 1; j < k; ++j) sum += H[9 * i + j] * x[j];
            x[i] = -sum / H[9 * i + i];
        }
        for (int i = 0; i < 9; i++) v[b - k][cp[i]] = x[i];
    }
    if (k == 7) return pair(v[0], v[1], t3, t5);
    int m = planes(v, k, H, cp, false, t3, t5);
    if (m < 0) m = planes(v, k, H, cp, true, t3, t5);
    return m;
}

// Rows that annihilate all terms involving either outer angle give a
// scalar linear equation in (1, cos t4, sin t4).
static int extract_t4(const Work& wk, double* th) {
    constexpr int order[27] = {1,  2,  4,  5,  7,  8,  9,  10, 11, 12, 13, 14, 15, 16,
                               17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 0,  3,  6};
    double L[MAXR][27], scale = 0;
    const int n = wk.n;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < 27; ++j) {
            L[i][j] = wk.R[27 * i + order[j]];
            scale = std::max(scale, std::abs(L[i][j]));
        }
    for (int k = 0; k < n && k < 24; ++k) {
        int pi = k, pj = k;
        double best = 0.;
        for (int i = k; i < n; ++i)
            for (int j = k; j < 24; ++j) {
                double x = std::abs(L[i][j]);
                if (x > best) {
                    best = x;
                    pi = i;
                    pj = j;
                }
            }
        if (!(best > 0) || best < 1.e-12 * scale) {
            double amp = 0.;
            int row = k;
            for (int i = k; i < n; ++i) {
                double m = std::max(std::abs(L[i][25]), std::abs(L[i][26]));
                if (m > amp) {
                    amp = m;
                    row = i;
                }
            }
            if (amp <= 1.e-7 * scale || best > 1.e-10 * amp) return -1;
            double pair[2][3];
            int roots = circle(L[row] + 24, pair);
            if (roots != 2) return -1;
            for (int r = 0; r < 2; r++) th[r] = std::atan2(pair[r][2], pair[r][1]);
            if (th[1] < th[0]) std::swap(th[0], th[1]);
            return roots;
        }
        if (pi != k)
            for (int j = k; j < 27; ++j) std::swap(L[k][j], L[pi][j]);
        if (pj != k)
            for (int i = k; i < n; ++i) std::swap(L[i][k], L[i][pj]);
        double inv = 1. / L[k][k];
        for (int i = k + 1; i < n; ++i) {
            double c = inv * L[i][k];
            for (int j = k + 1; j < 27; ++j) L[i][j] -= c * L[k][j];
        }
    }
    return -1;
}

// Extract a low-order equation from the *same* merged coefficients.
// Returns -1 if the structure is absent or if the reduction is ill-conditioned.
// transpose exchanges the two outer retained joints, leaving t4 unchanged.
static int quartic(const Work& wk, bool transpose, double* th, int& degree) {
    // Partition the rows according to the last angle. The first 18 columns
    // carry cos(t5), sin(t5); the last nine are products of phi(t3), phi(t4).
    double z[MAXR][27];
    for (int r = 0; r < wk.n; ++r) {
        const double* a = wk.R + 27 * r;
        for (int j = 0; j < 9; ++j) {
            const int i = transpose ? 3 * (j % 3) + j / 3 : 3 * j;
            z[r][2 * j] = a[i + (transpose ? 9 : 1)];
            z[r][2 * j + 1] = a[i + (transpose ? 18 : 2)];
            z[r][18 + j] = a[i];
        }
    }
    // Complete pivoting by row operations only, preserving the column order.
    // Nonzero rows with zero leading block give the pure (t3,t4) equations.
    if (wk.n < 8) return -1;
    for (int k = 0; k < 8; ++k) {
        const int first = k < 5 ? 0 : 18, limit = k < 5 ? 18 : 27;
        int best = -1, col = -1;
        double m = 0.;
        for (int i = k; i < wk.n; ++i)
            for (int j = first; j < limit; ++j) {
                const double t = std::abs(z[i][j]);
                if (t > m) {
                    m = t;
                    best = i;
                    col = j;
                }
            }
        if (!(m > 1e-9)) return -1;
        if (k == 5) {
            double residual = 0.;
            for (int i = k; i < wk.n; ++i)
                for (int j = 0; j < 18; ++j) residual = std::max(residual, std::abs(z[i][j]));
            if (residual > 1e-11 * m) return -1;
        }
        if (k != best)
            for (int j = first; j < 27; ++j) std::swap(z[k][j], z[best][j]);
        const double inv = 1. / z[k][col];
        for (int j = first; j < 27; ++j) z[k][j] *= inv;
        for (int i = k + 1; i < wk.n; ++i) {
            const double f = z[i][col];
            for (int j = first; j < 27; ++j) z[i][j] -= f * z[k][j];
            z[i][col] = 0.;
        }
    }
    // Three equations P[:,0,:]+cos(t3) P[:,1,:]+sin(t3) P[:,2,:],
    // each multiplied by phi(t4)=(1,cos(t4),sin(t4)). A complex row
    // combination annihilating C=P[:,1,:]+i P[:,2,:] leaves only exp(i*t3).
    const double* P[3] = {z[5] + 18, z[6] + 18, z[7] + 18};
    double lr[3] = {}, li[3] = {}, best = 0.;
    for (int j = 0; j < 3; ++j) {
        const int k = (j + 1) % 3;
        double x[3], y[3], s = 0.;
        for (int i = 0; i < 3; ++i) {
            const double* p = P[(i + 1) % 3];
            const double* q = P[(i + 2) % 3];
            x[i] = p[3 + j] * q[3 + k] - p[6 + j] * q[6 + k] - p[3 + k] * q[3 + j] + p[6 + k] * q[6 + j];
            y[i] = p[3 + j] * q[6 + k] + p[6 + j] * q[3 + k] - p[3 + k] * q[6 + j] - p[6 + k] * q[3 + j];
            s += x[i] * x[i] + y[i] * y[i];
        }
        if (s > best) {
            best = s;
            std::copy_n(x, 3, lr);
            std::copy_n(y, 3, li);
        }
    }
    if (!(best > 1e-18)) return -1;
    double K[3][4], ar[3], ai[3], an = 0., bn = 0., err = 0.;
    for (int j = 0; j < 3; ++j) {
        double a = 0., b = 0., c = 0., d = 0., e = 0., f = 0.;
        for (int i = 0; i < 3; ++i) {
            a += lr[i] * P[i][j];
            b += li[i] * P[i][j];
            c += lr[i] * P[i][3 + j];
            d += li[i] * P[i][3 + j];
            e += lr[i] * P[i][6 + j];
            f += li[i] * P[i][6 + j];
        }
        ar[j] = a;
        ai[j] = b;
        an += a * a + b * b;
        bn += c * c + d * d;
        err += (c - f) * (c - f) + (d + e) * (d + e);
        // det K(t4) = |a(t4)|^2 - |b(t4)|^2 for a+b exp(i*t3)=0.
        K[j][0] = a + c;
        K[j][1] = b + d;
        K[j][2] = d - b;
        K[j][3] = a - c;
    }
    if (!(an + bn > best * 1e-18) || err > best * 1e-20) return -1;
    if (bn <= an * 1e-22) {
        // A real equation times an irrelevant complex phase. Solve it once.
        int j = 0;
        for (int i = 1; i < 3; ++i)
            if (ar[i] * ar[i] + ai[i] * ai[i] > ar[j] * ar[j] + ai[j] * ai[j]) j = i;
        double t[3];
        for (int i = 0; i < 3; ++i) {
            if (std::abs(ar[i] * ai[j] - ai[i] * ar[j]) > 1e-10 * an) return -1;
            t[i] = ar[i] * ar[j] + ai[i] * ai[j];
        }
        const double r2 = t[1] * t[1] + t[2] * t[2], disc = r2 - t[0] * t[0];
        if (!(r2 > 1e-18 * an * an)) return -1;
        if (disc < -1e-8 * r2) return 0;
        if (!(disc > 1e-12 * r2)) return -1;
        const double a = std::atan2(t[2], t[1]), b = std::atan2(std::sqrt(disc), -t[0]);
        th[0] = wrap(a - b);
        th[1] = wrap(a + b);
        if (th[1] < th[0]) std::swap(th[0], th[1]);
        degree = 2;
        return 2;
    }
    if (bn < an * 1e-16) return -1;
    bool ok = false;
    double cond = 1e300;
    const int n = mobius_roots(K[0], K[1], K[2], 2, th, &ok, &cond);
    if (!ok || !(cond <= 1e7) || n < 1 || n > 4) return -1;
    std::sort(th, th + n);
    // An unresolved root cluster may hide more than one branch.
    for (int i = 1; i < n; ++i)
        if (!(th[i] - th[i - 1] > 1e-9)) return -1;
    if (n > 1 && th[0] + 2 * PI - th[n - 1] <= 1e-9) return -1;
    degree = 4;
    return n;
}

static int roots(Work& wk, bool transpose, double* th) {
    int n = quartic(wk, transpose, th, wk.path);
    if (n < 1) {
        n = extract_t4(wk, th);
        if (n > 0) wk.path = 2;
    }
    return n;
}
} // namespace reduction

// step 3, fast path: with q4 known the equations are LINEAR in the 8 products of (1, cos q3, sin q3) x (1, cos q5, sin q5).
// The n x 9 matrix H(q4) has rank 8 at a simple solution; its null vector is (1, c3, s3) x (1, c5, s5).
// The reduced paths also recover multiple pairs at one q4. An uncertain result requires the general solver.
// Every candidate is refined and its pose is checked.
// Keep the general and reduced rank tests separate. Inlining the two back
// substitutions into a larger caller changes floating-point contraction on
// GCC with -march=native, which affects the wrist singularity cases.
template<bool reduced, class Capture = void>
#if defined(__GNUC__)
[[gnu::noinline]]
#endif
int fast_linear(const Work& wk, double t4, double* t3, double* t5, bool* sure, Capture* capture = nullptr,
                const Chain* chain = nullptr) {
    const int n = wk.n; double H[MAXR * 9], c4 = std::cos(t4), s4 = std::sin(t4); int cp[9] = {0, 1, 2, 3, 4, 5, 6, 7, 8};
    for (int r = 0; r < n; r++) for (int a = 0; a < 3; a++) for (int g = 0; g < 3; g++) {
        const double* x = wk.R + r * 27 + a * 9 + g; H[r * 9 + a * 3 + g] = x[0] + x[3] * c4 + x[6] * s4;
    }
    double p0 = 0; *sure = false;
    for (int k = 0; k < 9; k++) {                                              // elimination with complete pivoting
        int pi = k, pj = k; double big = -1;
        for (int i = k; i < n; i++) for (int j = k; j < 9; j++) if (std::fabs(H[i * 9 + j]) > big) { big = std::fabs(H[i * 9 + j]); pi = i; pj = j; }
        if (k == 0) p0 = big;
        if (k == 8) { if (big > 1e-2 * p0) { *sure = true; return 0; } break; }   // rank 9: no solution at this q4
        if (big <= 1e-7 * p0) {                                           // rank < 8: several solutions can share this q4
            if constexpr (!std::is_void_v<Capture>) capture->low(*chain, wk, t4, k, H, cp);
            if constexpr (!reduced) return 0;
            const int count = reduction::recover(k, H, cp, t3, t5);
            if (count < 0) return 0;
            *sure = true;
            return count;
        }
        if (pi != k) for (int j = 0; j < 9; j++) std::swap(H[k * 9 + j], H[pi * 9 + j]);
        if (pj != k) { for (int i = 0; i < n; i++) std::swap(H[i * 9 + k], H[i * 9 + pj]); std::swap(cp[k], cp[pj]); }
        double d = 1 / H[k * 9 + k];
        for (int i = k + 1; i < n; i++) { double f = H[i * 9 + k] * d; if (f != 0) for (int j = k + 1; j < 9; j++) H[i * 9 + j] -= f * H[k * 9 + j]; }
    }
    double x[9], m[9]; x[8] = 1;
    for (int i = 7; i >= 0; i--) { double sum = 0; for (int j = i + 1; j < 9; j++) sum += H[i * 9 + j] * x[j]; x[i] = -sum / H[i * 9 + i]; }
    for (int j = 0; j < 9; j++) m[cp[j]] = x[j];
    if (std::fabs(m[0]) < 1e-9 * (std::fabs(m[1]) + std::fabs(m[2]) + std::fabs(m[3]) + std::fabs(m[6]) + 1e-300)) return 0;
    double c5 = m[1] / m[0], s5 = m[2] / m[0], c3 = m[3] / m[0], s3 = m[6] / m[0];
    double dev = std::max(std::max(std::fabs(c3 * c3 + s3 * s3 - 1), std::fabs(c5 * c5 + s5 * s5 - 1)),
                          std::max(std::max(std::fabs(m[4] / m[0] - c3 * c5), std::fabs(m[5] / m[0] - c3 * s5)), std::max(std::fabs(m[7] / m[0] - s3 * c5), std::fabs(m[8] / m[0] - s3 * s5))));
    if (!(dev < 0.3)) return 0;
    *sure = dev < 1e-6;
    *t3 = std::atan2(s3, c3); *t5 = std::atan2(s5, c5); return 1;
}

// step 3, general path: (q3, q5) for one q4.  q3 from a 6 x 6 eigenvalue problem and q5 from a null vector, or with the
// roles of the two angles exchanged if that 6 x 6 problem is the better conditioned one.
#if defined(__GNUC__)
[[gnu::noinline]]
#endif
int roots_q3q5(const Robot& rb, const Work& wk, double t4, double* t3o, double* t5o, bool* cont) {
    int n = wk.n; double c4 = std::cos(t4), s4 = std::sin(t4); double K[3][MAXR * 3], Kz[3][9];
    double th3[6]; bool reg = false; int k3 = 0, cnt = 0;
    auto build = [&](bool swap) {                                              // K[a][r, g]: a belongs to the hidden angle
        for (int r = 0; r < n; r++) for (int a = 0; a < 3; a++) for (int g = 0; g < 3; g++) {
            const double* x = wk.R + r * 27 + (swap ? g * 9 + a : a * 9 + g); K[a][r * 3 + g] = x[0] + x[3] * c4 + x[6] * s4;
        }
        for (int a = 0; a < 3; a++) for (int i = 0; i < 3; i++) for (int g = 0; g < 3; g++) {
            double acc = 0; for (int r = 0; r < n; r++) acc += rb.G3[i * MAXR + r] * K[a][r * 3 + g];
            Kz[a][i * 3 + g] = acc;
        }
        double cnd = 1e300; k3 = mobius_roots(Kz[0], Kz[1], Kz[2], 3, th3, &reg, &cnd); return cnd;
    };
    bool swap = false; double c0 = build(false);
    if (c0 >= 1e6) { if (build(true) < c0) swap = true; else build(false); }
    if (!reg) *cont = true;                                                    // the angle is not determined at this q4
    double scale2 = 0;
    for (int a = 0; a < 3; a++) for (int j = 0; j < n * 3; j++) scale2 += K[a][j] * K[a][j];
    for (int i = 0; i < k3; i++) {
        double c3 = std::cos(th3[i]), s3 = std::sin(th3[i]), S[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
        for (int r = 0; r < n; r++) {
            double v[3];
            for (int g = 0; g < 3; g++) v[g] = K[0][r * 3 + g] + K[1][r * 3 + g] * c3 + K[2][r * 3 + g] * s3;
            for (int x = 0; x < 3; x++) for (int y = 0; y < 3; y++) S[x * 3 + y] += v[x] * v[y];
        }
        double w[3], V[9]; eig3(S, w, V);
        if (w[2] <= 1e-14 * scale2) { *cont = true; continue; }                // K vanishes: any value of the other angle solves the equations (a continuum)
        double tol2 = SING_TOL * SING_TOL * w[2];
        if (w[0] > tol2) continue;                                             // a root of the projection only
        if (w[1] > tol2) {
            double v0 = V[0], v1 = V[3], v2 = V[6];
            if (std::fabs(v0) > 1e-9 && std::fabs(std::hypot(v1, v2) / std::fabs(v0) - 1) < 0.1 && cnt < MAXSOL) { t3o[cnt] = th3[i]; t5o[cnt++] = std::atan2(v2 / v0, v1 / v0); }
        } else {                                                               // two-dimensional null space: a conic
            double N0[3] = {V[1], V[4], V[7]}, N1[3] = {V[0], V[3], V[6]};
            double a = N0[0] * N0[0] - N0[1] * N0[1] - N0[2] * N0[2], b = N0[0] * N1[0] - N0[1] * N1[1] - N0[2] * N1[2], c = N1[0] * N1[0] - N1[1] * N1[1] - N1[2] * N1[2];
            double xs[2][2]; int nx = 0;
            if (std::fabs(c) > 1e-12 * std::max(std::max(std::fabs(a), std::fabs(b)), 1e-300)) {
                double disc = b * b - a * c;
                if (disc >= -1e-12 * (b * b + std::fabs(a * c))) { double rt = std::sqrt(std::max(disc, 0.0)); xs[0][0] = 1; xs[0][1] = (-b + rt) / c; xs[1][0] = 1; xs[1][1] = (-b - rt) / c; nx = 2; }
            } else { xs[0][0] = 0; xs[0][1] = 1; nx = 1; if (std::fabs(b) > 1e-300) { xs[1][0] = 1; xs[1][1] = -a / (2 * b); nx = 2; } }
            for (int j = 0; j < nx; j++) {
                double v0 = N0[0] * xs[j][0] + N1[0] * xs[j][1], v1 = N0[1] * xs[j][0] + N1[1] * xs[j][1], v2 = N0[2] * xs[j][0] + N1[2] * xs[j][1];
                if (std::fabs(v0) > 1e-9 && cnt < MAXSOL) { t3o[cnt] = th3[i]; t5o[cnt++] = std::atan2(v2 / v0, v1 / v0); }
            }
        }
    }
    if (swap) for (int i = 0; i < cnt; i++) std::swap(t3o[i], t5o[i]);
    return cnt;
}

// step 4: q1, q2, q6 in closed form; appends to Q (n x 6), returns the new count
int complete(const Chain& ch, const double* W, double t3, double t4, double t5, double* Q, int cnt, bool* cont) {
    double X[16], V[16], tmp[16];
    rz_left(std::cos(t5), std::sin(t5), ch.G[4], X); mul44(ch.G[3], X, tmp);
    rz_left(std::cos(t4), std::sin(t4), tmp, X); mul44(ch.G[2], X, tmp);
    rz_left(std::cos(t3), std::sin(t3), tmp, X); mul44(ch.G[1], X, V);       // G2 Rz(q3) G3 Rz(q4) G4 Rz(q5) G5
    const double* F1 = ch.G[0];
    double vu[3] = {V[2], V[6], V[10]}, vp[3] = {V[3], V[7], V[11]}, wu[3] = {W[2], W[6], W[10]}, wp[3] = {W[3], W[7], W[11]};
    double t1[3] = {F1[3], F1[7], F1[11]}, f3[3] = {F1[8], F1[9], F1[10]}, g[3];
    for (int j = 0; j < 3; j++) g[j] = t1[0] * F1[j] + t1[1] * F1[4 + j] + t1[2] * F1[8 + j];
    double A[4][2], b[4];
    auto row = [](const double* h, const double* v, double* o) { o[0] = h[0] * v[0] + h[1] * v[1]; o[1] = h[1] * v[0] - h[0] * v[1]; };
    double g2[3] = {2 * g[0], 2 * g[1], 2 * g[2]};
    row(f3, vu, A[0]); row(f3, vp, A[1]); row(g2, vp, A[2]); row(g, vu, A[3]);
    double dot = [](const double* x, const double* y) { return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]; }(wp, wp);
    b[0] = wu[2] - f3[2] * vu[2];
    b[1] = wp[2] - t1[2] - f3[2] * vp[2];
    b[2] = dot - (vp[0] * vp[0] + vp[1] * vp[1] + vp[2] * vp[2]) - (t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]) - 2 * g[2] * vp[2];
    b[3] = (wp[0] * wu[0] + wp[1] * wu[1] + wp[2] * wu[2]) - (vp[0] * vu[0] + vp[1] * vu[1] + vp[2] * vu[2]) - g[2] * vu[2];
    // singular value decomposition of the 4 x 2 matrix through its 2 x 2 Gram matrix (closed form)
    double s00 = 0, s01 = 0, s11 = 0, r0 = 0, r1 = 0;
    for (int i = 0; i < 4; i++) { s00 += A[i][0] * A[i][0]; s01 += A[i][0] * A[i][1]; s11 += A[i][1] * A[i][1]; r0 += A[i][0] * b[i]; r1 += A[i][1] * b[i]; }
    double tr = s00 + s11, df = std::hypot(s00 - s11, 2 * s01), l0 = 0.5 * (tr + df);
    if (l0 < 1e-24) { *cont = true; return cnt; }                              // q2 is not determined: a continuum
    // second singular value from a QR step (accurate when the Gram matrix is nearly singular)
    double e0[2]; { double ang = 0.5 * std::atan2(2 * s01, s00 - s11); e0[0] = std::cos(ang); e0[1] = std::sin(ang); }
    double e1[2] = {-e0[1], e0[0]}, n0 = 0, n1 = 0, c01 = 0;
    for (int i = 0; i < 4; i++) { double p = A[i][0] * e0[0] + A[i][1] * e0[1], q = A[i][0] * e1[0] + A[i][1] * e1[1]; n0 += p * p; n1 += q * q; c01 += p * q; }
    double sv0 = std::sqrt(n0), sv1 = std::sqrt(std::max(n1 - c01 * c01 / n0, 0.0));
    double q2s[2]; int nq = 0;
    if (sv1 > 1e-7 * sv0) {
        double det = s00 * s11 - s01 * s01, x = (s11 * r0 - s01 * r1) / det, y = (s00 * r1 - s01 * r0) / det;
        q2s[nq++] = std::atan2(y, x);
    } else {                                                                   // one independent equation: two values of q2
        double pb = 0; for (int i = 0; i < 4; i++) pb += (A[i][0] * e0[0] + A[i][1] * e0[1]) * b[i];
        double al = pb / n0, h = 1 - al * al;
        if (h >= -1e-9) { double rt = std::sqrt(std::max(h, 0.0)); for (int sg = -1; sg <= 1; sg += 2) q2s[nq++] = std::atan2(al * e0[1] + sg * rt * e1[1], al * e0[0] + sg * rt * e1[0]); }
    }
    for (int i = 0; i < nq && cnt < MAXC; i++) {
        double Y[16]; rz_left(std::cos(q2s[i]), std::sin(q2s[i]), V, tmp); mul44(F1, tmp, Y);
        double yu[2] = {Y[2], Y[6]}, yp[2] = {Y[3], Y[7]};
        double q1 = std::atan2(yu[0] * wu[1] - yu[1] * wu[0] + yp[0] * wp[1] - yp[1] * wp[0], yu[0] * wu[0] + yu[1] * wu[1] + yp[0] * wp[0] + yp[1] * wp[1]);
        double Z[16]; rz_left(std::cos(q1), std::sin(q1), Y, Z);
        double r10 = Z[1] * W[0] + Z[5] * W[4] + Z[9] * W[8], r00 = Z[0] * W[0] + Z[4] * W[4] + Z[8] * W[8];   // (Z^T W)[1][0], [0][0]
        double* q = Q + cnt * 6; q[0] = q1; q[1] = q2s[i]; q[2] = t3; q[3] = t4; q[4] = t5; q[5] = std::atan2(r10, r00); cnt++;
    }
    return cnt;
}

// The Gauss-Newton step: min ||J step - r|| by Householder QR (J and r are overwritten).  QR keeps the condition number of J,
// where the normal equations J^T J would square it.  The upper triangle of J is left holding R for the test below.
bool qr_step(double J[12][6], double r[12], double step[6]) {
    for (int k = 0; k < 6; ++k) {
        double norm2 = 0;
        for (int i = k; i < 12; ++i) norm2 += J[i][k] * J[i][k];
        if (!(norm2 > 1e-28) || !std::isfinite(norm2)) return false;
        const double beta = -std::copysign(std::sqrt(norm2), J[k][k]);
        const double v = J[k][k] - beta, tau = -v / beta;
        J[k][k] = beta;
        // The Householder vector has an implicit leading 1.
        for (int i = k + 1; i < 12; ++i) J[i][k] /= v;
        for (int j = k + 1; j < 6; ++j) {
            double s = J[k][j];
            for (int i = k + 1; i < 12; ++i) s += J[i][k] * J[i][j];
            s *= tau;
            J[k][j] -= s;
            for (int i = k + 1; i < 12; ++i) J[i][j] -= s * J[i][k];
        }
        double s = r[k];
        for (int i = k + 1; i < 12; ++i) s += J[i][k] * r[i];
        s *= tau;
        r[k] -= s;
        for (int i = k + 1; i < 12; ++i) r[i] -= s * J[i][k];
    }
    for (int i = 5; i >= 0; --i) {
        for (int j = i + 1; j < 6; ++j) r[i] -= J[i][j] * step[j];
        step[i] = r[i] / J[i][i];
        if (!std::isfinite(step[i])) return false;
    }
    return true;
}

// cond_1(J^T J) from R alone (J^T J = R^T R), or 0 when a bound shows that it is below limit.  Above 1e14 the Jacobian is
// singular (a multiple solution or a point of a continuum).  Above 1e20 (sixth singular value below about 1e-10 of the first)
// the pose is flat around the solution: postures up to 1e-4 or 1e-3 rad away meet it within the tolerance.
double gram_condition(const double R[12][6], double limit) {
    // Bound each absolute row sum of U = inv(R) by back substitution.
    // cond_1(R^T R) <= 6 ||R||_F^2 ||U||_F^2 <= 6 f g.
    double bound[6], f = 0, g = 0;
    for (int i = 5; i >= 0; --i) {
        double s = 1;
        f += R[i][i] * R[i][i];
        for (int j = i + 1; j < 6; ++j) {
            s += std::fabs(R[i][j]) * bound[j];
            f += R[i][j] * R[i][j];
        }
        bound[i] = s / std::fabs(R[i][i]);
        g += bound[i] * bound[i];
    }
    if (6 * f * g < 0.99 * limit) return 0;

    // The bound is not decisive: compute the column sums of R^T R and U U^T.
    double U[6][6];
    for (int i = 5; i >= 0; --i) {
        U[i][i] = 1 / R[i][i];
        for (int j = i + 1; j < 6; ++j) {
            double z = 0;
            for (int k = i + 1; k <= j; ++k) z += R[i][k] * U[k][j];
            U[i][j] = -z * U[i][i];
        }
    }
    double a[6] = {}, b[6] = {};
    for (int i = 0; i < 6; ++i) for (int j = i; j < 6; ++j) {
        double v = 0, w = 0;
        for (int k = 0; k <= i; ++k) v += R[k][i] * R[k][j];
        for (int k = j; k < 6; ++k) w += U[i][k] * U[j][k];
        a[i] += std::fabs(v); b[i] += std::fabs(w);
        if (i != j) { a[j] += std::fabs(v); b[j] += std::fabs(w); }
    }
    const double cond = (*std::max_element(a, a + 6)) * (*std::max_element(b, b + 6));
    return std::isfinite(cond) ? cond : 1e300;
}

// Gauss-Newton on the 12 pose residuals; returns the final max residual.  singular: the Jacobian is singular at the result;
// flat (may be null): the pose is flat around the result (see gram_condition); weak (may be null): cond_1(J^T J) is above
// 1e8 there, which is a sixth singular value below about 1e-4 of the first.
double polish(const Robot& rb, const double* T, double* q, bool& singular, bool* flat = nullptr, bool* weak = nullptr) {
    if (flat) *flat = false;
    if (weak) *weak = false;
    double res = 1e300, J[12][6], M[16], wax[6][3], org[6][3];
    auto jacobian = [&]() {                                                    // of the 12 residuals at the posture of M, wax, org
        for (int k = 0; k < 6; k++) {
            const double* w = wax[k]; double d[3] = {M[3] - org[k][0], M[7] - org[k][1], M[11] - org[k][2]};
            J[0][k] = w[1] * d[2] - w[2] * d[1]; J[1][k] = w[2] * d[0] - w[0] * d[2]; J[2][k] = w[0] * d[1] - w[1] * d[0];
            for (int j = 0; j < 3; j++) {                                      // column j of [w]x R
                double c0 = M[j], c1 = M[4 + j], c2 = M[8 + j];
                J[3 + j][k] = w[1] * c2 - w[2] * c1; J[6 + j][k] = w[2] * c0 - w[0] * c2; J[9 + j][k] = w[0] * c1 - w[1] * c0;
            }
        }
    };
    for (int it = 0; it < 31; it++) {                                          // 7 steps; more only while the pose is not yet met
        double tmp[16];
        std::memcpy(M, rb.B, sizeof M);
        for (int j = 0; j < 6; j++) {
            wax[j][0] = M[2]; wax[j][1] = M[6]; wax[j][2] = M[10]; org[j][0] = M[3]; org[j][1] = M[7]; org[j][2] = M[11];
            double c = std::cos(q[j]), s = std::sin(q[j]);
            for (int i = 0; i < 3; i++) { double x = M[i * 4], y = M[i * 4 + 1]; tmp[i * 4] = c * x + s * y; tmp[i * 4 + 1] = -s * x + c * y; tmp[i * 4 + 2] = M[i * 4 + 2]; tmp[i * 4 + 3] = M[i * 4 + 3]; }
            tmp[12] = tmp[13] = tmp[14] = 0; tmp[15] = 1;
            mul44(tmp, rb.F[j], M);
        }
        double r[12]; res = 0;
        for (int i = 0; i < 3; i++) { r[i] = M[i * 4 + 3] - T[i * 4 + 3]; for (int j = 0; j < 3; j++) r[3 + i * 3 + j] = M[i * 4 + j] - T[i * 4 + j]; }
        for (int i = 0; i < 12; i++) res = std::max(res, std::fabs(r[i]));
        if ((res < 2e-15 && it > 0) || (it >= 6 && res < 1e-12) || it == 30) break;
        jacobian();
        double step[6];
        if (!qr_step(J, r, step)) { singular = true; return res; }
        double mx = 0;
        for (int a = 0; a < 6; ++a) { q[a] -= step[a]; mx = std::max(mx, std::fabs(step[a])); }
        if (mx < 1e-15) { it = 29; }
    }
    double cond = res < rb.tol ? gram_condition(J, 1e8) : 0;
    if (cond > 1e8) {
        // The factor R in J belongs to the iterate before the last step.  Close to a singular solution the smallest singular
        // value changes much over that step, so the Jacobian is taken again at the result.
        double zero[12] = {}, step[6];
        jacobian();
        cond = qr_step(J, zero, step) ? gram_condition(J, 1e8) : 1e300;
    }
    singular = cond > 1e14;
    if (flat) *flat = cond > 1e20;
    if (weak) *weak = cond > 1e8;
    return res;
}

// A kept triple qualifies unless it has failed twice or more and in more than one eighth of its counted tries.  A triple that
// was never tried qualifies.
inline bool qualifies(const Robot& rb, int k) {
    const int f = rb.nf[k].load(std::memory_order_relaxed), n = f + rb.np[k].load(std::memory_order_relaxed);
    return !(f >= 2 && f * 8 > n);
}
// The kept triple whose 16 x 16 problem is tried: the first one in the given order (see set_order) that qualifies.  If none does: the one
// with the smallest share of failures, provided that share is below one half (a try that fails costs as much as it saves when
// it passes); otherwise none (-1): no triple is preferred, and all six are tried in their order.  solving: the call belongs to
// a solve; in the case that no triple qualifies the counts are cleared now and then, so that the triples are looked at again.
inline int first_set(const Robot& rb, bool solving = false, const int* ord = KORDER) {
    int best = -1; double share = 0.5;
    for (int i = 0; i < 6; i++) {
        const int k = ord[i]; if (qualifies(rb, k)) return k;
        const int f = rb.nf[k].load(std::memory_order_relaxed), n = f + rb.np[k].load(std::memory_order_relaxed);
        if ((double)f / n < share) { share = (double)f / n; best = k; }
    }
    if (solving && rb.stale.fetch_add(1, std::memory_order_relaxed) >= 4096) {
        for (int k = 0; k < 6; k++) { rb.np[k].store(0, std::memory_order_relaxed); rb.nf[k].store(0, std::memory_order_relaxed); }
        rb.stale.store(0, std::memory_order_relaxed);
    }
    return best;
}
// what a solve has seen of the 16 x 16 problem of triple k: counted, and old counts fade (both are halved at 64 tries)
inline void learn(const Robot& rb, int k, bool passed) {
    (passed ? rb.np[k] : rb.nf[k]).fetch_add(1, std::memory_order_relaxed);
    const int a = rb.np[k].load(std::memory_order_relaxed), b = rb.nf[k].load(std::memory_order_relaxed);
    if (a + b >= 64) { rb.np[k].store(a / 2, std::memory_order_relaxed); rb.nf[k].store(b / 2, std::memory_order_relaxed); }
}
// whether triple k would qualify with one more failure counted (the counts are left as they are)
inline bool qualifies_after_failure(const Robot& rb, int k) {
    int a = rb.np[k].load(std::memory_order_relaxed), b = rb.nf[k].load(std::memory_order_relaxed) + 1;
    if (a + b >= 64) { a /= 2; b /= 2; }
    return !(b >= 2 && b * 8 > a + b);
}

// The 24 x 24 path of a target: the problem of the triple that is the best conditioned, which is the first good one
// in the order: the triples that qualify, then the others.  failed16: the triple whose 16 x 16 try has just failed for this
// target and is not counted yet (-1: none); it stands in the order where it would stand with that failure counted.  Returns the
// number of roots q4; ch, wk and *kk are those of the triple used.  *regular is false if the problems of all six triples fail.
// A target with a continuum of solutions usually leaves the problem of some triple regular (one whose joint q4 does not move
// along the continuum); the continuum is then found when the other joints are read.
int fallback24(const Robot& rb, const double* T, Chain& ch, Work& wk, double* th4, bool* regular, int* kk, int failed16) {
    int fb[6], nf = 0, n4 = 0;
    if (g_kept >= 0) fb[nf++] = g_kept;
    else {
        // Keep the two passes complementary even if another solve updates the counts.
        bool preferred[6];
        for (int k = 0; k < 6; ++k) preferred[k] = k == failed16 ? qualifies_after_failure(rb, k) : qualifies(rb, k);
        for (int pass = 0; pass < 2; ++pass)
            for (int k : KORDER) if (preferred[k] == (pass == 0)) fb[nf++] = k;
    }
    double bestc = 1e301; int bi = 0, lasti = 0;
    for (int i = 0; i < nf; i++) {
        double cnd = 1e300;
        *kk = fb[i];
        // Neither reduction nor the 16x16 solve modifies the merged rows.
        if (ch.k != *kk) {
            make_chain(rb, *kk, T, ch);
            build_equations(rb, ch, wk);
        }
        wk.path = 24;
        n4 = roots_q4(rb, wk, th4, regular, &cnd); lasti = i;
        if (cnd < bestc) { bestc = cnd; bi = i; }
        if (cnd < 1e7) break;
    }
    if (bi != lasti) {                                                     // the best one was not the last one computed
        *kk = fb[bi]; make_chain(rb, *kk, T, ch); build_equations(rb, ch, wk); wk.path = 24; n4 = roots_q4(rb, wk, th4, regular);
    }
    return n4;
}

// Spatial Jacobian in the reference frame of B, with lengths in units of the size of the arm. Each row of jt is
// one joint twist [origin x axis, axis]. Joint 6 cannot change any of the axes.
bool near_singular(const Robot& rb, const double* q) {
    constexpr double threshold = 1e-3;
    double M[16], tmp[16], jt[6][6], L[6][6];
    std::memcpy(M, rb.B, sizeof M);
    for (int i = 0; i < 6; ++i) {
        const double x = M[2], y = M[6], z = M[10];
        jt[i][0] = M[7] * z - M[11] * y;
        jt[i][1] = M[11] * x - M[3] * z;
        jt[i][2] = M[3] * y - M[7] * x;
        jt[i][3] = x; jt[i][4] = y; jt[i][5] = z;
        if (i < 5) {
            rz_left(std::cos(q[i]), std::sin(q[i]), rb.F[i], tmp);
            mul44(M, tmp, M);
        }
    }
    // J^T J - threshold^2 I is positive definite exactly when sigma_min > threshold.
    // Cholesky checks this inequality without computing the singular values.
    for (int i = 0; i < 6; ++i) for (int j = 0; j <= i; ++j) {
        double v = 0;
        for (int k = 0; k < 6; ++k) v += jt[i][k] * jt[j][k];
        if (i == j) v -= threshold * threshold;
        for (int k = 0; k < j; ++k) v -= L[i][k] * L[j][k];
        if (i == j) {
            if (!(v > 0) || !std::isfinite(v)) return true;
            L[i][i] = std::sqrt(v);
        } else L[i][j] = v / L[j][j];
    }
    return false;
}

#include "dq_cases.h"

// The sets in the order in which they are tried for a target of class cls: first those whose hidden angle can come from a Dixon
// matrix (if dixon is set), then the others, each part in the order KORDER.
inline void set_order(const Robot& rb, int cls, bool dixon, int* ord) {
    int n = 0; bool first[6];
    for (int k = 0; k < 6; k++) first[k] = dixon && dixon_possible(rb, k, cls);
    for (int pass = 0; pass < 2; pass++) for (int k : KORDER) if (first[k] == (pass == 0)) ord[n++] = k;
}

// Applied to the final list, after the counting, the merging of duplicates and the ordering.
struct OutputOptions {
    bool include_near;
    unsigned char* mask = nullptr;  // one byte per returned row
    int* filtered = nullptr;        // number of rows excluded
};

// Recover joint angles, polish and merge. A negative count rejects the entire reduction,
// including any rows written so far. The full solver always starts with an empty list.
// weak (32 bytes, may be null): for each solution kept, whether the pose is weakly determined there (see polish).
template<bool reduced, class Capture = void>
int recover_solutions(const Robot& rb, const double* T, const Chain& ch, const Work& wk, const double* th4,
                      int n4, double* Qout, int& nc, bool& cont, Capture* capture = nullptr, unsigned char* weak = nullptr) {
    const int kk = ch.k;
    double cand[MAXC * 6]; nc = 0; cont = false;
    for (int i = 0; i < n4; i++) {
        double t3[MAXSOL + 1], t5[MAXSOL + 1]; bool sure = false;
        int k = 0;
        if (g_fast) {
            if constexpr (std::is_void_v<Capture>) k = fast_linear<reduced>(wk, th4[i], t3, t5, &sure);
            else k = fast_linear<reduced>(wk, th4[i], t3, t5, &sure, capture, &ch);
        }
        if (reduced && !sure) return -1;
        if (!sure) k += roots_q3q5(rb, wk, th4[i], t3 + k, t5 + k, &cont);
        if (g_stage < 4) { nc += k; continue; }
        for (int j = 0; j < k; j++) nc = complete(ch, wk.W, t3[j], th4[i], t5[j], cand, nc, &cont);
        if (reduced && cont) return -1;
    }
    if (g_stage < 5) return nc;
    int ns = 0; double rs[32]; bool fl[32]; unsigned char wf[32];          // pose residual of each solution kept so far, its flat and weak flags
    for (int i = 0; i < nc; i++) {
        double q[6];
        for (int j = 0; j < 6; j++) q[(kk + j) % 6] = cand[i * 6 + j];     // back to the original numbering of the joints
        bool singular = false, flat = false, weakly = false;
        double res = polish(rb, T, q, singular, &flat, &weakly);
        if (reduced && (!(res < rb.tol) || singular || near_singular(rb, q))) return -1;
        if (res >= rb.tol) continue;                                           // not converged on the target: no solution
        if (singular) cont = true;
        for (int j = 0; j < 6; j++) q[j] = wrap(q[j]);
        int same = -1;                                                         // a solution already kept that is closer than 1e-5 rad,
        for (int s = 0; s < ns && same < 0; s++) {                             // or than 1e-3 rad if the pose is flat around both
            double d2 = 0; for (int j = 0; j < 6; j++) { double d = wrap(q[j] - Qout[s * 6 + j]); d2 += d * d; }
            if (d2 < 1e-10 || (flat && fl[s] && d2 < 1e-6)) same = s;
        }
        if (reduced && same >= 0) return -1;
        if (same >= 0) { if (res < rs[same]) { std::memcpy(Qout + same * 6, q, 6 * sizeof(double)); rs[same] = res; fl[same] = flat; wf[same] = weakly; } }   // the more accurate of the two
        else if (ns < 32) { std::memcpy(Qout + ns * 6, q, 6 * sizeof(double)); rs[ns] = res; fl[ns] = flat; wf[ns] = weakly; ns++; }
    }
    if (weak) std::copy_n(wf, ns, weak);
    return reduced && (!ns || nc != ns) ? -1 : ns;
}

// The solutions of a set whose hidden angle came from the Dixon matrix of the loop dl.  At each root the other angles are read
// from the null vectors of that matrix (dixon_read: one solution, or two that share the root); a root at which this does not
// apply is read from the eight equations of the set, which are built only then (built).  The rest is as in recover_solutions.
int recover_dixon(const Robot& rb, const double* T, const Chain& ch, Work& wk, bool& built, const DixonLoop& dl,
                  const double* th4, int n4, double* Qout, int& nc, bool& cont, unsigned char* weak) {
    const int kk = ch.k;
    double cand[MAXC * 6]; nc = 0; cont = false;
    for (int i = 0; i < n4; i++) {
        double q[2][6];
        const int nr = nc + 2 <= MAXC ? dixon_read(dl, th4[i], q) : 0;
        for (int r = 0; r < nr; r++, nc++) {
            double* o = cand + 6 * nc;                                         // the order of the joints of the set
            if (dl.alt) for (int j = 0; j < 6; j++) o[(j + 3) % 6] = q[r][j]; else std::memcpy(o, q[r], sizeof q[r]);
        }
        if (nr) continue;
        if (!built) { build_equations(rb, ch, wk); wk.path = 16; built = true; }
        double t3[MAXSOL + 1], t5[MAXSOL + 1]; bool sure = false;
        int k = g_fast ? fast_linear<false>(wk, th4[i], t3, t5, &sure) : 0;
        if (!sure) k += roots_q3q5(rb, wk, th4[i], t3 + k, t5 + k, &cont);
        for (int j = 0; j < k; j++) nc = complete(ch, wk.W, t3[j], th4[i], t5[j], cand, nc, &cont);
    }
    if (g_stage < 5) return nc;
    int ns = 0; double rs[32]; bool fl[32]; unsigned char wf[32];
    for (int i = 0; i < nc; i++) {
        double q[6];
        for (int j = 0; j < 6; j++) q[(kk + j) % 6] = cand[i * 6 + j];
        bool singular = false, flat = false, weakly = false;
        double res = polish(rb, T, q, singular, &flat, &weakly);
        if (res >= rb.tol) continue;
        if (singular) cont = true;
        for (int j = 0; j < 6; j++) q[j] = wrap(q[j]);
        int same = -1;
        for (int s = 0; s < ns && same < 0; s++) {
            double d2 = 0; for (int j = 0; j < 6; j++) { double d = wrap(q[j] - Qout[s * 6 + j]); d2 += d * d; }
            if (d2 < 1e-10 || (flat && fl[s] && d2 < 1e-6)) same = s;
        }
        if (same >= 0) { if (res < rs[same]) { std::memcpy(Qout + same * 6, q, 6 * sizeof(double)); rs[same] = res; fl[same] = flat; wf[same] = weakly; } }
        else if (ns < 32) { std::memcpy(Qout + ns * 6, q, 6 * sizeof(double)); rs[ns] = res; fl[ns] = flat; wf[ns] = weakly; ns++; }
    }
    if (weak) std::copy_n(wf, ns, weak);
    return ns;
}

// The ns solutions in Qout in their fixed order.  mg receives the margin of each solution to the joint limits (zero when the
// limits are not applied); returns the number of solutions inside the limits.
inline int order_solutions(const Robot& rb, double* Qout, int ns, double* mg, bool apply_limits) {
    int inside = ns;
    for (int i = 0; i < ns; i++) mg[i] = 0;
    if (apply_limits && rb.nlim) {
        inside = 0;
        for (int i = 0; i < ns; i++) {
            double m = 1e300;
            for (int c = 0; c < 6; c++) if (rb.lo[c] < rb.hi[c]) {
                double& a = Qout[i * 6 + c]; a += 2 * PI * std::nearbyint((0.5 * (rb.lo[c] + rb.hi[c]) - a) / (2 * PI));   // the turn nearest to the middle of the range
                m = std::min(m, std::min(a - rb.lo[c], rb.hi[c] - a) / (rb.hi[c] - rb.lo[c]));
            }
            mg[i] = m; inside += m >= 0;
        }
    }
    for (int i = 1; i < ns; i++) {                                         // a fixed order: by the margin, the largest first, then by the
        double q[6], m = mg[i]; std::memcpy(q, Qout + i * 6, sizeof q); int j = i;   // first joint angle, the second, ... (margins closer than
        auto before = [&](int k) {                                         // 1e-12 and angles closer than 1e-9 count as equal), so that the
            if (std::fabs(m - mg[k]) > 1e-12) return m > mg[k];            // list does not depend on the triple
            for (int c = 0; c < 6; c++) if (std::fabs(q[c] - Qout[k * 6 + c]) > 1e-9) return q[c] < Qout[k * 6 + c];
            return false;
        };
        while (j > 0 && before(j - 1)) { std::memcpy(Qout + j * 6, Qout + (j - 1) * 6, sizeof q); mg[j] = mg[j - 1]; j--; }
        std::memcpy(Qout + j * 6, q, sizeof q); mg[j] = m;
    }
    return inside;
}

template<bool apply_limits = true>
int finish_solutions(const Robot& rb, double* Qout, int* info, OutputOptions output, int rows, int path,
                     int kk, int n4, int nc, int ns, bool regular) {
    double mg[32];                                                         // margin of each solution to the joint limits
    int inside = order_solutions(rb, Qout, ns, mg, apply_limits);
    if (path == 2 || path == 4) {
        // A reduced result has already passed the near-singularity check on every row.
        if (output.mask) std::fill_n(output.mask, ns, 0);
    } else if (!output.include_near || output.mask) {
        int kept = 0;
        for (int i = 0; i < ns; ++i) {
            const bool near = near_singular(rb, Qout + 6 * i);
            if (near && !output.include_near) {
                inside -= mg[i] >= 0;
                continue;
            }
            if (output.mask) output.mask[kept] = near;
            if (kept != i) std::copy_n(Qout + 6 * i, 6, Qout + 6 * kept);
            ++kept;
        }
        if (output.filtered) *output.filtered = ns - kept;
        ns = kept;
    }
    if (info) { info[0] = regular ? 1 : 0; info[1] = rows; info[2] = n4; info[3] = nc; info[4] = path; info[5] = kk; info[6] = inside; }
    return ns;
}

// The rows of Q2 (n2 rows, weak flags w2) that Qout (ns rows, weak flags weak) does not have are appended to Qout.  A row is new
// if no row lies within 1e-5 rad of it, or within 1e-3 rad when the pose is weakly determined at the row (see polish): such a
// row is accurate to less than 1e-5 rad.  Returns the new number of rows; *added is set if a row was appended.
int merge_rows(double* Qout, unsigned char* weak, int ns, const double* Q2, const unsigned char* w2, int n2, bool* added) {
    for (int i = 0; i < n2 && ns < 32; i++) {
        const double radius2 = w2[i] ? 1e-6 : 1e-10;
        bool found = false;
        for (int s = 0; s < ns && !found; s++) {
            double d2 = 0; for (int j = 0; j < 6; j++) { double d = wrap(Q2[i * 6 + j] - Qout[s * 6 + j]); d2 += d * d; }
            found = d2 < radius2;
        }
        if (!found) { std::memcpy(Qout + ns * 6, Q2 + i * 6, 6 * sizeof(double)); weak[ns] = w2[i]; ns++; *added = true; }
    }
    return ns;
}

// force16: -2 = the triple is chosen from the counts; otherwise this triple is tried (-1: none).  tally (12 ints, may be null):
// what the target says about the triples is counted there, passes in [k] and failures in [6 + k], and the counts of the robot are
// left as they are.
//
// Certificate.  Every root of the 16 x 16 problem belongs to one solution, so a triple is certified for a target if the number of
// its roots that count as real, with multiplicity, equals the number of solutions it returns: every such root has then given its
// solution.  A solution can be lost when several solutions share the hidden angle or nearly do, because the two other retained
// angles are then read at an inaccurate multiple root.  Another triple has another hidden joint, which separates these
// solutions.  The triples are therefore tried in their order, the given one first, until one is certified, and its solutions are
// returned.  The target is reported as regular only if a triple is certified.  If none is, the solutions of all triples that
// pass the rank test are returned together, with those of the 24 x 24 problem of the fallback if the given triple fails the rank
// test, and with those of the 24 x 24 problems of all six triples if none passes it.  When the caller has fixed the triple
// (settle, ufcaik_set_kept), only that one is used: its 16 x 16 problem, or the 24 x 24 path if that fails the rank test.
//
// Capture is void for ordinary calls, including batch and settle. Only the explicit
// curve query observes the pivots, and it works on the unrestricted angle torus.
template<class Capture = void>
int solve(const Robot& rb, const double* T, double* Qout, int* info, int force16 = -2, int* tally = nullptr,
          OutputOptions output = {true}, int batch_order = -1, Capture* capture = nullptr) {
    if (output.filtered) *output.filtered = 0;
    if (!rb.valid) {
        if (info) std::fill_n(info, 7, 0);
        return 0;
    }
    constexpr bool plain = std::is_void_v<Capture>;                           // an ordinary solve, not a curve query
    struct Routes { bool was; Routes(bool on) : was(t_routes) { if (on) t_routes = true; } ~Routes() { t_routes = was; } } routes(!plain);
    Work wk; Chain ch; double th4[24]; bool regular = false; int n4 = 0, kk = 0; wk.path = 16; wk.n = 0;
    double mu_t = 0;
    const int cls = target_class(rb, T, &mu_t);
    const int dcls = cls == 0 && mu_t < FIT_MIN ? 4 : cls;                    // for the Dixon loops: the pair 6-1 skew, but not far enough from coplanar
    int nc = 0;
    bool cont = false;
    ch.k = -1;
    // settle() tests one specific triple.  Batch workers instead use the same frozen hint and never update the shared order in
    // the parallel part.
    const bool may_reduce = (force16 == -2 || tally) && g_kept < 0 && g_path != 24 && g_fast && g_stage >= 5;
    // A set whose three eliminated joints are a special group: the 4 x 4 problem.  For the sets 1 .. 4 the arm alone decides
    // (found when the links were set); for the sets 0 and 5 the target joins the joints 6 and 1, and the group can be special
    // only if these two axes are coplanar and so are those of the other pair of the group.
    bool special_found = false;
    if (may_reduce && plain) {
        Chain sc;
        for (int k : KORDER) {
            if (k >= 1 && k <= 4 ? !rb.special[k] : (cls == 0 || rb.pair_kind[k == 0 ? 0 : 4] == 0)) continue;
            make_chain(rb, k, T, sc);
            int nr = 0, ncand = 0, degree = 4;
            const int ns = group_solve(rb, T, sc, Qout, &nr, &ncand, &degree);
            if (ns == -2) continue;
            special_found = true;
            if (ns > 0) return finish_solutions<plain>(rb, Qout, info, output, 4, degree, k, nr, ncand, ns, true);
        }
    }
    // With a special group the problem has fewer than 16 solutions.  The other roots of a Dixon matrix then belong to no
    // solution, and the count of real roots cannot certify a set: the Dixon matrix is used only where no group is special.
    const bool use_dixon = plain && g_path != 24 && !rb.any_special && !special_found;
    int ord[6]; set_order(rb, dcls, use_dixon, ord);
    const int k16 = g_kept >= 0 ? g_kept : force16 >= -1 ? force16 : first_set(rb, true, ord);
    if (g_stage < 1) {                                                     // profiling: the equations of the first triple only
        kk = k16 >= 0 ? k16 : 0; make_chain(rb, kk, T, ch); build_equations(rb, ch, wk); return wk.n;
    }
    // The reduction to a quadratic or quartic read from the two write-ups serves the curve query, which observes its pivots.  It
    // is tried on the first queries of each class of target; once it has worked for a class it is always tried there, and if it
    // has not worked on RED_PROBE queries of the class it is left out.
    const bool try_reduced = may_reduce && !plain && rb.red_miss[cls].load(std::memory_order_relaxed) < RED_PROBE;
    if (try_reduced) {
        const int hint = tally ? batch_order : rb.reduced_order.load(std::memory_order_relaxed);
        const int first = hint >= 0 ? hint : std::max(0, k16);
        make_chain(rb, first, T, ch);
        equations_routes(rb, ch, wk);
        const reduction::Plan plan = reduction::predict(wk, first);
        if (plan.k >= 0) {
            // Keep the original equations when trying a different order, so
            // a failed reduction need not repeat the QR eliminations.
            Chain other_ch;
            Work other_wk;
            Chain& active = plan.k == first ? ch : other_ch;
            Work& rows = plan.k == first ? wk : other_wk;
            if (plan.k != first) {
                make_chain(rb, plan.k, T, active);
                equations_routes(rb, active, rows);
            }
            const int nr = reduction::roots(rows, plan.transpose, th4);
            if (nr > 0) {
                const int ns = recover_solutions<true>(rb, T, active, rows, th4, nr, Qout, nc, cont);
                if (ns > 0) {
                    if (!tally && hint != plan.k) rb.reduced_order.store(plan.k, std::memory_order_relaxed);
                    if (!tally) rb.red_miss[cls].store(-1, std::memory_order_relaxed);
                    return finish_solutions<std::is_void_v<Capture>>(rb, Qout, info, output, rows.n, rows.path, plan.k, nr, nc, ns, true);
                }
            }
        }
        if (!tally && hint >= 0) rb.reduced_order.store(-1, std::memory_order_relaxed);
        if (!tally) { const int m = rb.red_miss[cls].load(std::memory_order_relaxed); if (m >= 0) rb.red_miss[cls].store(m + 1, std::memory_order_relaxed); }
    }
    unsigned char weak[32];
    if (g_stage < 5 || g_path == 24) {
        // Profiling: one triple, its 16 x 16 problem or the fallback, and nothing is counted.
        if (g_path != 24 && k16 >= 0) {
            kk = k16;
            const bool possible = use_dixon && dixon_possible(rb, kk, dcls);
            bool built = ch.k == kk;
            if (!built) { make_chain(rb, kk, T, ch); if (!possible) { build_equations(rb, ch, wk); built = true; } }
            wk.path = 16;
            int nr = 0; DixonLoop dl;
            const int m = possible ? dixon_set_roots(rb, T, kk, dcls, ch, th4, &nr, dl) : -1;
            if (m >= 0) {
                if (g_stage < 3) return m;
                const int ns = recover_dixon(rb, T, ch, wk, built, dl, th4, m, Qout, nc, cont, weak);
                if (g_stage < 5) return ns;
                return finish_solutions<std::is_void_v<Capture>>(rb, Qout, info, output, built ? wk.n : 4, 16, kk, m, nc, ns, !cont);
            }
            if (!built) { build_equations(rb, ch, wk); wk.path = 16; }
            n4 = roots_q4_16(wk, th4, &regular);
        }
        if (!regular) n4 = fallback24(rb, T, ch, wk, th4, &regular, &kk, -1);
        if (g_stage < 2) return wk.n;
        if (g_stage < 3) return n4;
        if constexpr (!std::is_void_v<Capture>) { if (!regular && !n4) capture->sections(ch, wk); }
        const int ns = recover_solutions<false>(rb, T, ch, wk, th4, n4, Qout, nc, cont, capture, weak);
        if (g_stage < 5) return ns;
        return finish_solutions<std::is_void_v<Capture>>(rb, Qout, info, output, wk.n, wk.path, kk, n4, nc, ns, regular && !cont);
    }
    const bool free = (force16 == -2 || tally) && g_kept < 0;                   // other triples may be tried
    int order[6], no = 0;                                                       // the given triple, those that qualify, the others
    bool preferred[6];                                                          // read once: another solve may change the counts
    for (int j = 0; j < 6; j++) preferred[j] = qualifies(rb, j);
    if (k16 >= 0) order[no++] = k16;
    for (int pass = 0; pass < 2; pass++)
        for (int j : ord) if (j != k16 && preferred[j] == (pass == 0)) order[no++] = j;
    const int ntry = free ? no : (k16 >= 0 ? 1 : 0);
    Work w2; Chain c2; c2.k = -1;
    double Q2[32 * 6], th[24]; unsigned char wf2[32];
    // The solutions of one triple from the roots in th.  The curve query observes one problem of a solve: the 16 x 16 problem of
    // the given triple, or the 24 x 24 problem of the fallback if the given triple fails the rank test.
    auto recover = [&](const Chain& c, const Work& w, int m4, int& nc2, bool& cont2, bool observed) {
        if constexpr (!std::is_void_v<Capture>) {
            if (observed) return recover_solutions<false>(rb, T, c, w, th, m4, Q2, nc2, cont2, capture, wf2);
        }
        return recover_solutions<false, void>(rb, T, c, w, th, m4, Q2, nc2, cont2, nullptr, wf2);
    };
    int ns = 0, solved = 0, cert = -1;
    bool disagree = false, first_failed = false;
    int r_rows = 0, r_n4 = 0, r_nc = 0, r_path = 16; bool r_cont = false;       // the numbers that are reported: those of the triple
    kk = k16 >= 0 ? k16 : 0;                                                    // that is certified, else of the first one solved
    for (int i = 0; i < ntry && cert < 0; i++) {
        const int j = order[i];
        const bool own = ch.k == j;                                             // the equations of this triple are there already
        Work& w = own ? wk : w2; Chain& c = own ? ch : c2;
        // The roots of the hidden angle: from the Dixon matrix of a loop that eliminates a skew pair, if there is one and its
        // matrix is fit for this target; otherwise from the 16 x 16 problem of the eight equations.  With the Dixon matrix the
        // eight equations are built only if a root has to be read from them.
        const bool possible = use_dixon && dixon_possible(rb, j, dcls);
        bool built = own;
        if (!own) { make_chain(rb, j, T, c); if (!possible) { build_equations(rb, c, w); built = true; } }
        w.path = 16;
        bool reg = false; int nreal = 0, nc2 = 0; bool cont2 = false;
        DixonLoop dl;
        int m4 = possible ? dixon_set_roots(rb, T, j, dcls, c, th, &nreal, dl) : -1;
        const bool by_dixon = m4 >= 0;
        if (by_dixon) reg = true;
        else {
            if (!built) { build_equations(rb, c, w); w.path = 16; built = true; }
            m4 = roots_q4_16(w, th, &reg, &nreal);
        }
        if (!reg) { if (j == k16) first_failed = true; continue; }
        const int n2 = by_dixon ? recover_dixon(rb, T, c, w, built, dl, th, m4, Q2, nc2, cont2, wf2) : recover(c, w, m4, nc2, cont2, j == k16);
        if (!built) w.n = 4;                                                    // the four equations of the loop
        solved++;
        if (n2 == nreal) {
            // Certified.  A row that an earlier triple has found and this one has not is kept, and the target is then not
            // reported as regular.
            double P[32 * 6]; unsigned char pw[32]; const int np0 = ns;
            std::memcpy(P, Qout, (size_t)np0 * 6 * sizeof(double)); std::copy_n(weak, np0, pw);
            std::memcpy(Qout, Q2, (size_t)n2 * 6 * sizeof(double)); std::copy_n(wf2, n2, weak);
            ns = merge_rows(Qout, weak, n2, P, pw, np0, &disagree);
            cert = j; kk = j; r_rows = w.n; r_n4 = m4; r_nc = nc2; r_cont = cont2;
        } else {
            bool added = false;
            ns = merge_rows(Qout, weak, ns, Q2, wf2, n2, &added);
            if (solved == 1) { kk = j; r_rows = w.n; r_n4 = m4; r_nc = nc2; r_cont = cont2; }
        }
    }
    bool regular_out = cert >= 0 && !r_cont && !disagree;
    const bool unsolved = first_failed || k16 < 0;                              // the given triple has not been solved
    const int failed16 = first_failed && !tally ? k16 : -1;
    if (cert >= 0) {
        if constexpr (!std::is_void_v<Capture>) {
            // The curve query observes the 24 x 24 problem of the fallback; its solutions are not used.
            if (free && unsolved) {
                bool reg24 = false; int k24 = 0, nc24 = 0; bool cont24 = false;
                const int m24 = fallback24(rb, T, ch, wk, th4, &reg24, &k24, failed16);
                if (!reg24 && !m24) capture->sections(ch, wk);
                recover_solutions<false>(rb, T, ch, wk, th4, m24, Q2, nc24, cont24, capture, wf2);
            }
        }
    } else if (free) {
        // No triple is certified, and the target is not reported as regular.  If the given triple fails the rank test, the
        // 24 x 24 problem that the fallback chooses is solved too.  If no 16 x 16 problem passes the rank test, so are the
        // 24 x 24 problems of the five other triples.  All solutions are returned together.
        if (unsolved) {
            bool reg24 = false, added = false; int k24 = 0, nc24 = 0; bool cont24 = false;
            const int m24 = fallback24(rb, T, ch, wk, th4, &reg24, &k24, failed16);
            if constexpr (!std::is_void_v<Capture>) { if (!reg24 && !m24) capture->sections(ch, wk); }
            const int n24 = recover_solutions<false>(rb, T, ch, wk, th4, m24, Q2, nc24, cont24, capture, wf2);
            ns = merge_rows(Qout, weak, ns, Q2, wf2, n24, &added);
            if (solved == 0) {
                kk = k24; r_rows = wk.n; r_n4 = m24; r_nc = nc24; r_path = 24; r_cont = cont24;
                for (int i = 0; i < no; i++) {
                    const int j = order[i];
                    if (j == k24) continue;
                    make_chain(rb, j, T, c2); build_equations(rb, c2, w2); w2.path = 24;
                    bool reg = false; int nc2 = 0; bool cont2 = false;
                    const int m4 = roots_q4(rb, w2, th, &reg);
                    const int n2 = recover(c2, w2, m4, nc2, cont2, false);
                    ns = merge_rows(Qout, weak, ns, Q2, wf2, n2, &added);
                }
            }
        }
    } else if (solved == 0) {
        // One triple only may be used, and its 16 x 16 problem fails the rank test (or none is to be tried): the 24 x 24 path.
        n4 = fallback24(rb, T, ch, wk, th4, &regular, &kk, failed16);
        if constexpr (!std::is_void_v<Capture>) { if (!regular && !n4) capture->sections(ch, wk); }
        ns = recover_solutions<false>(rb, T, ch, wk, th4, n4, Qout, nc, cont, capture, weak);
        r_rows = wk.n; r_n4 = n4; r_nc = nc; r_path = 24; r_cont = cont;
        regular_out = regular && !cont;
    }
    // What the target says about the triples is counted only when it is clear: a pass for the triple that is certified, and a
    // failure for the given one if another is certified (or, when no other may be tried, if the target is regular all the same).
    // A degenerate target says nothing about the triple that was tried.
    if (g_kept < 0) {
        auto count = [&](int k, bool passed) { if (tally) tally[passed ? k : 6 + k]++; else learn(rb, k, passed); };
        if (cert >= 0) {
            count(cert, true);
            if (k16 >= 0 && cert != k16) count(k16, false);
        } else if (!free && k16 >= 0 && !r_cont && (r_path == 16 || regular_out)) count(k16, false);
    }
    return finish_solutions<std::is_void_v<Capture>>(rb, Qout, info, output, r_rows, r_path, kk, r_n4, r_nc, ns, regular_out);
}
}  // namespace

API int ufcaik_robot_size() { return (int)sizeof(Robot); }

namespace {
const char LENGTH_WARNING[] = "Warning: UFCA-IK requires lengths in meters. The six link offsets total more than 50 m. Check the model and target units.\n";

// the links of the robot and everything that follows from them alone
bool set_links(Robot& rb, const double* B, const double* Fs) {
    double size = 0;                                                           // the size of the arm: the sum of the lengths of the
    for (int i = 0; i < 6; i++) { const double* t = Fs + 16 * i; size += std::sqrt(t[3] * t[3] + t[7] * t[7] + t[11] * t[11]); }   // six link offsets, which no reach can exceed
    rb.reduced_order.store(-1, std::memory_order_relaxed);
    if (!g_keep_red) for (auto& m : rb.red_miss) m.store(0, std::memory_order_relaxed);
    rb.size = 1;
    rb.valid = size <= 50;
    if (!rb.valid) return false;
    // Every computation is made with lengths in units of the size of the arm: the links here, each target where it enters
    // (unit_target).  The tests then mean the same for a small and a large arm, and for any unit of length.
    if (size > 0) rb.size = size;
    auto unit = [&](const double* M, double* o) { std::memcpy(o, M, 16 * sizeof(double)); o[3] /= rb.size; o[7] /= rb.size; o[11] /= rb.size; };
    unit(B, rb.B);
    rb.tol = 1e-12;
    inv_rigid(rb.B, rb.Bi);
    for (int i = 0; i < 6; i++) {
        unit(Fs + 16 * i, rb.F[i]);
        inv_rigid(rb.F[i], rb.Fi[i]);
        dq_from44(rb.F[i], rb.gF[i]);
    }
    for (int p = 0; p < 5; p++) { rb.pair_kind[p] = (unsigned char)link_kind(rb.F[p]); rb.pair_mu[p] = rb.pair_kind[p] ? 0 : link_moment(rb.F[p]); }
    for (int g = 0; g < 4; g++) rb.group_tau[g] = group_measure(rb.gF[g + 1], rb.gF[g]);
    rb.special[0] = rb.special[5] = false;                                     // these two groups hold the pair that the target joins
    rb.any_special = false;
    for (int k = 1; k <= 4; k++) { rb.special[k] = rb.pair_kind[k - 1] && rb.pair_kind[k] && group_special(rb.gF[k], rb.gF[k - 1]); rb.any_special |= rb.special[k]; }
    return true;                                                               // the equations need nothing more from the links
}

// The first counts, from three random targets of the arm itself: the triple that a solve would try is tried on them until it has
// three counted tries (a triple that fails twice gives way to the next one on the way).  Afterwards the choice of a solve
// rests on at least three tries, and it does not depend on the targets of the caller.  Does nothing if that is the case already.
// The targets are solved completely, with that triple alone: a pass is counted if the triple is certified for the target, a
// failure if it is not and the target is not found degenerate.  On an arm whose targets are all degenerate nothing is counted,
// and the three targets are tried once.
void settle(const Robot& rb) {
    if (!rb.valid) return;
    unsigned long long st = 0x9E3779B97F4A7C15ULL;
    auto rnd = [&]() { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return (double)(st >> 11) / 9007199254740992.0 * 2 - 1; };
    double Ts[3][16]; bool made = false; int skipped[6] = {0, 0, 0, 0, 0, 0};  // tries of a triple that were not counted
    int ord[6]; set_order(rb, 0, !rb.any_special, ord);        // random targets: the axes of joints 6 and 1 are skew
    for (int it = 0; it < 18; it++) {
        const int k = first_set(rb, false, ord); if (k < 0) return;
        const int n = rb.np[k].load(std::memory_order_relaxed) + rb.nf[k].load(std::memory_order_relaxed); if (n >= 3) return;
        const int at = n + skipped[k]; if (at >= 3) return;                    // the three targets are used up for this triple
        if (!made) {
            for (int t = 0; t < 3; t++) {
                double M[16], tmp[16]; std::memcpy(M, rb.B, sizeof M);
                for (int j = 0; j < 6; j++) { double a = PI * rnd(); rz_left(std::cos(a), std::sin(a), rb.F[j], tmp); mul44(M, tmp, M); }
                std::memcpy(Ts[t], M, sizeof M);
            }
            made = true;
        }
        double Q[32 * 6]; solve(rb, Ts[at], Q, nullptr, k);            // tries triple k and counts as any solve does
        if (rb.np[k].load(std::memory_order_relaxed) + rb.nf[k].load(std::memory_order_relaxed) == n) skipped[k]++;
    }
}
}  // namespace

API int ufcaik_try_init(const double* B, const double* Fs, void* robot) {
    Robot& rb = *new (robot) Robot;
    for (int a = 0; a < 3; a++) { rb.CG[a] = std::cos(2 * PI * a / 3); rb.SG[a] = std::sin(2 * PI * a / 3); rb.D3[a] = 1.0 / 3; rb.D3[3 + a] = 2 * rb.CG[a] / 3; rb.D3[6 + a] = 2 * rb.SG[a] / 3; }
    unsigned long long st = 88172645463325252ULL;                             // xorshift: generic fixed matrices
    auto rnd = [&]() { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return (double)(st >> 11) / 9007199254740992.0 * 2 - 1; };
    for (double& x : rb.G) x = rnd();
    for (double& x : rb.G3) x = rnd();
    for (int k = 0; k < 6; k++) { rb.np[k].store(0, std::memory_order_relaxed); rb.nf[k].store(0, std::memory_order_relaxed); }   // nothing is known yet
    for (int c = 0; c < 6; c++) rb.lo[c] = rb.hi[c] = 0;                       // no joint limits
    rb.nlim = 0;
    rb.stale.store(0, std::memory_order_relaxed);
    for (auto& m : rb.red_miss) m.store(0, std::memory_order_relaxed);
    return set_links(rb, B, Fs);
}

API void ufcaik_init(const double* B, const double* Fs, void* robot) {
    if (!ufcaik_try_init(B, Fs, robot)) std::fputs(LENGTH_WARNING, stderr);
}

// New links for a robot that was initialized: the counts of the six kept triples are kept.  For a family of arms that differ
// in the shape of a link only (one joint of a longer chain held at different angles), each of which is solved once.
API int ufcaik_try_relink(const double* B, const double* Fs, void* robot) { return set_links(*(Robot*)robot, B, Fs); }
API void ufcaik_relink(const double* B, const double* Fs, void* robot) {
    if (!ufcaik_try_relink(B, Fs, robot)) std::fputs(LENGTH_WARNING, stderr);
}

API void ufcaik_settle(const void* robot) { settle(*(const Robot*)robot); }

// Joint limits [rad], six lower and six upper ones; a joint with lo[c] >= hi[c] has none.  They change the form and the order of
// the returned solutions (see the head of this file), never their number.  ufcaik_relink keeps them.
API void ufcaik_set_limits(void* robot, const double* lo, const double* hi) {
    Robot& rb = *(Robot*)robot; rb.nlim = 0;
    for (int c = 0; c < 6; c++) { rb.lo[c] = lo[c]; rb.hi[c] = hi[c]; rb.nlim += lo[c] < hi[c]; }
}
// The margin of each of n joint vectors Q (n x 6, as ufcaik_solve returns them): the distance of an angle from its nearer limit,
// as a share of the range, for the joint where this is smallest.  Positive inside the limits, negative outside; infinite if the
// robot has no joint limits.
API void ufcaik_margins(const void* robot, const double* Q, int n, double* margin) {
    const Robot& rb = *(const Robot*)robot;
    for (int i = 0; i < n; i++) {
        double m = INFINITY;
        for (int c = 0; c < 6; c++) if (rb.lo[c] < rb.hi[c]) m = std::min(m, std::min(Q[i * 6 + c] - rb.lo[c], rb.hi[c] - Q[i * 6 + c]) / (rb.hi[c] - rb.lo[c]));
        margin[i] = m;
    }
}

namespace {
// The target as it is solved.  P = T when the rotation part of T is orthonormal to 1e-14.  A rotation part that differs from a
// rotation matrix by rounding (a pose read from a file, a float32 matrix) is replaced by the nearest rotation matrix, the
// orthogonal factor of its polar decomposition (Newton iteration X <- (X + X^-T) / 2).  False if T is not a rigid transform:
// an entry is not finite, the last row is not (0, 0, 0, 1), the determinant of the rotation part is not positive, or an entry
// of R^T R - I exceeds 1e-2.
bool rigid_target(const double* T, double* P) {
    for (int i = 0; i < 16; ++i) if (!std::isfinite(T[i])) return false;
    for (int i = 0; i < 4; ++i) if (std::fabs(T[12 + i] - (i == 3)) > 1e-8) return false;
    double dev = 0;
    for (int i = 0; i < 3; ++i) for (int j = 0; j <= i; ++j)
        dev = std::max(dev, std::fabs(T[i] * T[j] + T[i + 4] * T[j + 4] + T[i + 8] * T[j + 8] - (i == j)));
    double X[9] = {T[0], T[1], T[2], T[4], T[5], T[6], T[8], T[9], T[10]}, C[9];
    auto cofactors = [&]() {                                               // C = det(X) X^-T; returns det(X)
        C[0] = X[4] * X[8] - X[5] * X[7]; C[1] = X[5] * X[6] - X[3] * X[8]; C[2] = X[3] * X[7] - X[4] * X[6];
        C[3] = X[2] * X[7] - X[1] * X[8]; C[4] = X[0] * X[8] - X[2] * X[6]; C[5] = X[1] * X[6] - X[0] * X[7];
        C[6] = X[1] * X[5] - X[2] * X[4]; C[7] = X[2] * X[3] - X[0] * X[5]; C[8] = X[0] * X[4] - X[1] * X[3];
        return X[0] * C[0] + X[1] * C[1] + X[2] * C[2];
    };
    if (!(dev <= 1e-2) || !(cofactors() > 0)) return false;
    std::copy_n(T, 12, P); P[12] = P[13] = P[14] = 0; P[15] = 1;
    if (dev <= 1e-14) return true;
    for (int it = 0; it < 8; ++it) {
        const double det = cofactors(); double change = 0;
        for (int i = 0; i < 9; ++i) { const double y = 0.5 * (X[i] + C[i] / det); change = std::max(change, std::fabs(y - X[i])); X[i] = y; }
        if (change < 1e-16) break;
    }
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) P[4 * i + j] = X[3 * i + j];
    return true;
}
// The target as it is solved, with lengths in units of the size of the arm.  False if T is not a rigid transform.
bool unit_target(const Robot& rb, const double* T, double* P) {
    if (!rigid_target(T, P)) return false;
    P[3] /= rb.size; P[7] /= rb.size; P[11] /= rb.size;
    return true;
}
}  // namespace

// The target P that the solver uses for T (see rigid_target), in the unit of length of T; returns 0 if T is not a rigid
// transform, and P is then not written.
API int ufcaik_target(const double* T, double* P) { return rigid_target(T, P) ? 1 : 0; }

// The n joint vectors Q (n x 6) put into the form and the fixed order of ufcaik_solve: with joint limits, every angle of a joint
// with a limit in the turn nearest to the middle of its range, and the rows by their margin; returns the number of rows inside
// the limits.
API int ufcaik_order(const void* robot, double* Q, int n) {
    std::vector<double> margin((size_t)std::max(n, 1));
    return order_solutions(*(const Robot*)robot, Q, n, margin.data(), true);
}

// info: the seven entries of ufcaik_solve.  mask (32 bytes, one per row) and filtered (rows removed) may each be null.
// Returns -1, with info set to zero, if T is not a rigid transform.
API int ufcaik_solve_ex(const void* robot, const double* T, double* Q, int* info, int include_near_singular,
                        unsigned char* mask, int* filtered) {
    double P[16];
    if (!unit_target(*(const Robot*)robot, T, P)) {
        if (info) std::fill_n(info, 7, 0);
        if (filtered) *filtered = 0;
        return -1;
    }
    return solve(*(const Robot*)robot, P, Q, info, -2, nullptr, {include_near_singular != 0, mask, filtered});
}
API int ufcaik_solve(const void* robot, const double* T, double* Q, int* info) {
    return ufcaik_solve_ex(robot, T, Q, info, 1, nullptr, nullptr);
}

// 1 if one of the n joint vectors Q is near singular, else 0.  mask (n bytes) flags each row; with mask null the test stops
// at the first flagged row.
API int ufcaik_near_singular(const void* robot, const double* Q, int n, unsigned char* mask) {
    const Robot& rb = *(const Robot*)robot;
    bool any = false;
    for (int i = 0; i < n; ++i) {
        const bool flag = rb.valid && near_singular(rb, Q + 6 * i);
        if (mask) mask[i] = flag;
        else if (flag) return 1;
        any |= flag;
    }
    return any;
}

API double ufcaik_bench_ex(const void* robot, const double* Ts, int n, int reps, long long* nsol, int include_near_singular) {
    const Robot& rb = *(const Robot*)robot; double Q[32 * 6]; long long tot = 0;
    if (!rb.valid) { if (nsol) *nsol = 0; return 0; }
    auto t0 = std::chrono::steady_clock::now();
    for (int r = 0; r < reps; r++) for (int i = 0; i < n; i++)
        tot += std::max(0, ufcaik_solve_ex(robot, Ts + 16 * i, Q, nullptr, include_near_singular, nullptr, nullptr));
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (nsol) *nsol = tot;
    return dt;
}
API double ufcaik_bench(const void* robot, const double* Ts, int n, int reps, long long* nsol) {
    return ufcaik_bench_ex(robot, Ts, n, reps, nsol, 1);
}

// n targets on nthreads threads: Q[i*32*6 ...] and cnt[i] per target; returns the seconds spent.  cnt[i] is -1 for a target
// that is not a rigid transform.
API double ufcaik_solve_batch_ex(const void* robot, const double* Ts, int n, double* Q, int* cnt, int nthreads,
                                 int include_near_singular) {
    const Robot& rb = *(const Robot*)robot; auto t0 = std::chrono::steady_clock::now();
    if (!rb.valid) { std::fill_n(cnt, n, 0); return 0; }
    // The first targets are solved one after the other and are learned from.  The triple that the counts then name is tried for
    // all the others; the threads only count, and their counts are added to those of the robot when all have finished.  The
    // result therefore does not depend on the number of threads or on their timing.
    const OutputOptions output{include_near_singular != 0};
    const int n0 = std::min(n, 64);
    for (int i = 0; i < n0; i++) {
        double P[16];
        cnt[i] = unit_target(rb, Ts + 16 * i, P) ? solve(rb, P, Q + (size_t)i * 32 * 6, nullptr, -2, nullptr, output) : -1;
    }
    int ord[6]; set_order(rb, 0, !rb.any_special, ord);
    const int k = first_set(rb, false, ord), m = n - n0, nt = std::max(1, nthreads); std::vector<int> tally((size_t)nt * 12, 0);
    const int batch_order = rb.reduced_order.load(std::memory_order_relaxed);
    auto work = [&](int t, int a, int b) {
        for (int i = a; i < b; i++) {
            double P[16];
            cnt[i] = unit_target(rb, Ts + 16 * i, P)
                ? solve(rb, P, Q + (size_t)i * 32 * 6, nullptr, k, &tally[(size_t)t * 12], output, batch_order) : -1;
        }
    };
    if (nt == 1) work(0, n0, n);
    else {
        std::vector<std::thread> th;
        for (int t = 0; t < nt; t++) th.emplace_back(work, t, n0 + (int)((long long)m * t / nt), n0 + (int)((long long)m * (t + 1) / nt));
        for (auto& x : th) x.join();
    }
    for (int j = 0; j < 6; j++) {
        int a = rb.np[j].load(), b = rb.nf[j].load(); for (int t = 0; t < nt; t++) { a += tally[(size_t)t * 12 + j]; b += tally[(size_t)t * 12 + 6 + j]; }
        while (a + b >= 64) { a /= 2; b /= 2; }
        rb.np[j].store(a); rb.nf[j].store(b);
    }
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

API double ufcaik_solve_batch(const void* robot, const double* Ts, int n, double* Q, int* cnt, int nthreads) {
    return ufcaik_solve_batch_ex(robot, Ts, n, Q, cnt, nthreads, 1);
}

API void ufcaik_set_stage(int s) { g_stage = s; }
API void ufcaik_set_fast(int f) { g_fast = f; }
API void ufcaik_set_path(int p) { g_path = p; }
API void ufcaik_set_kept(int k) { g_kept = k; }
API void ufcaik_set_keep_red(int v) { g_keep_red = v; }
// the kept triples that qualify at present, in the order in which they would be tried (the first one is tried by the next
// solve); if none qualifies, the one that is tried all the same, if any.  counts: passes [k] and failures [6 + k] of each triple.
API int ufcaik_triples(const void* robot, int* ks) {
    const Robot& rb = *(const Robot*)robot; int n = 0;
    if (!rb.valid) return 0;
    int ord[6]; set_order(rb, 0, !rb.any_special, ord);
    for (int i = 0; i < 6; i++) if (qualifies(rb, ord[i])) ks[n++] = ord[i];
    if (n == 0) { const int k = first_set(rb, false, ord); if (k >= 0) ks[n++] = k; }
    return n;
}
API void ufcaik_counts(const void* robot, int* c) { const Robot& rb = *(const Robot*)robot; for (int k = 0; k < 6; k++) { c[k] = rb.np[k].load(); c[6 + k] = rb.nf[k].load(); } }

API int ufcaik_qz_eigvals(const double* A, const double* B, int n, double* ar, double* ai, double* be) {   // for testing the QZ routine, n <= 16
    double a[256], b[256];
    if (n < 1 || n > 16) return 0;
    std::memcpy(a, A, sizeof(double) * n * n); std::memcpy(b, B, sizeof(double) * n * n);
    return qz_eigvals(a, b, n, ar, ai, be) ? 1 : 0;
}
API int ufcaik_eigvals(const double* A, int n, double* wr, double* wi) {         // for testing the eigenvalue routine
    double a[576]; std::memcpy(a, A, sizeof(double) * n * n); balanc(a, n); elmhes(a, n); return hqr(a, n, wr, wi) ? 1 : 0;
}

// A host that embeds only the point solver (or distributes just its .cpp)
// does not need either of the curve headers or the extra exported functions.
#if !defined(UFCA_IK_EMBEDDED) && __has_include("curve_trace.h") && __has_include("curve_entries.h")
namespace {
#include "curve_trace.h"
#include "curve_entries.h"
} // namespace

// Solve once on the unrestricted torus. The owned result outlives the robot.
// counts[0..5]: point count, curve count, total samples, unresolved count,
// validated seed count and the accepted scalar IK path. All counts are in rows.
// A null handle means invalid input or a native failure. An empty result still
// owns a valid handle. No exceptions may escape through the C interface.
API void* ufcaik_curves(const void* robot, const double* T, double step, int* counts) noexcept {
    if (!counts) return nullptr;
    std::fill_n(counts, 6, 0);
    if (!robot || !T || !std::isfinite(step) || step <= 0. || g_stage < 5) return nullptr;
    const Robot& rb = *static_cast<const Robot*>(robot);
    double P[16];
    if (!rb.valid || !unit_target(rb, T, P)) return nullptr;
    T = P;
    try {
        curve_entries::Collector capture(rb, T);
        double Qout[32 * 6];
        int info[7] = {};
        const int n = solve(rb, T, Qout, info, -2, nullptr, {true}, -1, &capture);
        if (n < 0 || n > 32) return nullptr;
        std::vector<curve_trace::Q> points(n);
        for (int i = 0; i < n; ++i) {
            std::copy_n(Qout + 6*i, 6, points[i].data());
            // A returned point can itself witness a family even when no
            // circular null factor was visible in the chosen projection.
            if (near_singular(rb, points[i].data())) capture.add(points[i]);
        }
        auto result = curve_trace::run(rb, T, points, capture.seeds, step);
        constexpr std::size_t limit = (std::numeric_limits<int>::max)();
        if (result.points.size() > limit || result.curves.size() >= limit ||
            result.unresolved.size() > limit || capture.seeds.size() > limit) return nullptr;
        std::size_t samples = 0;
        for (const auto& curve : result.curves) {
            if (curve.size() > limit - samples) return nullptr;
            samples += curve.size();
        }
        auto* owned = new curve_trace::Result(std::move(result));
        counts[0] = static_cast<int>(owned->points.size());
        counts[1] = static_cast<int>(owned->curves.size());
        counts[2] = static_cast<int>(samples);
        counts[3] = static_cast<int>(owned->unresolved.size());
        counts[4] = static_cast<int>(capture.seeds.size());
        counts[5] = info[4];
        return owned;
    } catch (...) {
        return nullptr;
    }
}

// Each output may be null. Otherwise the caller supplies storage according
// to counts. offsets has ncurves + 1 integers, beginning at zero.
API void ufcaik_curves_copy(const void* result, double* points, double* curves, int* offsets,
                            double* unresolved) noexcept {
    if (!result) return;
    const auto& out = *static_cast<const curve_trace::Result*>(result);
    auto copy = [](const std::vector<curve_trace::Q>& rows, double* dest) {
        for (const auto& q : rows) dest = std::copy_n(q.data(), 6, dest);
    };
    if (points) copy(out.points, points);
    if (unresolved) copy(out.unresolved, unresolved);
    std::size_t start = 0;
    if (offsets) offsets[0] = 0;
    for (std::size_t i = 0; i < out.curves.size(); ++i) {
        if (curves) copy(out.curves[i], curves + 6*start);
        start += out.curves[i].size();
        if (offsets) offsets[i+1] = static_cast<int>(start);
    }
}

API void ufcaik_curves_free(void* result) noexcept {
    delete static_cast<curve_trace::Result*>(result);
}

#if __has_include("algebraic_family.h")
#include "algebraic_family.h"

namespace {
bool family_counts(const families::Result& r, int* counts) {
    constexpr std::size_t limit = (std::numeric_limits<int>::max)();
    if (r.points.size() > limit || r.f.size() > limit || r.pending.size() > limit) return false;
    counts[0] = static_cast<int>(r.points.size());
    counts[1] = static_cast<int>(r.f.size());
    counts[2] = static_cast<int>(r.pending.size());
    counts[3] = r.path;
    counts[4] = r.pivot;
    counts[5] = r.rejected;
    counts[6] = r.dropped;
    counts[7] = r.nranges;
    counts[8] = r.multi ? (r.multi->ch.k + 3) % 6 : -1;
    return true;
}

} // namespace

// Q must hold 32*6 doubles and counts must hold 9 ints. A null return
// with counts[0]>=0 means that the target is regular and has no curve: Q
// holds counts[0] rows exactly as ufcaik_solve returns them (turns, order),
// counts[1] is the number of rows inside the joint limits, counts[3] the
// path. With clip!=0 only the rows inside the limits are counted in
// counts[0]. Negative counts[0] report invalid T (-2) or failure (-1).
// A non-null return is unrestricted and uses exactly the
// build/copy/many/free protocol below. In that case ignore Q and apply
// limits after classifying curves and isolated singular solutions.
API void* ufcaik_family_query(const void* robot, const double* T, double* Q,
                              int* counts, int clip) noexcept {
    if (!counts) return nullptr;
    std::fill_n(counts, 9, 0);
    counts[0] = counts[8] = -1;
    if (!robot || !T || !Q || g_stage < 5) return nullptr;
    double P[16];
    const auto& rb = *static_cast<const Robot*>(robot);
    if (!rigid_target(T, P)) { counts[0] = -2; return nullptr; }
    if (!rb.valid) return nullptr;
    P[3] /= rb.size; P[7] /= rb.size; P[11] /= rb.size;                    // lengths in units of the size of the arm
    T = P;
    try {
        families::Result res{};
        const int n = families::build_into(rb,T,res,Q);
        if (n >= 0) {
            double margin[32];
            const int inside = order_solutions(rb, Q, n, margin, true);
            counts[0] = clip ? inside : n;
            counts[1] = inside;
            counts[3] = res.path;
            return nullptr;
        }
        auto r = std::make_unique<families::Result>(std::move(res));
        if (!family_counts(*r, counts)) return nullptr;
        return r.release();
    } catch (...) {
        counts[0] = -1;
        return nullptr;
    }
}

// Build the formulas on the unrestricted joint torus, including isolated
// near-singular points. The handle owns its coefficients and stays valid
// across relink, subsequent IK calls and destruction of the original robot.
// The caller supplies counts[9]. Its entries are the numbers of points,
// ordered loops and unresolved witnesses, scalar IK path, rank-one attempts,
// rejected attempts, suppressed duplicates, projection intervals and the
// projection axis (zero-based, or -1). Null indicates an error. Even empty
// successful results must be released once with ufcaik_family_free.
API void* ufcaik_family_build(const void* robot, const double* T, int* counts) noexcept {
    if (!counts) return nullptr;
    std::fill_n(counts, 9, 0);
    if (!robot || !T || g_stage < 5) return nullptr;
    const auto& rb = *static_cast<const Robot*>(robot);
    double P[16];
    if (!rb.valid || !unit_target(rb, T, P)) return nullptr;
    T = P;
    try {
        auto r = std::make_unique<families::Result>();
        families::build(rb, T, *r);
        if (!family_counts(*r, counts)) return nullptr;
        return r.release();
    } catch (...) {
        return nullptr;
    }
}

// Omit any output by passing null. The row-major buffers are points
// [counts[0],6], pending [counts[2],6] and forms [counts[1],26].
// A formula row contains kind, axis, lo, hi, middle, origin[6], velocity[6]
// and nine auxiliary coefficients. Kind 0 gives origin+(2*pi*u-pi)*velocity
// modulo 2*pi. Other kinds need the additional data owned by the handle.
API void ufcaik_family_copy(const void* h, double* points, double* pending, double* forms) noexcept {
    if (!h) return;
    const auto& r = *static_cast<const families::Result*>(h);
    if (points) for (const auto& q : r.points) points = std::copy_n(q.data(), 6, points);
    if (pending) for (const auto& q : r.pending) pending = std::copy_n(q.data(), 6, pending);
    if (forms) for (const auto& f : r.f) {
        *forms++ = f.kind;
        *forms++ = f.axis;
        *forms++ = f.lo;
        *forms++ = f.hi;
        *forms++ = f.middle;
        forms = std::copy_n(f.origin.data(), 6, forms);
        forms = std::copy_n(f.velocity.data(), 6, forms);
        forms = std::copy_n(f.M.data(), 9, forms);
    }
}

// Evaluate loop j at n independent phases in [0,1), in any order. Writes
// n rows of six angles in radians. Allocation-free and read-only. A return
// value of 0 indicates invalid arguments or a failed lift, in which case
// discard all rows. A valid zero-size query returns 1.
API int ufcaik_family_many(const void* h, int j, const double* params, int n, double* output) noexcept {
    if (!h || j < 0 || n < 0 || (n && (!params || !output))) return 0;
    const auto& r = *static_cast<const families::Result*>(h);
    if (static_cast<std::size_t>(j) >= r.f.size()) return 0;
    const auto& f = r.f[j];
    for (int i = 0; i < n; ++i) {
        const double u = params[i];
        curve_trace::Q q;
        if (!(u >= 0. && u < 1.) || !r.eval(f, u, q)) return 0;
        for (double a : q) {
            if (!std::isfinite(a)) return 0;
            *output++ = std::abs(a) > PI ? wrap(a) : a;
        }
    }
    return 1;
}

// Nonzero if the full elimination pencil was singular. This flag alone
// does not prove that a real one-dimensional component exists.
// 1 if the solve behind this family reported the target as regular (the entry info[0] of ufcaik_solve), else 0.
API int ufcaik_family_regular(const void* h) noexcept {
    return h && static_cast<const families::Result*>(h)->regular;
}

API int ufcaik_family_singular_pencil(const void* h) noexcept {
    return h && static_cast<const families::Result*>(h)->singular_pencil;
}

API void ufcaik_family_free(void* h) noexcept {
    delete static_cast<families::Result*>(h);
}
#endif
#endif

#ifdef UFCA_IK_EMBEDDED
} // namespace ufca_ik_embedded
#undef API
#endif
