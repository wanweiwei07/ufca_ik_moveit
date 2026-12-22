// C interface of the solver core, third_party/ufca_ik/ufca_ik.cpp.
//
// The core is an unmodified copy of ufca_ik/cpp/ufca_ik.cpp of https://github.com/wanweiwei07/ufca_ik (MIT license),
// the solver of the paper "Unified, fast, and complete algebraic inverse kinematics for 6R manipulators".
// The file has no header of its own, so the functions that the plugin uses are declared here.
//
//   Forward kinematics convention of the core:  T = B Rz(q1) F1 Rz(q2) F2 ... Rz(q6) F6
//   All 4x4 matrices are row-major double[16].
#pragma once

extern "C" {
/// Size in bytes of the opaque robot buffer (it holds doubles: allocate it with the alignment of double).
int ufcaik_robot_size();
/// Prepares the robot buffer.  B: double[16], Fs: double[6 * 16]. All lengths must be in meters.
/// A sum of the six link offset lengths above 50 m triggers a warning and disables the model until a valid init or relink.
/// Since version 0.2.0 of the core this takes a few microseconds, because nothing is tested here.  The core counts
/// during the solves how often the 16 x 16 problem of each of its six sets of retained joints passed its rank test,
/// and a solve tries the first set, in a fixed order, that seldom failed.
void ufcaik_init(const double* B, const double* Fs, void* robot);
/// Plugin helper. Returns 0 if the latest initialization or relink rejected the model.
int ufcaik_is_valid(const void* robot);
/// Makes the first counts with three random targets of the manipulator itself, so that the set tried by the first
/// solves does not depend on the targets of the caller.  Optional.
void ufcaik_settle(const void* robot);
/// New links for a prepared robot buffer.  The counts are kept.  For manipulators that differ in the shape of a link
/// only, such as a seven-axis arm with one joint held at different angles.
void ufcaik_relink(const double* B, const double* Fs, void* robot);
/// Addition of this package (src/ufca_ik_core_unit.cpp): ufcaik_init, and then the counts of the prepared manipulator
/// `like` are copied.  For a manipulator that is a variation of `like`, for example the same seven-axis arm with
/// another angle of the held joint.  ufcaik_solve still tests the set on every target and goes on to the fallback,
/// so the solutions are the same.
void ufcaik_init_like(const double* B, const double* Fs, const void* like, void* robot);
/// Solutions for the target T (double[16]), excluding near-singular configurations by default.
/// Q: double[32 * 6], solution i is Q[i * 6 + j], angles in [-pi, pi),
/// ordered by the first joint angle, then the second, and so on.
/// info: int[8] or nullptr; info[0] = 1 if the target is regular, 0 if the core reports it as degenerate
/// (the returned set may then be incomplete).  Returns the number of solutions (at most 32).
/// A solve updates the counts in the robot buffer, although the pointer is const.  The counts are atomic, so
/// concurrent calls on the same buffer are allowed.  ufcaik_init, ufcaik_init_like and ufcaik_relink must not run
/// on a buffer at the same time as another call on it.
int ufcaik_solve(const void* robot, const double* T, double* Q, int* info);
/// Set include_near_singular to 1 to retain all configurations. The optional mask has 32 bytes in
/// returned solution order. The optional filtered count reports how many solutions were excluded.
int ufcaik_solve_ex(const void* robot, const double* T, double* Q, int* info, int include_near_singular,
                    unsigned char* mask, int* filtered);
/// Optional spatial Jacobian check on the returned rows. Returns 1 if any has sigma_min <= 1e-3.
/// mask is an array of n bytes in solution order, or nullptr for the aggregate result alone.
int ufcaik_near_singular(const void* robot, const double* Q, int n, unsigned char* mask);
}

namespace ufca_ik_kinematics_plugin
{
constexpr int UFCAIK_MAX_SOLUTIONS = 32;  ///< capacity of the solution buffer of ufcaik_solve
constexpr int UFCAIK_INFO_SIZE = 8;       ///< size of the info buffer of ufcaik_solve
}  // namespace ufca_ik_kinematics_plugin
