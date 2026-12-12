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
/// Prepares the robot buffer.  B: double[16], Fs: double[6 * 16].
void ufcaik_init(const double* B, const double* Fs, void* robot);
/// Addition of this package (src/ufca_ik_core_unit.cpp): prepares the robot buffer for a manipulator that is a
/// variation of the prepared manipulator `like`, for example the same seven-axis arm with another angle of the held
/// joint.  The order in which the sets of retained joints are tried is taken from `like` instead of being chosen
/// again, which is the slow part of ufcaik_init.  ufcaik_solve still tests the set on every target and goes on to
/// the other sets and to the fallback, so the solutions are the same.
void ufcaik_init_like(const double* B, const double* Fs, const void* like, void* robot);
/// All solutions for the target T (double[16]).  Q: double[32 * 6], solution i is Q[i * 6 + j], angles in [-pi, pi).
/// info: int[8] or nullptr; info[0] = 1 if the target is regular, 0 if the core reports it as degenerate
/// (the returned set may then be incomplete).  Returns the number of solutions (at most 32).
/// The robot buffer is only read: concurrent calls on the same buffer are allowed.
int ufcaik_solve(const void* robot, const double* T, double* Q, int* info);
}

namespace ufca_ik_kinematics_plugin
{
constexpr int UFCAIK_MAX_SOLUTIONS = 32;  ///< capacity of the solution buffer of ufcaik_solve
constexpr int UFCAIK_INFO_SIZE = 8;       ///< size of the info buffer of ufcaik_solve
}  // namespace ufca_ik_kinematics_plugin
