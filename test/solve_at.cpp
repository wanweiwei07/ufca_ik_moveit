// Solves the pose of one given joint vector and prints what the plugin returns.  A debugging aid, used for the
// section on singular configurations in README.md.
//
//   solve_at <robot.urdf> q1 q2 ... qn        (n = 6 or 7; a seven-axis arm holds its default redundant joint at q)
#include <cstdio>
#include <cstdlib>

#include <ufca_ik_kinematics_plugin/ufca_ik_kinematics_plugin.hpp>

#include "test_common.hpp"

int main(int argc, char** argv)
{
  if (argc < 8)
  {
    std::fprintf(stderr, "usage: solve_at <robot.urdf> q1 q2 ... qn\n");
    return 2;
  }
  const test_common::TestRobot r = test_common::loadRobotFile(argv[1]);
  if (!r.model || !r.jmg)
    return 1;
  ufca_ik_kinematics_plugin::UfcaIKKinematicsPlugin plugin;
  if (!plugin.initialize(nullptr, *r.model, "arm", r.base, { r.tip }, 0.1))
    return 1;
  std::vector<double> q;
  for (int i = 2; i < argc; ++i)
    q.push_back(std::atof(argv[i]));
  if (q.size() != plugin.getDimension())
  {
    std::fprintf(stderr, "%zu joint values are needed\n", plugin.getDimension());
    return 2;
  }
  std::vector<unsigned int> redundant;
  plugin.getRedundantJoints(redundant);
  const Eigen::Isometry3d target = test_common::statePose(r, q);
  std::vector<std::vector<double>> raw;
  bool regular = false;
  plugin.solveAllNoLimits(target, redundant.empty() ? 0.0 : q[redundant[0]], raw, &regular);
  double match = 1e9;
  for (const std::vector<double>& s : raw)
    match = std::min(match, test_common::jointDifference(r, s, q));
  std::printf("solver: regular=%d, %zu solutions (limits not applied), distance of the nearest one to q: %.3e rad\n",
              regular ? 1 : 0, raw.size(), raw.empty() ? -1.0 : match);
  for (const std::vector<double>& s : raw)
  {
    std::printf("   ");
    for (double v : s)
      std::printf(" % .6f", v);
    std::printf("\n");
  }
  std::vector<double> sol;
  moveit_msgs::msg::MoveItErrorCodes ec;
  const bool ok = plugin.searchPositionIK(test_common::toPose(target), q, 0.5, sol, ec);
  std::printf("searchPositionIK with q as the seed: %s (error code %d)", ok ? "found" : "NOT found", ec.val);
  if (ok)
    std::printf(", distance to q %.3e rad, position error %.3e m", test_common::jointDifference(r, sol, q),
                test_common::positionError(test_common::statePose(r, sol), target));
  std::printf("\n");
  // a seed near q (0.02 rad off in every joint but the redundant one): the solution near the seed is wanted
  std::vector<double> near = q;
  for (std::size_t j = 0; j < near.size(); ++j)
    if (redundant.empty() || j != redundant[0])
      near[j] += (j % 2 ? -0.02 : 0.02);
  const bool ok_near = plugin.searchPositionIK(test_common::toPose(target), near, 0.5, sol, ec);
  std::printf("searchPositionIK with a seed 0.02 rad off q: %s (error code %d)", ok_near ? "found" : "NOT found", ec.val);
  if (ok_near)
    std::printf(", distance to the seed %.3e rad, position error %.3e m, rotation error %.3e rad",
                test_common::jointDifference(r, sol, near), test_common::positionError(test_common::statePose(r, sol), target),
                test_common::rotationError(test_common::statePose(r, sol), target));
  std::printf("\n");
  return 0;
}
