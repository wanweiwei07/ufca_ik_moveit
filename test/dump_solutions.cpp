// Writes targets and all solver branches (through the plugin, including near-singular rows, without joint limits) to a
// text file, for the comparison with the Python reference of the solver (tools/crosscheck_python.py).
//
//   dump_solutions <robot.urdf> <output.txt> [number of targets = 24] [seed = 1]
//
// One line per target:  q (generating joint vector, n values) | T (4x4, row-major, 16 values) | regular (0/1) |
// number of solutions | the solutions (n values each).  The pose comes from moveit::core::RobotState.
#include <cstdio>
#include <cstdlib>

#include <ufca_ik_kinematics_plugin/ufca_ik_kinematics_plugin.hpp>

#include "test_common.hpp"

int main(int argc, char** argv)
{
  if (argc < 3)
  {
    std::fprintf(stderr, "usage: dump_solutions <robot.urdf> <output.txt> [number of targets] [seed]\n");
    return 2;
  }
  const int n = argc > 3 ? std::atoi(argv[3]) : 24;
  const unsigned long seed = argc > 4 ? std::strtoul(argv[4], nullptr, 10) : 1;
  const test_common::TestRobot r = test_common::loadRobotFile(argv[1]);
  if (!r.model || !r.jmg)
  {
    std::fprintf(stderr, "cannot build the robot model from %s\n", argv[1]);
    return 1;
  }
  ufca_ik_kinematics_plugin::UfcaIKKinematicsPlugin plugin;
  rclcpp::init(argc, argv);
  rclcpp::NodeOptions options;
  options.parameter_overrides({ rclcpp::Parameter("robot_description_kinematics.arm.include_near_singular", true) });
  const auto node = std::make_shared<rclcpp::Node>("ufca_ik_dump_solutions", options);
  if (!plugin.initialize(node, *r.model, "arm", r.base, { r.tip }, 0.1))
    return 1;
  if (plugin.getDimension() != 6)
  {
    std::fprintf(stderr, "a six-axis robot is needed\n");
    return 1;
  }
  std::FILE* out = std::fopen(argv[2], "w");
  if (!out)
  {
    std::fprintf(stderr, "cannot write %s\n", argv[2]);
    return 1;
  }
  std::mt19937_64 rng(seed);
  for (int i = 0; i < n; ++i)
  {
    const std::vector<double> q = test_common::randomJoints(r, rng);
    const Eigen::Isometry3d target = test_common::statePose(r, q);
    std::vector<std::vector<double>> sols;
    bool regular = false;
    plugin.solveAllNoLimits(target, 0.0, sols, &regular);
    for (double v : q)
      std::fprintf(out, "%.17g ", v);
    std::fprintf(out, "| ");
    for (int a = 0; a < 4; ++a)
      for (int b = 0; b < 4; ++b)
        std::fprintf(out, "%.17g ", target.matrix()(a, b));
    std::fprintf(out, "| %d | %zu |", regular ? 1 : 0, sols.size());
    for (const std::vector<double>& s : sols)
      for (double v : s)
        std::fprintf(out, " %.17g", v);
    std::fprintf(out, "\n");
  }
  std::fclose(out);
  rclcpp::shutdown();
  std::printf("wrote %d targets of %s to %s\n", n, argv[1], argv[2]);
  return 0;
}
