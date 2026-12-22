// The plugin as a MoveIt user gets it: selected by the line "kinematics_solver: ..." of kinematics.yaml (here given
// as node parameters), loaded by the robot model loader of MoveIt, and used through RobotState::setFromIK.
// This test does not link the plugin library.  It needs the installed package in the environment (colcon test).
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <random>
#include <sstream>

#include <gtest/gtest.h>
#include <rclcpp/rclcpp.hpp>
#include <urdf_parser/urdf_parser.h>

#if __has_include(<moveit/robot_model_loader/robot_model_loader.hpp>)
#include <moveit/kinematics_base/kinematics_base.hpp>
#include <moveit/robot_model/robot_model.hpp>
#include <moveit/robot_model_loader/robot_model_loader.hpp>
#include <moveit/robot_state/robot_state.hpp>
#include <moveit/robot_state/cartesian_interpolator.hpp>
#define UFCA_IK_TEST_CARTESIAN 1  // the interface of the Cartesian interpolator of this MoveIt version
#else
#include <moveit/kinematics_base/kinematics_base.h>
#include <moveit/robot_model/robot_model.h>
#include <moveit/robot_model_loader/robot_model_loader.h>
#include <moveit/robot_state/robot_state.h>
#endif

namespace
{
const std::string ROBOTS_DIR = UFCA_IK_TEST_ROBOTS_DIR;
const std::string PLUGIN = "ufca_ik_kinematics_plugin/UfcaIKKinematicsPlugin";
// step of the redundant joint; the environment variable UFCA_IK_TEST_RESOLUTION gives another value for experiments
const double SEARCH_RESOLUTION = std::getenv("UFCA_IK_TEST_RESOLUTION") ? std::atof(std::getenv("UFCA_IK_TEST_RESOLUTION")) : 0.1;

std::string readFile(const std::string& path)
{
  std::ifstream in(path);
  std::stringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

// A robot model as MoveIt loads it, with the kinematics solver named in the parameters of kinematics.yaml.
struct LoadedRobot
{
  rclcpp::Node::SharedPtr node;
  std::shared_ptr<robot_model_loader::RobotModelLoader> loader;
  moveit::core::RobotModelPtr model;
  const moveit::core::JointModelGroup* jmg = nullptr;
  std::string tip;
};

LoadedRobot loadRobot(const std::string& robot, const std::string& solver, const std::vector<rclcpp::Parameter>& extra)
{
  LoadedRobot r;
  const std::string urdf_text = readFile(ROBOTS_DIR + "/" + robot + ".urdf");
  const urdf::ModelInterfaceSharedPtr urdf_model = urdf::parseURDF(urdf_text);
  if (!urdf_model)
    return r;
  urdf::LinkConstSharedPtr link = urdf_model->getRoot();
  const std::string base = link->name;
  while (!link->child_links.empty())
    link = link->child_links.front();
  r.tip = link->name;
  const std::string srdf_text = "<?xml version=\"1.0\"?><robot name=\"" + urdf_model->getName() +
                                "\"><group name=\"arm\"><chain base_link=\"" + base + "\" tip_link=\"" + r.tip +
                                "\"/></group></robot>";

  // what a launch file passes: robot_description, robot_description_semantic and the content of kinematics.yaml
  std::vector<rclcpp::Parameter> parameters = {
    rclcpp::Parameter("robot_description", urdf_text),
    rclcpp::Parameter("robot_description_semantic", srdf_text),
    rclcpp::Parameter("robot_description_kinematics.arm.kinematics_solver", solver),
    rclcpp::Parameter("robot_description_kinematics.arm.kinematics_solver_search_resolution", SEARCH_RESOLUTION),
    rclcpp::Parameter("robot_description_kinematics.arm.kinematics_solver_timeout", 0.5),
  };
  parameters.insert(parameters.end(), extra.begin(), extra.end());
  rclcpp::NodeOptions options;
  options.parameter_overrides(parameters);
  options.automatically_declare_parameters_from_overrides(true);
  r.node = std::make_shared<rclcpp::Node>("ufca_ik_integration_" + robot, options);
  r.loader = std::make_shared<robot_model_loader::RobotModelLoader>(r.node, "robot_description", true);
  r.model = r.loader->getModel();
  if (r.model)
    r.jmg = r.model->getJointModelGroup("arm");
  return r;
}

#ifdef UFCA_IK_TEST_CARTESIAN
// Straight Cartesian paths of 5 cm by the interpolator of MoveIt.  Every waypoint is an IK call seeded with the
// previous waypoint, so a path is completed only if the solver returns the solution next to the seed.
// A path can also end early for a good reason (joint limit, border of the workspace).
struct PathStats
{
  int complete = 0, paths = 100;
  double mean_fraction = 0, largest_step = 0;
  std::size_t waypoints = 0;
};

PathStats cartesianPaths(const LoadedRobot& r)
{
  PathStats st;
  std::mt19937_64 rng(6);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  random_numbers::RandomNumberGenerator state_rng(12345);  // the same start states for every solver
  moveit::core::RobotState start(r.model);
  for (int i = 0; i < st.paths; ++i)
  {
    start.setToRandomPositions(r.jmg, state_rng);
    start.update();
    const Eigen::Vector3d translation = 0.05 * Eigen::Vector3d(u(rng), u(rng), u(rng)).normalized();
    std::vector<moveit::core::RobotStatePtr> path;
    const double achieved = moveit::core::CartesianInterpolator::computeCartesianPath(
        &start, r.jmg, path, r.model->getLinkModel(r.tip), translation, true, moveit::core::MaxEEFStep(0.005),
        moveit::core::CartesianPrecision());
    const double fraction = achieved / 0.05;
    st.mean_fraction += fraction / st.paths;
    if (fraction > 0.999)
    {
      ++st.complete;
      st.waypoints += path.size();
      for (std::size_t k = 1; k < path.size(); ++k)
      {
        std::vector<double> a, b;
        path[k - 1]->copyJointGroupPositions(r.jmg, a);
        path[k]->copyJointGroupPositions(r.jmg, b);
        for (std::size_t j = 0; j < a.size(); ++j)
          st.largest_step = std::max(st.largest_step, std::fabs(a[j] - b[j]));
      }
    }
  }
  return st;
}
#endif

// Random reachable poses from random seeds through RobotState::setFromIK with a given timeout: the global use of a
// solver (grasp poses, goal states).  The same poses and seeds for every solver.
struct RandomPoseStats
{
  int found = 0, n = 300;
  double median_us = 0, p95_us = 0, max_us = 0, max_pos = 0, max_rot = 0;
};

RandomPoseStats randomPoses(const LoadedRobot& r, double timeout)
{
  RandomPoseStats st;
  random_numbers::RandomNumberGenerator rng(2026);
  moveit::core::RobotState reference(r.model), state(r.model);
  std::vector<double> times;
  for (int i = 0; i < st.n; ++i)
  {
    reference.setToRandomPositions(r.jmg, rng);
    reference.update();
    const Eigen::Isometry3d target = reference.getGlobalLinkTransform(r.tip);
    state.setToRandomPositions(r.jmg, rng);  // the seed
    const auto t0 = std::chrono::steady_clock::now();
    const bool ok = state.setFromIK(r.jmg, target, r.tip, timeout);
    times.push_back(1e6 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    if (ok)
    {
      ++st.found;
      state.update();
      const Eigen::Isometry3d fk = state.getGlobalLinkTransform(r.tip);
      st.max_pos = std::max(st.max_pos, (fk.translation() - target.translation()).norm());
      st.max_rot = std::max(st.max_rot, std::fabs(Eigen::AngleAxisd(fk.linear().transpose() * target.linear()).angle()));
    }
  }
  std::sort(times.begin(), times.end());
  st.median_us = times[times.size() / 2];
  st.p95_us = times[times.size() * 95 / 100];
  st.max_us = times.back();
  return st;
}

void runRobot(const std::string& robot, const std::vector<rclcpp::Parameter>& extra, std::size_t dof)
{
  const LoadedRobot loaded = loadRobot(robot, PLUGIN, extra);
  const moveit::core::RobotModelPtr model = loaded.model;
  ASSERT_TRUE(model);
  const moveit::core::JointModelGroup* jmg = loaded.jmg;
  ASSERT_TRUE(jmg);
  const std::string tip = loaded.tip;
  const kinematics::KinematicsBaseConstPtr solver = jmg->getSolverInstance();
  ASSERT_TRUE(solver) << "MoveIt did not load a kinematics solver for the group";
  EXPECT_EQ(solver->getJointNames().size(), dof);
  std::vector<unsigned int> redundant;
  solver->getRedundantJoints(redundant);
  std::printf("[stats] integration %s: solver loaded by MoveIt; group '%s', base frame '%s', tip frame '%s', %zu joints, "
              "default timeout %.3f s",
              robot.c_str(), solver->getGroupName().c_str(), solver->getBaseFrame().c_str(), solver->getTipFrame().c_str(),
              solver->getJointNames().size(), jmg->getDefaultIKTimeout());
  if (!redundant.empty())
    std::printf(", redundant joint '%s', step %.3f rad", solver->getJointNames()[redundant[0]].c_str(),
                solver->getSearchDiscretization(redundant[0]));
  std::printf("\n");

  random_numbers::RandomNumberGenerator rng(4);  // fixed seed: the same poses and seeds in every run
  moveit::core::RobotState reference(model), state(model);
  int found = 0, valid_bounds = 0, callback_calls = 0, found_with_callback = 0;
  double max_pos = 0, max_rot = 0;
  const int n = 200;
  for (int i = 0; i < n; ++i)
  {
    reference.setToRandomPositions(jmg, rng);
    reference.update();
    const Eigen::Isometry3d target = reference.getGlobalLinkTransform(tip);
    state.setToRandomPositions(jmg, rng);  // the seed
    if (state.setFromIK(jmg, target, tip, 0.5))
    {
      ++found;
      state.update();
      const Eigen::Isometry3d fk = state.getGlobalLinkTransform(tip);
      max_pos = std::max(max_pos, (fk.translation() - target.translation()).norm());
      max_rot = std::max(max_rot, std::fabs(Eigen::AngleAxisd(fk.linear().transpose() * target.linear()).angle()));
      if (state.satisfiesBounds(jmg))
        ++valid_bounds;
    }
    // with a validity callback that refuses the first candidate
    state.setToRandomPositions(jmg, rng);
    int calls = 0;
    const moveit::core::GroupStateValidityCallbackFn callback = [&](moveit::core::RobotState*, const moveit::core::JointModelGroup*,
                                                                  const double*) { return ++calls > 1; };
    if (state.setFromIK(jmg, target, tip, 0.5, callback))
      ++found_with_callback;
    callback_calls += calls;
  }
  std::printf("[stats] integration %s: RobotState::setFromIK found=%d/%d inside_bounds=%d max_pos=%.3e m max_rot=%.3e rad | "
              "with a callback that refuses the first candidate: found=%d/%d, mean callback calls=%.2f\n",
              robot.c_str(), found, n, valid_bounds, max_pos, max_rot, found_with_callback, n,
              static_cast<double>(callback_calls) / n);
  std::fflush(stdout);
  EXPECT_GE(found, dof == 6 ? n : n * 9 / 10);
  EXPECT_EQ(valid_bounds, found);
  EXPECT_LT(max_pos, 1e-6);
  EXPECT_LT(max_rot, 1e-6);

#ifdef UFCA_IK_TEST_CARTESIAN
  // the same paths with the numerical KDL plugin of MoveIt as a reference (it follows the seed by construction)
  const PathStats mine = cartesianPaths(loaded);
  const LoadedRobot with_kdl = loadRobot(robot, "kdl_kinematics_plugin/KDLKinematicsPlugin", {});
  ASSERT_TRUE(with_kdl.model && with_kdl.jmg && with_kdl.jmg->getSolverInstance());
  const PathStats kdl = cartesianPaths(with_kdl);
  for (const auto& entry : { std::make_pair("this plugin", mine), std::make_pair("KDL plugin ", kdl) })
    std::printf("[stats] integration %s: computeCartesianPath, 5 cm in a random direction from a random state, %s: "
                "complete=%d/%d mean fraction=%.3f, in the complete paths: %zu waypoints, largest joint step between "
                "waypoints=%.3f rad\n",
                robot.c_str(), entry.first, entry.second.complete, entry.second.paths, entry.second.mean_fraction,
                entry.second.waypoints, entry.second.largest_step);
  std::fflush(stdout);
  // Six axes: the plugin follows the solution next to the seed, as the numerical solver does.
  // Seven axes: no assertion, because the result depends on the parameters under test (redundant joint,
  // seed_continuation); the numbers are printed for the record.
  if (dof == 6)
  {
    EXPECT_GE(mine.complete, kdl.complete * 9 / 10);
  }

  // the global use: random reachable poses from random seeds, with the timeout of common MoveIt configurations
  // (5 ms) and with a long one
  for (const double timeout : { 0.005, 0.05 })
  {
    const RandomPoseStats a = randomPoses(loaded, timeout);
    const RandomPoseStats b = randomPoses(with_kdl, timeout);
    for (const auto& entry : { std::make_pair("this plugin", a), std::make_pair("KDL plugin ", b) })
      std::printf("[stats] integration %s: setFromIK, random reachable poses from random seeds, timeout %.0f ms, %s: "
                  "found=%d/%d median=%.1f us 95th percentile=%.1f us max=%.1f us max_pos=%.2e m max_rot=%.2e rad\n",
                  robot.c_str(), 1e3 * timeout, entry.first, entry.second.found, entry.second.n, entry.second.median_us,
                  entry.second.p95_us, entry.second.max_us, entry.second.max_pos, entry.second.max_rot);
    std::fflush(stdout);
    if (dof == 6)
    {
      EXPECT_EQ(a.found, a.n);  // every pose is reachable inside the limits
    }
  }
#endif
}
}  // namespace

TEST(MoveItIntegration, SixAxisCrx5ia)
{
  // These benchmarks require every generated pose to remain reachable, even on a singular branch.
  runRobot("crx5ia", { rclcpp::Parameter("robot_description_kinematics.arm.include_near_singular", true) }, 6);
}

TEST(MoveItIntegration, SixAxisUr3e)
{
  runRobot("ur3e", { rclcpp::Parameter("robot_description_kinematics.arm.include_near_singular", true) }, 6);
}

TEST(MoveItIntegration, SevenAxisFr3DefaultRedundantJoint)
{
  runRobot("fr3", {}, 7);
}

TEST(MoveItIntegration, SevenAxisFr3RedundantJointFromKinematicsYaml)
{
  runRobot("fr3", { rclcpp::Parameter("robot_description_kinematics.arm.redundant_joint", "joint7") }, 7);
}

TEST(MoveItIntegration, SevenAxisFr3WithoutSeedContinuation)
{
  runRobot("fr3", { rclcpp::Parameter("robot_description_kinematics.arm.seed_continuation", false) }, 7);
}

int main(int argc, char** argv)
{
  rclcpp::init(argc, argv);
  testing::InitGoogleTest(&argc, argv);
  const int result = RUN_ALL_TESTS();
  rclcpp::shutdown();
  return result;
}
