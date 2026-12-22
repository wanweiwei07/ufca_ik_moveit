// Tests of ufca_ik_kinematics_plugin::UfcaIKKinematicsPlugin on robot models built from URDF text.
// Target poses come from moveit::core::RobotState, not from the forward kinematics of the plugin.
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <thread>

#include <Eigen/SVD>
#include <gtest/gtest.h>
#include <pluginlib/class_loader.hpp>
#include <rclcpp/rclcpp.hpp>

#include <ufca_ik_kinematics_plugin/ufca_ik_kinematics_plugin.hpp>

#include "test_common.hpp"

using namespace test_common;
using ufca_ik_kinematics_plugin::UfcaIKKinematicsPlugin;
using ErrorCodes = moveit_msgs::msg::MoveItErrorCodes;

namespace
{
const std::string ROBOTS_DIR = UFCA_IK_TEST_ROBOTS_DIR;
// random joint vectors per robot in the sweep; the environment variable UFCA_IK_TEST_SAMPLES gives a larger run
const int SAMPLES = std::getenv("UFCA_IK_TEST_SAMPLES") ? std::max(1, std::atoi(std::getenv("UFCA_IK_TEST_SAMPLES"))) : 400;
const double POSE_TOL_POS = 1e-6;  // m
const double POSE_TOL_ROT = 1e-6;  // rad
const double MATCH_TOL = 1e-5;     // rad: the generating joint vector must be among the solutions

rclcpp::Node::SharedPtr g_node;

rclcpp::Node::SharedPtr makeNode(const std::string& name, const std::vector<rclcpp::Parameter>& overrides = {})
{
  rclcpp::NodeOptions options;
  options.parameter_overrides(overrides);
  return std::make_shared<rclcpp::Node>(name, options);
}

// Tests that require the generating configuration even if it is near singular.
rclcpp::Node::SharedPtr allBranchesNode()
{
  return makeNode("ufca_ik_all_branches",
                  { rclcpp::Parameter("robot_description_kinematics.arm.include_near_singular", true) });
}

double secondsSince(const std::chrono::steady_clock::time_point& t0)
{
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

bool initPlugin(UfcaIKKinematicsPlugin& plugin, const TestRobot& r, const rclcpp::Node::SharedPtr& node = g_node,
                double search_discretization = 0.1)
{
  return plugin.initialize(node, *r.model, "arm", r.base, { r.tip }, search_discretization);
}

// A serial chain with pseudo-random geometry: joint axes in general directions, origins with rotations.
//   types[i]: 'r' revolute (limits -2.9 .. 2.9), 'c' continuous, 'p' prismatic, 'w' revolute with limits -7 .. 7,
//             'm' revolute that mimics joint j1
//   fixed_after: index of a joint after which a fixed joint with an offset is inserted (-1: none)
// Links: base, l1 .. ln (child of joint i), f<i> (fixed link after joint i), flange and tcp behind two fixed joints.
std::string syntheticUrdf(const std::string& types, int fixed_after = -1, const std::string& extra = "",
                          unsigned seed = 7)
{
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  std::ostringstream s;
  s.precision(17);
  s << "<?xml version=\"1.0\"?><robot name=\"synthetic\"><link name=\"world_link\"/><link name=\"base\"/>";
  s << "<joint name=\"world_to_base\" type=\"fixed\"><parent link=\"world_link\"/><child link=\"base\"/>"
       "<origin xyz=\"0.1 -0.2 0.3\" rpy=\"0.3 -0.2 0.5\"/></joint>";
  std::string parent = "base";
  for (std::size_t i = 0; i < types.size(); ++i)
  {
    const std::string n = std::to_string(i + 1);
    const char t = types[i];
    s << "<link name=\"l" << n << "\"/><joint name=\"j" << n << "\" type=\""
      << (t == 'c' ? "continuous" : t == 'p' ? "prismatic" : "revolute") << "\"><parent link=\"" << parent
      << "\"/><child link=\"l" << n << "\"/><origin xyz=\"" << 0.15 * u(rng) << " " << 0.15 * u(rng) << " "
      << 0.12 + 0.1 * u(rng) << "\" rpy=\"" << 1.2 * u(rng) << " " << 1.2 * u(rng) << " " << 1.2 * u(rng) << "\"/>";
    double ax = u(rng), ay = u(rng), az = u(rng);  // not normalized, not along a coordinate axis
    if (std::fabs(ax) + std::fabs(ay) + std::fabs(az) < 0.3)
      az = 1.0;
    s << "<axis xyz=\"" << ax << " " << ay << " " << az << "\"/>";
    if (t == 'r' || t == 'm')
      s << "<limit lower=\"-2.9\" upper=\"2.9\" effort=\"1\" velocity=\"1\"/>";
    if (t == 'w')
      s << "<limit lower=\"-7\" upper=\"7\" effort=\"1\" velocity=\"1\"/>";
    if (t == 'p')
      s << "<limit lower=\"-0.2\" upper=\"0.2\" effort=\"1\" velocity=\"1\"/>";
    if (t == 'm')
      s << "<mimic joint=\"j1\" multiplier=\"1.0\" offset=\"0.0\"/>";
    s << "</joint>";
    parent = "l" + n;
    if (static_cast<int>(i) == fixed_after)
    {
      s << "<link name=\"f" << n << "\"/><joint name=\"fixed" << n << "\" type=\"fixed\"><parent link=\"" << parent
        << "\"/><child link=\"f" << n << "\"/><origin xyz=\"0.07 -0.04 0.09\" rpy=\"0.4 0.3 -0.6\"/></joint>";
      parent = "f" + n;
    }
  }
  s << "<link name=\"flange\"/><joint name=\"to_flange\" type=\"fixed\"><parent link=\"" << parent
    << "\"/><child link=\"flange\"/><origin xyz=\"0 0 0.05\" rpy=\"0 0 0.7\"/></joint>";
  s << "<link name=\"tcp\"/><joint name=\"to_tcp\" type=\"fixed\"><parent link=\"flange\"/><child link=\"tcp\"/>"
       "<origin xyz=\"0.01 0.02 0.1\" rpy=\"0.3 0.2 0.1\"/></joint>";
  s << extra << "</robot>";
  return s.str();
}

TestRobot syntheticRobot(const std::string& types, int fixed_after = -1, const std::string& base = "base",
                         const std::string& tip = "tcp")
{
  // the group is always the chain base .. tcp; base and tip are the frames given to the plugin
  TestRobot r = makeRobot(syntheticUrdf(types, fixed_after), chainSrdf("synthetic", "base", "tcp"), base, tip);
  return r;
}

// A robot of test/robots by its name, or a generated one: "synthetic:<types>" (see syntheticUrdf).
TestRobot namedRobot(const std::string& name)
{
  const std::string prefix = "synthetic:";
  if (name.compare(0, prefix.size(), prefix) == 0)
    return syntheticRobot(name.substr(prefix.size()));
  return loadRobotFile(ROBOTS_DIR + "/" + name + ".urdf");
}

struct SweepStats
{
  int samples = 0, single_fail = 0, multi_fail = 0, missing = 0, outside = 0, not_closest = 0;
  double max_pos_single = 0, max_rot_single = 0, max_pos_multi = 0, max_rot_multi = 0, worst_match = 0;
  double sum_solutions = 0;
  std::size_t max_solutions = 0;
  std::vector<double> t_single, t_multi;
};
}  // namespace

// ------------------------------------------------------------------------------------------------ the sweep
class RobotSweep : public testing::TestWithParam<std::string>
{
};

TEST_P(RobotSweep, SingleMultiSeedTiming)
{
  const TestRobot r = namedRobot(GetParam());
  ASSERT_TRUE(r.model) << "the URDF file does not parse";
  ASSERT_TRUE(r.jmg);
  UfcaIKKinematicsPlugin plugin;
  ASSERT_TRUE(initPlugin(plugin, r, r.lower.size() == 6 ? allBranchesNode() : g_node));
  ASSERT_EQ(plugin.getJointNames(), r.jmg->getActiveJointModelNames());
  const std::size_t dim = plugin.getDimension();
  std::vector<unsigned int> redundant;
  plugin.getRedundantJoints(redundant);
  ASSERT_EQ(redundant.size(), dim == 7 ? 1u : 0u);

  std::mt19937_64 rng(20261212);
  SweepStats st;
  kinematics::KinematicsQueryOptions options;  // NO_DISCRETIZATION
  for (int i = 0; i < SAMPLES; ++i)
  {
    const std::vector<double> q = randomJoints(r, rng);
    const Eigen::Isometry3d target = statePose(r, q);
    const geometry_msgs::msg::Pose pose = toPose(target);
    std::vector<double> seed = randomJoints(r, rng);
    if (dim == 7)
      seed[redundant[0]] = q[redundant[0]];  // the redundant joint is held at its seed value in these two calls
    ++st.samples;

    // (a) the single-solution call
    std::vector<double> sol;
    ErrorCodes ec;
    auto t0 = std::chrono::steady_clock::now();
    const bool ok = plugin.getPositionIK(pose, seed, sol, ec);
    st.t_single.push_back(secondsSince(t0));
    if (!ok || ec.val != ErrorCodes::SUCCESS)
    {
      ++st.single_fail;
      continue;
    }
    if (!insideLimits(r, sol))
      ++st.outside;
    const Eigen::Isometry3d fk = statePose(r, sol);
    st.max_pos_single = std::max(st.max_pos_single, positionError(fk, target));
    st.max_rot_single = std::max(st.max_rot_single, rotationError(fk, target));

    // (b) the multi-solution call
    std::vector<std::vector<double>> sols;
    kinematics::KinematicsResult result;
    t0 = std::chrono::steady_clock::now();
    const bool ok_multi = plugin.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ pose }, seed, sols, result, options);
    st.t_multi.push_back(secondsSince(t0));
    if (!ok_multi || result.kinematic_error != kinematics::KinematicErrors::OK || sols.empty())
    {
      ++st.multi_fail;
      continue;
    }
    st.sum_solutions += static_cast<double>(sols.size());
    st.max_solutions = std::max(st.max_solutions, sols.size());
    double match = 1e9, closest = 1e9;
    for (const std::vector<double>& s : sols)
    {
      if (!insideLimits(r, s))
        ++st.outside;
      const Eigen::Isometry3d fk_s = statePose(r, s);
      st.max_pos_multi = std::max(st.max_pos_multi, positionError(fk_s, target));
      st.max_rot_multi = std::max(st.max_rot_multi, rotationError(fk_s, target));
      match = std::min(match, jointDifference(r, s, q));
      closest = std::min(closest, seedDistance(r, s, seed));
    }
    st.worst_match = std::max(st.worst_match, match);
    if (match > MATCH_TOL)
    {
      // details of the case: what the solver says, and how close the configuration is to a singular one
      // (smallest singular value of the Jacobian of the six solved joints)
      if (++st.missing <= 5)
      {
        std::vector<std::vector<double>> raw;
        bool regular = true;
        plugin.solveAllNoLimits(target, dim == 7 ? q[redundant[0]] : 0.0, raw, &regular);
        moveit::core::RobotState state(r.model);
        state.setToDefaultValues();
        state.setJointGroupPositions(r.jmg, q);
        state.update();
        Eigen::MatrixXd jacobian = state.getJacobian(r.jmg);
        if (dim == 7)
        {
          Eigen::MatrixXd six(6, 6);
          for (int col = 0, k = 0; col < 7; ++col)
            if (col != static_cast<int>(redundant[0]))
              six.col(k++) = jacobian.col(col);
          jacobian = six;
        }
        const Eigen::VectorXd sv = Eigen::JacobiSVD<Eigen::MatrixXd>(jacobian).singularValues();
        std::printf("[stats] %-16s generating vector not within %.0e rad of a solution: sample %d, nearest solution at "
                    "%.3e rad, %zu solutions inside the limits, solver: %zu solutions, regular=%d, singular values of "
                    "the Jacobian: largest %.3e, smallest %.3e\n",
                    GetParam().c_str(), MATCH_TOL, i, match, sols.size(), raw.size(), regular ? 1 : 0, sv(0), sv(5));
        std::printf("[stats] %-16s   its joint vector:", GetParam().c_str());
        for (double v : q)
          std::printf(" %.17g", v);
        std::printf("\n");
      }
    }

    // (c) the single solution is the one closest to the seed among the returned set
    if (seedDistance(r, sol, seed) > closest + 1e-9 || jointDifference(r, sol, sols.front()) > 1e-9)
      ++st.not_closest;
  }

  std::printf("[stats] %-16s dof=%zu samples=%d | single: fail=%d max_pos=%.3e m max_rot=%.3e rad median=%.1f us | "
              "multi: fail=%d missing_generating=%d worst_match=%.3e rad max_pos=%.3e m max_rot=%.3e rad "
              "mean_solutions=%.2f max_solutions=%zu median=%.1f us | outside_limits=%d not_closest_to_seed=%d\n",
              GetParam().c_str(), dim, st.samples, st.single_fail, st.max_pos_single, st.max_rot_single,
              1e6 * median(st.t_single), st.multi_fail, st.missing, st.worst_match, st.max_pos_multi, st.max_rot_multi,
              st.sum_solutions / std::max(1, st.samples - st.single_fail - st.multi_fail), st.max_solutions,
              1e6 * median(st.t_multi), st.outside, st.not_closest);
  std::fflush(stdout);
  EXPECT_EQ(st.single_fail, 0);
  EXPECT_EQ(st.multi_fail, 0);
  EXPECT_EQ(st.missing, 0);
  EXPECT_EQ(st.outside, 0);
  EXPECT_EQ(st.not_closest, 0);
  EXPECT_LT(st.max_pos_single, POSE_TOL_POS);
  EXPECT_LT(st.max_rot_single, POSE_TOL_ROT);
  EXPECT_LT(st.max_pos_multi, POSE_TOL_POS);
  EXPECT_LT(st.max_rot_multi, POSE_TOL_ROT);
}

INSTANTIATE_TEST_SUITE_P(Robots, RobotSweep,
                         testing::Values("crx5ia", "ur3e", "rs007l", "cobotta", "lite6", "jaco2_j2n6s300", "fr3",
                                         "marvin_m6s", "rizon4", "gen3_7dof",
                                         // generated arms of general geometry: six axes with joints of more than one
                                         // turn and a continuous joint; seven axes whose redundant joint (the third)
                                         // may turn more than one turn
                                         "synthetic:rwcrrw", "synthetic:rrwrrcr"));

// ------------------------------------------------------------------------------------------------ seven axes
class SevenAxis : public testing::TestWithParam<std::string>
{
};

// searchPositionIK from a seed whose redundant value is NOT the generating one: the redundant joint is stepped.
TEST_P(SevenAxis, SearchStepsTheRedundantJoint)
{
  const TestRobot r = namedRobot(GetParam());
  ASSERT_TRUE(r.model);
  UfcaIKKinematicsPlugin plugin;
  ASSERT_TRUE(initPlugin(plugin, r));
  ASSERT_EQ(plugin.getDimension(), 7u);
  std::mt19937_64 rng(77);
  int found = 0, timed_out = 0, none = 0, bad = 0, locked_found = 0;
  double max_pos = 0, max_rot = 0;
  std::vector<double> times;
  const int n = 200;
  for (int i = 0; i < n; ++i)
  {
    const std::vector<double> q = randomJoints(r, rng);
    const Eigen::Isometry3d target = statePose(r, q);
    const std::vector<double> seed = randomJoints(r, rng);
    std::vector<double> sol;
    ErrorCodes ec;
    const auto t0 = std::chrono::steady_clock::now();
    const bool ok = plugin.searchPositionIK(toPose(target), seed, 1.0, sol, ec);
    times.push_back(secondsSince(t0));
    if (ok)
    {
      ++found;
      const Eigen::Isometry3d fk = statePose(r, sol);
      max_pos = std::max(max_pos, positionError(fk, target));
      max_rot = std::max(max_rot, rotationError(fk, target));
      if (!insideLimits(r, sol) || ec.val != ErrorCodes::SUCCESS)
        ++bad;
    }
    else if (ec.val == ErrorCodes::TIMED_OUT)
      ++timed_out;
    else
      ++none;
    // with lock_redundant_joints the redundant joint stays at its seed value
    kinematics::KinematicsQueryOptions locked;
    locked.lock_redundant_joints = true;
    std::vector<unsigned int> redundant;
    plugin.getRedundantJoints(redundant);
    if (plugin.searchPositionIK(toPose(target), seed, 1.0, sol, ec, locked))
    {
      ++locked_found;
      if (std::fabs(sol[redundant[0]] - seed[redundant[0]]) > 1e-9)
        ++bad;
    }
  }
  std::printf("[stats] %-16s search from a random seed: found=%d/%d no_solution=%d timed_out=%d max_pos=%.3e m "
              "max_rot=%.3e rad median=%.1f us max=%.1f ms | with lock_redundant_joints: found=%d/%d\n",
              GetParam().c_str(), found, n, none, timed_out, max_pos, max_rot, 1e6 * median(times),
              1e3 * *std::max_element(times.begin(), times.end()), locked_found, n);
  std::fflush(stdout);
  EXPECT_EQ(bad, 0);
  EXPECT_EQ(timed_out, 0);
  EXPECT_LT(max_pos, POSE_TOL_POS);
  EXPECT_LT(max_rot, POSE_TOL_ROT);
  EXPECT_GE(found, n * 9 / 10);    // the poses are reachable; a step of 0.1 rad can miss a narrow interval
  EXPECT_GE(found, locked_found);  // stepping can only add solutions
}

// The discretization methods of the multi-solution call.
TEST_P(SevenAxis, DiscretizationMethods)
{
  const TestRobot r = namedRobot(GetParam());
  ASSERT_TRUE(r.model);
  UfcaIKKinematicsPlugin plugin;
  ASSERT_TRUE(initPlugin(plugin, r));
  std::vector<unsigned int> redundant;
  plugin.getRedundantJoints(redundant);
  ASSERT_EQ(redundant.size(), 1u);
  const unsigned int h = redundant[0];
  std::mt19937_64 rng(5);
  const std::map<kinematics::DiscretizationMethod, std::string> methods = {
    { kinematics::DiscretizationMethods::NO_DISCRETIZATION, "NO_DISCRETIZATION" },
    { kinematics::DiscretizationMethods::ALL_DISCRETIZED, "ALL_DISCRETIZED" },
    { kinematics::DiscretizationMethods::SOME_DISCRETIZED, "SOME_DISCRETIZED" },
    { kinematics::DiscretizationMethods::ALL_RANDOM_SAMPLED, "ALL_RANDOM_SAMPLED" },
    { kinematics::DiscretizationMethods::SOME_RANDOM_SAMPLED, "SOME_RANDOM_SAMPLED" }
  };
  const int n = 20;
  for (const auto& method : methods)
  {
    double sum = 0, max_pos = 0, max_rot = 0, sum_values = 0;
    int bad = 0;
    std::vector<double> times;
    for (int i = 0; i < n; ++i)
    {
      const std::vector<double> q = randomJoints(r, rng);
      const Eigen::Isometry3d target = statePose(r, q);
      std::vector<double> seed = randomJoints(r, rng);
      seed[h] = q[h];
      kinematics::KinematicsQueryOptions options;
      options.discretization_method = method.first;
      std::vector<std::vector<double>> sols;
      kinematics::KinematicsResult result;
      const auto t0 = std::chrono::steady_clock::now();
      const bool ok = plugin.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ toPose(target) }, seed, sols, result, options);
      times.push_back(secondsSince(t0));
      if (!ok)
      {
        ++bad;  // the generating vector is a solution at the seed value of the redundant joint
        continue;
      }
      sum += static_cast<double>(sols.size());
      std::vector<double> values;
      double previous = -1, match = 1e9;
      for (const std::vector<double>& s : sols)
      {
        const Eigen::Isometry3d fk = statePose(r, s);
        max_pos = std::max(max_pos, positionError(fk, target));
        max_rot = std::max(max_rot, rotationError(fk, target));
        if (!insideLimits(r, s))
          ++bad;
        const double d = seedDistance(r, s, seed);
        if (d < previous - 1e-12)
          ++bad;  // sorted by distance to the seed
        previous = d;
        match = std::min(match, jointDifference(r, s, q));
        if (std::none_of(values.begin(), values.end(), [&](double v) { return std::fabs(v - s[h]) < 1e-9; }))
          values.push_back(s[h]);
        // without discretization the redundant joint keeps its seed angle (up to full turns, if its limits allow them)
        if (method.first == kinematics::DiscretizationMethods::NO_DISCRETIZATION && std::fabs(wrapToPi(s[h] - seed[h])) > 1e-9)
          ++bad;
      }
      if (match > MATCH_TOL)
        ++bad;
      sum_values += static_cast<double>(values.size());
    }
    std::printf("[stats] %-16s %-20s mean_solutions=%.1f mean_values_of_redundant_joint_with_solutions=%.1f "
                "max_pos=%.3e m max_rot=%.3e rad median=%.2f ms\n",
                GetParam().c_str(), method.second.c_str(), sum / n, sum_values / n, max_pos, max_rot,
                1e3 * median(times));
    EXPECT_EQ(bad, 0) << method.second;
    EXPECT_LT(max_pos, POSE_TOL_POS);
    EXPECT_LT(max_rot, POSE_TOL_ROT);
  }
  std::fflush(stdout);
  kinematics::KinematicsQueryOptions options;
  options.discretization_method = static_cast<kinematics::DiscretizationMethod>(7);  // not one of the five methods
  std::vector<std::vector<double>> sols;
  kinematics::KinematicsResult result;
  const std::vector<double> q = randomJoints(r, rng);
  EXPECT_FALSE(plugin.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ toPose(statePose(r, q)) }, q, sols, result, options));
  EXPECT_EQ(result.kinematic_error, kinematics::KinematicErrors::UNSUPORTED_DISCRETIZATION_REQUESTED);
}

INSTANTIATE_TEST_SUITE_P(Robots, SevenAxis,
                         testing::Values("fr3", "marvin_m6s", "rizon4", "gen3_7dof", "synthetic:rrwrrcr"));

// Parameter seed_continuation (default true): with a seed next to a solution the search returns a solution next to
// the seed, and the redundant joint may move with the others.  Compared with the parameter set to false on the same
// queries ("standard": the redundant joint keeps its seed angle as long as a solution exists there).
TEST_P(SevenAxis, SeedContinuation)
{
  const TestRobot r = namedRobot(GetParam());
  ASSERT_TRUE(r.model);
  UfcaIKKinematicsPlugin standard, continuation;
  const auto node_off = makeNode("ufca_ik_test_param_no_continuation",
                                 { rclcpp::Parameter("robot_description_kinematics.arm.seed_continuation", false) });
  ASSERT_TRUE(initPlugin(standard, r, node_off));
  ASSERT_TRUE(initPlugin(continuation, r));  // the default
  std::vector<unsigned int> redundant;
  continuation.getRedundantJoints(redundant);
  const unsigned int h = redundant[0];
  std::mt19937_64 rng(21);
  std::uniform_real_distribution<double> off(-0.02, 0.02);
  struct Stats
  {
    int found = 0, bad = 0, far = 0, random_found = 0, moved = 0;
    double sum_distance = 0, max_distance = 0;
    std::vector<double> t_near, t_random;
  } st[2];
  const int n = 300;
  for (int i = 0; i < n; ++i)
  {
    const std::vector<double> q = randomJoints(r, rng);
    const Eigen::Isometry3d target = statePose(r, q);
    std::vector<double> seed = q;  // up to 0.02 rad off the solution q in every joint, the redundant one included
    for (std::size_t j = 0; j < seed.size(); ++j)
      seed[j] = std::min(std::max(seed[j] + off(rng), r.lower[j]), r.upper[j]);
    const std::vector<double> random_seed = randomJoints(r, rng);
    for (int k = 0; k < 2; ++k)
    {
      const UfcaIKKinematicsPlugin& plugin = k == 0 ? standard : continuation;
      std::vector<double> sol;
      ErrorCodes ec;
      auto t0 = std::chrono::steady_clock::now();
      const bool ok = plugin.searchPositionIK(toPose(target), seed, 1.0, sol, ec);
      st[k].t_near.push_back(secondsSince(t0));
      if (ok)
      {
        ++st[k].found;
        if (!insideLimits(r, sol) || positionError(statePose(r, sol), target) > POSE_TOL_POS ||
            rotationError(statePose(r, sol), target) > POSE_TOL_ROT)
          ++st[k].bad;
        const double d = jointDifference(r, sol, seed);
        st[k].sum_distance += d;
        st[k].max_distance = std::max(st[k].max_distance, d);
        st[k].far += d > 0.1 ? 1 : 0;
        st[k].moved += std::fabs(r.bounded[h] ? sol[h] - seed[h] : wrapToPi(sol[h] - seed[h])) > 1e-9 ? 1 : 0;
      }
      t0 = std::chrono::steady_clock::now();
      if (plugin.searchPositionIK(toPose(target), random_seed, 1.0, sol, ec))
      {
        ++st[k].random_found;
        if (!insideLimits(r, sol) || positionError(statePose(r, sol), target) > POSE_TOL_POS ||
            rotationError(statePose(r, sol), target) > POSE_TOL_ROT)
          ++st[k].bad;
      }
      st[k].t_random.push_back(secondsSince(t0));
    }
  }
  for (int k = 0; k < 2; ++k)
    std::printf("[stats] %-16s seed_continuation=%s | seed within 0.02 rad of a solution: found=%d/%d, largest joint "
                "difference seed-solution: mean=%.4f max=%.3f rad, above 0.1 rad: %d, redundant joint moved in %d, "
                "median=%.1f us | random seed: found=%d/%d median=%.1f us\n",
                GetParam().c_str(), k == 0 ? "false" : "true ", st[k].found, n, st[k].sum_distance / std::max(1, st[k].found),
                st[k].max_distance, st[k].far, st[k].moved, 1e6 * median(st[k].t_near), st[k].random_found, n,
                1e6 * median(st[k].t_random));
  std::fflush(stdout);
  EXPECT_EQ(st[0].bad, 0);
  EXPECT_EQ(st[1].bad, 0);
  EXPECT_EQ(st[1].found, n);
  EXPECT_GE(st[1].random_found, st[0].random_found);
  EXPECT_LE(st[1].far, st[0].far);  // not more jumps away from the seed than without the parameter
  // with lock_redundant_joints the parameter has no effect: the redundant joint keeps its seed angle
  kinematics::KinematicsQueryOptions locked;
  locked.lock_redundant_joints = true;
  const std::vector<double> q = randomJoints(r, rng);
  std::vector<double> sol;
  ErrorCodes ec;
  ASSERT_TRUE(continuation.searchPositionIK(toPose(statePose(r, q)), q, 1.0, sol, ec, locked));
  EXPECT_NEAR(sol[h], q[h], 1e-12);
}

// The solver of a thread starts with the counts that initialize() made (ufcaik_init_like) and keeps what its own
// solves count while the angle of the held joint changes (ufcaik_relink).  The counts decide which set of retained
// joints is tried first.  The solutions must be those of a solver without counts (ufcaik_init), also at special
// angles of the held joint, at which other sets of retained joints can be the regular ones.
TEST_P(SevenAxis, SolverCountsDoNotChangeTheSolutions)
{
  const TestRobot r = namedRobot(GetParam());
  ASSERT_TRUE(r.model);
  for (unsigned int h = 0; h < 7; ++h)  // every joint as the held joint
  {
    UfcaIKKinematicsPlugin plugin;
    ASSERT_TRUE(initPlugin(plugin, r));
    ASSERT_TRUE(plugin.setRedundantJoints(std::vector<unsigned int>{ h }));
    std::mt19937_64 rng(500 + h);
    const double special[] = { 0.0, 1.5707963267948966, -1.5707963267948966, 3.141592653589793, r.lower[h], r.upper[h] };
    int compared = 0, different = 0, degenerate = 0, different_degenerate = 0, missing_generating = 0;
    std::size_t solutions = 0;
    std::vector<double> t_kept, t_fresh;
    const int n = 150;
    for (int i = 0; i < n; ++i)
    {
      std::vector<double> q = randomJoints(r, rng);
      const bool is_special = i % 3 == 2;  // every third target has a special angle of the held joint
      if (is_special)
      {
        const double v = special[(i / 3) % 6];
        if (!r.bounded[h] || (v >= r.lower[h] && v <= r.upper[h]))
          q[h] = v;
      }
      const Eigen::Isometry3d target = statePose(r, q);
      std::vector<std::vector<double>> kept, fresh;
      bool regular_kept = false, regular_fresh = false;
      auto t0 = std::chrono::steady_clock::now();
      plugin.solveAllNoLimits(target, q[h], kept, &regular_kept, false);
      const double seconds_kept = secondsSince(t0);
      t0 = std::chrono::steady_clock::now();
      plugin.solveAllNoLimits(target, q[h], fresh, &regular_fresh, true);
      const double seconds_fresh = secondsSince(t0);
      if (!is_special)  // a special angle repeats, and the thread keeps the solver that it prepared last
      {
        t_kept.push_back(seconds_kept);
        t_fresh.push_back(seconds_fresh);
      }
      // the same set of solutions: every solution of one solver is among those of the other
      bool same = kept.size() == fresh.size();
      for (const std::vector<double>& a : kept)
      {
        bool found = false;
        for (const std::vector<double>& b : fresh)
        {
          double worst = 0;
          for (std::size_t j = 0; j < a.size(); ++j)
            worst = std::max(worst, std::fabs(wrapToPi(a[j] - b[j])));
          found = found || worst < 1e-6;
        }
        same = same && found;
      }
      bool generating = false;
      for (const std::vector<double>& a : kept)
      {
        double worst = 0;
        for (std::size_t j = 0; j < a.size(); ++j)
          worst = std::max(worst, std::fabs(wrapToPi(a[j] - q[j])));
        generating = generating || worst < 1e-5;
      }
      if (regular_kept && regular_fresh)
      {
        ++compared;
        solutions += fresh.size();
        different += same ? 0 : 1;
        missing_generating += generating ? 0 : 1;
      }
      else
      {
        ++degenerate;
        different_degenerate += same ? 0 : 1;
      }
    }
    std::printf("[stats] %-16s held joint %u: regular targets=%d with %zu solutions, different sets=%d, generating vector "
                "missing=%d | degenerate targets=%d, different sets=%d | preparation and query, median: solver of "
                "the thread %.1f us, solver without counts %.1f us\n",
                GetParam().c_str(), h + 1, compared, solutions, different, missing_generating, degenerate,
                different_degenerate, 1e6 * median(t_kept), 1e6 * median(t_fresh));
    std::fflush(stdout);
    EXPECT_EQ(different, 0);
    EXPECT_EQ(missing_generating, 0);
    // An arm with a spherical shoulder and a spherical wrist whose elbow is held has a continuum of solutions or
    // none for every target: then all targets are reported as degenerate by both solvers.
    EXPECT_TRUE(compared > n / 2 || degenerate == n);
  }
}

// The redundant joint: default, parameter of the plugin, setRedundantJoints.
TEST(RedundantJoint, DefaultParameterAndSetter)
{
  const TestRobot r = loadRobotFile(ROBOTS_DIR + "/fr3.urdf");
  ASSERT_TRUE(r.model);
  std::vector<unsigned int> redundant;
  {
    UfcaIKKinematicsPlugin plugin;
    ASSERT_TRUE(initPlugin(plugin, r));
    plugin.getRedundantJoints(redundant);
    ASSERT_EQ(redundant, std::vector<unsigned int>{ 2 });  // default: the third joint
    EXPECT_DOUBLE_EQ(plugin.getSearchDiscretization(2), 0.1);
  }
  {
    UfcaIKKinematicsPlugin plugin;  // without a node the defaults are used
    ASSERT_TRUE(plugin.initialize(nullptr, *r.model, "arm", r.base, { r.tip }, 0.05));
    plugin.getRedundantJoints(redundant);
    EXPECT_EQ(redundant, std::vector<unsigned int>{ 2 });
    EXPECT_DOUBLE_EQ(plugin.getSearchDiscretization(2), 0.05);
  }
  {
    const auto node = makeNode("ufca_ik_test_param_joint7",
                               { rclcpp::Parameter("robot_description_kinematics.arm.redundant_joint", "joint7") });
    UfcaIKKinematicsPlugin plugin;
    ASSERT_TRUE(initPlugin(plugin, r, node, 0.2));
    plugin.getRedundantJoints(redundant);
    ASSERT_EQ(redundant, std::vector<unsigned int>{ 6 });
    EXPECT_DOUBLE_EQ(plugin.getSearchDiscretization(6), 0.2);

    // the solutions keep joint7 at its seed value
    std::mt19937_64 rng(3);
    const std::vector<double> q = randomJoints(r, rng);
    std::vector<double> seed = randomJoints(r, rng), sol;
    seed[6] = q[6];
    ErrorCodes ec;
    ASSERT_TRUE(plugin.getPositionIK(toPose(statePose(r, q)), seed, sol, ec));
    EXPECT_NEAR(sol[6], q[6], 1e-12);
    EXPECT_LT(positionError(statePose(r, sol), statePose(r, q)), POSE_TOL_POS);

    // setRedundantJoints: exactly one joint; the step in use is kept
    EXPECT_FALSE(plugin.setRedundantJoints(std::vector<unsigned int>{}));
    EXPECT_FALSE(plugin.setRedundantJoints(std::vector<unsigned int>{ 0, 1 }));
    EXPECT_FALSE(plugin.setRedundantJoints(std::vector<unsigned int>{ 7 }));
    EXPECT_TRUE(plugin.setRedundantJoints(std::vector<unsigned int>{ 0 }));
    plugin.getRedundantJoints(redundant);
    EXPECT_EQ(redundant, std::vector<unsigned int>{ 0 });
    EXPECT_DOUBLE_EQ(plugin.getSearchDiscretization(0), 0.2);
    EXPECT_TRUE(plugin.setRedundantJoints(std::vector<std::string>{ "joint5" }));  // by name (base class)
    plugin.getRedundantJoints(redundant);
    EXPECT_EQ(redundant, std::vector<unsigned int>{ 4 });
    seed = randomJoints(r, rng);
    seed[4] = q[4];
    ASSERT_TRUE(plugin.getPositionIK(toPose(statePose(r, q)), seed, sol, ec));
    EXPECT_NEAR(sol[4], q[4], 1e-12);
    EXPECT_LT(positionError(statePose(r, sol), statePose(r, q)), POSE_TOL_POS);
  }
  {
    const auto node = makeNode("ufca_ik_test_param_unknown",
                               { rclcpp::Parameter("robot_description_kinematics.arm.redundant_joint", "no_such_joint") });
    UfcaIKKinematicsPlugin plugin;
    EXPECT_FALSE(initPlugin(plugin, r, node));
  }
  {
    const TestRobot six = loadRobotFile(ROBOTS_DIR + "/crx5ia.urdf");
    ASSERT_TRUE(six.model);
    UfcaIKKinematicsPlugin plugin;
    EXPECT_FALSE(plugin.setRedundantJoints(std::vector<unsigned int>{}));  // before initialize
    ASSERT_TRUE(initPlugin(plugin, six));
    EXPECT_TRUE(plugin.setRedundantJoints(std::vector<unsigned int>{}));
    EXPECT_FALSE(plugin.setRedundantJoints(std::vector<unsigned int>{ 2 }));
  }
}

// ------------------------------------------------------------------------------------------------ six axes
// consistency limits, and the order in which the callback sees the candidates
TEST(Search, ConsistencyLimitsAndCallbackOrder)
{
  for (const std::string name : { "crx5ia", "ur3e", "rs007l" })
  {
    const TestRobot r = loadRobotFile(ROBOTS_DIR + "/" + name + ".urdf");
    ASSERT_TRUE(r.model);
    UfcaIKKinematicsPlugin plugin;
    ASSERT_TRUE(initPlugin(plugin, r, allBranchesNode()));
    const kinematics::KinematicsBase& base = plugin;
    std::mt19937_64 rng(11);
    std::uniform_real_distribution<double> small(-0.04, 0.04);
    int order_errors = 0, consistency_errors = 0, accepted_errors = 0, reject_errors = 0;
    double sum_candidates = 0;
    const int n = 200;
    for (int i = 0; i < n; ++i)
    {
      const std::vector<double> q = randomJoints(r, rng);
      const Eigen::Isometry3d target = statePose(r, q);
      const geometry_msgs::msg::Pose pose = toPose(target);
      ErrorCodes ec;
      std::vector<double> sol;

      // seed close to q, consistency limit 0.05: a solution within 0.05 rad of the seed in every joint exists (q)
      std::vector<double> near = q;
      for (std::size_t j = 0; j < near.size(); ++j)
        near[j] = std::min(std::max(near[j] + small(rng), r.lower[j]), r.upper[j]);
      const std::vector<double> limits(q.size(), 0.05);
      if (!plugin.searchPositionIK(pose, near, 0.5, limits, sol, ec) || !insideLimits(r, sol) ||
          positionError(statePose(r, sol), target) > POSE_TOL_POS || rotationError(statePose(r, sol), target) > POSE_TOL_ROT)
        ++consistency_errors;
      else
        for (std::size_t j = 0; j < sol.size(); ++j)
          if (std::fabs(sol[j] - near[j]) > 0.05 + 1e-12)
            ++consistency_errors;
      // a seed far from every solution in joint 2 and a narrow limit: no solution
      std::vector<std::vector<double>> all;
      kinematics::KinematicsResult result;
      ASSERT_TRUE(plugin.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ pose }, q, all, result, kinematics::KinematicsQueryOptions()));
      std::vector<double> far = randomJoints(r, rng);
      double nearest = 1e9;
      for (const std::vector<double>& s : all)
        nearest = std::min(nearest, std::fabs(s[1] - far[1]));
      if (nearest > 0.02)
      {
        std::vector<double> narrow(q.size(), 100.0);
        narrow[1] = 0.01;
        if (plugin.searchPositionIK(pose, far, 0.5, narrow, sol, ec) || ec.val != ErrorCodes::NO_IK_SOLUTION)
          ++consistency_errors;
      }

      // callback: sees the candidates in order of distance to the seed; rejects the first two
      const std::vector<double> seed = randomJoints(r, rng);
      std::vector<std::vector<double>> seen;
      const kinematics::KinematicsBase::IKCallbackFn reject_two = [&](const geometry_msgs::msg::Pose&,
                                                                    const std::vector<double>& candidate, ErrorCodes& code) {
        seen.push_back(candidate);
        code.val = seen.size() > 2 ? ErrorCodes::SUCCESS : ErrorCodes::NO_IK_SOLUTION;
      };
      const bool ok = plugin.searchPositionIK(pose, seed, 0.5, sol, reject_two, ec);
      for (std::size_t k = 1; k < seen.size(); ++k)
        if (seedDistance(r, seen[k], seed) < seedDistance(r, seen[k - 1], seed) - 1e-12)
          ++order_errors;
      for (const std::vector<double>& s : seen)
        if (!insideLimits(r, s) || positionError(statePose(r, s), target) > POSE_TOL_POS)
          ++order_errors;
      if (ok && (seen.size() != 3 || sol != seen.back() || ec.val != ErrorCodes::SUCCESS))
        ++accepted_errors;
      if (!ok && (seen.size() > 2 || ec.val != ErrorCodes::NO_IK_SOLUTION))
        ++accepted_errors;

      // callback that rejects everything: every candidate is offered once; through the overload for several
      // poses of the base class (the one that moveit::core::RobotState::setFromIK calls)
      seen.clear();
      const kinematics::KinematicsBase::IKCallbackFn reject_all = [&](const geometry_msgs::msg::Pose&,
                                                                    const std::vector<double>& candidate, ErrorCodes& code) {
        seen.push_back(candidate);
        code.val = ErrorCodes::NO_IK_SOLUTION;
      };
      if (base.searchPositionIK(std::vector<geometry_msgs::msg::Pose>{ pose }, seed, 0.5, std::vector<double>(), sol,
                                reject_all, ec) ||
          ec.val != ErrorCodes::NO_IK_SOLUTION)
        ++reject_errors;
      std::vector<std::vector<double>> raw;
      plugin.solveAllNoLimits(target, 0.0, raw);
      std::size_t expected = 0;  // solutions of the solver that have an equivalent inside the limits
      for (const std::vector<double>& s : raw)
      {
        bool inside = true;
        for (std::size_t j = 0; j < s.size(); ++j)
        {
          bool any = false;
          for (int k = -3; k <= 3; ++k)
            any = any || (s[j] + 2 * PI * k >= r.lower[j] - 1e-7 && s[j] + 2 * PI * k <= r.upper[j] + 1e-7);
          inside = inside && any;
        }
        expected += inside ? 1 : 0;
      }
      if (seen.size() != expected)
        ++reject_errors;
      sum_candidates += static_cast<double>(seen.size());
    }
    std::printf("[stats] %-16s search with callback: mean_candidates=%.2f order_errors=%d consistency_errors=%d "
                "accept_errors=%d reject_all_errors=%d (of %d poses)\n",
                name.c_str(), sum_candidates / n, order_errors, consistency_errors, accepted_errors, reject_errors, n);
    std::fflush(stdout);
    EXPECT_EQ(order_errors, 0);
    EXPECT_EQ(consistency_errors, 0);
    EXPECT_EQ(accepted_errors, 0);
    EXPECT_EQ(reject_errors, 0);
  }
}

// Joints that may turn more than one turn: the parameter return_all_turns.
TEST(Turns, ReturnAllTurns)
{
  const TestRobot r = loadRobotFile(ROBOTS_DIR + "/ur3e.urdf");  // every joint -2 pi .. 2 pi
  ASSERT_TRUE(r.model);
  UfcaIKKinematicsPlugin all_turns, one_turn;
  ASSERT_TRUE(initPlugin(all_turns, r, allBranchesNode()));
  const auto node = makeNode("ufca_ik_test_param_turns",
                             { rclcpp::Parameter("robot_description_kinematics.arm.return_all_turns", false),
                               rclcpp::Parameter("robot_description_kinematics.arm.include_near_singular", true) });
  ASSERT_TRUE(initPlugin(one_turn, r, node));
  std::mt19937_64 rng(42);
  int errors = 0;
  double sum_all = 0, sum_one = 0, sum_raw = 0;
  const int n = 100;
  for (int i = 0; i < n; ++i)
  {
    const std::vector<double> q = randomJoints(r, rng), seed = randomJoints(r, rng);
    const Eigen::Isometry3d target = statePose(r, q);
    std::vector<std::vector<double>> raw, a, b;
    kinematics::KinematicsResult result;
    all_turns.solveAllNoLimits(target, 0.0, raw);
    ASSERT_TRUE(all_turns.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ toPose(target) }, seed, a, result, kinematics::KinematicsQueryOptions()));
    ASSERT_TRUE(one_turn.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ toPose(target) }, seed, b, result, kinematics::KinematicsQueryOptions()));
    std::size_t expected = 0;  // number of joint vectors inside the limits, counted independently
    for (const std::vector<double>& s : raw)
    {
      std::size_t product = 1;
      for (std::size_t j = 0; j < s.size(); ++j)
      {
        std::size_t count = 0;
        for (int k = -3; k <= 3; ++k)
          count += (s[j] + 2 * PI * k >= r.lower[j] - 1e-7 && s[j] + 2 * PI * k <= r.upper[j] + 1e-7) ? 1 : 0;
        product *= count;
      }
      expected += product;
    }
    if (a.size() != expected || b.size() != raw.size())
      ++errors;
    // one_turn: each solution is the equivalent closest to the seed, joint by joint
    for (const std::vector<double>& s : b)
      for (std::size_t j = 0; j < s.size(); ++j)
        for (int k = -2; k <= 2; ++k)
          if (k != 0 && s[j] + 2 * PI * k >= r.lower[j] && s[j] + 2 * PI * k <= r.upper[j] &&
              std::fabs(s[j] + 2 * PI * k - seed[j]) < std::fabs(s[j] - seed[j]) - 1e-12)
            ++errors;
    sum_all += static_cast<double>(a.size());
    sum_one += static_cast<double>(b.size());
    sum_raw += static_cast<double>(raw.size());
  }
  std::printf("[stats] ur3e             return_all_turns: mean solutions of the solver=%.2f, returned with true=%.1f, "
              "with false=%.2f, errors=%d\n",
              sum_raw / n, sum_all / n, sum_one / n, errors);
  std::fflush(stdout);
  EXPECT_EQ(errors, 0);
}

// ------------------------------------------------------------------------------------------------ chain extraction
// Axes in general directions (not normalized), a fixed joint in the middle, the tip behind two fixed joints,
// continuous joints, a base frame that is not the parent of the first joint.
TEST(ChainExtraction, SyntheticUrdf)
{
  struct Case
  {
    std::string base, tip;
  };
  for (const Case& c : { Case{ "base", "tcp" }, Case{ "world_link", "tcp" }, Case{ "base", "flange" }, Case{ "base", "l6" } })
  {
    const TestRobot r = syntheticRobot("rrcrrc", 2, c.base, c.tip);
    ASSERT_TRUE(r.model);
    UfcaIKKinematicsPlugin plugin;
    ASSERT_TRUE(initPlugin(plugin, r, allBranchesNode())) << c.base << " -> " << c.tip;
    EXPECT_EQ(plugin.getJointNames(), (std::vector<std::string>{ "j1", "j2", "j3", "j4", "j5", "j6" }));
    std::vector<std::string> links = { "l1", "l2", "l3", "f3", "l4", "l5", "l6", "flange", "tcp" };
    if (c.base == "world_link")
      links.insert(links.begin(), "base");
    while (links.back() != c.tip)
      links.pop_back();
    EXPECT_EQ(plugin.getLinkNames(), links);
    EXPECT_EQ(plugin.getBaseFrame(), c.base);
    EXPECT_EQ(plugin.getTipFrame(), c.tip);

    std::mt19937_64 rng(1);
    double max_fk_pos = 0, max_fk_rot = 0, max_ik_pos = 0, max_ik_rot = 0, worst_match = 0;
    int missing = 0;
    std::size_t max_solutions = 0;
    const int n = 300;
    for (int i = 0; i < n; ++i)
    {
      const std::vector<double> q = randomJoints(r, rng);
      // forward kinematics of every link of the chain against RobotState
      std::vector<geometry_msgs::msg::Pose> poses;
      std::vector<std::string> names = links;
      names.push_back(c.base);
      ASSERT_TRUE(plugin.getPositionFK(names, q, poses));
      ASSERT_EQ(poses.size(), names.size());
      for (std::size_t k = 0; k < names.size(); ++k)
      {
        const Eigen::Isometry3d expected = statePose(r, q, c.base, names[k]);
        max_fk_pos = std::max(max_fk_pos, positionError(fromPose(poses[k]), expected));
        max_fk_rot = std::max(max_fk_rot, rotationError(fromPose(poses[k]), expected));
      }
      // inverse kinematics
      const Eigen::Isometry3d target = statePose(r, q, c.base, c.tip);
      std::vector<std::vector<double>> sols;
      kinematics::KinematicsResult result;
      if (!plugin.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ toPose(target) }, q, sols, result, kinematics::KinematicsQueryOptions()))
      {
        ++missing;
        continue;
      }
      max_solutions = std::max(max_solutions, sols.size());
      double match = 1e9;
      for (const std::vector<double>& s : sols)
      {
        const Eigen::Isometry3d fk = statePose(r, s, c.base, c.tip);
        max_ik_pos = std::max(max_ik_pos, positionError(fk, target));
        max_ik_rot = std::max(max_ik_rot, rotationError(fk, target));
        EXPECT_TRUE(insideLimits(r, s));
        match = std::min(match, jointDifference(r, s, q));
      }
      worst_match = std::max(worst_match, match);
      if (match > MATCH_TOL)
        ++missing;
    }
    std::printf("[stats] synthetic %s -> %s: FK of all chain links max_pos=%.3e m max_rot=%.3e rad | IK missing_generating=%d/%d "
                "worst_match=%.3e rad max_pos=%.3e m max_rot=%.3e rad max_solutions=%zu\n",
                c.base.c_str(), c.tip.c_str(), max_fk_pos, max_fk_rot, missing, n, worst_match, max_ik_pos, max_ik_rot,
                max_solutions);
    std::fflush(stdout);
    EXPECT_LT(max_fk_pos, 1e-9);
    EXPECT_LT(max_fk_rot, 1e-9);
    EXPECT_EQ(missing, 0);
    EXPECT_LT(max_ik_pos, POSE_TOL_POS);
    EXPECT_LT(max_ik_rot, POSE_TOL_ROT);

    std::vector<geometry_msgs::msg::Pose> poses;
    EXPECT_FALSE(plugin.getPositionFK({ "no_such_link" }, std::vector<double>(6, 0.0), poses));
    EXPECT_FALSE(plugin.getPositionFK({ c.tip }, std::vector<double>(5, 0.0), poses));
  }
}

// ------------------------------------------------------------------------------------------------ rejected groups
TEST(Rejected, ExcessiveLinkOffsets)
{
  for (const auto* types : { "rrrrrr", "rrrrrrr" })
  {
    std::string urdf = syntheticUrdf(types);
    const std::string offset = "0.01 0.02 0.1";
    const auto pos = urdf.find(offset);
    ASSERT_NE(pos, std::string::npos);
    urdf.replace(pos, offset.size(), "10 20 100");
    const TestRobot r = makeRobot(urdf, chainSrdf("synthetic", "base", "tcp"), "base", "tcp");
    ASSERT_TRUE(r.model);
    UfcaIKKinematicsPlugin plugin;
    EXPECT_FALSE(initPlugin(plugin, r));
    std::vector<double> sol;
    ErrorCodes ec;
    EXPECT_FALSE(plugin.getPositionIK(geometry_msgs::msg::Pose(), std::vector<double>(r.jmg->getVariableCount(), 0.0), sol, ec));
  }
}

TEST(Rejected, UnsupportedGroups)
{
  std::string why;
  {  // a prismatic joint
    const TestRobot r = syntheticRobot("rrprrr");
    ASSERT_TRUE(r.model);
    UfcaIKKinematicsPlugin plugin;
    EXPECT_FALSE(initPlugin(plugin, r));
    EXPECT_FALSE(plugin.supportsGroup(r.jmg, &why));
    EXPECT_NE(why.find("prismatic"), std::string::npos) << why;
    std::printf("[stats] rejected, prismatic joint: %s\n", why.c_str());
    std::vector<double> sol;
    ErrorCodes ec;
    EXPECT_FALSE(plugin.getPositionIK(geometry_msgs::msg::Pose(), std::vector<double>(6, 0.0), sol, ec));  // not initialized
  }
  {  // five joints
    const TestRobot r = syntheticRobot("rrrrr");
    ASSERT_TRUE(r.model);
    UfcaIKKinematicsPlugin plugin;
    EXPECT_FALSE(initPlugin(plugin, r));
    EXPECT_FALSE(plugin.supportsGroup(r.jmg, &why));
    EXPECT_NE(why.find("5 active joints"), std::string::npos) << why;
    std::printf("[stats] rejected, five joints: %s\n", why.c_str());
  }
  {  // eight joints
    const TestRobot r = syntheticRobot("rrrrrrrr");
    ASSERT_TRUE(r.model);
    UfcaIKKinematicsPlugin plugin;
    EXPECT_FALSE(initPlugin(plugin, r));
    EXPECT_FALSE(plugin.supportsGroup(r.jmg, &why));
    EXPECT_NE(why.find("8 active joints"), std::string::npos) << why;
    std::printf("[stats] rejected, eight joints: %s\n", why.c_str());
  }
  {  // a mimic joint
    const TestRobot r = syntheticRobot("rrrmrrr");
    ASSERT_TRUE(r.model);
    UfcaIKKinematicsPlugin plugin;
    EXPECT_FALSE(initPlugin(plugin, r));
    EXPECT_FALSE(plugin.supportsGroup(r.jmg, &why));
    EXPECT_NE(why.find("mimic"), std::string::npos) << why;
    std::printf("[stats] rejected, mimic joint: %s\n", why.c_str());
  }
  {  // a tree: a second branch in the group
    const std::string branch = "<link name=\"b1\"/><joint name=\"jb1\" type=\"revolute\"><parent link=\"l3\"/><child link=\"b1\"/>"
                               "<origin xyz=\"0.1 0 0\" rpy=\"0 0 0\"/><axis xyz=\"0 0 1\"/>"
                               "<limit lower=\"-1\" upper=\"1\" effort=\"1\" velocity=\"1\"/></joint>";
    const TestRobot r = makeRobot(syntheticUrdf("rrrrrr", -1, branch),
                                  chainSrdf("synthetic", "base", "tcp", "<chain base_link=\"base\" tip_link=\"b1\"/>"), "base", "tcp");
    ASSERT_TRUE(r.model);
    ASSERT_TRUE(r.jmg);
    UfcaIKKinematicsPlugin plugin;
    EXPECT_FALSE(initPlugin(plugin, r));
    EXPECT_FALSE(plugin.supportsGroup(r.jmg, &why));
    std::printf("[stats] rejected, tree: %s\n", why.c_str());
  }
  {  // a valid group, but frames that do not fit it
    const TestRobot r = syntheticRobot("rrrrrr");
    ASSERT_TRUE(r.model);
    UfcaIKKinematicsPlugin plugin;
    EXPECT_TRUE(plugin.supportsGroup(r.jmg, &why));
    EXPECT_FALSE(plugin.initialize(g_node, *r.model, "arm", "base", { "tcp", "flange" }, 0.1));  // two tips
    EXPECT_FALSE(plugin.initialize(g_node, *r.model, "arm", "base", { "l5" }, 0.1));             // five joints before the tip
    EXPECT_FALSE(plugin.initialize(g_node, *r.model, "arm", "l1", { "tcp" }, 0.1));              // five joints after the base
    EXPECT_FALSE(plugin.initialize(g_node, *r.model, "arm", "tcp", { "base" }, 0.1));            // base is not an ancestor
    EXPECT_FALSE(plugin.initialize(g_node, *r.model, "arm", "no_such_link", { "tcp" }, 0.1));
    EXPECT_FALSE(plugin.initialize(g_node, *r.model, "no_such_group", "base", { "tcp" }, 0.1));
    EXPECT_TRUE(plugin.initialize(g_node, *r.model, "arm", "base", { "tcp" }, 0.1));             // and it can still be initialized
  }
  std::fflush(stdout);
}

// Bad queries are refused without a crash.
TEST(Rejected, BadQueries)
{
  const TestRobot r = loadRobotFile(ROBOTS_DIR + "/crx5ia.urdf");
  ASSERT_TRUE(r.model);
  UfcaIKKinematicsPlugin plugin;
  ASSERT_TRUE(initPlugin(plugin, r));
  std::mt19937_64 rng(9);
  const std::vector<double> q = randomJoints(r, rng);
  geometry_msgs::msg::Pose pose = toPose(statePose(r, q));
  std::vector<double> sol;
  ErrorCodes ec;
  EXPECT_FALSE(plugin.getPositionIK(pose, std::vector<double>(5, 0.0), sol, ec));                      // seed of the wrong size
  EXPECT_FALSE(plugin.searchPositionIK(pose, q, 0.1, std::vector<double>(3, 0.1), sol, ec));           // consistency limits
  geometry_msgs::msg::Pose zero = pose;
  zero.orientation.w = zero.orientation.x = zero.orientation.y = zero.orientation.z = 0.0;
  EXPECT_FALSE(plugin.getPositionIK(zero, q, sol, ec));                                                // no orientation
  geometry_msgs::msg::Pose far = pose;
  far.position.x = 10.0;
  EXPECT_FALSE(plugin.getPositionIK(far, q, sol, ec));                                                 // out of reach
  EXPECT_EQ(ec.val, ErrorCodes::NO_IK_SOLUTION);
  EXPECT_FALSE(plugin.searchPositionIK(far, q, 0.1, sol, ec));
  EXPECT_EQ(ec.val, ErrorCodes::NO_IK_SOLUTION);
  std::vector<std::vector<double>> sols;
  kinematics::KinematicsResult result;
  EXPECT_FALSE(plugin.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ far }, q, sols, result, kinematics::KinematicsQueryOptions()));
  EXPECT_EQ(result.kinematic_error, kinematics::KinematicErrors::NO_SOLUTION);
  EXPECT_FALSE(plugin.getPositionIK(std::vector<geometry_msgs::msg::Pose>{}, q, sols, result, kinematics::KinematicsQueryOptions()));
  EXPECT_EQ(result.kinematic_error, kinematics::KinematicErrors::EMPTY_TIP_POSES);
  EXPECT_FALSE(plugin.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ pose, pose }, q, sols, result, kinematics::KinematicsQueryOptions()));
  EXPECT_EQ(result.kinematic_error, kinematics::KinematicErrors::MULTIPLE_TIPS_NOT_SUPPORTED);
  // a quaternion that is not of unit length is normalized
  geometry_msgs::msg::Pose scaled = pose;
  scaled.orientation.w *= 3.0;
  scaled.orientation.x *= 3.0;
  scaled.orientation.y *= 3.0;
  scaled.orientation.z *= 3.0;
  ASSERT_TRUE(plugin.getPositionIK(scaled, q, sol, ec));
  EXPECT_LT(jointDifference(r, sol, q), MATCH_TOL);
}

// ------------------------------------------------------------------------------------------------ singular targets
TEST(SingularTargets, SixAxisFilterKeepsOtherBranches)
{
  const TestRobot r = namedRobot("rs007l");
  ASSERT_TRUE(r.model && r.jmg);
  UfcaIKKinematicsPlugin standard, all;
  ASSERT_TRUE(initPlugin(standard, r));
  ASSERT_TRUE(initPlugin(all, r, allBranchesNode()));
  // Four wrist branches have sigma_min about 3e-5. The other four have sigma_min about 0.144.
  const std::vector<double> q{ 0.3, 0.5, -0.8, 0.7, 1e-4, 0.4 };
  const auto target = statePose(r, q);
  const auto pose = toPose(target);
  std::vector<std::vector<double>> kept, full;
  bool regular = false, full_regular = false;
  ASSERT_TRUE(standard.solveAllNoLimits(target, 0.0, kept, &regular));
  ASSERT_TRUE(all.solveAllNoLimits(target, 0.0, full, &full_regular));
  ASSERT_EQ(full.size(), 8u);
  ASSERT_EQ(kept.size(), 4u);
  EXPECT_TRUE(regular);
  EXPECT_EQ(regular, full_regular);
  for (const auto& s : kept)
    EXPECT_GT(std::fabs(s[4]), 0.1);

  std::vector<double> sol;
  ErrorCodes ec;
  ASSERT_TRUE(standard.getPositionIK(pose, q, sol, ec));
  EXPECT_GT(std::fabs(sol[4]), 0.1);
  ASSERT_TRUE(all.getPositionIK(pose, q, sol, ec));
  EXPECT_LT(jointDifference(r, sol, q), MATCH_TOL);
  kinematics::KinematicsResult result;
  ASSERT_TRUE(standard.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ pose }, q, kept, result,
                                     kinematics::KinematicsQueryOptions()));
  for (const auto& s : kept)
    EXPECT_GT(std::fabs(s[4]), 0.1);

  // At exactly zero wrist angle the independent refinement from the seed must obey the same policy.
  const std::vector<double> singular{ 0.3, 0.5, -0.8, 0.7, 0.0, 0.4 };
  const auto singular_pose = toPose(statePose(r, singular));
  const std::vector<double> limits(6, 0.01);
  EXPECT_FALSE(standard.searchPositionIK(singular_pose, singular, 0.5, limits, sol, ec));
  EXPECT_EQ(ec.val, ErrorCodes::NO_IK_SOLUTION);
  ASSERT_TRUE(all.searchPositionIK(singular_pose, singular, 0.5, limits, sol, ec));
  EXPECT_LT(jointDifference(r, sol, singular), MATCH_TOL);
}

TEST(SingularTargets, SevenAxisLockedSubchain)
{
  const TestRobot r = namedRobot("fr3");
  ASSERT_TRUE(r.model && r.jmg);
  UfcaIKKinematicsPlugin plugin;
  ASSERT_TRUE(initPlugin(plugin, r));
  // Full spatial Jacobian sigma_min = 0.097. Removing the third column lowers it to 0.000386.
  const std::vector<double> q{ -0.16, -0.54, -1.43, -2.38, 1.6, 2.4, 1.2 };
  kinematics::KinematicsQueryOptions locked;
  locked.lock_redundant_joints = true;
  std::vector<double> sol;
  ErrorCodes ec;
  ASSERT_TRUE(plugin.searchPositionIK(toPose(statePose(r, q)), q, 0.5, sol, ec, locked));
  EXPECT_LT(jointDifference(r, sol, q), MATCH_TOL);
}

TEST(SingularTargets, FilteredPoseHasNoCandidates)
{
  const TestRobot r = namedRobot("ur3e");
  ASSERT_TRUE(r.model && r.jmg);
  UfcaIKKinematicsPlugin plugin;
  ASSERT_TRUE(initPlugin(plugin, r, nullptr));
  const std::vector<double> q(6, 0.0);
  const auto pose = toPose(statePose(r, q));
  std::vector<double> sol;
  ErrorCodes ec;
  EXPECT_FALSE(plugin.getPositionIK(pose, q, sol, ec));
  EXPECT_EQ(ec.val, ErrorCodes::NO_IK_SOLUTION);
  std::vector<std::vector<double>> rows;
  kinematics::KinematicsResult result;
  EXPECT_FALSE(plugin.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ pose }, q, rows, result,
                                    kinematics::KinematicsQueryOptions()));
  EXPECT_TRUE(rows.empty());
  EXPECT_EQ(result.kinematic_error, kinematics::KinematicErrors::NO_SOLUTION);
  int calls = 0;
  const kinematics::KinematicsBase::IKCallbackFn callback =
      [&](const geometry_msgs::msg::Pose&, const std::vector<double>&, ErrorCodes&) { ++calls; };
  EXPECT_FALSE(plugin.searchPositionIK(pose, q, 0.5, sol, callback, ec));
  EXPECT_EQ(ec.val, ErrorCodes::NO_IK_SOLUTION);
  EXPECT_EQ(calls, 0);
}

// At a singular configuration the solutions can form a continuum (for example joint 4 and joint 6 of a spherical
// wrist with joint 5 at zero).  The solver returns single members of it, or none.  The plugin adds the member that
// a local refinement reaches from the seed, so a seed at or near the configuration gets the solution next to it.
TEST(SingularTargets, SolutionNearTheSeed)
{
  struct Case
  {
    std::string robot;
    std::vector<double> q;
  };
  const std::vector<Case> cases = {
    { "rs007l", { 0.3, 0.5, -0.8, 0.7, 0, 0.4 } },   // spherical wrist, joint 5 at zero
    { "rs007l", { 0, 0, 0, 0, 0, 0 } },
    { "ur3e", { 0.3, -1.2, 1.0, 0.4, 0, 0.5 } },     // axes 4 and 6 parallel
    { "ur3e", { 0, 0, 0, 0, 0, 0 } },
    { "ur3e", { 0.3, -1.2, 0, 0.4, 1.1, 0.5 } },     // elbow straight
    { "crx5ia", { 0, 0, 0, 0, 0, 0 } },
    { "lite6", { 0.2, 0.4, 1.0, 0.5, 0, 0.3 } },
    { "rizon4", { 0, 0, 0, 0, 0, 0, 0 } },           // stretched seven-axis arms
    { "gen3_7dof", { 0, 0, 0, 0, 0, 0, 0 } },
    { "marvin_m6s", { 0, 0, 0, 0, 0, 0, 0 } },
  };
  for (const Case& c : cases)
  {
    const TestRobot r = loadRobotFile(ROBOTS_DIR + "/" + c.robot + ".urdf");
    ASSERT_TRUE(r.model);
    ASSERT_TRUE(insideLimits(r, c.q));
    UfcaIKKinematicsPlugin plugin;
    ASSERT_TRUE(initPlugin(plugin, r, c.q.size() == 6 ? allBranchesNode() : g_node));
    std::vector<unsigned int> redundant;
    plugin.getRedundantJoints(redundant);
    const Eigen::Isometry3d target = statePose(r, c.q);
    const geometry_msgs::msg::Pose pose = toPose(target);
    std::vector<std::vector<double>> raw;
    bool regular = true;
    plugin.solveAllNoLimits(target, redundant.empty() ? 0.0 : c.q[redundant[0]], raw, &regular);
    double raw_nearest = 1e9;
    for (const std::vector<double>& s : raw)
      raw_nearest = std::min(raw_nearest, jointDifference(r, s, c.q));

    // the seed is the configuration itself
    std::vector<double> sol;
    ErrorCodes ec;
    ASSERT_TRUE(plugin.getPositionIK(pose, c.q, sol, ec)) << c.robot;
    const double d_exact = jointDifference(r, sol, c.q);
    EXPECT_LT(d_exact, 1e-5) << c.robot;
    EXPECT_LT(positionError(statePose(r, sol), target), POSE_TOL_POS);
    EXPECT_LT(rotationError(statePose(r, sol), target), POSE_TOL_ROT);

    // seeds near the configuration (up to 0.02 rad off in every joint but the redundant one)
    std::mt19937_64 rng(8);
    std::uniform_real_distribution<double> off(-0.02, 0.02);
    double worst_distance = 0, max_pos = 0, max_rot = 0;
    int not_found = 0, far_found = 0;
    const int n = 100;
    for (int i = 0; i < n; ++i)
    {
      std::vector<double> seed = c.q;
      for (std::size_t j = 0; j < seed.size(); ++j)
        if (redundant.empty() || j != redundant[0])
          seed[j] = std::min(std::max(seed[j] + off(rng), r.lower[j]), r.upper[j]);
      if (!plugin.searchPositionIK(pose, seed, 0.5, sol, ec))
      {
        ++not_found;
        continue;
      }
      worst_distance = std::max(worst_distance, jointDifference(r, sol, seed));
      max_pos = std::max(max_pos, positionError(statePose(r, sol), target));
      max_rot = std::max(max_rot, rotationError(statePose(r, sol), target));
      // a random seed: reported only (far from a continuum the refinement does not always converge)
      if (plugin.searchPositionIK(pose, randomJoints(r, rng), 0.5, sol, ec))
        ++far_found;
    }
    std::printf("[stats] singular %-10s solver alone: regular=%d solutions=%zu nearest_to_q=%.2e rad | plugin, seed = q: "
                "distance %.2e rad | seeds within 0.02 rad of q: not_found=%d/%d largest distance seed-solution=%.3f rad "
                "max_pos=%.2e m max_rot=%.2e rad | random seeds: found=%d/%d\n",
                c.robot.c_str(), regular ? 1 : 0, raw.size(), raw.empty() ? -1.0 : raw_nearest, d_exact, not_found, n,
                worst_distance, max_pos, max_rot, far_found, n);
    std::fflush(stdout);
    EXPECT_EQ(not_found, 0) << c.robot;
    EXPECT_LT(worst_distance, 0.1) << c.robot;  // no jump: the solution stays next to the seed
    EXPECT_LT(max_pos, POSE_TOL_POS);
    EXPECT_LT(max_rot, POSE_TOL_ROT);
  }
}

// Poses out of reach: no solution, and the time that the refusal takes.
TEST(Unreachable, NoSolutionAndTiming)
{
  for (const std::string name : { "crx5ia", "ur3e", "rs007l", "fr3" })
  {
    const TestRobot r = loadRobotFile(ROBOTS_DIR + "/" + name + ".urdf");
    ASSERT_TRUE(r.model);
    UfcaIKKinematicsPlugin plugin;
    ASSERT_TRUE(initPlugin(plugin, r));
    std::mt19937_64 rng(31);
    int found = 0, regular_count = 0, wrong_code = 0;
    std::vector<double> t_single, t_search;
    const int n = 100;
    for (int i = 0; i < n; ++i)
    {
      const std::vector<double> q = randomJoints(r, rng);
      Eigen::Isometry3d target = statePose(r, q);
      target.translation() = target.translation().normalized() * 3.0;  // 3 m from the base
      std::vector<std::vector<double>> raw;
      bool regular = false;
      plugin.solveAllNoLimits(target, q.size() == 7 ? q[2] : 0.0, raw, &regular);
      regular_count += regular ? 1 : 0;
      std::vector<double> sol;
      ErrorCodes ec;
      auto t0 = std::chrono::steady_clock::now();
      found += plugin.getPositionIK(toPose(target), q, sol, ec) ? 1 : 0;
      t_single.push_back(secondsSince(t0));
      t0 = std::chrono::steady_clock::now();
      found += plugin.searchPositionIK(toPose(target), q, 1.0, sol, ec) ? 1 : 0;
      t_search.push_back(secondsSince(t0));
      wrong_code += ec.val != ErrorCodes::NO_IK_SOLUTION ? 1 : 0;
    }
    std::printf("[stats] unreachable %-8s found=%d/%d solver_reports_regular=%d/%d | median getPositionIK=%.1f us, "
                "searchPositionIK=%.1f us (max %.1f ms)\n",
                name.c_str(), found, 2 * n, regular_count, n, 1e6 * median(t_single), 1e6 * median(t_search),
                1e3 * *std::max_element(t_search.begin(), t_search.end()));
    std::fflush(stdout);
    EXPECT_EQ(found, 0);
    EXPECT_EQ(wrong_code, 0);
  }
}

// ------------------------------------------------------------------------------------------------ threads
// The const methods work on local buffers: the same object is queried from several threads.
TEST(Threads, ConcurrentQueries)
{
  for (const std::string name : { "crx5ia", "fr3" })
  {
    const TestRobot r = loadRobotFile(ROBOTS_DIR + "/" + name + ".urdf");
    ASSERT_TRUE(r.model);
    UfcaIKKinematicsPlugin plugin;
    ASSERT_TRUE(initPlugin(plugin, r, r.lower.size() == 6 ? allBranchesNode() : g_node));
    std::mt19937_64 rng(123);
    const int n = 200;
    std::vector<geometry_msgs::msg::Pose> poses;
    std::vector<std::vector<double>> seeds;
    for (int i = 0; i < n; ++i)
    {
      const std::vector<double> q = randomJoints(r, rng);
      poses.push_back(toPose(statePose(r, q)));
      seeds.push_back(q);
    }
    std::vector<std::vector<std::vector<double>>> reference(n);
    std::vector<std::vector<double>> reference_single(n);  // of the search, which may return the refined seed
    for (int i = 0; i < n; ++i)
    {
      kinematics::KinematicsResult result;
      plugin.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ poses[i] }, seeds[i], reference[i], result, kinematics::KinematicsQueryOptions());
      ErrorCodes ec;
      ASSERT_TRUE(plugin.searchPositionIK(poses[i], seeds[i], 0.5, reference_single[i], ec));
    }
    std::atomic<int> differences{ 0 };
    std::vector<std::thread> threads;
    for (int t = 0; t < 8; ++t)
      threads.emplace_back([&, t]() {
        for (int rep = 0; rep < 3; ++rep)
          for (int k = 0; k < n; ++k)
          {
            const int i = (k * 7 + t * 13) % n;
            std::vector<std::vector<double>> sols;
            kinematics::KinematicsResult result;
            plugin.getPositionIK(std::vector<geometry_msgs::msg::Pose>{ poses[i] }, seeds[i], sols, result, kinematics::KinematicsQueryOptions());
            std::vector<double> single;
            ErrorCodes ec;
            const bool ok = plugin.searchPositionIK(poses[i], seeds[i], 0.5, single, ec);
            if (reference[i].empty() || sols != reference[i] || !ok || single != reference_single[i])
              ++differences;
          }
      });
    for (std::thread& th : threads)
      th.join();
    std::printf("[stats] %-16s 8 threads x 3 x %d queries on one object: results that differ from the single-thread run=%d\n",
                name.c_str(), n, differences.load());
    std::fflush(stdout);
    EXPECT_EQ(differences.load(), 0);
  }
}

// ------------------------------------------------------------------------------------------------ pluginlib
// The class is found by its name through pluginlib, as MoveIt does it.  Needs the installed package in the
// environment (colcon test, or after "source install/setup.bash").
TEST(Pluginlib, LoadByName)
{
  pluginlib::ClassLoader<kinematics::KinematicsBase> loader("moveit_core", "kinematics::KinematicsBase");
  const std::string name = "ufca_ik_kinematics_plugin/UfcaIKKinematicsPlugin";
  const std::vector<std::string> declared = loader.getDeclaredClasses();
  ASSERT_NE(std::find(declared.begin(), declared.end(), name), declared.end())
      << "the plugin is not declared in the ament index (is the workspace sourced?)";
  std::shared_ptr<kinematics::KinematicsBase> solver;
  ASSERT_NO_THROW(solver = loader.createSharedInstance(name));
  ASSERT_TRUE(solver);
  std::printf("[stats] pluginlib: class '%s' loaded from %s\n", name.c_str(), loader.getClassLibraryPath(name).c_str());

  for (const std::string robot : { "crx5ia", "fr3" })
  {
    const TestRobot r = loadRobotFile(ROBOTS_DIR + "/" + robot + ".urdf");
    ASSERT_TRUE(r.model);
    std::shared_ptr<kinematics::KinematicsBase> instance = loader.createSharedInstance(name);
    const auto node = r.lower.size() == 6 ? allBranchesNode() : g_node;
    ASSERT_TRUE(instance->initialize(node, *r.model, "arm", r.base, { r.tip }, 0.1));
    std::vector<double> t_init;  // the time that the start-up of the plugin for a group takes
    for (int i = 0; i < 20; ++i)
    {
      const auto t0 = std::chrono::steady_clock::now();
      ASSERT_TRUE(instance->initialize(node, *r.model, "arm", r.base, { r.tip }, 0.1));
      t_init.push_back(secondsSince(t0));
    }
    std::printf("[stats] pluginlib: %s, initialize takes %.2f ms (median of 20 calls)\n", robot.c_str(), 1e3 * median(t_init));
    std::mt19937_64 rng(2);
    int found = 0;
    const int n = 50;
    for (int i = 0; i < n; ++i)
    {
      const std::vector<double> q = randomJoints(r, rng);
      const Eigen::Isometry3d target = statePose(r, q);
      std::vector<double> sol;
      ErrorCodes ec;
      if (instance->searchPositionIK(toPose(target), q, 0.5, sol, ec) && positionError(statePose(r, sol), target) < POSE_TOL_POS &&
          rotationError(statePose(r, sol), target) < POSE_TOL_ROT && jointDifference(r, sol, q) < MATCH_TOL)
        ++found;
    }
    std::printf("[stats] pluginlib: %s, instance created by name: %d/%d poses solved with the seed as the solution\n",
                robot.c_str(), found, n);
    EXPECT_EQ(found, n);
  }
  std::fflush(stdout);
}

int main(int argc, char** argv)
{
  rclcpp::init(argc, argv);
  testing::InitGoogleTest(&argc, argv);
  g_node = makeNode("ufca_ik_plugin_test");
  const int result = RUN_ALL_TESTS();
  g_node.reset();
  rclcpp::shutdown();
  return result;
}
