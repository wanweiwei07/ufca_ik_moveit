// Helpers shared by the test programs: robot models from URDF text, poses from moveit::core::RobotState.
#pragma once

#include <algorithm>
#include <cmath>
#include <fstream>
#include <memory>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Geometry>
#include <geometry_msgs/msg/pose.hpp>
#include <srdfdom/model.h>
#include <urdf_parser/urdf_parser.h>

#if __has_include(<moveit/robot_model/robot_model.hpp>)
#include <moveit/robot_model/robot_model.hpp>
#include <moveit/robot_state/robot_state.hpp>
#else
#include <moveit/robot_model/robot_model.h>
#include <moveit/robot_state/robot_state.h>
#endif

namespace test_common
{
const double PI = 3.14159265358979323846;

inline double wrapToPi(double a)
{
  a = std::fmod(a + PI, 2 * PI);
  if (a < 0)
    a += 2 * PI;
  return a - PI;
}

inline std::string readFile(const std::string& path)
{
  std::ifstream in(path);
  if (!in)
    throw std::runtime_error("cannot read " + path);
  std::stringstream ss;
  ss << in.rdbuf();
  return ss.str();
}

struct TestRobot
{
  moveit::core::RobotModelPtr model;
  const moveit::core::JointModelGroup* jmg = nullptr;
  std::string base, tip;
  std::vector<bool> bounded;  // per active joint of the group
  std::vector<double> lower, upper;
};

/// SRDF text with one chain group "arm".
inline std::string chainSrdf(const std::string& robot_name, const std::string& base, const std::string& tip,
                             const std::string& extra_group_content = "")
{
  return "<?xml version=\"1.0\"?><robot name=\"" + robot_name + "\"><group name=\"arm\"><chain base_link=\"" + base +
         "\" tip_link=\"" + tip + "\"/>" + extra_group_content + "</group></robot>";
}

/// Robot model from URDF and SRDF text; null model if one of them does not parse.
inline TestRobot makeRobot(const std::string& urdf_text, const std::string& srdf_text, const std::string& base,
                           const std::string& tip)
{
  TestRobot r;
  urdf::ModelInterfaceSharedPtr urdf_model = urdf::parseURDF(urdf_text);
  if (!urdf_model)
    return r;
  auto srdf_model = std::make_shared<srdf::Model>();
  if (!srdf_model->initString(*urdf_model, srdf_text))
    return r;
  r.model = std::make_shared<moveit::core::RobotModel>(urdf_model, srdf_model);
  r.jmg = r.model->getJointModelGroup("arm");
  r.base = base;
  r.tip = tip;
  if (r.jmg)
  {
    for (const moveit::core::JointModel* jm : r.jmg->getActiveJointModels())
    {
      const moveit::core::VariableBounds& b = jm->getVariableBounds()[0];
      r.bounded.push_back(b.position_bounded_);
      r.lower.push_back(b.position_bounded_ ? b.min_position_ : -PI);
      r.upper.push_back(b.position_bounded_ ? b.max_position_ : PI);
    }
  }
  return r;
}

/// Some URDF files of the repository of the solver (gen3_7dof, jaco2_j2n6s300) give <limit lower=".." upper=".."/>
/// without the attributes effort and velocity, which the URDF parser of ROS requires for a revolute joint.
/// They are added here in memory; the files in test/robots stay unmodified copies.
inline std::string addMissingLimitAttributes(std::string text)
{
  std::size_t pos = 0;
  while ((pos = text.find("<limit", pos)) != std::string::npos)
  {
    const std::size_t end = text.find('>', pos);
    if (end == std::string::npos)
      break;
    const std::string tag = text.substr(pos, end - pos);
    std::string add;
    if (tag.find("effort=") == std::string::npos)
      add += " effort=\"0\"";
    if (tag.find("velocity=") == std::string::npos)
      add += " velocity=\"0\"";
    text.insert(text[end - 1] == '/' ? end - 1 : end, add);
    pos = end + add.size();
  }
  return text;
}

/// A robot of test/robots: the chain from the root link to the single leaf link.
inline TestRobot loadRobotFile(const std::string& path)
{
  const std::string text = addMissingLimitAttributes(readFile(path));
  urdf::ModelInterfaceSharedPtr urdf_model = urdf::parseURDF(text);
  if (!urdf_model)
    return TestRobot();
  urdf::LinkConstSharedPtr link = urdf_model->getRoot();
  const std::string base = link->name;
  while (!link->child_links.empty())
    link = link->child_links.front();
  return makeRobot(text, chainSrdf(urdf_model->getName(), base, link->name), base, link->name);
}

inline std::vector<double> randomJoints(const TestRobot& r, std::mt19937_64& rng)
{
  std::vector<double> q(r.lower.size());
  for (std::size_t j = 0; j < q.size(); ++j)
    q[j] = std::uniform_real_distribution<double>(r.lower[j], r.upper[j])(rng);
  return q;
}

/// Pose of link `tip` in the frame of link `base` by moveit::core::RobotState (independent of the plugin).
inline Eigen::Isometry3d statePose(const TestRobot& r, const std::vector<double>& q, const std::string& base,
                                   const std::string& tip)
{
  moveit::core::RobotState state(r.model);
  state.setToDefaultValues();
  state.setJointGroupPositions(r.jmg, q);
  state.update();
  return state.getGlobalLinkTransform(base).inverse() * state.getGlobalLinkTransform(tip);
}

inline Eigen::Isometry3d statePose(const TestRobot& r, const std::vector<double>& q)
{
  return statePose(r, q, r.base, r.tip);
}

inline geometry_msgs::msg::Pose toPose(const Eigen::Isometry3d& t)
{
  geometry_msgs::msg::Pose pose;
  const Eigen::Quaterniond q(t.linear());
  pose.position.x = t.translation().x();
  pose.position.y = t.translation().y();
  pose.position.z = t.translation().z();
  pose.orientation.w = q.w();
  pose.orientation.x = q.x();
  pose.orientation.y = q.y();
  pose.orientation.z = q.z();
  return pose;
}

inline Eigen::Isometry3d fromPose(const geometry_msgs::msg::Pose& pose)
{
  return Eigen::Translation3d(pose.position.x, pose.position.y, pose.position.z) *
         Eigen::Quaterniond(pose.orientation.w, pose.orientation.x, pose.orientation.y, pose.orientation.z);
}

inline double positionError(const Eigen::Isometry3d& a, const Eigen::Isometry3d& b)
{
  return (a.translation() - b.translation()).norm();
}

inline double rotationError(const Eigen::Isometry3d& a, const Eigen::Isometry3d& b)
{
  return std::fabs(Eigen::AngleAxisd(a.linear().transpose() * b.linear()).angle());
}

inline bool insideLimits(const TestRobot& r, const std::vector<double>& q, double tol = 0.0)
{
  for (std::size_t j = 0; j < q.size(); ++j)
    if (q[j] < r.lower[j] - tol || q[j] > r.upper[j] + tol)  // continuous joints: [-pi, pi]
      return false;
  return true;
}

/// Distance of the plugin: Euclidean over the joints, around the circle for continuous joints.
inline double seedDistance(const TestRobot& r, const std::vector<double>& q, const std::vector<double>& seed)
{
  double d2 = 0;
  for (std::size_t j = 0; j < q.size(); ++j)
  {
    const double d = r.bounded[j] ? q[j] - seed[j] : wrapToPi(q[j] - seed[j]);
    d2 += d * d;
  }
  return std::sqrt(d2);
}

/// Largest joint difference between two joint vectors (around the circle for continuous joints).
inline double jointDifference(const TestRobot& r, const std::vector<double>& a, const std::vector<double>& b)
{
  double worst = 0;
  for (std::size_t j = 0; j < a.size(); ++j)
    worst = std::max(worst, std::fabs(r.bounded[j] ? a[j] - b[j] : wrapToPi(a[j] - b[j])));
  return worst;
}

inline double median(std::vector<double> v)
{
  if (v.empty())
    return 0.0;
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}
}  // namespace test_common
