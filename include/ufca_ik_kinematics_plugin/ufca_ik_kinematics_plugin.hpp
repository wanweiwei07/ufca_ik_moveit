// MoveIt 2 kinematics plugin around the solver of the paper
// "Unified, fast, and complete algebraic inverse kinematics for 6R manipulators"
// (https://github.com/wanweiwei07/ufca_ik).  MIT license.
//
// The plugin reads the kinematic chain of the group from the robot model at start-up.  Nothing is generated per robot.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include <Eigen/Geometry>

#include <geometry_msgs/msg/pose.hpp>
#include <moveit_msgs/msg/move_it_error_codes.hpp>
#include <rclcpp/rclcpp.hpp>

// MoveIt renamed its headers from .h to .hpp.
#if __has_include(<moveit/kinematics_base/kinematics_base.hpp>)
#include <moveit/kinematics_base/kinematics_base.hpp>
#else
#include <moveit/kinematics_base/kinematics_base.h>
#endif
#if __has_include(<moveit/robot_model/robot_model.hpp>)
#include <moveit/robot_model/robot_model.hpp>
#else
#include <moveit/robot_model/robot_model.h>
#endif

namespace ufca_ik_kinematics_plugin
{
/**
 * @brief Inverse kinematics of a chain with six revolute joints, or with seven of which one is held.
 * Six-axis groups exclude near-singular solutions unless include_near_singular is enabled.
 *
 * Supported groups: one chain, six or seven active joints, all of them revolute or continuous, no mimic joint.
 * Fixed joints anywhere between the base frame and the tip frame are merged.
 *
 * After initialize() the query methods only read the members of the object, and every query works on buffers of its
 * own thread, so the const methods may be called from several threads at once.
 */
class UfcaIKKinematicsPlugin : public kinematics::KinematicsBase
{
public:
  UfcaIKKinematicsPlugin();

  // Keep the overloads of the base class visible (poses of several tips, redundant joints by name).
  using kinematics::KinematicsBase::getPositionIK;
  using kinematics::KinematicsBase::searchPositionIK;
  using kinematics::KinematicsBase::setRedundantJoints;

  bool initialize(const rclcpp::Node::SharedPtr& node, const moveit::core::RobotModel& robot_model,
                  const std::string& group_name, const std::string& base_frame,
                  const std::vector<std::string>& tip_frames, double search_discretization) override;

  /// The solution closest to the seed.  Seven-axis group: the redundant joint is held at its seed value.
  bool
  getPositionIK(const geometry_msgs::msg::Pose& ik_pose, const std::vector<double>& ik_seed_state,
                std::vector<double>& solution, moveit_msgs::msg::MoveItErrorCodes& error_code,
                const kinematics::KinematicsQueryOptions& options = kinematics::KinematicsQueryOptions()) const override;

  /// All solutions inside the joint limits, sorted by distance to the seed.  See README.md for the discretization
  /// methods of the redundant joint.
  bool getPositionIK(const std::vector<geometry_msgs::msg::Pose>& ik_poses, const std::vector<double>& ik_seed_state,
                     std::vector<std::vector<double>>& solutions, kinematics::KinematicsResult& result,
                     const kinematics::KinematicsQueryOptions& options) const override;

  bool searchPositionIK(
      const geometry_msgs::msg::Pose& ik_pose, const std::vector<double>& ik_seed_state, double timeout,
      std::vector<double>& solution, moveit_msgs::msg::MoveItErrorCodes& error_code,
      const kinematics::KinematicsQueryOptions& options = kinematics::KinematicsQueryOptions()) const override;

  bool searchPositionIK(
      const geometry_msgs::msg::Pose& ik_pose, const std::vector<double>& ik_seed_state, double timeout,
      const std::vector<double>& consistency_limits, std::vector<double>& solution,
      moveit_msgs::msg::MoveItErrorCodes& error_code,
      const kinematics::KinematicsQueryOptions& options = kinematics::KinematicsQueryOptions()) const override;

  bool searchPositionIK(
      const geometry_msgs::msg::Pose& ik_pose, const std::vector<double>& ik_seed_state, double timeout,
      std::vector<double>& solution, const IKCallbackFn& solution_callback,
      moveit_msgs::msg::MoveItErrorCodes& error_code,
      const kinematics::KinematicsQueryOptions& options = kinematics::KinematicsQueryOptions()) const override;

  bool searchPositionIK(
      const geometry_msgs::msg::Pose& ik_pose, const std::vector<double>& ik_seed_state, double timeout,
      const std::vector<double>& consistency_limits, std::vector<double>& solution,
      const IKCallbackFn& solution_callback, moveit_msgs::msg::MoveItErrorCodes& error_code,
      const kinematics::KinematicsQueryOptions& options = kinematics::KinematicsQueryOptions()) const override;

  /// Poses, in the base frame, of links on the chain between the base frame and the tip frame.
  bool getPositionFK(const std::vector<std::string>& link_names, const std::vector<double>& joint_angles,
                     std::vector<geometry_msgs::msg::Pose>& poses) const override;

  /// The active joints of the chain, from the base to the tip (six or seven names).
  const std::vector<std::string>& getJointNames() const override;

  /// The links of the chain after the base frame, up to and including the tip frame.
  const std::vector<std::string>& getLinkNames() const override;

  bool supportsGroup(const moveit::core::JointModelGroup* jmg, std::string* error_text_out = nullptr) const override;

  /// Seven-axis group: exactly one index (0..6) into getJointNames().  Six-axis group: only the empty list.
  /// The search discretization that is in use is kept.  Must be called after initialize().
  bool setRedundantJoints(const std::vector<unsigned int>& redundant_joint_indices) override;

  // ------------------------------------------------------------------ additions to the MoveIt interface
  /**
   * @brief Solutions with angles in [-pi, pi), without joint limits. Six-axis groups apply include_near_singular.
   * @param pose        target pose of the tip frame in the base frame
   * @param held_angle  seven-axis group: angle of the redundant joint (it is copied into the solutions); ignored
   *                    for a six-axis group
   * @param solutions   joint vectors in the order of getJointNames(); each one passed the forward kinematics check
   * @param regular     if not null: false when the solver reports the target as degenerate (a solution with a
   *                    singular Jacobian or a continuum of solutions). This flag is evaluated before filtering.
   * @param full_preparation  seven-axis group: solve with a solver that has no counts (ufcaik_init) instead of with
   *                    the solver of the calling thread, which holds the counts of initialize() and of the earlier
   *                    queries of the thread.  The counts decide which set of retained joints is tried first.  The
   *                    solutions are the same; the argument exists for checks.
   * @return false if the plugin is not initialized
   */
  bool solveAllNoLimits(const Eigen::Isometry3d& pose, double held_angle, std::vector<std::vector<double>>& solutions,
                        bool* regular = nullptr, bool full_preparation = false) const;

  /// Pose of the tip frame in the base frame, computed from the joint origins and axes of the robot model.
  bool forwardKinematics(const std::vector<double>& joint_angles, Eigen::Isometry3d& pose) const;

  /// Number of active joints of the group (6 or 7); 0 before initialize().
  std::size_t getDimension() const
  {
    return joints_.size();
  }

private:
  struct ChainJoint  // one active joint of the chain
  {
    std::string name;
    Eigen::Isometry3d origin;  // from the frame of the previous active joint (after its rotation), or from the base
                               // frame, to the frame of this joint: origins of the fixed joints in between included
    Eigen::Vector3d axis;      // unit axis in the frame of this joint
    bool bounded;              // false: continuous joint, angles are returned in [-pi, pi)
    double lower, upper;
  };
  struct ChainLink  // one link on the chain
  {
    std::string name;
    int after_joint;           // index of the last active joint before this link, -1 for none
    Eigen::Isometry3d offset;  // fixed transform from the frame of that joint (after its rotation) to the link
  };
  struct Candidate
  {
    std::vector<double> q;
    double dist;  // distance to the seed
  };

  /// B and F1..F6 of the solver for the chain; held = index of the held joint, or -1 for a six-axis chain.
  void solverModel(int held, double held_angle, double* B, double* Fs) const;
  /// Product of the joint transforms up to and including active joint `upto` (-1: identity).
  Eigen::Isometry3d chainFK(const std::vector<double>& q, int upto) const;
  /// All solutions for one value of the held joint, as full joint vectors, checked by forward kinematics.
  /// seed (may be null): if the solver reports the target as degenerate, the solution that a local refinement
  /// reaches from the seed is added (see refineFromSeed).
  void solveHeld(const Eigen::Isometry3d& target, int held, double held_angle, std::vector<std::vector<double>>& out,
                 bool* regular, const std::vector<double>* seed, bool full_preparation = false) const;
  /// Seven-axis group: prepares the solver for one generic angle of the held joint and makes its first counts (see
  /// robot7_).
  bool prepareHeldTemplate(int held);
  /// Local refinement of the seed towards the target (Levenberg-Marquardt on the pose error; the held joint is
  /// fixed, held = -1 moves all joints).  Used for degenerate targets, where the solutions can form a continuum of
  /// which the solver returns single members or none, and for the parameter seed_continuation.
  /// Returns true if q reproduces the target.
  bool refineFromSeed(const Eigen::Isometry3d& target, int held, double held_angle, const std::vector<double>& seed,
                      int max_iterations, std::vector<double>& q) const;
  /// Applies limits and consistency limits to the raw solutions.  all_turns = false: one candidate per raw solution,
  /// the equivalent closest to the seed.  all_turns = true: every equivalent inside the limits.
  void makeCandidates(const std::vector<std::vector<double>>& raw, const std::vector<double>& seed,
                      const std::vector<double>& consistency_limits, bool all_turns,
                      std::vector<Candidate>& out) const;
  /// Index of the held joint (seven-axis group), -1 for a six-axis group.
  int heldIndex() const;
  double discretization(int held) const;
  /// Range of the held joint and its seed value moved into this range.
  void heldRange(int held, double seed_value, double* lower, double* upper, double* start) const;
  double jointDistance(std::size_t j, double value, double seed) const;
  bool checkQuery(const std::vector<double>& seed, const std::vector<double>& consistency_limits) const;
  bool searchImpl(const geometry_msgs::msg::Pose& ik_pose, const std::vector<double>& ik_seed_state, double timeout,
                  const std::vector<double>& consistency_limits, std::vector<double>& solution,
                  const IKCallbackFn& solution_callback, moveit_msgs::msg::MoveItErrorCodes& error_code,
                  const kinematics::KinematicsQueryOptions& options) const;

  bool initialized_;
  std::vector<ChainJoint> joints_;  // six or seven
  std::vector<ChainLink> links_;
  Eigen::Isometry3d tip_offset_;    // from the frame of the last active joint (after its rotation) to the tip frame
  std::vector<std::string> joint_names_;
  std::vector<std::string> link_names_;
  std::vector<double> robot6_;      // robot buffer of the solver for a six-axis chain (after initialize the queries
                                    // change only its atomic counts, so they may run at the same time)
  std::vector<double> robot7_;      // seven-axis chain: the solver for one generic angle of the held joint
                                    // robot7_held_, with its first counts; the solver of each thread starts with
                                    // these counts (read-only after initialize / setRedundantJoints)
  int robot7_held_;
  int held_default_;                // held joint chosen at initialize (seven-axis group), -1 otherwise
  double search_discretization_;    // step of the held joint given to initialize
  bool return_all_turns_;           // parameter return_all_turns
  bool seed_continuation_;          // parameter seed_continuation
  bool include_near_singular_;      // parameter include_near_singular, six-axis groups only
  std::uint64_t instance_id_;       // new at every initialize(): key of the per-thread solver buffer of solveHeld
};
}  // namespace ufca_ik_kinematics_plugin
