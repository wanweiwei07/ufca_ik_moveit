# ufca_ik_kinematics_plugin

**A replacement for IKFast in MoveIt 2 that needs no code generation.** Build the package, change one line in
`kinematics.yaml`, and MoveIt can solve a six-axis arm in 12 to 23 µs per pose. The plugin excludes near-singular
six-axis solutions by default. Set `include_near_singular: true` to keep them. There
is no OpenRAVE, no old version of SymPy, no generated C++ file per robot, and no new file when the robot or its tool
changes.

```yaml
arm:
  kinematics_solver: ufca_ik_kinematics_plugin/UfcaIKKinematicsPlugin    # instead of <robot>_ikfast_plugin/IKFastKinematicsPlugin
```

What this plugin does that IKFast does not:

- **Any six-axis geometry.** IKFast needs an arm that admits a closed form. This plugin solves a 6R arm of any
  geometry. The arm does not need a spherical wrist, parallel axes, or intersecting axes.
- **Seven-axis arms without regeneration.** IKFast generates one solver per choice of the free joint. This plugin
  reads the joint to hold from the parameter `redundant_joint`, so a change is one line.
- **The robot model is read when MoveIt starts.** The plugin takes the kinematic chain of the planning group from the
  URDF, which took less than one millisecond in the tests. A change of the URDF, such as a new tool frame, needs no
  further step.

## What the package is

This package is a MoveIt 2 kinematics plugin for robot arms with six revolute joints, and for seven-axis arms with
one joint held. It wraps the solver of the paper "Unified, fast, and complete algebraic inverse kinematics for 6R
manipulators" by Weiwei Wan and Kensuke Harada. The source of the solver is the repository
[ufca_ik](https://github.com/wanweiwei07/ufca_ik), and `ufca_ik` is only the name of the repository and of the
packages. This package contains version 0.6.0 of the solver.

The workflow of this repository builds the plugin and runs its tests on ROS 2 Humble, Jazzy and Kilted. The numbers
in this document were measured on Kilted (Ubuntu 24.04, MoveIt 2.14.1).

## Build

Clone the repository into the `src` folder of a colcon workspace and build it.

```bash
source /opt/ros/jazzy/setup.bash        # or humble, kilted
cd ~/my_ws/src
git clone https://github.com/wanweiwei07/ufca_ik_moveit.git
cd ~/my_ws
colcon build --packages-select ufca_ik_kinematics_plugin
source install/setup.bash
```

The package depends on `moveit_core`, `moveit_msgs`, `geometry_msgs`, `pluginlib`, `rclcpp`, `eigen` and
`generate_parameter_library`. The tests also need `moveit_ros_planning`, `moveit_kinematics`, `srdfdom`, `urdf` and
`ament_cmake_gtest`. All of them are part of a normal MoveIt 2 installation.

If no build type is given, the package builds itself as `Release`, because the solver needs compiler optimization.
The CMake option `-DUFCA_IK_MARCH_NATIVE=ON` compiles the solver with `-march=native`. The library then runs only
on the kind of processor on which it was built.

The solver itself is the file `third_party/ufca_ik/ufca_ik.cpp` with its two header files `dq_cases.h` and
`dq_dixon_table.h`. They are unmodified copies of the files of `ufca_ik/cpp/` of the repository. The solver needs
only the C++ standard library, and it is compiled into the plugin library. Its functions are not exported by the
library.

## Use

Select the plugin for a planning group with one line in `kinematics.yaml`.

```yaml
arm:
  kinematics_solver: ufca_ik_kinematics_plugin/UfcaIKKinematicsPlugin
```

Here `arm` is the name of the planning group in the SRDF file. A complete example is in `config/kinematics.yaml`.

The group must be one chain with exactly six active joints, or with exactly seven. Every active joint must be
revolute or continuous. Fixed joints anywhere in the chain are merged. Joint axes may point in any direction. The
plugin uses the base frame and the tip frame that MoveIt gives it. The tip may be a link behind fixed joints, such as
a flange or a tool frame.

## Comparison with the KDL plugin

KDL is the default kinematics plugin of MoveIt. It is a numerical solver that iterates from the seed and returns one
solution. The table compares the two plugins through the same MoveIt call, `RobotState::setFromIK`, on 300 random
reachable poses with random seeds. The six-axis benchmarks include near-singular solutions. A timeout of 5 ms is
common in MoveIt configurations.

| Arm | Timeout | This plugin, poses solved | This plugin, median time | KDL, poses solved | KDL, median time |
| --- | --- | --- | --- | --- | --- |
| FANUC CRX-5iA | 5 ms | 300 | 37 µs | 273 | 582 µs |
| FANUC CRX-5iA | 50 ms | 300 | 37 µs | 299 | 714 µs |
| Universal Robots UR3e | 5 ms | 300 | 33 µs | 269 | 591 µs |
| Universal Robots UR3e | 50 ms | 300 | 33 µs | 299 | 646 µs |
| Franka Research 3 (seven axes) | 5 ms | 300 | 53 µs | 274 | 417 µs |
| Franka Research 3 (seven axes) | 50 ms | 300 | 53 µs | 300 | 446 µs |

The plugin solves every pose, and its median time is 8 to 18 times shorter. Its slowest query took 0.9 ms, and the
slowest query of KDL took 54 ms. With the timeout of 5 ms, KDL finds no solution for about one pose in ten. The
plugin also returns multiple solutions of a pose with the multi-solution call.

The times of the plugin in the table were measured with version 0.2 of the solver. With version 0.6.0 the median time of
a single call of the plugin is 23 µs for the CRX-5iA, 13 µs for the UR3e, and 23 µs for the Franka Research 3.

The Cartesian interpolator of MoveIt was run on 100 straight paths of 5 cm from random states. The plugin completed
72 paths on the CRX-5iA, 64 on the UR3e and 83 on the Franka Research 3. KDL completed 72, 60 and 85. A path can end
early at a joint limit or at the border of the workspace, whatever the solver.

The numbers are from the test program `test_moveit_integration` on one core of an Intel Core Ultra 9 285K processor.

## Parameters

The standard MoveIt settings of the group apply.

- `kinematics_solver_search_resolution` is the step, in radians, of the redundant joint of a seven-axis group during
  a search. The MoveIt default is 0.1. Steps below 0.001 rad are raised to 0.001 rad. Six-axis groups do not use
  it.
- `kinematics_solver_timeout` is the time in seconds that one search may take.

The plugin has four parameters of its own. They are written next to `kinematics_solver` in `kinematics.yaml`, and
they are read once when the plugin starts.

| Parameter | Type | Default | Meaning |
| --- | --- | --- | --- |
| `include_near_singular` | bool | `false` | Six-axis groups only. Set to `true` to retain near-singular configurations, including those refined from the seed. |
| `redundant_joint` | string | `""` | Seven-axis groups only. The name of the joint that is held while the other six joints are solved. The empty string selects the third joint of the chain, counted from the base. |
| `seed_continuation` | bool | `true` | Seven-axis groups, `searchPositionIK` only. If `true`, a search first follows the seed with all seven joints, so that the redundant joint moves smoothly along a path. If `false`, the redundant joint keeps its seed angle as long as a solution exists there. See "Seven-axis arms" below. |
| `return_all_turns` | bool | `true` | Multi-solution `getPositionIK` only. If the limits of a joint span more than one full turn, `true` returns every equivalent angle `q + 2 pi k` inside the limits as a separate solution, and `false` returns only the equivalent closest to the seed. |

## What the calls return

All poses are poses of the tip frame in the base frame. A quaternion that is not of unit length is normalized.
Every solution of the solver is checked against the forward kinematics of the robot model inside the plugin before
it is returned. The tolerance is 1e-6 m and 1e-6 rad, and the errors measured in the tests are below 1e-8.

**Distance to the seed.** The distance between a solution and the seed is the Euclidean distance of the joint
vectors. For a continuous joint the difference is measured around the circle.

**`getPositionIK` with one solution.** The plugin applies the singularity filter and joint limits and returns the
remaining solution closest to the seed. It returns `NO_IK_SOLUTION` if there are no candidates left. For a seven-axis
group the redundant joint stays at its seed value in this call, and nothing is searched.

**`searchPositionIK`, all overloads.** The candidates are tried in order of distance to the seed. Without a
callback the first candidate is returned. With a callback each candidate is offered to the callback until one is
accepted. If consistency limits are given, a candidate must be within the limit of the seed in every joint. For a
seven-axis group the search is described under "Seven-axis arms". The first candidate is always evaluated, also when
the timeout is zero. The error code is `TIMED_OUT` if the timeout stopped the search, and `NO_IK_SOLUTION` if all
candidates were tried. The option `lock_redundant_joints` keeps the redundant joint at its seed value.

**`getPositionIK` with several solutions.** The call takes exactly one pose and returns all retained solutions inside
the joint limits, sorted by distance to the seed. For a six-axis group the discretization method has no effect. For a
seven-axis group it selects the values of the redundant joint.

| Method | Values of the redundant joint |
| --- | --- |
| `NO_DISCRETIZATION` | Only the seed value. |
| `ALL_DISCRETIZED` | The seed value, and a uniform grid over the whole range of the joint with the search resolution as the step, both ends included. |
| `SOME_DISCRETIZED` | The same as `ALL_DISCRETIZED`, because there is one redundant joint. |
| `ALL_RANDOM_SAMPLED` | The seed value, and as many uniformly random values in the range as the grid would have. |
| `SOME_RANDOM_SAMPLED` | The same as `ALL_RANDOM_SAMPLED`. |

The value `solution_percentage` of the result is the share of the tried values of the redundant joint for which at
least one solution was inside the limits. With the default resolution of 0.1 rad a discretized call solves about 60
six-axis problems and takes 2 to 4 ms.

**`getPositionFK`** returns the poses of links on the chain between the base frame and the tip frame.
`getLinkNames` lists these links, and `getJointNames` lists the six or seven joints from the base to the tip.

Two methods are added to the MoveIt interface for users who link the library directly. `solveAllNoLimits` returns
the solutions exactly as the solver gives them, with angles in [-pi, pi), ordered by the joint angles, and without
joint limits. It respects `include_near_singular` on six-axis groups. Its `regular` output describes the target
before filtering. Its last argument selects a solver without counts (see "Seven-axis arms"), which is used in the tests.
`forwardKinematics` returns the pose of the tip frame.

## Seven-axis arms

A seven-axis arm has one joint more than the pose determines. The plugin holds one joint, the redundant joint, at a
fixed angle. The other six joints then form a 6R arm, and the solver returns all their solutions. Any of the seven
joints can be the redundant joint. A near-singular six-joint subchain can belong to a regular seven-axis
configuration. Seven-axis groups therefore always keep the subchain solutions, even with
`lock_redundant_joints` enabled. The plugin does not apply a full seven-axis singularity test.

The redundant joint is chosen in this order.

1. A call of `setRedundantJoints` with exactly one joint, after `initialize`. The installed MoveIt version does not
   make this call itself. It is for users who create the plugin object in their own code.
2. The parameter `redundant_joint`.
3. The third joint of the chain. For the common arms with a shoulder, an elbow and a wrist this is the rotation of
   the upper arm.

The redundant joint must leave a 6R arm with isolated solutions. If the elbow joint of an arm with a spherical
shoulder and a spherical wrist is held, the six free joints have a continuum of solutions or none for every pose,
and the plugin reports every target as degenerate. Another joint has to be chosen for such an arm.

The six free joints form another 6R arm for every angle of the redundant joint, so the solver gets new links for
every angle. This takes a few microseconds, because the solver tests nothing when it is prepared. The solver has six
sets of retained joints. It counts during the queries how often the problem of each set passed its rank test, and a
query tries the first set that seldom failed. A failure at a degenerate target is not counted. The plugin makes the
first counts once when it starts, at an angle of the redundant joint that has no special value. Every thread starts
with these counts and keeps its own counts while the angle changes. A query still tests the set on its own target
and goes on to the fallback of the solver when the test fails, so the counts affect the time and not the solutions. In the tests, 5,082 targets on five arms gave the
same 31,542 solutions with the counts of the thread and with a solver that had no counts. Every joint was used as
the redundant joint, and its angle included the special values 0, 90 degrees, 180 degrees, and the joint limits. A
single query of a seven-axis arm takes 14 to 25 microseconds.

### How a search proceeds

A search (`searchPositionIK`, which `RobotState::setFromIK` and the Cartesian interpolator call) has three stages.

1. All seven joints are moved from the seed towards the target by at most 30 local steps of least norm. If this
   reaches the pose inside the joint limits, the joint vector reached is offered as the first candidate. This is the
   solution next to the seed, and the redundant joint moves with the other joints. The solver is not called, so
   this stage takes about 4 microseconds when the seed is close to a solution.
2. If this candidate does not exist or is refused, the solver is prepared for the seed angle of the redundant joint
   and for the angle reached in stage 1. The candidates of both angles are offered in order of distance to the seed.
3. The redundant joint is stepped outward from its seed value in both directions by the search resolution, inside
   its limits and its consistency limit, until a candidate is accepted or the timeout expires. The two ends of the
   range are tried last.

Stage 1 makes consecutive solutions along a Cartesian path stay close together. In the tests the seed was placed
within 0.02 rad of a solution, 300 times for each of five seven-axis arms. The search returned a solution farther
than 0.1 rad from the seed in none of the cases on four arms and in one case on the Kinova Gen3.

The parameter `seed_continuation: false` switches stage 1 off. The redundant joint then keeps its seed angle as long
as the other six joints have any solution there. Near a joint limit this solution can be one of another branch, far
from the seed. In the same test this happened for 3 to 13 percent of the seeds, and the Cartesian interpolator
completed 70 of 100 paths on the Franka Research 3 instead of 83. The option `lock_redundant_joints` also switches
stage 1 off for a query.

A search from a seed far from every solution usually needs stage 2 or stage 3. From random seeds it took 10 to 60
microseconds at the median and at most about 1 ms.

## Joint limits

The limits are those of the robot model at the time when the plugin starts, so limits from `joint_limits.yaml` are
used if MoveIt has applied them.

- The solver returns angles in [-pi, pi). For a joint with limits the plugin considers all equivalent angles
  `q + 2 pi k` inside the limits. A joint with the limits 0.4 to 4.6 rad is therefore handled correctly, and so is a
  joint that may turn two full turns.
- The single-solution call and the search use, for each solution of the solver, the equivalent closest to the seed.
- The multi-solution call returns every equivalent as a separate solution (parameter `return_all_turns`). For an arm
  on which all six joints have the range -2 pi to 2 pi this gives up to 64 joint vectors for one solution of the
  solver.
- A continuous joint has no limits. Its angle is returned in [-pi, pi).
- A solution that is outside a limit by less than 1e-7 rad is moved onto the limit.
- The seed does not have to be inside the limits. The seed value of the redundant joint is moved into its limits.

## Singular configurations

For a six-axis group the plugin checks each solution separately. It excludes a configuration when the smallest
singular value of its 6 × 6 spatial Jacobian is at most 0.001. Each column is `[origin × axis, axis]`, with
joint origins in meters and unit axes expressed in the group's base frame. This threshold depends on the frame
and length units. Other branches at the same pose remain available. If every branch is filtered out, the query can
return no solution even for a reachable pose.

To include these configurations, set the option on the planning group in `kinematics.yaml`.

```yaml
arm:
  kinematics_solver: ufca_ik_kinematics_plugin/UfcaIKKinematicsPlugin
  include_near_singular: true
```

At a singular configuration the solutions of a pose can form a continuum. An example is a spherical wrist with its
middle joint at zero, where only the sum of the two outer wrist angles is determined. The solver returns single
members of such a continuum, or no solution at all, and it reports the target as degenerate. For a query with a
seed the plugin also refines that seed towards the target. The result must reproduce the pose and pass the same
filter as the other solutions. Enabling `include_near_singular` lets a six-axis arm return a member of the
continuum close to the seed when this refinement succeeds. The set of solutions of a
degenerate target is not complete, and which members the solver returns can depend on its counts, that is, on the
earlier queries.

Close to a singular configuration two solutions lie close together. The solver treats solutions within 1e-5 rad as
one solution.

## Threads

After `initialize` the query methods change nothing in the object except the counts of the solver, which are atomic,
and every query works in buffers of its own thread. The same plugin object can be used from several threads at the
same time. The counts decide which set of retained joints a query tries first. The time of a query can therefore
depend on the earlier queries, and the solutions of a regular target do not. `initialize`, `setRedundantJoints` and
`setSearchDiscretization` must not run at the same time as a query.

## What is not supported

- Groups with a prismatic, planar or floating joint, groups with a mimic joint, groups with fewer than six or more
  than seven active joints, and groups that are not one chain. `initialize` returns false and prints the reason.
- More than one tip frame, and more than one pose in a query.
- Seven-axis groups with more than one redundant joint.
- Approximate solutions (`return_approximate_solution`) and position-only inverse kinematics. The option is ignored.
- Cost functions of `searchPositionIK` (`IKCostFn`). MoveIt reports an error if one is passed.
- A change of the joint limits after the plugin has started.

## Tests

`colcon test --packages-select ufca_ik_kinematics_plugin` runs two test programs. `test_ufca_ik_plugin` builds robot
models from the URDF files in `test/robots` and from generated URDF text, and it compares the plugin with
`moveit::core::RobotState`. It also loads the plugin through pluginlib by its name. `test_moveit_integration` selects
the plugin with the parameters of `kinematics.yaml`, lets MoveIt load it, calls `RobotState::setFromIK`, and
compares it with the KDL plugin.

The URDF files in `test/robots` are unmodified copies of files of the `ufca_ik` repository. They describe the
kinematics of the arms only.

## License and citation

The package and the solver are released under the MIT license. If you use them, please cite the paper "Unified,
fast, and complete algebraic inverse kinematics for 6R manipulators" (see the repository for the current reference).
