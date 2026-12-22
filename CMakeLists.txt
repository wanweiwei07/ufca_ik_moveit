cmake_minimum_required(VERSION 3.16)
project(ufca_ik_kinematics_plugin)

if(NOT CMAKE_CXX_STANDARD)
  set(CMAKE_CXX_STANDARD 17)
endif()
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# colcon builds without optimization unless a build type is given; the solver core needs optimization.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  message(STATUS "${PROJECT_NAME}: no build type given, using Release")
  set(CMAKE_BUILD_TYPE Release)
endif()

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  add_compile_options(-Wall -Wextra -Wpedantic)
endif()

option(UFCA_IK_MARCH_NATIVE "Compile the solver core with -march=native (the binary then runs only on this kind of CPU)" OFF)

find_package(ament_cmake REQUIRED)
find_package(Eigen3 REQUIRED)
find_package(generate_parameter_library REQUIRED)
find_package(geometry_msgs REQUIRED)
find_package(moveit_core REQUIRED)
find_package(moveit_msgs REQUIRED)
find_package(pluginlib REQUIRED)
find_package(rclcpp REQUIRED)

# Parameters of the plugin: the header ufca_ik_kinematics_plugin/ufca_ik_kinematics_parameters.hpp is generated.
generate_parameter_library(ufca_ik_kinematics_parameters src/ufca_ik_kinematics_parameters.yaml)

# The solver core third_party/ufca_ik/ufca_ik.cpp with its headers dq_cases.h and dq_dixon_table.h is an UNMODIFIED copy
# of the files of ufca_ik/cpp/ of https://github.com/wanweiwei07/ufca_ik (MIT license, see third_party/ufca_ik/LICENSE).
# It needs only the C++ standard library and is compiled into the plugin library.  -ffp-contract=off: no multiplication
# is merged with an addition, so that the results are the same on every processor.  Its symbols are hidden, so that the plugin does not
# clash with another copy of the solver in the same process.
# src/ufca_ik_core_unit.cpp includes the core and adds one function that needs the internal types of the core.
add_library(ufca_ik_kinematics_plugin SHARED
  src/ufca_ik_kinematics_plugin.cpp
  src/ufca_ik_core_unit.cpp)
set(UFCA_IK_CORE_OPTIONS -O3 -ffp-contract=off -fvisibility=hidden -w)
if(UFCA_IK_MARCH_NATIVE)
  list(APPEND UFCA_IK_CORE_OPTIONS -march=native)
endif()
set_source_files_properties(src/ufca_ik_core_unit.cpp PROPERTIES
  COMPILE_OPTIONS "${UFCA_IK_CORE_OPTIONS}"
  OBJECT_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/third_party/ufca_ik/ufca_ik.cpp;${CMAKE_CURRENT_SOURCE_DIR}/third_party/ufca_ik/dq_cases.h;${CMAKE_CURRENT_SOURCE_DIR}/third_party/ufca_ik/dq_dixon_table.h")

target_include_directories(ufca_ik_kinematics_plugin PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<INSTALL_INTERFACE:include/${PROJECT_NAME}>)
target_link_libraries(ufca_ik_kinematics_plugin
  PUBLIC
    Eigen3::Eigen
    moveit_core::moveit_kinematics_base
    moveit_core::moveit_robot_model
    rclcpp::rclcpp
    ${geometry_msgs_TARGETS}
    ${moveit_msgs_TARGETS}
  PRIVATE
    pluginlib::pluginlib
    ufca_ik_kinematics_parameters)

pluginlib_export_plugin_description_file(moveit_core ufca_ik_kinematics_plugin_description.xml)

install(TARGETS ufca_ik_kinematics_plugin ufca_ik_kinematics_parameters
  EXPORT ${PROJECT_NAME}Targets
  ARCHIVE DESTINATION lib
  LIBRARY DESTINATION lib
  RUNTIME DESTINATION bin)
install(DIRECTORY include/ DESTINATION include/${PROJECT_NAME})
install(DIRECTORY config DESTINATION share/${PROJECT_NAME})

if(BUILD_TESTING)
  find_package(ament_cmake_gtest REQUIRED)
  find_package(moveit_ros_planning REQUIRED)
  find_package(srdfdom REQUIRED)
  find_package(urdf REQUIRED)

  # The plugin called directly and through pluginlib, on robot models built from the URDF files of test/robots.
  ament_add_gtest(test_ufca_ik_plugin test/test_ufca_ik_plugin.cpp TIMEOUT 600)
  if(TARGET test_ufca_ik_plugin)
    target_compile_definitions(test_ufca_ik_plugin PRIVATE
      UFCA_IK_TEST_ROBOTS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/test/robots")
    target_link_libraries(test_ufca_ik_plugin
      ufca_ik_kinematics_plugin
      moveit_core::moveit_robot_model
      moveit_core::moveit_robot_state
      pluginlib::pluginlib
      srdfdom::srdfdom
      urdf::urdf)
  endif()

  # The plugin selected by one line of kinematics.yaml and used through moveit::core::RobotState::setFromIK and
  # the Cartesian interpolator of MoveIt (with the KDL plugin of moveit_kinematics as the reference, found at run
  # time through pluginlib).
  ament_add_gtest(test_moveit_integration test/test_moveit_integration.cpp TIMEOUT 300)
  if(TARGET test_moveit_integration)
    target_compile_definitions(test_moveit_integration PRIVATE
      UFCA_IK_TEST_ROBOTS_DIR="${CMAKE_CURRENT_SOURCE_DIR}/test/robots")
    target_link_libraries(test_moveit_integration
      moveit_core::moveit_robot_model
      moveit_core::moveit_robot_state
      moveit_ros_planning::moveit_robot_model_loader
      rclcpp::rclcpp
      urdf::urdf)
  endif()

  # dump_solutions: writes targets and the solutions of the solver for the comparison with the Python reference.
  # solve_at: solves the pose of one given joint vector (a debugging aid).  Both are used by the scripts in tools/.
  foreach(tool dump_solutions solve_at)
    add_executable(${tool} test/${tool}.cpp)
    target_link_libraries(${tool}
      ufca_ik_kinematics_plugin
      moveit_core::moveit_robot_model
      moveit_core::moveit_robot_state
      srdfdom::srdfdom
      urdf::urdf)
    install(TARGETS ${tool} RUNTIME DESTINATION lib/${PROJECT_NAME})
  endforeach()
endif()

ament_export_targets(${PROJECT_NAME}Targets HAS_LIBRARY_TARGET)
ament_export_dependencies(Eigen3 generate_parameter_library geometry_msgs moveit_core moveit_msgs pluginlib rclcpp)
ament_package()
