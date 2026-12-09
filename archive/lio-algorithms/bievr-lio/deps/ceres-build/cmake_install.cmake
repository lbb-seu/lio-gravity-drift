# Install script for directory: /workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0

# Set the install prefix
if(NOT DEFINED CMAKE_INSTALL_PREFIX)
  set(CMAKE_INSTALL_PREFIX "/workspace/algorithms/bievr-lio/deps/install")
endif()
string(REGEX REPLACE "/$" "" CMAKE_INSTALL_PREFIX "${CMAKE_INSTALL_PREFIX}")

# Set the install configuration name.
if(NOT DEFINED CMAKE_INSTALL_CONFIG_NAME)
  if(BUILD_TYPE)
    string(REGEX REPLACE "^[^A-Za-z0-9_]+" ""
           CMAKE_INSTALL_CONFIG_NAME "${BUILD_TYPE}")
  else()
    set(CMAKE_INSTALL_CONFIG_NAME "Release")
  endif()
  message(STATUS "Install configuration: \"${CMAKE_INSTALL_CONFIG_NAME}\"")
endif()

# Set the component getting installed.
if(NOT CMAKE_INSTALL_COMPONENT)
  if(COMPONENT)
    message(STATUS "Install component: \"${COMPONENT}\"")
    set(CMAKE_INSTALL_COMPONENT "${COMPONENT}")
  else()
    set(CMAKE_INSTALL_COMPONENT)
  endif()
endif()

# Install shared libraries without execute permission?
if(NOT DEFINED CMAKE_INSTALL_SO_NO_EXE)
  set(CMAKE_INSTALL_SO_NO_EXE "1")
endif()

# Is this installation the result of a crosscompile?
if(NOT DEFINED CMAKE_CROSSCOMPILING)
  set(CMAKE_CROSSCOMPILING "FALSE")
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xUnspecifiedx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib/cmake/Ceres" TYPE FILE FILES
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/cmake/FindSuiteSparse.cmake"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/cmake/FindMETIS.cmake"
    )
endif()

if(NOT CMAKE_INSTALL_LOCAL_ONLY)
  # Include the install script for the subdirectory.
  include("/workspace/algorithms/bievr-lio/deps/ceres-build/internal/ceres/cmake_install.cmake")
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xUnspecifiedx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/include/ceres" TYPE FILE FILES
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/autodiff_cost_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/autodiff_first_order_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/autodiff_manifold.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/c_api.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/ceres.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/conditioned_cost_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/constants.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/context.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/cost_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/cost_function_to_functor.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/covariance.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/crs_matrix.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/cubic_interpolation.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/dynamic_autodiff_cost_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/dynamic_cost_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/dynamic_cost_function_to_functor.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/dynamic_numeric_diff_cost_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/evaluation_callback.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/first_order_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/gradient_checker.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/gradient_problem.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/gradient_problem_solver.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/iteration_callback.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/jet.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/jet_fwd.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/line_manifold.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/loss_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/manifold.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/manifold_test_utils.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/normal_prior.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/numeric_diff_cost_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/numeric_diff_first_order_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/numeric_diff_options.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/ordered_groups.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/problem.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/product_manifold.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/rotation.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/sized_cost_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/solver.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/sphere_manifold.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/tiny_solver.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/tiny_solver_autodiff_function.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/tiny_solver_cost_function_adapter.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/types.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/version.h"
    )
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xUnspecifiedx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/include/ceres/internal" TYPE FILE FILES
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/array_selector.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/autodiff.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/disable_warnings.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/eigen.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/euler_angles.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/fixed_array.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/householder_vector.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/integer_sequence_algorithm.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/jet_traits.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/line_parameterization.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/memory.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/numeric_diff.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/parameter_dims.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/port.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/reenable_warnings.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/sphere_manifold_functions.h"
    "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/include/ceres/internal/variadic_evaluate.h"
    )
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xUnspecifiedx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/include" TYPE DIRECTORY FILES "/workspace/algorithms/bievr-lio/deps/ceres-build/include/")
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xUnspecifiedx" OR NOT CMAKE_INSTALL_COMPONENT)
  if(EXISTS "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/cmake/Ceres/CeresTargets.cmake")
    file(DIFFERENT EXPORT_FILE_CHANGED FILES
         "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/cmake/Ceres/CeresTargets.cmake"
         "/workspace/algorithms/bievr-lio/deps/ceres-build/CMakeFiles/Export/lib/cmake/Ceres/CeresTargets.cmake")
    if(EXPORT_FILE_CHANGED)
      file(GLOB OLD_CONFIG_FILES "$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/cmake/Ceres/CeresTargets-*.cmake")
      if(OLD_CONFIG_FILES)
        message(STATUS "Old export file \"$ENV{DESTDIR}${CMAKE_INSTALL_PREFIX}/lib/cmake/Ceres/CeresTargets.cmake\" will be replaced.  Removing files [${OLD_CONFIG_FILES}].")
        file(REMOVE ${OLD_CONFIG_FILES})
      endif()
    endif()
  endif()
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib/cmake/Ceres" TYPE FILE FILES "/workspace/algorithms/bievr-lio/deps/ceres-build/CMakeFiles/Export/lib/cmake/Ceres/CeresTargets.cmake")
  if("${CMAKE_INSTALL_CONFIG_NAME}" MATCHES "^([Rr][Ee][Ll][Ee][Aa][Ss][Ee])$")
    file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib/cmake/Ceres" TYPE FILE FILES "/workspace/algorithms/bievr-lio/deps/ceres-build/CMakeFiles/Export/lib/cmake/Ceres/CeresTargets-release.cmake")
  endif()
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xUnspecifiedx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib/cmake/Ceres" TYPE FILE RENAME "CeresConfig.cmake" FILES "/workspace/algorithms/bievr-lio/deps/ceres-build/CeresConfig-install.cmake")
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xUnspecifiedx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib/cmake/Ceres" TYPE FILE FILES "/workspace/algorithms/bievr-lio/deps/ceres-build/CeresConfigVersion.cmake")
endif()

if("x${CMAKE_INSTALL_COMPONENT}x" STREQUAL "xUnspecifiedx" OR NOT CMAKE_INSTALL_COMPONENT)
  file(INSTALL DESTINATION "${CMAKE_INSTALL_PREFIX}/lib/cmake/Ceres" TYPE FILE FILES "/workspace/algorithms/bievr-lio/deps/ceres-solver-2.2.0/cmake/FindGlog.cmake")
endif()

if(CMAKE_INSTALL_COMPONENT)
  set(CMAKE_INSTALL_MANIFEST "install_manifest_${CMAKE_INSTALL_COMPONENT}.txt")
else()
  set(CMAKE_INSTALL_MANIFEST "install_manifest.txt")
endif()

string(REPLACE ";" "\n" CMAKE_INSTALL_MANIFEST_CONTENT
       "${CMAKE_INSTALL_MANIFEST_FILES}")
file(WRITE "/workspace/algorithms/bievr-lio/deps/ceres-build/${CMAKE_INSTALL_MANIFEST}"
     "${CMAKE_INSTALL_MANIFEST_CONTENT}")
