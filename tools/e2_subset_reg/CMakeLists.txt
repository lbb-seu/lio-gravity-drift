cmake_minimum_required(VERSION 3.16)
project(e2_subset_reg LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Eigen3 REQUIRED)
find_package(PCL 1.10 REQUIRED COMPONENTS common kdtree)
find_package(OpenMP REQUIRED)

add_library(e2_core INTERFACE)
target_include_directories(e2_core INTERFACE
  ${CMAKE_CURRENT_SOURCE_DIR}/include
  ${EIGEN3_INCLUDE_DIRS}
  ${PCL_INCLUDE_DIRS}
)
target_link_libraries(e2_core INTERFACE
  ${PCL_LIBRARIES}
  OpenMP::OpenMP_CXX
)
target_compile_options(e2_core INTERFACE -O3 -Wall -Wextra -Wno-unused-parameter)

add_executable(e2_reg_cli src/e2_reg_cli.cpp)
target_link_libraries(e2_reg_cli PRIVATE e2_core)

add_executable(e2_unit_tests tests/e2_unit_tests.cpp)
target_link_libraries(e2_unit_tests PRIVATE e2_core)
