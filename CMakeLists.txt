cmake_minimum_required(VERSION 3.16)
project(cfd2d LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type" FORCE)
endif()

option(CFD2D_BUILD_TESTS "Build unit tests" ON)

# ---- library: one target per module as modules are added ----
add_library(cfd2d_flux src/flux/roe.cpp)
target_include_directories(cfd2d_flux PUBLIC src)
target_compile_options(cfd2d_flux PRIVATE -Wall -Wextra -Wpedantic)

# ---- tests ----
if(CFD2D_BUILD_TESTS)
  enable_testing()
  add_executable(cfd2d_tests tests/test_main.cpp tests/test_roe.cpp)
  target_include_directories(cfd2d_tests PRIVATE third_party)
  target_link_libraries(cfd2d_tests PRIVATE cfd2d_flux)
  target_compile_options(cfd2d_tests PRIVATE -Wall -Wextra)
  add_test(NAME unit COMMAND cfd2d_tests)
endif()
