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

add_library(cfd2d_reconstruction src/reconstruction/muscl.cpp)
target_include_directories(cfd2d_reconstruction PUBLIC src)
target_compile_options(cfd2d_reconstruction PRIVATE -Wall -Wextra -Wpedantic)

# ---- tests ----
if(CFD2D_BUILD_TESTS)
  enable_testing()
  add_executable(cfd2d_tests tests/test_main.cpp tests/test_gas.cpp tests/test_roe.cpp tests/test_muscl.cpp tests/test_diagnostics.cpp)
  target_include_directories(cfd2d_tests PRIVATE third_party verification)
  target_link_libraries(cfd2d_tests PRIVATE cfd2d_flux cfd2d_reconstruction)
  target_compile_options(cfd2d_tests PRIVATE -Wall -Wextra)
  add_test(NAME unit COMMAND cfd2d_tests)
endif()

# ---- verification: MMS order-of-accuracy study (tools/mms/run_order_study.py) ----
add_executable(mms_euler verification/mms/mms_euler.cpp)
target_include_directories(mms_euler PRIVATE verification)
target_link_libraries(mms_euler PRIVATE cfd2d_flux cfd2d_reconstruction)
target_compile_options(mms_euler PRIVATE -Wall -Wextra)

# optional: Newton-Krylov (--integrator newton) through PETSc.
# configure with  -DCFD2D_WITH_PETSC=ON  and PKG_CONFIG_PATH=$PETSC_DIR/$PETSC_ARCH/lib/pkgconfig
option(CFD2D_WITH_PETSC "Build the PETSc Newton-Krylov integrator in mms_euler" OFF)
if(CFD2D_WITH_PETSC)
  find_package(PkgConfig REQUIRED)
  pkg_check_modules(PETSC REQUIRED IMPORTED_TARGET PETSc)
  find_package(MPI REQUIRED COMPONENTS CXX)
  target_link_libraries(mms_euler PRIVATE PkgConfig::PETSC MPI::MPI_CXX)
  target_compile_definitions(mms_euler PRIVATE CFD2D_WITH_PETSC)
endif()

# ---- verification: 1D Sod shock tube (tools/sod/run_sod.py) ----
add_executable(sod1d verification/sod/sod1d.cpp)
target_link_libraries(sod1d PRIVATE cfd2d_flux cfd2d_reconstruction)
target_compile_options(sod1d PRIVATE -Wall -Wextra)
