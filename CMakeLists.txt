cmake_minimum_required(VERSION 3.19)  # string(JSON) for the regression case list
project(cfd2d LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type" FORCE)
endif()

option(CFD2D_BUILD_TESTS "Build unit tests" ON)

# Link-time optimization lets the face loops inline roeFlux / reconstruction across
# translation units. It does not change floating-point results (bitwise identical).
option(CFD2D_LTO "Enable link-time optimization when supported" ON)
if(CFD2D_LTO)
  include(CheckIPOSupported)
  check_ipo_supported(RESULT CFD2D_IPO_OK OUTPUT CFD2D_IPO_MSG)
  if(CFD2D_IPO_OK)
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)
  else()
    message(STATUS "LTO not supported: ${CFD2D_IPO_MSG}")
  endif()
endif()

# -march=native: measured about as fast as the portable LTO build (see verification/performance),
# and it enables FMA contraction, so results differ from
# a portable build at the 1e-15 level, and the binary may not run on other CPUs.
option(CFD2D_NATIVE "Compile with -march=native" OFF)
if(CFD2D_NATIVE)
  add_compile_options(-march=native)
endif()

# ---- library: one target per module as modules are added ----
add_library(cfd2d_flux src/flux/roe.cpp src/flux/riemann.cpp)
target_include_directories(cfd2d_flux PUBLIC src)
target_compile_options(cfd2d_flux PRIVATE -Wall -Wextra -Wpedantic)

add_library(cfd2d_reconstruction src/reconstruction/muscl.cpp)
target_include_directories(cfd2d_reconstruction PUBLIC src)
target_compile_options(cfd2d_reconstruction PRIVATE -Wall -Wextra -Wpedantic)

# structured-grid flow solver: mesh, boundary conditions, viscous flux, residual / time stepping, I/O
add_library(cfd2d_solver
  src/mesh/structured_mesh.cpp src/bc/boundary.cpp src/viscous/viscous.cpp src/turbulence/spalart_allmaras.cpp
  src/solver/flow_solver.cpp src/solver/flow_solver_sa.cpp src/solver/case_setup.cpp src/io/config.cpp src/io/output.cpp)
target_include_directories(cfd2d_solver PUBLIC src)
target_link_libraries(cfd2d_solver PUBLIC cfd2d_flux cfd2d_reconstruction)
target_compile_options(cfd2d_solver PRIVATE -Wall -Wextra -Wpedantic)

add_executable(cfd2d src/app/main.cpp)
target_link_libraries(cfd2d PRIVATE cfd2d_solver)

# order-of-accuracy check of the flow solver (Euler / Navier-Stokes MMS, Cartesian or wavy grid)
add_executable(ns_mms verification/ns_mms/ns_mms.cpp)
target_include_directories(ns_mms PRIVATE verification)
target_link_libraries(ns_mms PRIVATE cfd2d_solver)

# domain decomposition (no MPI inside, so the serial unit tests can check it)
add_library(cfd2d_parallel verification/parallel/local_mesh.cpp)
target_include_directories(cfd2d_parallel PUBLIC src verification)
target_compile_options(cfd2d_parallel PRIVATE -Wall -Wextra)
# METIS for --partition metis, e.g. from PETSc --download-metis:
#   -DCFD2D_METIS_DIR=$HOME/opt/petsc-3.22.2/arch-opt
set(CFD2D_METIS_DIR "" CACHE PATH "METIS install prefix (include/metis.h, lib/libmetis)")
find_path(METIS_INCLUDE_DIR metis.h HINTS ${CFD2D_METIS_DIR}/include)
find_library(METIS_LIBRARY metis HINTS ${CFD2D_METIS_DIR}/lib)
if(METIS_INCLUDE_DIR AND METIS_LIBRARY)
  message(STATUS "METIS: ${METIS_LIBRARY}")
  target_include_directories(cfd2d_parallel PRIVATE ${METIS_INCLUDE_DIR})
  target_link_libraries(cfd2d_parallel PUBLIC ${METIS_LIBRARY})
  target_compile_definitions(cfd2d_parallel PRIVATE CFD2D_WITH_METIS)
  if(CFD2D_METIS_DIR)
    set_target_properties(cfd2d_parallel PROPERTIES INTERFACE_LINK_OPTIONS "-Wl,-rpath,${CFD2D_METIS_DIR}/lib")
  endif()
else()
  message(STATUS "METIS not found: only --partition block is available")
endif()

# ---- tests ----
if(CFD2D_BUILD_TESTS)
  enable_testing()
  add_executable(cfd2d_tests tests/test_main.cpp tests/test_gas.cpp tests/test_roe.cpp tests/test_muscl.cpp tests/test_diagnostics.cpp
                 tests/test_partition.cpp tests/test_solver_modules.cpp tests/test_turbulence.cpp tests/test_unsteady.cpp tests/test_flux_riemann.cpp)
  target_include_directories(cfd2d_tests PRIVATE third_party verification)
  target_link_libraries(cfd2d_tests PRIVATE cfd2d_flux cfd2d_reconstruction cfd2d_parallel cfd2d_solver)
  target_compile_options(cfd2d_tests PRIVATE -Wall -Wextra)
  target_compile_definitions(cfd2d_tests PRIVATE CFD2D_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
  add_test(NAME unit COMMAND cfd2d_tests)

  # benchmark regression: one ctest per case in tests/regression/cases.json
  # (pending cases exit with 77 and are reported as skipped)
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  file(READ ${CMAKE_SOURCE_DIR}/tests/regression/cases.json CFD2D_CASES_JSON)
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/tests/regression/cases.json)
  string(JSON CFD2D_NCASES LENGTH "${CFD2D_CASES_JSON}")
  math(EXPR CFD2D_LAST "${CFD2D_NCASES} - 1")
  foreach(i RANGE ${CFD2D_LAST})
    string(JSON name MEMBER "${CFD2D_CASES_JSON}" ${i})
    if(NOT name MATCHES "^_")
      add_test(NAME regression.${name}
               COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tools/regression/run_regression.py
                       --build-dir ${CMAKE_BINARY_DIR} --case ${name})
      set_tests_properties(regression.${name} PROPERTIES SKIP_RETURN_CODE 77)
    endif()
  endforeach()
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
target_include_directories(sod1d PRIVATE verification)
target_link_libraries(sod1d PRIVATE cfd2d_flux cfd2d_reconstruction)
target_compile_options(sod1d PRIVATE -Wall -Wextra)

# ---- verification: MPI version of the MMS harness + serial-equivalence tests ----
find_package(MPI COMPONENTS CXX)
if(MPI_CXX_FOUND)
  add_executable(mms_mpi verification/parallel/mms_mpi.cpp)
  target_link_libraries(mms_mpi PRIVATE cfd2d_flux cfd2d_reconstruction cfd2d_parallel MPI::MPI_CXX)
  target_compile_options(mms_mpi PRIVATE -Wall -Wextra)
  if(CFD2D_BUILD_TESTS)
    set(CFD2D_PARTITIONS block)
    if(METIS_INCLUDE_DIR AND METIS_LIBRARY)
      list(APPEND CFD2D_PARTITIONS metis)
    endif()
    foreach(np 1 2 4 8)
      foreach(p ${CFD2D_PARTITIONS})
        add_test(NAME parallel.np${np}.${p}
                 COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tools/parallel/check_parallel.py
                         --build-dir ${CMAKE_BINARY_DIR} --mpiexec ${MPIEXEC_EXECUTABLE} --np ${np} --partition ${p})
      endforeach()
    endforeach()
  endif()
else()
  message(STATUS "MPI not found: mms_mpi not built")
endif()
