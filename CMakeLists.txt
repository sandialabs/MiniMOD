cmake_minimum_required(VERSION 3.10)

project(minimod LANGUAGES CXX)

option(ENABLE_MPI_PART "Enable MPI partitioned communication backend when supported" ON)
option(ENABLE_OPENMP "Enable OpenMP threading backend when available" ON)
option(ENABLE_OPEN_SHMEM "Enable OpenSHMEM" OFF)
option(ENABLE_CRAY_SHMEM "Enable Cray SHMEM" OFF)
option(ENABLE_NATIVE_TUNING "Enable -march=native/-mtune=native" OFF)

if(DEFINED BUILD AND NOT DEFINED CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "${BUILD}" CACHE STRING "Build type" FORCE)
endif()

if(NOT DEFINED CMAKE_BUILD_TYPE OR CMAKE_BUILD_TYPE STREQUAL "")
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS Debug Release RelWithDebInfo MinSizeRel)
message(STATUS "CMAKE_BUILD_TYPE: ${CMAKE_BUILD_TYPE}")

set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(MPI REQUIRED)
find_package(Threads REQUIRED)

if(ENABLE_OPENMP)
    find_package(OpenMP QUIET COMPONENTS CXX)
    if(OpenMP_CXX_FOUND)
        message(STATUS "OpenMP support enabled")
    else()
        message(STATUS "OpenMP not found; the openmp threading backend will be unavailable")
    endif()
endif()

include(CheckCXXSourceCompiles)
set(MPI_SUPPORTS_PARTITIONED_COMM OFF)
if(ENABLE_MPI_PART)
    set(CMAKE_REQUIRED_INCLUDES ${MPI_CXX_INCLUDE_DIRS})
    set(CMAKE_REQUIRED_LIBRARIES MPI::MPI_CXX)
    set(MPI_VERSION_TEST_CODE "
#include <mpi.h>
#if MPI_VERSION >= 4
int main() { return 0; }
#else
#error \"MPI version is less than 4.0\"
#endif
")
    check_cxx_source_compiles("${MPI_VERSION_TEST_CODE}" MPI_SUPPORTS_PARTITIONED_COMM)
    unset(CMAKE_REQUIRED_INCLUDES)
    unset(CMAKE_REQUIRED_LIBRARIES)
endif()

if(MPI_SUPPORTS_PARTITIONED_COMM)
    message(STATUS "MPI version supports partitioned communication (MPI 4.0 or greater).")
else()
    message(STATUS "MPI version does not support partitioned communication (requires MPI 4.0 or greater).")
endif()

set(SRC_DIR "${CMAKE_SOURCE_DIR}/src")
set(OBJ_DIR "${CMAKE_BINARY_DIR}/obj")

file(MAKE_DIRECTORY "${OBJ_DIR}/kernel")
file(MAKE_DIRECTORY "${OBJ_DIR}/granularity")
file(MAKE_DIRECTORY "${OBJ_DIR}/communication")
file(MAKE_DIRECTORY "${OBJ_DIR}/threading")
file(MAKE_DIRECTORY "${OBJ_DIR}/utility")

set(KERNEL_SOURCES
    ${SRC_DIR}/kernel/kernel_heat_diffusion_2d.cpp
    ${SRC_DIR}/kernel/kernel_heat_diffusion_3d.cpp
    ${SRC_DIR}/kernel/kernel_jacobi_residual_2d.cpp
    ${SRC_DIR}/kernel/kernel_collective_bench.cpp
    ${SRC_DIR}/kernel/kernel_channel_bench.cpp
    ${SRC_DIR}/kernel/kernel_granularity_bench.cpp
    ${SRC_DIR}/kernel/kernel_cmb.cpp
    ${SRC_DIR}/kernel/kernel_partitioned_send_bench.cpp
)

set(GRANULARITY_SOURCES
    ${SRC_DIR}/granularity/gran_bulk.cpp
    ${SRC_DIR}/granularity/gran_fine.cpp
    ${SRC_DIR}/granularity/gran_bins.cpp
    ${SRC_DIR}/granularity/gran_bins_nminus.cpp
    ${SRC_DIR}/granularity/gran_offload.cpp
    ${SRC_DIR}/granularity/gran_offload_bins.cpp
    ${SRC_DIR}/granularity/gran_offload_bins_nminus.cpp
)

set(COMMUNICATION_SOURCES
    ${SRC_DIR}/communication/comm_mpi_pt2pt.cpp
    ${SRC_DIR}/communication/comm_mpi_rma.cpp
    ${SRC_DIR}/communication/comm_mpi_pers.cpp
)

if(ENABLE_MPI_PART AND MPI_SUPPORTS_PARTITIONED_COMM)
    list(APPEND COMMUNICATION_SOURCES ${SRC_DIR}/communication/comm_mpi_part.cpp)
endif()

if(ENABLE_OPEN_SHMEM)
    list(APPEND COMMUNICATION_SOURCES ${SRC_DIR}/communication/comm_openshmem.cpp)
endif()

if(ENABLE_CRAY_SHMEM)
    list(APPEND COMMUNICATION_SOURCES ${SRC_DIR}/communication/comm_crayshmem.cpp)
endif()

set(THREADING_SOURCES
    ${SRC_DIR}/threading/threads_openmp.cpp
    ${SRC_DIR}/threading/threads_pthreads.cpp
)

set(UTILITY_SOURCES
    ${SRC_DIR}/utility/util_queue.cpp
    ${SRC_DIR}/utility/util_ring.cpp
)

set(SOURCES
    ${SRC_DIR}/driver.cpp
    ${SRC_DIR}/kernel.cpp
    ${SRC_DIR}/gran.cpp
    ${SRC_DIR}/comm.cpp
    ${SRC_DIR}/threads.cpp
    ${KERNEL_SOURCES}
    ${GRANULARITY_SOURCES}
    ${COMMUNICATION_SOURCES}
    ${THREADING_SOURCES}
    ${UTILITY_SOURCES}
)

add_executable(minimod ${SOURCES})

target_link_libraries(minimod PRIVATE MPI::MPI_CXX Threads::Threads)
target_compile_definitions(minimod PRIVATE HAVE_MPI)

if(ENABLE_MPI_PART AND MPI_SUPPORTS_PARTITIONED_COMM)
    target_compile_definitions(minimod PRIVATE HAVE_MPI_PART HAVE_MPI_PARTITIONED_COMM)
endif()

if(OpenMP_CXX_FOUND)
    target_link_libraries(minimod PRIVATE OpenMP::OpenMP_CXX)
    target_compile_definitions(minimod PRIVATE HAVE_OMP)
endif()

if(ENABLE_OPEN_SHMEM)
    target_compile_definitions(minimod PRIVATE HAVE_OSHMEM)
    target_link_libraries(minimod PRIVATE oshmem)
endif()

if(ENABLE_CRAY_SHMEM)
    target_compile_definitions(minimod PRIVATE HAVE_CRAY_SHMEM)
endif()

if(ENABLE_NATIVE_TUNING AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(minimod PRIVATE -march=native -mtune=native)
endif()

add_custom_target(clean_all
    COMMAND ${CMAKE_COMMAND} -E remove -f ${OBJ_DIR}/*.o minimod
    COMMENT "Cleaning build files"
)
