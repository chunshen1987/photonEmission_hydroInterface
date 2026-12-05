cmake_minimum_required (VERSION 3.10)
project (PhotonEmission LANGUAGES CXX C)

set(libname "hydro_photonEmission")
set(exename "hydro_photonEmission.e")

# require C++11
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package (GSL REQUIRED)
find_package (HDF5 REQUIRED)
include_directories(${HDF5_INCLUDE_DIRS})

if ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
    if (CMAKE_CXX_COMPILER_VERSION VERSION_LESS 6.0)
        message(FATAL_ERROR "Insufficient gcc version")
    endif()
endif()

set (CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_HOME_DIRECTORY}")
set (CMAKE_INSTALL_PREFIX "${CMAKE_HOME_DIRECTORY}")
set (CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_PREFIX}/lib")
message("prefix = " ${CMAKE_INSTALL_PREFIX})
message("rpath = " ${CMAKE_INSTALL_RPATH})

option (link_with_lib "Link executable with library" ON)
option (use_openmp "Run the fluid-cell loops on several threads with OpenMP" ON)

if (use_openmp)
    find_package (OpenMP COMPONENTS CXX)
    if (NOT OpenMP_CXX_FOUND AND APPLE)
        # Apple Clang has no OpenMP runtime; use Homebrew's libomp if present.
        execute_process (COMMAND brew --prefix libomp
                         OUTPUT_VARIABLE LIBOMP_PREFIX
                         OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
        if (LIBOMP_PREFIX AND EXISTS "${LIBOMP_PREFIX}/include/omp.h")
            set (OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${LIBOMP_PREFIX}/include")
            set (OpenMP_CXX_LIB_NAMES "omp")
            set (OpenMP_omp_LIBRARY "${LIBOMP_PREFIX}/lib/libomp.dylib")
            find_package (OpenMP COMPONENTS CXX)
        endif ()
    endif ()
    if (OpenMP_CXX_FOUND)
        message (STATUS "OpenMP found: the fluid-cell loops run in parallel")
    else ()
        message (WARNING "OpenMP not found: building a serial executable")
    endif ()
endif ()
option (unittest "Build Unit tests" OFF)

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -g -O3 -Wall -std=c++11")

if (unittest)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DDOCTEST_CONFIG_IMPLEMENT_WITH_MAIN")
else (unittest)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DDOCTEST_CONFIG_DISABLE")
endif (unittest)

INCLUDE_DIRECTORIES(${GSL_INCLUDE_DIRS})

add_subdirectory (src)
