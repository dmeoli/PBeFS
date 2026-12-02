# --------------------------------------------------------------------------- #
#    CMake file of the Python module pbefs._core                              #
#                                                                             #
#    Built by scikit-build-core from pyproject.toml at the root: it adds      #
#    PBeFS as a subproject, without the runtimes other than the threads of    #
#    ADS, and installs only the module (the component python).                #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
# --------------------------------------------------------------------------- #
cmake_minimum_required(VERSION 3.21)
project(pbefs_python LANGUAGES CXX)

set(CMAKE_POSITION_INDEPENDENT_CODE ON)
foreach (runtime OPENMP MPI FASTFLOW)
    set(PBEFS_WITH_${runtime} OFF CACHE BOOL "" FORCE)
endforeach ()
set(PBEFS_FETCH_FASTFLOW OFF CACHE BOOL "" FORCE)
set(BUILD_SHARED_LIBS OFF)
add_subdirectory(.. pbefs EXCLUDE_FROM_ALL)

find_package(Python 3.9 REQUIRED
             COMPONENTS Interpreter Development.Module)
find_package(nanobind CONFIG REQUIRED)

nanobind_add_module(_core NB_STATIC src/core.cpp)
target_link_libraries(_core PRIVATE PBeFS::PBeFS)
install(TARGETS _core LIBRARY DESTINATION pbefs COMPONENT python)
