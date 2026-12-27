# --------------------------------------------------------------------------- #
#    CMake file for PBeFS/test                                                #
#                                                                             #
#    In this file we define the tests of the library: one tester, test.cpp,   #
#    run once for each case, every case of a parallel runtime (or of the      #
#    symbolic searches, with Sylvan) only if the runtime is there, and the    #
#    MPI case under mpiexec with 1, 2 and 4 processes; with the module pbefs, #
#    a program that imports it.                                               #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
# --------------------------------------------------------------------------- #

# ----- the tester ---------------------------------------------------------- #
# one source per family of cases, so that no unit compiles all of them
add_executable(${modName}_test test.cpp search.cpp flatten.cpp layout.cpp
        memory.cpp idastar.cpp ddd.cpp files.cpp pdb.cpp bnbloc.cpp bnbctl.cpp
        parallel.cpp edge.cpp bounded.cpp bb.cpp permutation.cpp
        bidirectional.cpp pbidirectional.cpp pem.cpp greedy.cpp pgreedy.cpp
        bnb.cpp schemes.cpp planning.cpp incremental.cpp distributions.cpp
        manual.cpp moa.cpp oversubscribed.cpp incbnb.cpp observer.cpp
        costpartition.cpp cartesian.cpp exhaustive.cpp prove.cpp
        timelimit.cpp batchchildren.cpp sizing.cpp diverse.cpp)
target_link_libraries(${modName}_test PRIVATE ${modNamespace}::${modName})
target_compile_options(${modName}_test PRIVATE ${PBEFS_CXX_OPTIONS})

if (TARGET ${modName}_OpenMP)
    target_link_libraries(${modName}_test PRIVATE ${modNamespace}::OpenMP)
    target_compile_definitions(${modName}_test PRIVATE PBEFS_HAS_OPENMP)
endif ()
if (TARGET ${modName}_FastFlow)
    target_link_libraries(${modName}_test PRIVATE ${modNamespace}::FastFlow)
    target_compile_definitions(${modName}_test PRIVATE PBEFS_HAS_FASTFLOW)
endif ()
if (TARGET ${modName}_MPI)
    target_link_libraries(${modName}_test PRIVATE ${modNamespace}::MPI)
    target_compile_definitions(${modName}_test PRIVATE PBEFS_HAS_MPI)
endif ()
if (TARGET ${modName}_Symbolic)
    target_sources(${modName}_test PRIVATE symbolic.cpp)
    target_link_libraries(${modName}_test PRIVATE ${modNamespace}::Symbolic)
endif ()

set(dataDir ${PROJECT_SOURCE_DIR}/data)

# ----- the cases ----------------------------------------------------------- #
# The cases are those of tests.txt whose runtimes are built, and the case
# registry checks that tests.txt and the cases of the tester are the same.
# The MPI case runs on 1, 2 and 4 processes; the environment lets Open MPI
# (4 and 5) start more processes than the cores of a small runner, and the
# other implementations ignore it.
set(mpiOversubscribe
        "OMPI_MCA_rmaps_base_oversubscribe=1"
        "PRTE_MCA_rmaps_default_mapping_policy=:oversubscribe")
file(STRINGS tests.txt lines REGEX "^[a-z]")
foreach (line IN LISTS lines)
    string(REGEX MATCH "^([^ ]+) +([^ ]+)" _ "${line}")
    set(case ${CMAKE_MATCH_1})
    set(needs ${CMAKE_MATCH_2})
    string(REPLACE "+" ";" needed "${needs}")
    if (("openmp" IN_LIST needed AND NOT TARGET ${modName}_OpenMP) OR
            ("fastflow" IN_LIST needed AND NOT TARGET ${modName}_FastFlow) OR
            ("mpi" IN_LIST needed AND NOT TARGET ${modName}_MPI) OR
            ("sylvan" IN_LIST needed AND NOT TARGET ${modName}_Symbolic))
        continue ()
    endif ()
    if (needs STREQUAL "mpi")
        foreach (np 1 2 4)
            add_test(NAME ${modName}.${case}-${np}
                     COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG}
                             ${np} ${MPIEXEC_PREFLAGS}
                             $<TARGET_FILE:${modName}_test>
                             ${MPIEXEC_POSTFLAGS} ${case} ${dataDir})
            set_tests_properties(${modName}.${case}-${np} PROPERTIES
                    ENVIRONMENT "${mpiOversubscribe}")
        endforeach ()
    else ()
        add_test(NAME ${modName}.${case}
                 COMMAND ${modName}_test ${case} ${dataDir})
    endif ()
endforeach ()
add_test(NAME ${modName}.registry
         COMMAND ${modName}_test registry
                 ${CMAKE_CURRENT_SOURCE_DIR}/tests.txt)

# ----- the memory headroom ------------------------------------------------- #
# The case headroom-limit under a limit of 2000000 KiB on the address space,
# in which CLOSED built for 0.7 2^27 + 1 nodes fits in places as many as the
# nodes need and not in a power of 2 of them [see memory.cpp]: the 2 GiB of
# the power of 2 exceed the limit whatever else the program maps, and the
# 1 GiB of the places leaves 0.9 GiB to the program, whose build with
# --coverage maps 0.55 GiB of them. On Linux, with the structures of ADS and
# no sanitizer, which maps far more.
if (CMAKE_SYSTEM_NAME STREQUAL "Linux" AND PBEFS_STRUCTURES STREQUAL "ads"
        AND NOT CMAKE_CXX_FLAGS MATCHES "-fsanitize")
    set(limited "ulimit -v 2000000 && exec \"$0\" headroom-limit \"$1\"")
    add_test(NAME ${modName}.headroom-ulimit
             COMMAND sh -c "${limited}" $<TARGET_FILE:${modName}_test>
                     ${dataDir})
endif ()

# ----- the module ---------------------------------------------------------- #
# A program that imports the module pbefs in place of the headers [see
# module.cpp], built and run only with the module.
if (TARGET ${modName}_module)
    add_executable(${modName}_module_test module.cpp)
    target_link_libraries(${modName}_module_test PRIVATE
            ${modNamespace}::${modName}_module)
    target_compile_options(${modName}_module_test PRIVATE
            ${PBEFS_CXX_OPTIONS})
    add_test(NAME ${modName}.module COMMAND ${modName}_module_test)
endif ()

# ----- the label of this library's tests ----------------------------------- #
# The label lets the CI select exactly these tests with `ctest -L PBeFS`.
get_property(_tests DIRECTORY PROPERTY TESTS)
if (_tests)
    set_tests_properties(${_tests} PROPERTIES LABELS "${modName}"
                         TIMEOUT 900)
endif ()

# --------------------------------------------------------------------------- #
