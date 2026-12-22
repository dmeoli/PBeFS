# --------------------------------------------------------------------------- #
#    CMake file for PBeFS/tools                                               #
#                                                                             #
#    AStarBench, the benchmark of the shared-memory searches, and, if MPI is  #
#    there, AStarBenchMPI, the same sources compiled for HDAStarMPI;          #
#    BranchAndBoundBench and BranchAndBoundBenchMPI are the same for the      #
#    Branch-and-Bound; PDBBench is the benchmark of the pattern databases,    #
#    MOABench that of the multi-objective searches; BranchAndBoundCounts      #
#    counts the B&B against a textbook search. AStarBench runs the symbolic   #
#    searches too if Sylvan is there. With PBEFS_FLATTEN_SEARCH the four      #
#    benchmarks are compiled with PBEFS_FLATTEN_SEARCH defined, i.e., with    #
#    every call of the loops of their searches inlined [see                   #
#    flattens_search_v of SearchModel.h].                                     #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
# --------------------------------------------------------------------------- #

# the searches of AStarBench are compiled by AStarBenchPart.cpp once for
# each Domain of AStarBenchDomains.h and each of its three variants, through
# a unit generated here for each pair, so that no unit compiles the searches
# of more than one Domain type
file(STRINGS AStarBenchDomains.h benchDomains REGEX "^PBEFS_BENCH_DOMAIN")
list(LENGTH benchDomains benchDomainCount)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
        AStarBenchDomains.h)
set(PBEFS_ASTARBENCH_SOURCES AStarBench.cpp)
foreach (i RANGE 1 ${benchDomainCount})
    foreach (part 0 1 2)
        set(unit ${CMAKE_CURRENT_BINARY_DIR}/AStarBenchPart-${i}-${part}.cpp)
        file(CONFIGURE OUTPUT ${unit} @ONLY CONTENT
                "#define PBEFS_BENCH_DOMAIN_INDEX ${i}
#define PBEFS_BENCH_PART ${part}
#include \"${CMAKE_CURRENT_SOURCE_DIR}/AStarBenchPart.cpp\"
")
        list(APPEND PBEFS_ASTARBENCH_SOURCES ${unit})
    endforeach ()
endforeach ()

# TraceSearch and PDBBench likewise: TraceSearchPart.cpp and PDBBenchPart.cpp
# compiled once for each Domain of TraceSearchDomains.h and of
# PDBBenchDomains.h, so that no unit compiles the searches on more than one
# Domain type
foreach (tool TraceSearch PDBBench)
    string(TOUPPER ${tool} TOOL)
    if (tool STREQUAL "TraceSearch")
        set(prefix PBEFS_TRACE)
    else ()
        set(prefix PBEFS_PDB)
    endif ()
    file(STRINGS ${tool}Domains.h toolDomains REGEX "^${prefix}_DOMAIN")
    list(LENGTH toolDomains toolDomainCount)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
            ${tool}Domains.h)
    set(PBEFS_${TOOL}_SOURCES ${tool}.cpp)
    foreach (i RANGE 1 ${toolDomainCount})
        set(unit ${CMAKE_CURRENT_BINARY_DIR}/${tool}Part-${i}.cpp)
        file(CONFIGURE OUTPUT ${unit} @ONLY CONTENT
                "#define ${prefix}_DOMAIN_INDEX ${i}
#include \"${CMAKE_CURRENT_SOURCE_DIR}/${tool}Part.cpp\"
")
        list(APPEND PBEFS_${TOOL}_SOURCES ${unit})
    endforeach ()
endforeach ()

add_executable(AStarBench ${PBEFS_ASTARBENCH_SOURCES})
target_link_libraries(AStarBench PRIVATE ${modNamespace}::${modName})
add_executable(BranchAndBoundBench BranchAndBoundBench.cpp)
target_link_libraries(BranchAndBoundBench PRIVATE ${modNamespace}::${modName})
add_executable(PDBBench ${PBEFS_PDBBENCH_SOURCES})
target_link_libraries(PDBBench PRIVATE ${modNamespace}::${modName})
add_executable(MOABench MOABench.cpp)
target_link_libraries(MOABench PRIVATE ${modNamespace}::${modName})
add_executable(BranchAndBoundCounts BranchAndBoundCounts.cpp)
target_link_libraries(BranchAndBoundCounts PRIVATE
        ${modNamespace}::${modName})
add_executable(TraceSearch ${PBEFS_TRACESEARCH_SOURCES})
target_link_libraries(TraceSearch PRIVATE ${modNamespace}::${modName})
foreach (bench AStarBench BranchAndBoundBench PDBBench MOABench
        BranchAndBoundCounts TraceSearch)
    target_compile_options(${bench} PRIVATE ${PBEFS_CXX_OPTIONS})
    if (TARGET ${modName}_OpenMP)
        target_link_libraries(${bench} PRIVATE ${modNamespace}::OpenMP)
        target_compile_definitions(${bench} PRIVATE PBEFS_HAS_OPENMP)
    endif ()
    if (TARGET ${modName}_FastFlow)
        target_link_libraries(${bench} PRIVATE ${modNamespace}::FastFlow)
        target_compile_definitions(${bench} PRIVATE PBEFS_HAS_FASTFLOW)
    endif ()
endforeach ()

# the loops of the searches of the benchmarks with every call inlined
if (PBEFS_FLATTEN_SEARCH)
    foreach (bench AStarBench BranchAndBoundBench PDBBench MOABench)
        target_compile_definitions(${bench} PRIVATE PBEFS_FLATTEN_SEARCH)
    endforeach ()
endif ()

# the symbolic searches of AStarBench (--algo sym-*), with Sylvan
if (TARGET ${modName}_Symbolic)
    target_link_libraries(AStarBench PRIVATE ${modNamespace}::Symbolic)
endif ()

if (TARGET ${modName}_MPI)
    add_executable(AStarBenchMPI ${PBEFS_ASTARBENCH_SOURCES})
    target_link_libraries(AStarBenchMPI PRIVATE ${modNamespace}::MPI)
    target_compile_definitions(AStarBenchMPI PRIVATE PBEFS_BENCH_MPI)
    add_executable(BranchAndBoundBenchMPI BranchAndBoundBench.cpp)
    target_link_libraries(BranchAndBoundBenchMPI PRIVATE
            ${modNamespace}::MPI)
    target_compile_definitions(BranchAndBoundBenchMPI PRIVATE
            PBEFS_BENCH_MPI)
    foreach (bench AStarBenchMPI BranchAndBoundBenchMPI)
        target_compile_options(${bench} PRIVATE ${PBEFS_CXX_OPTIONS})
        if (PBEFS_FLATTEN_SEARCH)
            target_compile_definitions(${bench} PRIVATE PBEFS_FLATTEN_SEARCH)
        endif ()
    endforeach ()
endif ()

install(TARGETS AStarBench BranchAndBoundBench PDBBench MOABench
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
foreach (bench AStarBenchMPI BranchAndBoundBenchMPI)
    if (TARGET ${bench})
        install(TARGETS ${bench} RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
    endif ()
endforeach ()

# --------------------------------------------------------------------------- #
