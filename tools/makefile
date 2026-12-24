###############################################################################
################################## makefile ###################################
###############################################################################
#                                                                             #
#   makefile of the tools of PBeFS: AStarBench and BranchAndBoundBench,       #
#   with the threads, OpenMP and FastFlow, AStarBenchMPI and                  #
#   BranchAndBoundBenchMPI, the same sources compiled with mpicxx for         #
#   HDAStarMPI and MPIBranchAndBoundSearch, PDBBench, the benchmark of the    #
#   pattern databases, MOABench, that of the multi-objective searches,        #
#   BranchAndBoundCounts, the counts of the B&B against a textbook search,    #
#   and TraceSearch, the trace of a search; AStarBench runs the symbolic      #
#   searches too if Sylvan is there; with make FLATTEN=1 the four benchmarks  #
#   are compiled with every call of the loops of their searches inlined       #
#   [see flattens_search_v of SearchModel.h]                                  #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

# basic directory
DIR = .

# common flags
COMMON_SW = -std=c++20 -Wall -Wextra

# debug switches
SW_DEBUG = -g3 -O0 $(COMMON_SW)
# production switches
SW_RELEASE = -O3 $(COMMON_SW) -DNDEBUG

# the loops of the searches of the benchmarks with every call inlined, with
# make FLATTEN=1
BENCHDEF = $(if $(FLATTEN),-DPBEFS_FLATTEN_SEARCH)

# compilers
CC = g++
MPICC = mpicxx

# default target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

default: release

# debug target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

debug: SW = $(SW_DEBUG)
debug: $(DIR)/AStarBench $(DIR)/BranchAndBoundBench $(DIR)/PDBBench \
       $(DIR)/MOABench $(DIR)/BranchAndBoundCounts $(DIR)/TraceSearch

# release target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

release: SW = $(SW_RELEASE)
release: $(DIR)/AStarBench $(DIR)/BranchAndBoundBench $(DIR)/PDBBench \
         $(DIR)/MOABench $(DIR)/BranchAndBoundCounts $(DIR)/TraceSearch

# mpi target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

mpi: SW = $(SW_RELEASE)
mpi: $(DIR)/AStarBenchMPI $(DIR)/BranchAndBoundBenchMPI

# clean target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

clean::
	rm -f $(DIR)/*.o $(DIR)/*~ $(DIR)/AStarBench $(DIR)/AStarBenchMPI \
	      $(DIR)/BranchAndBoundBench $(DIR)/BranchAndBoundBenchMPI \
	      $(DIR)/PDBBench $(DIR)/MOABench $(DIR)/BranchAndBoundCounts \
	      $(DIR)/TraceSearch

# define & include the necessary modules- - - - - - - - - - - - - - - - - - -

# PBeFS
PBeFSSDR = ..
include $(PBeFSSDR)/makefile-c

# the programs- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

# AStarBench, with its searches compiled by AStarBenchPart.cpp once for each
# Domain of AStarBenchDomains.h and each of its three variants, the object
# AStarBenchPart-<Domain>-<variant>.o, so that no unit compiles the searches
# of more than one Domain type
ASTARBENCHH = $(DIR)/AStarBench.h $(DIR)/AStarBenchSolve.h \
              $(DIR)/AStarBenchDomains.h $(DIR)/BenchSearch.h \
              $(DIR)/BenchMeasure.h
ASTARBENCHN := $(shell seq $$(grep -c ^PBEFS_BENCH_DOMAIN \
               $(DIR)/AStarBenchDomains.h))
ASTARBENCHPARTS = $(foreach i,$(ASTARBENCHN),$(foreach p,0 1 2,$(i)-$(p)))
ASTARBENCHPARTOBJ = $(ASTARBENCHPARTS:%=$(DIR)/AStarBenchPart-%.o)
ASTARBENCHMPIPARTOBJ = $(ASTARBENCHPARTS:%=$(DIR)/AStarBenchMPIPart-%.o)
ASTARBENCHOBJ = $(DIR)/AStarBench.o $(ASTARBENCHPARTOBJ)
ASTARBENCHMPIOBJ = $(DIR)/AStarBench-mpi.o $(ASTARBENCHMPIPARTOBJ)
# the Domain and the variant of an object, from the stem <Domain>-<variant>
ASTARBENCHPARTDEF = -DPBEFS_BENCH_DOMAIN_INDEX=$(word 1,$(subst -, ,$*)) \
                    -DPBEFS_BENCH_PART=$(word 2,$(subst -, ,$*))

$(DIR)/AStarBench.o: $(DIR)/AStarBench.cpp $(ASTARBENCHH) $(PBeFSH)
	$(CC) -c -o $@ $< $(PBeFSINC) $(PBeFSDEF) $(PBeFSSYLDEF) $(BENCHDEF) $(SW)

$(ASTARBENCHPARTOBJ): $(DIR)/AStarBenchPart-%.o: $(DIR)/AStarBenchPart.cpp \
                      $(ASTARBENCHH) $(PBeFSH)
	$(CC) -c -o $@ $< $(ASTARBENCHPARTDEF) $(PBeFSINC) $(PBeFSDEF) \
	$(PBeFSSYLDEF) $(BENCHDEF) $(SW)

$(DIR)/AStarBench-mpi.o: $(DIR)/AStarBench.cpp $(ASTARBENCHH) $(PBeFSH) \
                         $(PBeFSMPIH)
	$(MPICC) -c -o $@ $< $(PBeFSINC) $(PBeFSMPIDEF) -DPBEFS_BENCH_MPI \
	-pthread $(BENCHDEF) $(SW)

$(ASTARBENCHMPIPARTOBJ): $(DIR)/AStarBenchMPIPart-%.o: \
                         $(DIR)/AStarBenchPart.cpp $(ASTARBENCHH) \
                         $(PBeFSH) $(PBeFSMPIH)
	$(MPICC) -c -o $@ $< $(ASTARBENCHPARTDEF) $(PBeFSINC) $(PBeFSMPIDEF) \
	-DPBEFS_BENCH_MPI -pthread $(BENCHDEF) $(SW)

$(DIR)/AStarBench: $(ASTARBENCHOBJ) $(PBeFSOBJ) $(PBeFSSYMOBJ)
	$(CC) -o $@ $(ASTARBENCHOBJ) $(PBeFSOBJ) $(PBeFSSYMOBJ) $(PBeFSSYMLIB) \
	$(PBeFSLIB) $(SW)

$(DIR)/AStarBenchMPI: $(ASTARBENCHMPIOBJ) $(PBeFSOBJ)
	$(MPICC) -o $@ $(ASTARBENCHMPIOBJ) $(PBeFSOBJ) -pthread $(PBeFSADSLIB) \
	$(SW)

$(DIR)/BranchAndBoundBench: $(DIR)/BranchAndBoundBench.cpp $(PBeFSH) \
                            $(DIR)/BenchMeasure.h $(PBeFSOBJ)
	$(CC) -o $@ $< $(PBeFSOBJ) $(PBeFSINC) $(PBeFSDEF) $(PBeFSLIB) $(BENCHDEF) \
	$(SW)

$(DIR)/BranchAndBoundBenchMPI: $(DIR)/BranchAndBoundBench.cpp $(PBeFSH) \
                               $(PBeFSMPIH) $(DIR)/BenchMeasure.h \
                               $(PBeFSOBJ)
	$(MPICC) -o $@ $< $(PBeFSOBJ) $(PBeFSINC) $(PBeFSMPIDEF) -DPBEFS_BENCH_MPI \
	-pthread $(PBeFSADSLIB) $(BENCHDEF) $(SW)

$(DIR)/BranchAndBoundCounts: $(DIR)/BranchAndBoundCounts.cpp $(PBeFSH) \
                             $(PBeFSOBJ)
	$(CC) -o $@ $< $(PBeFSOBJ) $(PBeFSINC) $(PBeFSDEF) $(PBeFSLIB) $(SW)

# PDBBench and TraceSearch likewise, with PDBBenchPart.cpp and
# TraceSearchPart.cpp compiled once for each Domain of PDBBenchDomains.h and
# of TraceSearchDomains.h, the objects PDBBenchPart-<Domain>.o and
# TraceSearchPart-<Domain>.o
PDBBENCHH = $(DIR)/PDBBench.h $(DIR)/PDBBenchDomains.h $(DIR)/BenchSearch.h
PDBBENCHN := $(shell seq $$(grep -c ^PBEFS_PDB_DOMAIN \
             $(DIR)/PDBBenchDomains.h))
PDBBENCHOBJ = $(DIR)/PDBBench.o $(PDBBENCHN:%=$(DIR)/PDBBenchPart-%.o)
TRACESEARCHH = $(DIR)/TraceSearch.h $(DIR)/TraceSearchDomains.h
TRACESEARCHN := $(shell seq $$(grep -c ^PBEFS_TRACE_DOMAIN \
                $(DIR)/TraceSearchDomains.h))
TRACESEARCHOBJ = $(DIR)/TraceSearch.o \
                 $(TRACESEARCHN:%=$(DIR)/TraceSearchPart-%.o)

$(DIR)/PDBBench.o: $(DIR)/PDBBench.cpp $(PDBBENCHH) $(PBeFSH)
	$(CC) -c -o $@ $< $(PBeFSINC) $(PBeFSDEF) $(BENCHDEF) $(SW)

$(DIR)/PDBBenchPart-%.o: $(DIR)/PDBBenchPart.cpp $(PDBBENCHH) $(PBeFSH)
	$(CC) -c -o $@ $< -DPBEFS_PDB_DOMAIN_INDEX=$* $(PBeFSINC) $(PBeFSDEF) \
	$(BENCHDEF) $(SW)

$(DIR)/PDBBench: $(PDBBENCHOBJ) $(PBeFSOBJ)
	$(CC) -o $@ $(PDBBENCHOBJ) $(PBeFSOBJ) $(PBeFSLIB) $(SW)

$(DIR)/MOABench: $(DIR)/MOABench.cpp $(PBeFSH) $(PBeFSOBJ)
	$(CC) -o $@ $< $(PBeFSOBJ) $(PBeFSINC) $(PBeFSDEF) $(PBeFSLIB) $(BENCHDEF) \
	$(SW)

$(DIR)/TraceSearch.o: $(DIR)/TraceSearch.cpp $(TRACESEARCHH) $(PBeFSH)
	$(CC) -c -o $@ $< $(PBeFSINC) $(PBeFSDEF) $(SW)

$(DIR)/TraceSearchPart-%.o: $(DIR)/TraceSearchPart.cpp $(TRACESEARCHH) \
                            $(PBeFSH)
	$(CC) -c -o $@ $< -DPBEFS_TRACE_DOMAIN_INDEX=$* $(PBeFSINC) \
	$(PBeFSDEF) $(SW)

$(DIR)/TraceSearch: $(TRACESEARCHOBJ) $(PBeFSOBJ)
	$(CC) -o $@ $(TRACESEARCHOBJ) $(PBeFSOBJ) $(PBeFSLIB) $(SW)

# distclean target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

distclean: clean

# phony targets - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

.PHONY: debug release mpi clean distclean

############################### End of makefile ###############################
