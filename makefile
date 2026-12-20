###############################################################################
################################## makefile ###################################
###############################################################################
#                                                                             #
#   makefile of PBeFS                                                         #
#                                                                             #
#   The searches of PBeFS are templates over the Domain, and they are         #
#   in the headers; the objects hold the parts that do not depend on it.      #
#                                                                             #
#   Input:  $(CC)      = compiler command                                     #
#           $(SW)      = compiler options                                     #
#           $(PBeFSSDR)  = the directory where PBeFS is                       #
#           $(PBeFSSTRUCT) = the data structures of A*: std or boost, none    #
#                          (or ads) for those of ADS                          #
#           $(ADSSDR)    = the directory where ADS is                         #
#           $(BLISS_ROOT) = the directory of the sources of bliss 0.77,       #
#                          optional                                           #
#                                                                             #
#   The object of the symbolic searches, Bdd.o, needs Sylvan, and it is not   #
#   in $(PBeFSOBJ): makefile-c gives it in $(PBeFSSYMOBJ) if Sylvan is found. #
#   find_symmetries() is that of bliss if its sources are in $(BLISS_ROOT),   #
#   whose objects then go into $(PBeFSOBJ), and one that throws otherwise.    #
#                                                                             #
#   Output: $(PBeFSOBJ)  = the final object(s) / library                      #
#           $(PBeFSH)    = the .h files to include                            #
#           $(PBeFSINC)  = the -I$( include directory )                       #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

# macros to be exported - - - - - - - - - - - - - - - - - - - - - - - - - - -

PBeFSOBJ = $(PBeFSSDR)/obj/Grid.o \
           $(PBeFSSDR)/obj/Planning.o \
           $(PBeFSSDR)/obj/SASHeuristics.o \
           $(PBeFSSDR)/obj/SASTask.o \
           $(PBeFSSDR)/obj/Solution.o

PBeFSBLISS = abstractgraph defs digraph graph orbit partition uintseqhash \
             utils
ifneq ($(wildcard $(BLISS_ROOT)/src/graph.hh),)
PBeFSOBJ += $(PBeFSSDR)/obj/PlanningBliss.o \
            $(patsubst %,$(PBeFSSDR)/obj/bliss-%.o,$(PBeFSBLISS))
else
PBeFSOBJ += $(PBeFSSDR)/obj/PlanningNoBliss.o
endif

PBeFSINC = -I$(PBeFSSDR)/include -isystem $(ADSSDR)/include

# CLOSED is the PointerTable of ADS, which the searches prefetch, even if
# ADS is told to delegate it to Boost [see the README, "The data structures"]
PBeFSINC += -DADS_POINTERTABLE_BOOST=0

# the data structures of A* [see include/PBeFS/astar/Structures.h]
ifeq ($(PBeFSSTRUCT),std)
PBeFSINC += -DPBEFS_STRUCTURES_STD
endif
ifeq ($(PBeFSSTRUCT),boost)
PBeFSINC += -DPBEFS_STRUCTURES_BOOST
endif

PBeFSH   = $(PBeFSSDR)/include/PBeFS/PBeFS.h \
           $(PBeFSSDR)/include/PBeFS/astar.h \
           $(PBeFSSDR)/include/PBeFS/bnb.h \
           $(PBeFSSDR)/include/PBeFS/core.h \
           $(PBeFSSDR)/include/PBeFS/core/SearchObserver.h \
           $(PBeFSSDR)/include/PBeFS/core/SearchUtils.h \
           $(PBeFSSDR)/include/PBeFS/core/TraceRecorder.h \
           $(PBeFSSDR)/include/PBeFS/astar/AbstractionPDB.h \
           $(PBeFSSDR)/include/PBeFS/astar/AnytimeAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/AStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/AutoDistribution.h \
           $(PBeFSSDR)/include/PBeFS/astar/BatchAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/BeamSearch.h \
           $(PBeFSSDR)/include/PBeFS/astar/BreadthFirst.h \
           $(PBeFSSDR)/include/PBeFS/astar/CartesianAbstraction.h \
           $(PBeFSSDR)/include/PBeFS/astar/ConcurrentClosed.h \
           $(PBeFSSDR)/include/PBeFS/astar/CostPartitioning.h \
           $(PBeFSSDR)/include/PBeFS/astar/DeadEndStore.h \
           $(PBeFSSDR)/include/PBeFS/astar/Deepening.h \
           $(PBeFSSDR)/include/PBeFS/astar/DimacsGraph.h \
           $(PBeFSSDR)/include/PBeFS/astar/Distribution.h \
           $(PBeFSSDR)/include/PBeFS/astar/Domain.h \
           $(PBeFSSDR)/include/PBeFS/astar/DynamicGraph.h \
           $(PBeFSSDR)/include/PBeFS/astar/EnforcedHillClimbing.h \
           $(PBeFSSDR)/include/PBeFS/astar/EPASE.h \
           $(PBeFSSDR)/include/PBeFS/astar/ExplicitGraph.h \
           $(PBeFSSDR)/include/PBeFS/astar/FactoredDomain.h \
           $(PBeFSSDR)/include/PBeFS/astar/FarmAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/FocalSearch.h \
           $(PBeFSSDR)/include/PBeFS/astar/FringeSearch.h \
           $(PBeFSSDR)/include/PBeFS/astar/GAAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/GreedySearch.h \
           $(PBeFSSDR)/include/PBeFS/astar/Grid.h \
           $(PBeFSSDR)/include/PBeFS/astar/HDAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/HDLPAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/HPAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/ImprovedOptimisticSearch.h \
           $(PBeFSSDR)/include/PBeFS/astar/IteratedSearch.h \
           $(PBeFSSDR)/include/PBeFS/astar/LPAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/MissionariesCannibals.h \
           $(PBeFSSDR)/include/PBeFS/astar/Modifications.h \
           $(PBeFSSDR)/include/PBeFS/astar/MOAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/MOStructures.h \
           $(PBeFSSDR)/include/PBeFS/astar/MPLP.h \
           $(PBeFSSDR)/include/PBeFS/astar/MQAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/MultiAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/MultiObjective.h \
           $(PBeFSSDR)/include/PBeFS/astar/MultiObjectiveGraph.h \
           $(PBeFSSDR)/include/PBeFS/astar/MultiObjectiveGrid.h \
           $(PBeFSSDR)/include/PBeFS/astar/NBlockMap.h \
           $(PBeFSSDR)/include/PBeFS/astar/Node.h \
           $(PBeFSSDR)/include/PBeFS/astar/NodeTable.h \
           $(PBeFSSDR)/include/PBeFS/astar/NQueens.h \
           $(PBeFSSDR)/include/PBeFS/astar/ObjectBlocks.h \
           $(PBeFSSDR)/include/PBeFS/astar/OpenList.h \
           $(PBeFSSDR)/include/PBeFS/astar/OptimisticSearch.h \
           $(PBeFSSDR)/include/PBeFS/astar/Pancake.h \
           $(PBeFSSDR)/include/PBeFS/astar/ParallelGreedy.h \
           $(PBeFSSDR)/include/PBeFS/astar/ParallelIDAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/ParallelMOAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/PartialExpansion.h \
           $(PBeFSSDR)/include/PBeFS/astar/PASE.h \
           $(PBeFSSDR)/include/PBeFS/astar/PSDD.h \
           $(PBeFSSDR)/include/PBeFS/astar/PatternDatabase.h \
           $(PBeFSSDR)/include/PBeFS/astar/Permutation.h \
           $(PBeFSSDR)/include/PBeFS/astar/PermutationPDB.h \
           $(PBeFSSDR)/include/PBeFS/astar/Planning.h \
           $(PBeFSSDR)/include/PBeFS/astar/PortfolioSearch.h \
           $(PBeFSSDR)/include/PBeFS/astar/PotentialSearch.h \
           $(PBeFSSDR)/include/PBeFS/astar/PWAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/RBFS.h \
           $(PBeFSSDR)/include/PBeFS/astar/RealTimeSearch.h \
           $(PBeFSSDR)/include/PBeFS/astar/RobotNav2D.h \
           $(PBeFSSDR)/include/PBeFS/astar/Romania.h \
           $(PBeFSSDR)/include/PBeFS/astar/RubiksCube.h \
           $(PBeFSSDR)/include/PBeFS/astar/SafePBNF.h \
           $(PBeFSSDR)/include/PBeFS/astar/SASHeuristics.h \
           $(PBeFSSDR)/include/PBeFS/astar/SASTask.h \
           $(PBeFSSDR)/include/PBeFS/astar/SequenceAlignment.h \
           $(PBeFSSDR)/include/PBeFS/astar/SequenceScore.h \
           $(PBeFSSDR)/include/PBeFS/astar/SlidingTile.h \
           $(PBeFSSDR)/include/PBeFS/astar/SlowDomain.h \
           $(PBeFSSDR)/include/PBeFS/astar/Solution.h \
           $(PBeFSSDR)/include/PBeFS/astar/SPAStar.h \
           $(PBeFSSDR)/include/PBeFS/astar/Structures.h \
           $(PBeFSSDR)/include/PBeFS/astar/TDS.h \
           $(PBeFSSDR)/include/PBeFS/astar/TopSpin.h \
           $(PBeFSSDR)/include/PBeFS/astar/TowersOfHanoi.h \
           $(PBeFSSDR)/include/PBeFS/astar/TravelingSalesman.h \
           $(PBeFSSDR)/include/PBeFS/astar/VacuumWorld.h \
           $(PBeFSSDR)/include/PBeFS/astar/WaterJugs.h \
           $(PBeFSSDR)/include/PBeFS/astar/Weight.h \
           $(PBeFSSDR)/include/PBeFS/astar/WidthSearch.h \
           $(wildcard $(PBeFSSDR)/include/PBeFS/astar/structures/*/*.h) \
           $(PBeFSSDR)/include/PBeFS/bnb/AffinityBranchAndBound.h \
           $(PBeFSSDR)/include/PBeFS/bnb/BBLocality.h \
           $(PBeFSSDR)/include/PBeFS/bnb/BranchAndBound.h \
           $(PBeFSSDR)/include/PBeFS/bnb/BranchAndBoundScheme.h \
           $(PBeFSSDR)/include/PBeFS/bnb/DeterministicBranchAndBound.h \
           $(PBeFSSDR)/include/PBeFS/bnb/FarmBranchAndBound.h \
           $(PBeFSSDR)/include/PBeFS/bnb/Knapsack.h \
           $(PBeFSSDR)/include/PBeFS/bnb/MultiQueueBranchAndBound.h \
           $(PBeFSSDR)/include/PBeFS/bnb/ParallelBranchAndBound.h \
           $(PBeFSSDR)/include/PBeFS/bnb/RandomTree.h \
           $(PBeFSSDR)/include/PBeFS/bnb/SelfSplitBranchAndBound.h \
           $(PBeFSSDR)/include/PBeFS/bnb/StealingBranchAndBound.h

# the headers of the optional runtimes- - - - - - - - - - - - - - - - - - - -

# what is compiled with mpicxx takes the C API of MPI only, without its C++
# bindings, which are deprecated and whose headers give warnings
# the headers of the symbolic searches, which need Sylvan [see makefile-c]
PBeFSSYMH = $(PBeFSSDR)/include/PBeFS/symbolic.h \
            $(PBeFSSDR)/include/PBeFS/symbolic/Bdd.h \
            $(PBeFSSDR)/include/PBeFS/symbolic/SymbolicDomain.h \
            $(PBeFSSDR)/include/PBeFS/symbolic/SymbolicModel.h \
            $(PBeFSSDR)/include/PBeFS/symbolic/SymbolicPuzzles.h \
            $(PBeFSSDR)/include/PBeFS/symbolic/SymbolicSAS.h \
            $(PBeFSSDR)/include/PBeFS/symbolic/SymbolicSearch.h

PBeFSMPIDEF = -DPBEFS_HAS_MPI -DADS_WITH_MPI -DOMPI_SKIP_MPICXX \
              -DMPICH_SKIP_MPICXX

PBeFSMPIH = $(PBeFSSDR)/include/PBeFS/astar/HDAStarMPI.h \
            $(PBeFSSDR)/include/PBeFS/astar/ParallelIDAStarMPI.h \
            $(PBeFSSDR)/include/PBeFS/bnb/MPIBranchAndBound.h

# clean - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

clean::
	rm -f $(PBeFSOBJ) $(PBeFSSDR)/*~ $(PBeFSSDR)/include/PBeFS/*~ \
	      $(PBeFSSDR)/include/PBeFS/*/*~ $(PBeFSSDR)/src/*~

# dependencies: every .o from its .cpp + every recursively included .h- - - -
# the objects of the library are position independent, so that the shared
# library can hold them [see makefile-inc]

$(PBeFSSDR)/obj/Grid.o: $(PBeFSSDR)/src/Grid.cpp $(PBeFSH)
	$(CC) -c $(PBeFSSDR)/src/Grid.cpp -o $@ $(PBeFSINC) -fPIC $(SW)

$(PBeFSSDR)/obj/Planning.o: $(PBeFSSDR)/src/Planning.cpp $(PBeFSH)
	$(CC) -c $(PBeFSSDR)/src/Planning.cpp -o $@ $(PBeFSINC) -fPIC $(SW)

$(PBeFSSDR)/obj/PlanningNoBliss.o: $(PBeFSSDR)/src/PlanningNoBliss.cpp \
	$(PBeFSH)
	$(CC) -c $(PBeFSSDR)/src/PlanningNoBliss.cpp -o $@ $(PBeFSINC) -fPIC \
	$(SW)

$(PBeFSSDR)/obj/PlanningBliss.o: $(PBeFSSDR)/src/PlanningBliss.cpp $(PBeFSH)
	$(CC) -c $(PBeFSSDR)/src/PlanningBliss.cpp -o $@ $(PBeFSINC) \
	-isystem $(BLISS_ROOT)/src -fPIC $(SW)

$(PBeFSSDR)/obj/bliss-%.o: $(BLISS_ROOT)/src/%.cc
	$(CC) -c $< -o $@ -I$(BLISS_ROOT)/src -DNDEBUG -fPIC $(SW)

$(PBeFSSDR)/obj/SASHeuristics.o: $(PBeFSSDR)/src/SASHeuristics.cpp $(PBeFSH)
	$(CC) -c $(PBeFSSDR)/src/SASHeuristics.cpp -o $@ $(PBeFSINC) -fPIC \
	$(SW)

$(PBeFSSDR)/obj/SASTask.o: $(PBeFSSDR)/src/SASTask.cpp $(PBeFSH)
	$(CC) -c $(PBeFSSDR)/src/SASTask.cpp -o $@ $(PBeFSINC) -fPIC $(SW)

$(PBeFSSDR)/obj/Solution.o: $(PBeFSSDR)/src/Solution.cpp $(PBeFSH)
	$(CC) -c $(PBeFSSDR)/src/Solution.cpp -o $@ $(PBeFSINC) -fPIC $(SW)

$(PBeFSSDR)/obj/Bdd.o: $(PBeFSSDR)/src/Bdd.cpp \
	$(PBeFSSDR)/include/PBeFS/symbolic/Bdd.h
	$(CC) -c $(PBeFSSDR)/src/Bdd.cpp -o $@ $(PBeFSINC) $(PBeFSSYLINC) $(SW)

############################### End of makefile ###############################
