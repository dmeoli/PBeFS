###############################################################################
################################## makefile ###################################
###############################################################################
#                                                                             #
#   makefile of test (for PBeFS)                                              #
#                                                                             #
#   make builds the tester with the threads, OpenMP and FastFlow, make mpi    #
#   the one with MPI too (compiled with mpicxx), make check runs all the      #
#   cases as ctest does.                                                      #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

# module name
NAME = PBeFS_test

# basic directory
DIR = .

# common flags
COMMON_SW = -std=c++20 -Wall -Wextra -Wpedantic

# debug switches
SW_DEBUG = -g3 -O0 $(COMMON_SW)
# debug switches with address sanitizer
SW_DEBUG_ASAN = -g3 -O1 $(COMMON_SW) -fsanitize=undefined -fsanitize=address \
                -fno-omit-frame-pointer
# production switches
SW_RELEASE = -O3 $(COMMON_SW) -DNDEBUG

# compiler
CC = g++
MPICC = mpicxx

# default target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

default: release

# debug target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

debug: SW = $(SW_DEBUG)
debug: $(DIR)/$(NAME)

# debug_asan target - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

debug_asan: SW = $(SW_DEBUG_ASAN)
debug_asan: $(DIR)/$(NAME)

# release target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

release: SW = $(SW_RELEASE)
release: $(DIR)/$(NAME)

# mpi target: the tester with MPI too - - - - - - - - - - - - - - - - - - - -

mpi: SW = $(SW_RELEASE)
mpi: $(DIR)/$(NAME)_mpi

# check target: all the cases - - - - - - - - - - - - - - - - - - - - - - - -

# the cases of tests.txt, those with MPI apart and those of Sylvan only if
# it is there, and the check of the list

CASES = $(shell awk -v syl="$(PBeFSSYLDEF)" '/^[a-z]/ && $$2 != "mpi" && \
	( syl != "" || $$2 !~ /sylvan/ ) { print $$1 }' tests.txt)
MPICASES = $(shell awk '/^[a-z]/ && $$2 == "mpi" { print $$1 }' tests.txt)

check: release
	@for c in $(CASES); do $(DIR)/$(NAME) $$c ../data | tail -1 || exit 1; done
	@$(DIR)/$(NAME) registry tests.txt | tail -1

check_mpi: mpi
	@for c in $(MPICASES); do for n in 1 2 4; do \
	mpiexec -n $$n $(DIR)/$(NAME)_mpi $$c ../data | tail -1 || exit 1; \
	done; done

# clean target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

clean::
	rm -f $(DIR)/*.o $(DIR)/*~ $(DIR)/$(NAME) $(DIR)/$(NAME)_mpi
	rm -rf $(DIR)/obj-test $(DIR)/obj-test-mpi

# define & include the necessary modules- - - - - - - - - - - - - - - - - - -
# each module outputs some macros to be used here:
# *OBJ is the final object(s) / library
# *LIB is the external libraries + -L< libdirs >
# *H   is the list of all include files
# *INC is the -I< include directories >

# PBeFS
PBeFSSDR = ..
include $(PBeFSSDR)/makefile-c

# main module (linking phase) - - - - - - - - - - - - - - - - - - - - - - - -

# object files, with those of the symbolic searches if Sylvan is there
MOBJ = $(PBeFSOBJ) $(PBeFSSYMOBJ)

# libraries
MLIB = $(PBeFSSYMLIB) $(PBeFSLIB)

# the sources of the tester, one per family of cases, which the compiler
# takes one at a time, with those of the symbolic searches if Sylvan is
# there
TESTSRC = $(DIR)/test.cpp $(DIR)/search.cpp $(DIR)/flatten.cpp \
          $(DIR)/layout.cpp $(DIR)/memory.cpp $(DIR)/idastar.cpp \
          $(DIR)/ddd.cpp $(DIR)/files.cpp $(DIR)/bnbloc.cpp $(DIR)/bnbctl.cpp \
          $(DIR)/pdb.cpp $(DIR)/parallel.cpp $(DIR)/edge.cpp \
          $(DIR)/bounded.cpp $(DIR)/bb.cpp $(DIR)/permutation.cpp \
          $(DIR)/bidirectional.cpp $(DIR)/pbidirectional.cpp \
          $(DIR)/pem.cpp $(DIR)/greedy.cpp $(DIR)/pgreedy.cpp $(DIR)/bnb.cpp \
          $(DIR)/schemes.cpp $(DIR)/planning.cpp $(DIR)/incremental.cpp \
          $(DIR)/distributions.cpp $(DIR)/manual.cpp $(DIR)/moa.cpp \
          $(DIR)/oversubscribed.cpp \
          $(DIR)/incbnb.cpp $(DIR)/observer.cpp $(DIR)/costpartition.cpp \
          $(DIR)/cartesian.cpp $(DIR)/exhaustive.cpp $(DIR)/prove.cpp \
          $(DIR)/timelimit.cpp $(DIR)/batchchildren.cpp \
          $(DIR)/sizing.cpp $(DIR)/diverse.cpp \
          $(if $(PBeFSSYLDEF),$(DIR)/symbolic.cpp)

# one object per source, in obj-test (obj-test-mpi for the tester with
# MPI), so that make -j compiles them in parallel
TESTOBJ = $(TESTSRC:$(DIR)/%.cpp=$(DIR)/obj-test/%.o)
TESTOBJMPI = $(TESTSRC:$(DIR)/%.cpp=$(DIR)/obj-test-mpi/%.o)

$(DIR)/$(NAME): $(TESTOBJ) $(MOBJ)
	$(CC) -o $@ $(TESTOBJ) $(MOBJ) $(MLIB) $(SW)

$(DIR)/$(NAME)_mpi: $(TESTOBJMPI) $(MOBJ)
	$(MPICC) -o $@ $(TESTOBJMPI) $(MOBJ) $(MLIB) $(SW)

$(DIR)/obj-test/%.o: $(DIR)/%.cpp $(DIR)/test.h $(DIR)/PBeFSConfig.h \
	$(PBeFSH) $(PBeFSSYMH) | $(DIR)/obj-test
	$(CC) -c $< -o $@ $(PBeFSINC) -I$(DIR) $(PBeFSDEF) $(PBeFSSYLDEF) $(SW)

$(DIR)/obj-test-mpi/%.o: $(DIR)/%.cpp $(DIR)/test.h $(DIR)/PBeFSConfig.h \
	$(PBeFSH) $(PBeFSSYMH) $(PBeFSMPIH) | $(DIR)/obj-test-mpi
	$(MPICC) -c $< -o $@ $(PBeFSINC) -I$(DIR) $(PBeFSDEF) $(PBeFSSYLDEF) \
	$(PBeFSMPIDEF) $(SW)

$(DIR)/obj-test $(DIR)/obj-test-mpi:
	mkdir -p $@

# the configuration header that CMake writes in the build directory
$(DIR)/PBeFSConfig.h:
	v=$$(git -C $(PBeFSSDR) describe --tags --abbrev=0 2>/dev/null) ; \
	printf '#define PBeFS_VERSION "%s"\n' "$${v:-0.0.0}" > $@


# distclean target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

distclean: clean
	rm -f $(DIR)/PBeFSConfig.h

# phony targets - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

.PHONY: debug debug_asan release mpi check check_mpi clean distclean

############################### End of makefile ###############################
