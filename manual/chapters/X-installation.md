# Appendix A. Building, installing and testing {#app-a}

[Source: [`CMakeLists.txt`][CMakeLists.txt],
[`CMakePresets.json`][CMakePresets.json], `makefile`, `makefile-c`,
`makefile-inc`, `makefile-lib`, `extlib/`, [`packaging/README.md`][README.md],
[`test/`][test], [`.github/workflows/ci.yml`][ci.yml], [`docs/`][docs]]

This appendix collects what one needs to build the library, to use it from
another project, to run its tests and to measure it (since the next release,
in place of the corresponding sections of the README of the repository).

## A.1 Requirements and the build with CMake {#sec-a-1}

The library needs a C++20 compiler, CMake 3.21 or GNU make, and ADS, whose
headers CMake finds by `find_package(ADS)` (with `ADS_ROOT` as a hint) or else
downloads at the commit `PBEFS_ADS_COMMIT`, and which the makefiles take from
`ADSSDR`. ADS in turn requires Google Highway, for its prefetch and its vector
kernels: CMake takes the Highway installed (e.g., `libhwy-dev` of apt,
`highway` of Homebrew and of MSYS2) or else downloads the release that ADS
names and installs it beside the library. OpenMP, MPI and FastFlow are
optional, and each of them is used if it is found. FastFlow is header-only:
CMake looks for it in `FASTFLOW_ROOT` (`/opt/fastflow` by default) and on the
include path, and if it is not there it downloads the commit
`PBEFS_FASTFLOW_COMMIT` (unless `PBEFS_FETCH_FASTFLOW` is `OFF`), while the
makefiles take its headers from `FF_ROOT` (`/opt/fastflow` by default on Linux
and macOS, none on Windows). With CMake one has

```sh
git clone https://github.com/dmeoli/PBeFS.git
cmake -S PBeFS -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build
cmake --install build --prefix <prefix>
```

where the following options apply.

* `PBEFS_WITH_OPENMP`, `PBEFS_WITH_MPI` and `PBEFS_WITH_FASTFLOW` (all `ON`
  by default) can exclude a runtime.
* `PBEFS_STRUCTURES` chooses the data structures of A$^*$
  ([§3.12](03-data-structures.md#sec-3-12)): `ads` (the default), `std`, or
  `boost`, which needs Boost 1.81 or later. Each set is a build of its own, in
  a directory of its own (e.g., `cmake -S PBeFS -B build-std
  -DCMAKE_BUILD_TYPE=Release -DPBEFS_STRUCTURES=std`). The makefiles take the
  set from `PBeFSSTRUCT` (e.g., `make PBeFSSTRUCT=boost`, and empty or `ads`
  for the default set), after a `make clean` whenever it changes, since make
  does not rebuild the objects when only the set changes.
* `PBEFS_WITH_HIGHWAY` (`ON`) builds an ADS downloaded by CMake on Highway,
  found or downloaded as said above; `OFF` leaves it out, for a compiler or a
  system that cannot have it, at the cost of the scalar code of ADS and of a
  prefetch that does nothing. The makefiles take Highway, hwloc and Boost
  wherever a program of [`extlib/ads-backends.cpp`][ads-backends.cpp] builds.
* The vector kernels of ADS are compiled for the instructions that the flags
  of the compiler give, and hence a build for the machine at hand, with
  vectors as wide as it has, takes `-march=native` (or a target such as
  `-march=x86-64-v3`) in `CMAKE_CXX_FLAGS`, or in `SW` with the makefiles;
  without it, g++ and clang++ compile for the baseline of the architecture
  (SSE2 on x86-64). `ADS_SIMD_DISPATCH` (`OFF`; `ADS_SIMD_DISPATCH=1` with
  the makefiles) compiles them instead for every set of instructions that
  Highway knows and chooses one when the program runs, for one binary shipped
  to many machines, at about twice the time and the memory of the compiler
  for each translation unit.
* `PBEFS_WITH_SYLVAN` (`ON`) builds the library `PBeFS::Symbolic` of the
  symbolic searches ([Chapter 18](18-symbolic.md#ch-18)) if Sylvan is found by
  `find_package(sylvan)` or, unless `PBEFS_FETCH_SYLVAN` is `OFF`, downloaded
  at the commit `PBEFS_SYLVAN_COMMIT`, which needs CMake 3.23; the makefiles
  take it installed in `SYLVAN_ROOT`.
* `PBEFS_WITH_BLISS` (`ON`) compiles into the library bliss 0.77, which finds
  the symmetries of the planning tasks ([Chapter 16](16-planning.md#ch-16)),
  from its sources in `BLISS_ROOT` or else downloaded and checked against
  `PBEFS_BLISS_SHA256`; without it, `find_symmetries()` throws and the
  symmetries are given by hand. The makefiles compile it if its sources are in
  `BLISS_ROOT`.
* `PBEFS_BUILD_TESTS`, `PBEFS_BUILD_EXAMPLES` and `PBEFS_BUILD_TOOLS` (`ON`
  only when PBeFS is the top-level project) build the tests, the examples and
  the benchmarks.
* `PBEFS_FLATTEN_SEARCH` (`OFF`) compiles the benchmarks `AStarBench`,
  `BranchAndBoundBench`, `PDBBench` and `MOABench` with every call of the
  loops of their searches inlined ([§2.3](02-best-first.md#sec-2-3)), as their
  timed runs want, at a much larger cost in memory and time of the compiler;
  the makefile of `tools` does the same with `make FLATTEN=1`.
* `BUILD_SHARED_LIBS` (`ON` when PBeFS is the top-level project, else that of
  the parent project) builds the libraries shared, and `OFF` static. The
  installed programs and libraries find the libraries of PBeFS by a run-time
  path relative to their own directory (on Windows the DLLs are next to the
  programs), and hence no `LD_LIBRARY_PATH` is needed.
* `PBEFS_BUILD_MODULE` (`OFF`) builds the C++20 module `pbefs`, the target
  `PBeFS::PBeFS_module`, which exports each name of the headers but those of
  the namespaces `detail`; a program can then write `import pbefs;` in place
  of the `#include` of the headers. The searches on MPI and the symbolic ones
  are exported only if the module is built with MPI and with Sylvan. The
  module needs CMake 3.28, the Ninja generator or a Visual Studio one, and
  Clang 16 with `clang-scan-deps` or GCC 15, without which the option is
  turned off with a warning (as it is with GCC on an ADS built on Highway,
  whose static functions GCC rejects in a module, and hence with GCC the
  module takes `-DPBEFS_WITH_HIGHWAY=OFF`); its interface,
  [`src/PBeFS.cppm`][PBeFS.cppm], is written by
  [`cmake/pbefs_module_exports.py`][pbefs_module_exports.py] from the AST of
  the headers.

The presets of [`CMakePresets.json`][CMakePresets.json] give the options of the
compiler for the tests and the tools: `--preset gnu` gives the warnings of g++
and clang++, and `--preset msvc` those of MSVC with `/bigobj`, without which
the tester does not compile with MSVC (e.g.,
`cmake --preset msvc -S PBeFS -B build`). They set `PBEFS_CXX_OPTIONS`, which
may also be given directly.

## A.2 Using the library from another project {#sec-a-2}

A CMake project uses the installed library with

```cmake
find_package(PBeFS REQUIRED)
target_link_libraries(myTarget PRIVATE PBeFS::PBeFS)
```

adding `PBeFS::OpenMP`, `PBeFS::MPI` or `PBeFS::FastFlow` for the
corresponding runtime, and `PBeFS::Symbolic` for the symbolic searches. These
are the components of the package, each present if the library was built with
its runtime and the runtime is found again by the project that uses it; hence,
`find_package(PBeFS REQUIRED COMPONENTS OpenMP)` fails without OpenMP, while
`find_package(PBeFS)` finds the package with no `PBeFS::OpenMP`. Without CMake,
`pkg-config --cflags --libs pbefs` gives the flags of the library alone.

Without installing anything, a CMake project can also take PBeFS at configure
time, with FetchContent (CMake 3.24 or later),

```cmake
include(FetchContent)
FetchContent_Declare(PBeFS
    GIT_REPOSITORY https://github.com/dmeoli/PBeFS.git
    GIT_TAG        main
    FIND_PACKAGE_ARGS)                   # an installed PBeFS, if there is one
FetchContent_MakeAvailable(PBeFS)
target_link_libraries(<target> PRIVATE PBeFS::PBeFS)
```

where, once a release is out, `URL` and the tarball of the release
(`PBeFS-X.Y.Z.tar.gz`) may replace the repository, or with CPM.cmake
(`CPMAddPackage("gh:dmeoli/PBeFS#main")`); as a subproject, PBeFS builds
neither its tests nor its examples nor its tools. With Meson, one takes it
from WrapDB by `meson wrap install pbefs` and `dependency('pbefs')`, in C++20.

The recipes of `packaging/` give PBeFS to vcpkg, conda-forge, Homebrew, Debian
and Ubuntu (`libpbefs-dev`), Conan, Spack, Nix, the AUR, MSYS2, xmake and Meson
WrapDB, each on the package of ADS of its channel and each installing the same
files; [`packaging/README.md`][README.md] gives the runtimes of each package
and the state of each channel.

## A.3 The makefiles {#sec-a-3}

Since the searches are templates over the `Domain`, they are in the headers,
and the library (`src`) holds only what does not depend on it, i.e., the grid
maps and the measures of a search. Without CMake, the makefile of a program
that uses the library needs only to include one of the three makefiles in the
root: `makefile` builds the objects and exports them together with the include
directive and the list of the headers, `makefile-c` adds the external libraries
of the runtimes (the threads, OpenMP and FastFlow), and `makefile-inc` gives
instead the library already built, which `make -f makefile-lib` builds and
`make -f makefile-lib install PREFIX=<prefix>` installs. The latter is the
shared `lib/libPBeFS.so` (`.dylib` on macOS), which the programs find at run
time in `lib` without `LD_LIBRARY_PATH`, or with `PBeFSSTATIC=1` the static
`lib/libPBeFS.a`, the default on Windows, where a DLL is found only next to the
program or on the `PATH`. `CC` chooses the compiler (`CC=g++` or
`CC=clang++`).

The places of the external libraries and the switches of OpenMP are those of
`extlib/makefile-default-paths-linux`, or of `-macos` and `-win` with
`PBeFSPLATFORM=macos` or `win`, unless they are given on the command line or
in `extlib/makefile-paths`, which git ignores: FastFlow in `FF_ROOT`, ADS in
`ADSSDR`, Boost in `BOOST_ROOT`, Highway in `HWY_ROOT`, hwloc in `HWLOC_ROOT`
and the OpenMP runtime of LLVM in `OMP_ROOT`. The switches of OpenMP in
`OMP_SW` and `OMP_LIB` are those of Apple clang on macOS, where the g++ of
Homebrew takes `OMP_SW=-fopenmp OMP_LIB=-fopenmp`. In `examples`, `test` and
`tools` a makefile builds the corresponding programs, and in `test` the targets
`check` and `check_mpi` also run the tests; in the root, `make`, `make test`,
`make test_mpi` and `make install` do the same for the repository. Both CMake
and the makefiles are tested on Linux, macOS and Windows (with MSYS2, and CMake
also with MSVC), with g++ and with clang++; on Windows, FastFlow, which relies
on POSIX, and MPI are left out.

## A.4 A first program {#sec-a-4}

The following program solves the instance 1 of Korf
[[7]](Z-bibliography.md#ref-7) sequentially, and then with HDA$^*$ and
Abstract Zobrist hashing ([Chapter 9](09-hash-distributed.md#ch-9)) on 8
threads; both costs are the optimal 57.

```cpp
#include "PBeFS/PBeFS.h"
using namespace PBeFS_di_unipi_it;

int main( void )
{
 const FifteenPuzzle d( FifteenPuzzle::parse(
                         "14 13 15 7 11 12 9 5 6 0 2 1 4 8 10 3" ) );
 const auto s = astar( d );
 ParallelOptions o;
 o.threads = 8;
 const AbstractZobristDistribution< FifteenPuzzle > az( d );
 const auto p = HDAStar< FifteenPuzzle , decltype( az ) >( d , az , o )
                 .solve();
 return( ( s.cost == 57 ) && ( p.cost == 57 ) ? 0 : 1 );
 }
```

## A.5 The documentation {#sec-a-5}

The API reference is at <https://dmeoli.github.io/PBeFS/>, a site of Sphinx
with the theme of Read the Docs, made of the README, of the pages of the
theory in [`docs/theory`][theory] (A$^*$ with its invariants and the cost of
its operations, the parallel A$^*$ searches, branch-and-bound and its parallel
schemes, with what each one guarantees), and of the reference of the classes
and of the functions that Breathe renders from the comments of the headers
(through Doxygen). In the reference, arranged by layer, by group of headers
(the searches, the domains, the runtimes, and so on), by header and by class,
the page of each search gives its pseudocode. To build the site locally, with
Doxygen installed, one runs `pip install -r docs/requirements.txt` and then
`python3 docs/pages.py && sphinx-build -b html docs build-docs/html`; the
manual is built as said in [`manual/build/Makefile`][Makefile].

## A.6 The tests and the continuous integration {#sec-a-6}

The tester [`test/test.cpp`][test.cpp] checks each search against references
that do not come from the library, i.e., a breadth-first search of the whole
state space of the 8-puzzle, the optimal costs of the 100 instances of Korf
[[7]](Z-bibliography.md#ref-7), Dijkstra's algorithm on random grids and on the
boards, the dynamic program on the whole lattice of an alignment, the one of
Held and Karp on the cities, and the distances on the map of Romania. Also, the
Pareto fronts of small graphs and grids are checked against the enumeration of
their simple paths ([`test/moa.cpp`][moa.cpp]), and the symbolic searches
against the explicit searches of the library on the same instances. For each
solution the tester checks both the cost and the path, which must start at the
initial state, end at a goal and be made of edges of the `Domain` whose costs
add up to the one reported. Its cases (the sequential A$^*$, then each parallel
search on each runtime with 1 to 8 workers, and HDA$^*$ over MPI with 1, 2 and
4 processes) are listed in [`test/tests.txt`][tests.txt], which both CMake and
the makefiles read, and the case `registry` checks that the list and the cases
of the tester are the same; `ctest` runs them together with the examples of
known answer.

The continuous integration runs them on the systems and with the compilers of
[§A.3](#sec-a-3), with CMake and with the makefiles, once more under
AddressSanitizer with UndefinedBehaviorSanitizer and under ThreadSanitizer
(which checks the synchronization of the searches in shared memory), and, with
each of the other sets of data structures of A$^*$, in Release and under
AddressSanitizer with UndefinedBehaviorSanitizer (with the preconditions of ADS
checked for its set); on the three systems it also builds `packaging/test`
against the installed package. The line coverage of the tests is on Coveralls.

## A.7 The protocol of the measures {#sec-a-7}

In the campaigns of the benchmarks ([`tools/bench/campaign.sh`][campaign.sh]
and [`tools/bench/structures.sh`][structures.sh]) each run is a separate
process, pinned with its workers to given cores of one NUMA node and with its
memory on that node, and each run that a table compares is made twice, in two
processes, so that the gap between the two (the A/A noise, which the scripts of
the tables report with each table) measures how far two timings can differ
because of the machine only. If the environment variable `PBEFS_PIN` is set,
the i-th worker is pinned to the i-th CPU of the affinity mask of the process
(as given, e.g., by `numactl --physcpubind` or `taskset`), which on machines
with several sockets is usually needed for the timings to be repeatable. A
campaign holds a lock on each of its cores, and a second one started on the
same cores waits for it; [`tools/bench/launch.sh`][launch.sh] starts a campaign
detached, saving its PID. The timings are meant to be taken on a machine at
rest: a virtual machine whose memory is given and taken back while it runs
(such as a virtual machine of Hyper-V with dynamic memory, which may stay at
about 2.4 GB for hours and swap on any large instance) gives timings that are
not comparable with each other. Finally, the directory `experiments` holds, one
folder per paper, what produced the tables of a paper (the plans of the runs as
launched, the runners, the outputs, the scripts of the tables and a short
README with the build and the machine of each table), e.g., `experiments/hdlpa`
for the paper on HD-LPA$^*$.

## A.8 The style of the code {#sec-a-8}

The code follows the style of the repository
[code-style](https://github.com/dmeoli/code-style), i.e., its `.clang-format`
with what its script format.py adds to it (e.g., `return( x );` and a space
before each comma), which clang-format has no option for, in its variant
`spaces`, which `.code-format` chooses: the indentation and the continuations
by spaces only, and a space after a cast (`( void ) x`). On a pull request, the
continuous integration checks the lines that the request changes, and posts as
suggestions on them the changes that put them in the style. With that
repository cloned in `~/code-style`, the command `~/code-style/code-format
--since origin/main FILE...` does the same before a commit (clang-format 22 is
needed, e.g., `pip install clang-format==22.1.5`).

<!-- the links to the sources, written by srclinks.py -->

[ads-backends.cpp]: https://github.com/dmeoli/PBeFS/blob/main/extlib/ads-backends.cpp
[campaign.sh]: https://github.com/dmeoli/PBeFS/blob/main/tools/bench/campaign.sh
[ci.yml]: https://github.com/dmeoli/PBeFS/blob/main/.github/workflows/ci.yml
[CMakeLists.txt]: https://github.com/dmeoli/PBeFS/blob/main/CMakeLists.txt
[CMakePresets.json]: https://github.com/dmeoli/PBeFS/blob/main/CMakePresets.json
[docs]: https://github.com/dmeoli/PBeFS/tree/main/docs
[launch.sh]: https://github.com/dmeoli/PBeFS/blob/main/tools/bench/launch.sh
[Makefile]: https://github.com/dmeoli/PBeFS/blob/main/manual/build/Makefile
[moa.cpp]: https://github.com/dmeoli/PBeFS/blob/main/test/moa.cpp
[PBeFS.cppm]: https://github.com/dmeoli/PBeFS/blob/main/src/PBeFS.cppm
[pbefs_module_exports.py]: https://github.com/dmeoli/PBeFS/blob/main/cmake/pbefs_module_exports.py
[README.md]: https://github.com/dmeoli/PBeFS/blob/main/packaging/README.md
[structures.sh]: https://github.com/dmeoli/PBeFS/blob/main/tools/bench/structures.sh
[test]: https://github.com/dmeoli/PBeFS/tree/main/test
[test.cpp]: https://github.com/dmeoli/PBeFS/blob/main/test/test.cpp
[tests.txt]: https://github.com/dmeoli/PBeFS/blob/main/test/tests.txt
[theory]: https://github.com/dmeoli/PBeFS/tree/main/docs/theory
