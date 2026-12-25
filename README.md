# Parallel Best-First Search

[![CI](https://github.com/dmeoli/PBeFS/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/dmeoli/PBeFS/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/dmeoli/PBeFS)](https://github.com/dmeoli/PBeFS/releases)
[![Coverage Status](https://coveralls.io/repos/github/dmeoli/PBeFS/badge.svg?branch=main)](https://coveralls.io/github/dmeoli/PBeFS?branch=main)
[![Documentation](https://img.shields.io/badge/docs-online-blue)](https://dmeoli.github.io/PBeFS/)
[![Manual](https://img.shields.io/badge/docs-Manual-blue)](https://dmeoli.github.io/PBeFS/manual/)
[![C++ Standard](https://img.shields.io/badge/C%2B%2B-20-blue)](https://en.cppreference.com/w/cpp/20)
[![Platforms](https://img.shields.io/badge/platforms-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey)](https://github.com/dmeoli/PBeFS/actions/workflows/ci.yml)
[![License: LGPL v3](https://img.shields.io/badge/License-LGPL_v3-blue.svg)](https://www.gnu.org/licenses/lgpl-3.0)
[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/dmeoli/PBeFS/main?urlpath=lab/tree/notebooks/search-8puzzle.ipynb)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/dmeoli/PBeFS/blob/main/notebooks/search-8puzzle.ipynb)
[![JupyterLite](https://jupyterlite.rtfd.io/en/latest/_static/badge.svg)](https://dmeoli.github.io/PBeFS/lite/lab/index.html?path=search-8puzzle.ipynb)

PBeFS is a C++20 library for the sequential and parallel best-first search of
two kinds of problems. The first is the A* search [[1]](#ref-1) of an implicit
state-space graph, i.e., one given by an initial state, a goal test and the
successors of a state, and the second the branch-and-bound of a tree whose
nodes have a bound and possibly a feasible value. In fact, A* is the special
case of branch-and-bound in which the bound of a node is $f = g + h$. Thus, the
two searches share their parallel schemes and their runtimes, and they differ
in that a graph has duplicates, which A* detects with a closed list, while a
tree has an incumbent. The parallel A* searches follow the classification of
the survey of Fukunaga et al. [[2]](#ref-2) (among them HDA* [[3]](#ref-3) with
its work distributions, from Zobrist hashing to Abstract Zobrist hashing
[[4]](#ref-4) and those built from a sample of the search, Safe PBNF
[[5]](#ref-5), PA*SE [[6]](#ref-6) and its edge-based variants
[[7]](#ref-7)), and the parallel branch-and-bound searches that of Gendron
and Crainic [[8]](#ref-8). All of them run on C++ threads,
[OpenMP](https://www.openmp.org/), FastFlow [[9]](#ref-9) and
[MPI](https://www.mpi-forum.org/), through the executors and the mailboxes of
[ADS](https://github.com/dmeoli/ADS), and hence one can compare the same
algorithm across runtimes and the same runtime across algorithms.

Around these searches, the library also has the memory-bounded and
external-memory searches (e.g., IDA*, RBFS and the delayed duplicate detection
on disk), the bounded-suboptimal and anytime ones, and the incremental LPA*
[[10]](#ref-10) and D* Lite [[11]](#ref-11) with their hash-distributed
parallel versions (HD-LPA* and HD-D* Lite). It also has pattern databases and
cost partitionings, the search of SAS+ planning tasks with the classical
admissible heuristics, the multi-objective searches, and the symbolic searches
on the decision diagrams of Sylvan [[12]](#ref-12). A problem is a type that
models a C++20 concept, and each search is a template over it; hence, a search
pays no virtual call in its inner loop, and a problem may implement only what
the searches it is meant for require (the compiler rejects a search that needs
more).

## The searches at work

From Python, through a binding of the library, the notebooks of
[`notebooks/`](notebooks/) run the searches and replay them with widgets. They
run in Jupyter, on Binder, on Colab, and in the browser through JupyterLite,
where the library is compiled to WebAssembly (see the badges above). The
animations below come from them.

<img src="docs/images/8puzzle-race.gif" width="760"
     alt="A*, IDA* and HDA* on the 8-puzzle">

A*, IDA* and HDA* on the 8-puzzle, each board of HDA* coloured by the worker
that expands it.

<img src="docs/images/grid-race.gif" width="760"
     alt="Dijkstra, A*, weighted A* and GBFS on a grid">

Dijkstra's algorithm, A*, weighted A* and GBFS on a grid with a wall, the
cells shaded by g.

<img src="docs/images/hda-distributions.gif" width="760"
     alt="The distributions of HDA* on a grid">

HDA* with 4 workers and five work distributions, each cell coloured by the
worker that expands it, with the nodes sent between the workers and the load
balance of each distribution.

<img src="docs/images/fog-replanning.gif" width="760"
     alt="A robot in the fog: D* Lite against A* from scratch">

A robot that sees only the cells near it replans at each step: D* Lite expands
only the cells whose distance the walls just seen have changed, which are
usually few, while A* from scratch expands the region before the robot again.

<img src="docs/images/traffic-replanning.gif" width="760"
     alt="A city with traffic: LPA* against A* from scratch">

As the traffic slows down and clears the roads of a city one at a time, LPA*
repairs the crossings whose distance the change has altered, while A* from
scratch searches again.

<img src="docs/images/knapsack-bnb.gif" width="760"
     alt="The branch-and-bound of a knapsack by three selections">

Branch-and-bound of a knapsack of 14 items by best-first,
depth-first and breadth-first selection, with the path of the optimum in gold.

<img src="docs/images/hanoi.gif" width="760"
     alt="The Towers of Hanoi with four pegs, heuristics and memory">

Four pegs and 8 disks of the Towers of Hanoi, solved by A* with the blind
heuristic and with additive pattern databases, and the memory of A* against
that of the sorted DDD-A*.

<img src="docs/images/rubik.gif" width="760"
     alt="Rubik's cube solved by IDA* with pattern databases">

A scramble of Rubik's cube of 12 moves solved by IDA* with three heuristics
of pattern databases, iteration by iteration, and the cube turning along the
optimal solution.

## Measures

On counts that do not depend on the machine, the searches are checked against
the codes and the tables of the literature. On instances of the 15-puzzle of
Korf [[13]](#ref-13) and on random grids, [A*](https://dmeoli.github.io/PBeFS/manual/chapters/02-best-first.html#sec-2-3)
and [LSS-LRTA*](https://dmeoli.github.io/PBeFS/manual/chapters/04-memory-bounded.html#sec-4-12) agree with those of
[HOG2](https://www.movingai.com/hog2/) up to the breaking of the ties. With the
[pattern databases 6-6-6-6 of Korf and
Felner](https://doi.org/10.1016/S0004-3702(01)00092-3) [[14]](#ref-14),
[IDA*](https://dmeoli.github.io/PBeFS/manual/chapters/04-memory-bounded.html#ida) generates on the problems 1, 3, 4 and 5
of Table 2 of [[15]](#ref-15) exactly the 2031102635, 21148144928, 10991471966
and 2899007625 nodes of that table. On the 2D navigation of [[7]](#ref-7), with
as many workers as the [code](https://github.com/shohinm/parallel_search) of
that paper, [ePA*SE](https://dmeoli.github.io/PBeFS/manual/chapters/08-shared-memory.html#sec-8-9) evaluates as many edges
as that code (within the variation between two runs) or fewer.

At compile time, the [default data structures](https://dmeoli.github.io/PBeFS/manual/chapters/03-data-structures.html#ch-3)
of A* (those of ADS) can be replaced by those of the standard library
([`unordered_map`](https://en.cppreference.com/w/cpp/container/unordered_map), [`deque`](https://en.cppreference.com/w/cpp/container/deque) and
[`priority_queue`](https://en.cppreference.com/w/cpp/container/priority_queue)) or of Boost
([`unordered_flat_map`](https://www.boost.org/doc/libs/1_83_0/libs/unordered/doc/html/unordered.html#unordered_flat_map),
[`object_pool`](https://www.boost.org/doc/libs/1_83_0/libs/pool/doc/html/boost/object_pool.html) and
[`d_ary_heap`](https://www.boost.org/doc/libs/1_83_0/doc/html/boost/heap/d_ary_heap.html)); the searches do not
change, since the three sets have the same interface (cf.
[section 3.12](https://dmeoli.github.io/PBeFS/manual/chapters/03-data-structures.html#sec-3-12) of the manual).
Below are the bytes per stored node, by the counter of the search and by the
peak resident memory (RSS) of the process (g++ 13.3 with `-O3`, Boost
1.83, AMD EPYC 9654). The instances are the 100 of Korf, random grids of 10000
by 10000 cells, and the map `Berlin_0_512` of Moving AI [[16]](#ref-16).
The default column was measured with the nodes of 32 bytes and the places of
16 of before; the default nodes of the 15-puzzle now take 16 bytes and their
places 8, and the table is to be measured again.

| problem | search | counter: default | std | Boost | RSS: default | std | Boost |
|---|---|--:|--:|--:|--:|--:|--:|
| 15-puzzle, Korf | A* | 47.0 | 83.3 | 75.3 | 50.8 | 93.4 | 100.1 |
| 15-puzzle, Korf | [HDA*](https://dmeoli.github.io/PBeFS/manual/chapters/09-hash-distributed.html#sec-9-2), 8 threads | 49.4 | 83.6 | 71.0 | 52.0 | 94.2 | 87.6 |
| grid 10000, 4 moves | A* | 35.2 | 74.9 | 64.2 | 59.1 | 97.2 | 101.5 |
| grid 10000, 8 moves | A* | 44.1 | 84.0 | 67.4 | 62.6 | 102.9 | 92.9 |
| `Berlin_0_512` | A* | 62.9 | 94.0 | 87.2 | 175.8 | 214.9 | 214.9 |

On the hardest instance of Korf (88), the peak RSS of A* is 22.9 GiB with the
default structures, 38.7 GiB with the standard library and 50.2 GiB with
Boost. Also, the misses of the caches are in
[section 3.13](https://dmeoli.github.io/PBeFS/manual/chapters/03-data-structures.html#sec-3-13) of the manual, and the
timings of the searches go in the benchmark section of each of its chapters as
they are measured on an idle machine.

## Getting started

The library needs a C++20 compiler, CMake 3.21 (or GNU make) and ADS, with
the Google Highway that ADS requires, both of which CMake downloads if it does
not find them installed (Highway, e.g., as `libhwy-dev` of apt or `highway` of
Homebrew); OpenMP, MPI and FastFlow are used if they are found. From the sources,

```sh
git clone https://github.com/dmeoli/PBeFS.git
cmake -S PBeFS -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build
```

(with `-DCMAKE_CXX_FLAGS=-march=native` for the vector instructions of the
machine at hand, see [appendix
A](https://dmeoli.github.io/PBeFS/manual/chapters/X-installation.html#sec-a-1)
of the manual), and a CMake project can take the library at configure time
with

```cmake
include(FetchContent)
FetchContent_Declare(PBeFS GIT_REPOSITORY https://github.com/dmeoli/PBeFS.git
                           GIT_TAG main)
FetchContent_MakeAvailable(PBeFS)
target_link_libraries(myTarget PRIVATE PBeFS::PBeFS)
```

As an example, the following program solves the instance 1 of Korf
sequentially, and then with HDA* and Abstract Zobrist hashing on 8 threads.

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

[Appendix
A](https://dmeoli.github.io/PBeFS/manual/chapters/X-installation.html) of the
manual gives the options of the build, the CMake package and its components,
the makefiles, the recipes of the package managers (vcpkg, conda-forge,
Homebrew, Debian, Conan, Spack, Nix, the AUR, MSYS2, xmake and Meson WrapDB, in
[`packaging/`](packaging/README.md)), the tests and the style of the code.

## Documentation

The [manual](https://dmeoli.github.io/PBeFS/manual/) (also in
[PDF](manual/PBeFS-manual.pdf), attached to each release) gives each search of
the library with its invariants, its proofs, its pseudocode and its code, and
ends each chapter with the benchmark of its searches and with exercises
checked by the tests. The [API reference](https://dmeoli.github.io/PBeFS/)
gives the classes and the functions, with the pseudocode of each search, and
the pages of the theory, and each change is listed in the
[CHANGELOG](CHANGELOG.md).

## Citing

If PBeFS is useful in a publication, one can cite it as below (or by the
"Cite this repository" of GitHub, which reads `CITATION.cff`)

```bibtex
@software{PBeFS,
  author = {Meoli, Donato},
  title  = {{PBeFS}: Parallel Best-First Search},
  url    = {https://github.com/dmeoli/PBeFS},
  year   = {2026}
}
```

## License

PBeFS is released under the [GNU Lesser General Public License version
3.0](https://opensource.org/licenses/lgpl-3.0.html) (see [LICENSE](LICENSE)).
Its sequential version was first written for the course of Knowledge
Engineering of prof. [Floriana
Esposito](https://www.uniba.it/it/docenti/esposito-floriana) at the University
of Bari, and the parallel ones for the course of Parallel and Distributed
Systems of prof. [Marco
Danelutto](https://www.unipi.it/en/about-us/organisation/people/marco-danelutto-4278-en/)
and prof. [Massimo
Torquati](https://www.unipi.it/en/about-us/organisation/people/massimo-torquati-78079-en/)
at the University of Pisa.

## References

<a id="ref-1"></a>[1] P. E. Hart, N. J. Nilsson and B. Raphael, [*A formal basis for the heuristic determination of minimum cost paths*](https://doi.org/10.1109/TSSC.1968.300136), IEEE Transactions on Systems Science and Cybernetics 4(2), 100-107, 1968.

<a id="ref-2"></a>[2] A. Fukunaga, A. Botea, Y. Jinnai and A. Kishimoto, [*A Survey of Parallel A\**](https://arxiv.org/abs/1708.05296), arXiv:1708.05296, 2017.

<a id="ref-3"></a>[3] A. Kishimoto, A. Fukunaga and A. Botea, [*Evaluation of a simple, scalable, parallel best-first search strategy*](https://doi.org/10.1016/j.artint.2012.10.007), Artificial Intelligence 195, 222-248, 2013.

<a id="ref-4"></a>[4] Y. Jinnai and A. Fukunaga, [*Abstract Zobrist hashing: an efficient work distribution method for parallel best-first search*](https://doi.org/10.1609/aaai.v30i1.10065), Proceedings of the AAAI Conference on Artificial Intelligence 30, 717-723, 2016.

<a id="ref-5"></a>[5] E. Burns, S. Lemons, W. Ruml and R. Zhou, [*Best-first heuristic search for multicore machines*](https://doi.org/10.1613/jair.3094), Journal of Artificial Intelligence Research 39, 689-743, 2010.

<a id="ref-6"></a>[6] M. Phillips, M. Likhachev and S. Koenig, [*PA\*SE: Parallel A\* for slow expansions*](https://doi.org/10.1609/icaps.v24i1.13652), Proceedings of the International Conference on Automated Planning and Scheduling (ICAPS) 24, 208-216, 2014.

<a id="ref-7"></a>[7] S. Mukherjee and M. Likhachev, [*GePA\*SE: Generalized edge-based parallel A\* for slow evaluations*](https://doi.org/10.1609/socs.v16i1.27295), Proceedings of the International Symposium on Combinatorial Search (SoCS) 16, 153-157, 2023.

<a id="ref-8"></a>[8] B. Gendron and T. G. Crainic, [*Parallel branch-and-bound algorithms: survey and synthesis*](https://doi.org/10.1287/opre.42.6.1042), Operations Research 42(6), 1042-1066, 1994.

<a id="ref-9"></a>[9] M. Aldinucci, M. Danelutto, P. Kilpatrick and M. Torquati, [*FastFlow: high-level and efficient streaming on multicore*](https://doi.org/10.1002/9781119332015.ch13), in Programming Multi-core and Many-core Computing Systems, Wiley, 261-280, 2017.

<a id="ref-10"></a>[10] S. Koenig, M. Likhachev and D. Furcy, [*Lifelong Planning A\**](https://doi.org/10.1016/j.artint.2003.12.001), Artificial Intelligence 155(1-2), 93-146, 2004.

<a id="ref-11"></a>[11] S. Koenig and M. Likhachev, [*D\* Lite*](https://aaai.org/papers/00476-aaai02-072-d-lite/), Proceedings of the AAAI Conference on Artificial Intelligence (AAAI) 18, 476-483, 2002; and [*Fast replanning for navigation in unknown terrain*](https://doi.org/10.1109/TRO.2004.838026), IEEE Transactions on Robotics 21(3), 354-363, 2005.

<a id="ref-12"></a>[12] T. van Dijk and J. van de Pol, [*Sylvan: multi-core framework for decision diagrams*](https://doi.org/10.1007/s10009-016-0433-2), International Journal on Software Tools for Technology Transfer 19(6), 675-696, 2017.

<a id="ref-13"></a>[13] R. E. Korf, [*Depth-first iterative-deepening: an optimal admissible tree search*](https://doi.org/10.1016/0004-3702(85)90084-0), Artificial Intelligence 27, 97-109, 1985.

<a id="ref-14"></a>[14] R. E. Korf and A. Felner, [*Disjoint pattern database heuristics*](https://doi.org/10.1016/S0004-3702(01)00092-3), Artificial Intelligence 134(1-2), 9-22, 2002.

<a id="ref-15"></a>[15] A. Felner, R. E. Korf and S. Hanan, [*Additive pattern database heuristics*](https://doi.org/10.1613/jair.1480), Journal of Artificial Intelligence Research 22, 279-318, 2004.

<a id="ref-16"></a>[16] N. R. Sturtevant, [*Benchmarks for grid-based pathfinding*](https://doi.org/10.1109/TCIAIG.2012.2197681), IEEE Transactions on Computational Intelligence and AI in Games 4(2), 144-148, 2012.
