/*--------------------------------------------------------------------------*/
/*---------------------- File BranchAndBoundBench.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Benchmark of the Branch-and-Bound (B&B) of PBeFS: solves random 0-1
 * knapsacks [see Knapsack.h], random traveling salesperson problems, the
 * trees of UTS [see UTS.h], the maximum cliques of DIMACS graphs [see
 * MaxClique.h], the quadratic assignments of QAPLIB [see QAP.h], the
 * flowshops of Taillard [see Flowshop.h], and the subgraph isomorphisms
 * and the common subgraphs of random graphs [see SubgraphIsomorphism.h and
 * MaxCommonSubgraph.h], with a chosen scheme, runtime, selection and number
 * of workers, and prints one line of comma-separated values per run, with
 * the columns of AStarBench.
 *
 * Compiled with PBEFS_BENCH_MPI defined, it is the benchmark of
 * MPIBranchAndBoundSearch (--algo mpi) and of MPIHubBranchAndBoundSearch
 * (--algo hub), to be started under mpiexec; only the process of rank 0
 * prints.
 *
 *     BranchAndBoundBench [options]
 *
 *     --domain  knapsack | tsp | uts | clique | qap | flowshop | sip |
 *               mcs                                        (knapsack)
 *     --size    <class>:<n>:<r> (knapsack) | <n> (tsp) | t1 | t2 | t3 |
 *               geo:<shape>:<b>:<g>:<seed> | bin:<b>:<m>:<q>:<seed> (uts)
 *               | <np>:<pp>:<nt>:<pt> (sip, mcs: sizes and percents of
 *               the edges of the two random graphs) | <n>:<pct> (clique
 *               without --file) | <n>:<m> (a random flowshop)
 *     --file    <file of a DIMACS graph or of QAPLIB> (clique, qap), or
 *               of the instances of Pisinger (knapsack, --ids the
 *               instances in it, with values long)
 *     --values  double | long     the values of the knapsack (double)
 *     --ids     <a-b,c,...>  the seeds, or the instances of Taillard (1)
 *     --algo    a scheme (listed by --help: sequential, shared, ...,
 *               affinity) | farm | ivm (sequential), or mpi | hub with
 *               MPI
 *     --params  <file of the parameters of the options, read before the
 *               flags given [see Params.h]>                (none)
 *     --runtime thread | openmp | fastflow                 (thread)
 *     --select  best_first | depth_first | breadth_first |
 *               best_estimate | plunging                   (best_first)
 *     --threads <p>                                        (1)
 *     --batch   <nodes per message>                        (16)
 *     --flush   <evaluations between flushes>              (1)
 *     --round   <nodes per round of the deterministic B&B> (0, 1 each)
 *     --split   <open nodes per worker of SelfSplit>       (0, i.e., 4)
 *     --dive    0 | 1: the dive that ends the SelfSplit sampling     (1)
 *     --share   0 | 1: the incumbent shared by the SelfSplit workers (0)
 *     --spawn   <spawn depth of depthbounded and ordered>  (2)
 *     --budget  <backtracks of budget>                     (10000)
 *     --stealall 0 | 1: a steal takes all of a level      (0)
 *     --discrepancy 0 | 1: ordered by discrepancy          (1)
 *     --indexed 0 | 1: the tasks as paths                  (0)
 *     --race    <selection,...>: the settings of a race    (none)
 *     --racenodes <evaluations of each racer>              (0, 100 p)
 *     --mode    optimize | decide | enumerate              (optimize)
 *     --target  <value sought by decide>                   (none)
 *     --incumbent <value> | opt: the initial incumbent     (none)
 *     --optimum <value> | opt: the optimal value, by which the nodes
 *               evaluated beyond it and at it are counted, printed on
 *               stderr as optimum,<instance>,<beyond>,<at>  (none)
 *     --prune   0 | 1: prune_level                         (0)
 *     --lazy    0 | 1: lazy_children                       (0)
 *     --dominance 0 | 1: the dominated nodes discarded     (0)
 *     --ties_by_depth 0 | 1: the deeper first on equal keys (1)
 *     --locality-select 0 | 1: the selection by locality    (0)
 *     --locality-count 0 | 1: the move costs counted       (0)
 *     --locality-abs <the absolute part of the window>     (0)
 *     --locality-gap <the part of the window relative to the gap>
 *                                                          (0)
 *     --locality-scan <the most nodes looked at>           (16)
 *     --locality-locked-scan <... in a queue under a lock> (1)
 *     --stickiness <operations on the same two queues of the
 *               MultiQueue (multiqueue, affinity)>          (1)
 *     --pending <decrements of the shared counter gathered by
 *               a worker (multiqueue, affinity)>            (1)
 *     --locked-pool 0 | 1: the pool of affinity under one lock
 *                                                          (0)
 *     --steal-group <workers of a group of stealing, whose
 *               queues a thief tries first>  (0, all at random)
 *     --executor search | once: the threads started by each
 *               search, or once for all the runs  (search)
 *     --order   degree | degree_sum | min_width | color_sort: the
 *               numbering of the vertices of the clique    (degree)
 *     --renumber 0 | 1: the Re-NUMBER of MCS in the clique (0)
 *     --clique-bound coloring | infra | maxsat | clisat: the bound of
 *               the clique                                 (coloring)
 *     --clique-start 0 | 1: an initial clique by a local search  (0)
 *     --kbound  dantzig | mt: the bound of the knapsack   (dantzig)
 *     --kbranch binary | nary: the branching of the knapsack (binary)
 *     --bound   1 | 2: the bound of the flowshop           (2)
 *     --branch  forward | backward | alternate | dynamic (or
 *               min_branch) | max_sum | min_min: the flowshop (forward)
 *     --sort    0 | 1: the children of the flowshop sorted (0)
 *     --checkpoint <file>: segments with checkpoints       (none)
 *     --every   <evaluations of a segment>                 (100000)
 *     --cluster <processes of a cluster of hub>            (4)
 *     --unit    <evaluations of a unit of work of hub>     (32)
 *     --limit   <evaluated nodes>                          (none)
 *     --time    <seconds>: the time limit                  (none)
 *     --slow    <iterations of busy work per evaluation>   (0)
 *     --repeat  <runs of each instance>                    (1)
 *     --changes <b>:<k>: b batches of k random changes (knapsack, clique,
 *               flowshop), the incremental B&B against the root (none)
 *     --header  print the header line
 *     --help    print this usage and exit, running nothing
 *
 * The knapsack of class 0, 1 or 2 of Pisinger (uncorrelated, weakly and
 * strongly correlated) has n items of weight at most r and the capacity
 * half the total weight, and with --values long its values are integer,
 * its bounds rounded down [see BasicKnapsack]; the traveling salesperson
 * problem has n random
 * cities of the unit square [see TravelingSalesman.h], and its B&B is the
 * tree of the partial tours of the Domain, each bounded by its cost plus
 * the minimum spanning tree heuristic. The columns are those of
 * AStarBench, so that the same scripts read both: dist is the selection,
 * open is empty, status is solved for an optimal value, cost the optimal
 * value, expanded the nodes evaluated, reexpanded those branched,
 * duplicates the pruned ones and those discarded as dominated (with
 * --dominance 1, by the sequential search of the knapsack [see
 * DominatingBranchAndBound]), stored the most open nodes of a queue, LB the
 * largest evaluations of a worker over their mean, and CO the nodes sent
 * to another worker over those generated. With --slow, each evaluation
 * does the busy work of SlowDomain [see SlowDomain.h] first, as a bound
 * computed by an expensive relaxation would. With --locality-select (and
 * --locality-abs, --locality-gap, --locality-scan, --locality-locked-scan)
 * the sequential search, shared and affinity choose the open nodes by their
 * move cost within the window of BBLocalOptions, and with --locality-count
 * they count the moves, as
 * BranchAndBoundCounts does [see BBLocality.h]; --ties_by_depth 0 breaks
 * the ties of the keys by the order of the pushes alone. --stickiness and
 * --pending are those of ParallelParams for multiqueue and for the pool of
 * affinity, which --locked-pool 1 puts back under one lock, and
 * --steal-group the groups of victims of stealing (the cores of a socket,
 * with PBEFS_PIN) [see BasicParallelBBOptions]. With --executor once, the
 * threads of --threads (of --race, if it has more settings) are started
 * once, before the first run, and lent to every search of the scheme and
 * to its racers, so that the column seconds does not hold
 * their start, which is printed on stderr instead as one line
 * start,<runtime>,<threads>,<seconds>. In the column
 * algo, SelfSplit with --share 1 is selfsplit-shared, and with --dive 0
 * selfsplit-nodive.
 * With --mode enumerate, cost is the number of the feasible nodes (the
 * nodes of a tree of UTS, the embeddings of a subgraph), and the last
 * column, recomputed, holds the evaluations that rebuild the nodes of the
 * tasks given as paths, or the ancestors of the intervals taken.
 *
 * With --changes b:k, the instance is changed b times by k random changes
 * each (the knapsack, with explicit children, by its capacity and its
 * profits, the clique, of --size <n>:<pct> a random graph if no --file is
 * given, with strict children, by edges removed, the flowshop, of --size
 * <n>:<m> a random one of n jobs and m machines if given, by its times),
 * and after the first search and each batch three lines are printed, with
 * the columns
 * domain, instance, algo, runtime, dist, threads, batch (the index of the
 * batch), repair, cost, evaluated, branched, generated, seeds, closed,
 * leaves and restart (1 if the search was from the root [see
 * IncrementalBranchAndBound::set_restart()]): the repair leaf of
 * IncrementalBranchAndBound by the rule of each event on each leaf, the
 * repair batch by the rule of the whole batch
 * (solve( seeds ) as a caller would do it by hand), and root, the search
 * from the root of the changed instance, which gives no seeds, closed and
 * leaves; a value that differs from that of root is an error.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <cstdint>

#include <cstdio>

#include <cstdlib>

#include <filesystem>

#include <iostream>

#include <map>

#include <memory>

#include <numeric>

#include <optional>

#include <set>

#include <random>

#include <sstream>

#include <stdexcept>

#include <string>

#include <utility>

#include <vector>

#include "PBeFS/astar/TravelingSalesman.h"

#include "PBeFS/bnb/Flowshop.h"

#include "PBeFS/bnb/Knapsack.h"

#include "PBeFS/bnb/MaxClique.h"

#include "PBeFS/bnb/MaxCommonSubgraph.h"

#include "PBeFS/bnb/QAP.h"

#include "PBeFS/bnb/SubgraphIsomorphism.h"

#include "PBeFS/bnb/UTS.h"

#include "BenchMeasure.h"

#ifdef PBEFS_BENCH_MPI
 #include "PBeFS/bnb/MPIHubBranchAndBound.h"
#else
 #include "PBeFS/Factory.h"
 #include "PBeFS/bnb/BBCheckpoint.h"
 #include "PBeFS/bnb/IncrementalBranchAndBound.h"
 #include "PBeFS/bnb/IntervalBranchAndBound.h"
 #ifdef PBEFS_HAS_OPENMP
  #include "ADS/parallel/OpenMPExecutor.h"
 #endif
 #include "PBeFS/bnb/FarmBranchAndBound.h"
 #ifdef PBEFS_HAS_FASTFLOW
  #include "ADS/parallel/FastFlowExecutor.h"
 #endif
#endif

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE AND USING ---------------------------*/
/*--------------------------------------------------------------------------*/

using namespace PBeFS_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*----------------------- TYPES AND GLOBAL VARIABLES -----------------------*/
/*--------------------------------------------------------------------------*/

// the usage that --help prints, the options of the comment above
static const char * const c_usage = R"(Usage:
    BranchAndBoundBench [options]

    --domain  knapsack | tsp | uts | clique | qap | flowshop | sip |
              mcs                                        (knapsack)
    --size    <class>:<n>:<r> (knapsack) | <n> (tsp) | t1 | t2 | t3 |
              geo:<shape>:<b>:<g>:<seed> | bin:<b>:<m>:<q>:<seed> (uts)
              | <np>:<pp>:<nt>:<pt> (sip, mcs: sizes and percents of
              the edges of the two random graphs) | <n>:<pct> (clique
              without --file) | <n>:<m> (a random flowshop)
    --file    <file of a DIMACS graph or of QAPLIB> (clique, qap), or
              of the instances of Pisinger (knapsack, --ids the
              instances in it, with values long)
    --values  double | long     the values of the knapsack (double)
    --ids     <a-b,c,...>  the seeds, or the instances of Taillard (1)
    --algo    a scheme (listed below: sequential, shared, ...,
              affinity) | farm | ivm (sequential), or mpi | hub with
              MPI
    --params  <file of the parameters of the options, read before the
              flags given>                               (none)
    --runtime thread | openmp | fastflow                 (thread)
    --select  best_first | depth_first | breadth_first |
              best_estimate | plunging                   (best_first)
    --threads <p>                                        (1)
    --batch   <nodes per message>                        (16)
    --flush   <evaluations between flushes>              (1)
    --round   <nodes per round of the deterministic B&B> (0, 1 each)
    --split   <open nodes per worker of SelfSplit>       (0, i.e., 4)
    --dive    0 | 1: the dive that ends the SelfSplit sampling     (1)
    --share   0 | 1: the incumbent shared by the SelfSplit workers (0)
    --spawn   <spawn depth of depthbounded and ordered>  (2)
    --budget  <backtracks of budget>                     (10000)
    --stealall 0 | 1: a steal takes all of a level      (0)
    --discrepancy 0 | 1: ordered by discrepancy          (1)
    --indexed 0 | 1: the tasks as paths                  (0)
    --race    <selection,...>: the settings of a race    (none)
    --racenodes <evaluations of each racer>              (0, 100 p)
    --mode    optimize | decide | enumerate              (optimize)
    --target  <value sought by decide>                   (none)
    --incumbent <value> | opt: the initial incumbent     (none)
    --optimum <value> | opt: the optimal value, by which the nodes
              evaluated beyond it and at it are counted, printed on
              stderr as optimum,<instance>,<beyond>,<at>  (none)
    --prune   0 | 1: prune_level                         (0)
    --lazy    0 | 1: lazy_children                       (0)
    --dominance 0 | 1: the dominated nodes discarded     (0)
    --ties_by_depth 0 | 1: the deeper first on equal keys (1)
    --locality-select 0 | 1: the selection by locality    (0)
    --locality-count 0 | 1: the move costs counted       (0)
    --locality-abs <the absolute part of the window>     (0)
    --locality-gap <the part of the window relative to the gap>
                                                         (0)
    --locality-scan <the most nodes looked at>           (16)
    --locality-locked-scan <... in a queue under a lock> (1)
    --stickiness <operations on the same two queues of the
              MultiQueue (multiqueue, affinity)>          (1)
    --pending <decrements of the shared counter gathered by
              a worker (multiqueue, affinity)>            (1)
    --locked-pool 0 | 1: the pool of affinity under one lock
                                                         (0)
    --steal-group <workers of a group of stealing, whose
              queues a thief tries first>  (0, all at random)
    --executor search | once: the threads started by each
              search, or once for all the runs  (search)
    --order   degree | degree_sum | min_width | color_sort: the
              numbering of the vertices of the clique    (degree)
    --renumber 0 | 1: the Re-NUMBER of MCS in the clique (0)
    --clique-bound coloring | infra | maxsat | clisat: the bound of
              the clique                                 (coloring)
    --clique-start 0 | 1: an initial clique by a local search  (0)
    --kbound  dantzig | mt: the bound of the knapsack   (dantzig)
    --kbranch binary | nary: the branching of the knapsack (binary)
    --bound   1 | 2: the bound of the flowshop           (2)
    --branch  forward | backward | alternate | dynamic (or
              min_branch) | max_sum | min_min: the flowshop (forward)
    --sort    0 | 1: the children of the flowshop sorted (0)
    --checkpoint <file>: segments with checkpoints       (none)
    --every   <evaluations of a segment>                 (100000)
    --cluster <processes of a cluster of hub>            (4)
    --unit    <evaluations of a unit of work of hub>     (32)
    --limit   <evaluated nodes>                          (none)
    --time    <seconds>: the time limit                  (none)
    --slow    <iterations of busy work per evaluation>   (0)
    --repeat  <runs of each instance>                    (1)
    --changes <b>:<k>: b batches of k random changes (knapsack, clique,
              flowshop), the incremental B&B against the root (none)
    --header  print the header line
    --help    print this usage and exit, running nothing
)";

// the options of the command line, by name
static std::map< std::string , std::string > opt = {
 { "domain" , "knapsack" } , { "size" , "" } , { "ids" , "1" } ,
 { "algo" , "sequential" } , { "runtime" , "thread" } ,
 { "select" , "best_first" } , { "threads" , "1" } , { "batch" , "16" } ,
 { "flush" , "1" } , { "round" , "0" } , { "split" , "0" } ,
 { "dive" , "1" } , { "share" , "0" } ,
 { "limit" , "0" } , { "time" , "0" } , { "repeat" , "1" } ,
 { "slow" , "0" } ,
 { "values" , "double" } , { "file" , "" } , { "spawn" , "2" } ,
 { "budget" , "10000" } , { "stealall" , "0" } , { "discrepancy" , "1" } ,
 { "indexed" , "0" } , { "race" , "" } , { "racenodes" , "0" } ,
 { "mode" , "optimize" } , { "target" , "" } , { "incumbent" , "" } ,
 { "optimum" , "" } , { "prune" , "0" } , { "lazy" , "0" } ,
 { "dominance" , "0" } ,
 { "bound" , "2" } , { "branch" , "forward" } ,
 { "sort" , "0" } , { "checkpoint" , "" } , { "every" , "100000" } ,
 { "cluster" , "4" } , { "unit" , "32" } , { "changes" , "" } ,
 { "order" , "degree" } , { "renumber" , "0" } , { "kbound" , "dantzig" } ,
 { "clique-bound" , "coloring" } , { "clique-start" , "0" } ,
 { "kbranch" , "binary" } , { "ties_by_depth" , "1" } ,
 { "locality-select" , "0" } , { "locality-count" , "0" } ,
 { "locality-abs" , "0" } , { "locality-gap" , "0" } ,
 { "locality-scan" , "16" } , { "locality-locked-scan" , "1" } ,
 { "stickiness" , "1" } , { "pending" , "1" } , { "locked-pool" , "0" } ,
 { "steal-group" , "0" } , { "executor" , "search" } , { "params" , "" } };

// the flags that are aliases of the parameters of BasicParallelBBOptions
// [see Params.h], each with the name of its parameter
static const std::pair< std::string , std::string > c_alias[] = {
 { "select" , "selection" } , { "threads" , "threads" } ,
 { "batch" , "batch" } , { "flush" , "flush_period" } , { "round" , "round" } ,
 { "split" , "split" } , { "dive" , "split_dive" } ,
 { "share" , "split_shared" } , { "limit" , "node_limit" } ,
 { "time" , "time_limit" } , { "spawn" , "spawn_depth" } ,
 { "budget" , "budget" } , { "stealall" , "steal_all" } ,
 { "discrepancy" , "discrepancy" } , { "indexed" , "indexed" } ,
 { "prune" , "prune_level" } , { "lazy" , "lazy_children" } ,
 { "dominance" , "dominance" } , { "ties_by_depth" , "ties_by_depth" } ,
 { "racenodes" , "race_nodes" } , { "stickiness" , "stickiness" } ,
 { "pending" , "pending_batch" } , { "locked-pool" , "locked_pool" } ,
 { "steal-group" , "steal_group" } , { "mode" , "mode" } ,
 { "target" , "target" } , { "incumbent" , "incumbent" } ,
 { "optimum" , "optimum" } };

static int rank = 0;                   // the MPI rank (0 without MPI)

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS TourTree -----------------------------*/
/*--------------------------------------------------------------------------*/
// the B&B of a Domain whose search space is a tree, here the partial tours
// of the TravelingSalesman: a node is a state with its cost g and its
// heuristic h, its bound is g + h, a goal is feasible with value g, and its
// children are the successors of the state, each estimated by its own
// g + h; the nodes are trivially copyable, and travel between processes as
// their bytes

struct TourTree {

 struct node_type {
  std::uint64_t s;                 // the state
  double g;                        // the cost of the partial tour
  double h;                        // the heuristic of s
  };

 static constexpr Sense sense = Sense::minimize;

 const TravelingSalesman & d;      // the Domain

 node_type root( void ) const {
  const auto s = d.initial_state();
  return( node_type{ s , 0 , d.heuristic( s ) } );
  }

 Evaluation evaluate( node_type & n ) const {
  Evaluation e;
  e.bound = n.g + n.h;
  if( d.is_goal( n.s ) )
   e.feasible = n.g;
  return( e );
  }

 template< class F >
 void branch( const node_type & n , F && f ) const {
  d.for_each_successor( n.s , n.h , [ & ]( std::uint64_t t , double c ,
                                           double ht ) {
   f( node_type{ t , n.g + c , ht } , n.g + c + ht );
   } );
  }

 std::uint64_t hash( const node_type & n ) const {
  return( ADS::splitmix64( n.s ) );
  }

 double estimate( const node_type & n ) const {
  return( n.g + n.h );
  }

 };  // end( struct( TourTree ) )

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS SlowProblem ----------------------------*/
/*--------------------------------------------------------------------------*/
// the B&B problem Q whose evaluations cost work iterations of busy work
// more, the computation of SlowDomain

template< class Q >
struct SlowProblem {

 using node_type = typename Q::node_type;
 using value_type = bb_value_t< Q >;

 static constexpr Sense sense = Q::sense;

 const Q & q;                      // the problem
 unsigned long work;               // the iterations per evaluation

 node_type root( void ) const { return( q.root() ); }

 BasicEvaluation< value_type > evaluate( node_type & n ) const {
  std::uint64_t i = 7;
  for( unsigned long k = 0 ; k < work ; ++k )
   i = ( 11 * i ) % 9999943;
  c_sink += i;
  return( q.evaluate( n ) );
  }

 template< class F >
 void branch( const node_type & n , F && f ) const {
  q.branch( n , std::forward< F >( f ) );
  }

 std::uint64_t hash( const node_type & n ) const { return( q.hash( n ) ); }

 value_type estimate( const node_type & n ) const {
  return( q.estimate( n ) );
  }

 void serialize( const node_type & n , std::vector< char > & out ) const
  requires requires( const Q & x , const node_type & m ,
                     std::vector< char > & o ) { x.serialize( m , o ); } {
  q.serialize( n , out );
  }

 node_type deserialize( const char * & in ) const
  requires requires( const Q & x , const char * & i ) {
                     x.deserialize( i ); } {
  return( q.deserialize( in ) );
  }

 inline static thread_local std::uint64_t c_sink = 0;  // keeps the work

 };  // end( struct( SlowProblem ) )

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
// the indices in a list "a-b,c,..."

static std::vector< int > parse_ids( const std::string & s )
{
 std::vector< int > v;
 std::istringstream in( s );
 std::string part;
 while( std::getline( in , part , ',' ) ) {
  const auto dash = part.find( '-' );
  const int a = std::stoi( part.substr( 0 , dash ) );
  const int b = dash == std::string::npos
                ? a : std::stoi( part.substr( dash + 1 ) );
  for( int i = a ; i <= b ; ++i )
   v.push_back( i );
  }
 return( v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the fields of --size separated by ':'

static std::vector< std::string > size_fields( void )
{
 std::vector< std::string > v;
 std::istringstream in( opt[ "size" ] );
 std::string part;
 while( std::getline( in , part , ':' ) )
  v.push_back( part );
 return( v );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the options from the command line, for values of type V; best is the
// optimum of the instance, if known: the file of --params, then the flags
// that are aliases of the parameters [see c_alias], then those that are not

template< class V >
static BasicParallelBBOptions< V > bb_options( std::optional< V > best =
                                                std::nullopt )
{
 BasicParallelBBOptions< V > o;
 ParamSource ps{ std::filesystem::path( opt[ "params" ] ) };
 for( const auto & [ flag , name ] : c_alias )
  if( ( ! opt[ flag ].empty() ) && ( opt[ flag ] != "opt" ) )
   ps.values.emplace_back( name , opt[ flag ] );
 read_params( o , ps );
 o.locality.select = opt[ "locality-select" ] != "0";
 o.locality.count = opt[ "locality-count" ] != "0";
 o.locality.abs = V( std::stod( opt[ "locality-abs" ] ) );
 o.locality.gap = std::stod( opt[ "locality-gap" ] );
 o.locality.scan = std::stoul( opt[ "locality-scan" ] );
 o.locality.locked_scan = std::stoul( opt[ "locality-locked-scan" ] );
 if( ! opt[ "race" ].empty() ) {
  std::istringstream in( opt[ "race" ] );
  for( std::string part ; std::getline( in , part , ',' ) ; ) {
   BasicBBOptions< V > r;
   if( ! set_param( r , "selection" , part ) )
    throw( std::invalid_argument( "unknown selection " + part ) );
   o.race.push_back( r );
   }
  }
 for( auto [ flag , v ] : { std::pair( "incumbent" , & o.incumbent ) ,
                             std::pair( "optimum" , & o.optimum ) } )
  if( opt[ flag ] == "opt" ) {
   if( ! best )
    throw( std::invalid_argument( "no known optimum" ) );
   *v = *best;
   }
 return( o );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// prints the line of a run

template< class S >
static void print( const std::string & instance , const S & s )
{
 if( rank != 0 )
  return;
 const auto & st = s.stats;
 double lb = 1;
 if( ! st.evaluated_by.empty() ) {
  const double sum = std::accumulate( st.evaluated_by.begin() ,
                                      st.evaluated_by.end() , 0.0 );
  if( sum > 0 )
   lb = double( *std::max_element( st.evaluated_by.begin() ,
                                   st.evaluated_by.end() ) ) *
        double( st.evaluated_by.size() ) / sum;
  }
 const double co = st.generated ? double( st.sent ) / double( st.generated )
                                : 0;
 // the variants of SelfSplit by the name of the search
 std::string algo = opt[ "algo" ];
 if( algo == "selfsplit" ) {
  if( opt[ "share" ] != "0" )
   algo += "-shared";
  if( opt[ "dive" ] == "0" )
   algo += "-nodive";
  }
 std::cout.precision( 12 );
 std::cout << opt[ "domain" ] << ',' << instance << ',' << algo
           << ',' << opt[ "runtime" ] << ',' << opt[ "select" ] << ','
           << opt[ "threads" ] << ',' << opt[ "batch" ] << ','
           << opt[ "flush" ] << ",," << status_name( s.status ) << ',';
 if( opt[ "mode" ] == "enumerate" )
  std::cout << st.solutions;
 else
  std::cout << s.value;
 std::cout << ',' << st.evaluated << ',' << st.branched << ','
           << st.generated << ','
           << st.pruned_generated + st.pruned_extracted + st.pruned_evaluated +
              st.dominated
           << ',' << st.sent << ',' << st.messages << ',' << st.max_open
           << ',' << lb << ',' << co << ',' << st.seconds << ','
           << st.recomputed << std::endl;
 if( ! opt[ "optimum" ].empty() )
  std::cerr << "optimum," << instance << ',' << st.above_optimum << ','
            << st.at_optimum << std::endl;
 }

#ifndef PBEFS_BENCH_MPI
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// with --executor once, the Executor E of --threads threads (or of as many
// as the settings of --race, if more) lent to every search and race, built
// at the first call and its threads started by an empty
// run, the seconds of both printed on stderr as "start,<runtime>,<p>,<s>";
// nullptr with --executor search, each search then building its own

template< class E >
static E * lent( void )
{
 if( opt[ "executor" ] == "search" )
  return( nullptr );
 if( opt[ "executor" ] != "once" )
  throw( std::invalid_argument( "--executor wants search or once" ) );
 static const std::unique_ptr< E > ex = [] {
  unsigned p = std::max( 1u , unsigned( std::stoul( opt[ "threads" ] ) ) );
  if( ! opt[ "race" ].empty() )
   p = std::max( p , unsigned( 1 + std::count( opt[ "race" ].begin() ,
                                               opt[ "race" ].end() ,
                                               ',' ) ) );
  Stopwatch c;
  auto e = std::make_unique< E >( p );
  e->run( p , []( std::size_t ) {} );
  std::cerr << "start," << opt[ "runtime" ] << ',' << p << ','
            << c.seconds() << std::endl;
  return( e );
  }();
 return( ex.get() );
 }
#endif

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// solves q with the scheme, runtime and selection of the command line, the
// optimum of the instance being best, if known

template< class Q >
static BBSolution< typename Q::node_type , bb_value_t< Q > > solve(
                                     const Q & q ,
                                     std::optional< bb_value_t< Q > > best )
{
 const auto o = bb_options< bb_value_t< Q > >( best );
 const std::string & algo = opt[ "algo" ];
 #ifdef PBEFS_BENCH_MPI
  if constexpr( MPIBranchAndBound< Q > ) {
   if( algo == "hub" ) {
    BBHubParams h;
    h.cluster = unsigned( std::stoul( opt[ "cluster" ] ) );
    h.unit_work = std::stoul( opt[ "unit" ] );
    return( MPIHubBranchAndBoundSearch< Q >( q , o , h ).solve() );
    }
   return( MPIBranchAndBoundSearch< Q >( q , o ).solve() );
   }
  else
   throw( std::invalid_argument( "the nodes of this domain do not travel "
                                 "over MPI" ) );
 #else
  const std::string & r = opt[ "runtime" ];
  if( algo == "farm" ) {
   if( r == "thread" )
    return( FarmBranchAndBound< Q , ADS::ThreadPool >( q , o ).solve() );
   #ifdef PBEFS_HAS_OPENMP
   if( r == "openmp" )
    return( FarmBranchAndBound< Q , ADS::OpenMPExecutor >( q , o )
            .solve() );
   #endif
   #ifdef PBEFS_HAS_FASTFLOW
   if( r == "fastflow" )
    return( FarmBranchAndBound< Q , ADS::FastFlowExecutor >( q , o )
            .solve() );
   #endif
   throw( std::invalid_argument( "unknown or unavailable runtime " + r ) );
   }
  if( algo == "ivm" ) {
   if constexpr( RadixBranchAndBound< Q > ) {
    if( r == "thread" )
     return( IntervalBranchAndBound< Q , ADS::ThreadPool >( q , o )
             .solve() );
    #ifdef PBEFS_HAS_OPENMP
    if( r == "openmp" )
     return( IntervalBranchAndBound< Q , ADS::OpenMPExecutor >( q , o )
             .solve() );
    #endif
    #ifdef PBEFS_HAS_FASTFLOW
    if( r == "fastflow" )
     return( IntervalBranchAndBound< Q , ADS::FastFlowExecutor >( q , o )
             .solve() );
    #endif
    throw( std::invalid_argument( "unknown or unavailable runtime " + r ) );
    }
   else
    throw( std::invalid_argument( "ivm is for flowshop and qap" ) );
   }
  const BBScheme s = bb_scheme( algo );
  const auto by = [ & ]( const Q & x , const auto & so , auto && starts ) {
   if( r == "thread" )
    return( parallel_branch_and_bound< Q , ADS::ThreadPool , NullObserver >(
             x , s , so , std::move( starts ) , nullptr , nullptr ,
             lent< ADS::ThreadPool >() ) );
   #ifdef PBEFS_HAS_OPENMP
   if( r == "openmp" )
    return( parallel_branch_and_bound< Q , ADS::OpenMPExecutor ,
                                       NullObserver >(
             x , s , so , std::move( starts ) , nullptr , nullptr ,
             lent< ADS::OpenMPExecutor >() ) );
   #endif
   #ifdef PBEFS_HAS_FASTFLOW
   if( r == "fastflow" )
    return( parallel_branch_and_bound< Q , ADS::FastFlowExecutor ,
                                       NullObserver >(
             x , s , so , std::move( starts ) , nullptr , nullptr ,
             lent< ADS::FastFlowExecutor >() ) );
   #endif
   throw( std::invalid_argument( "unknown or unavailable runtime " + r ) );
   };
  if( ! opt[ "checkpoint" ].empty() ) {
   if constexpr( SerializableBranchAndBound< Q > )
    return( checkpointed_branch_and_bound( q , o , by ,
                                           opt[ "checkpoint" ] ,
                                           std::stoul( opt[ "every" ] ) ) );
   else
    throw( std::invalid_argument( "no checkpoint for these nodes" ) );
   }
  return( by( q , o , std::optional< std::vector< BBLeaf<
               typename Q::node_type , bb_value_t< Q > > > >() ) );
 #endif
 }

#ifndef PBEFS_BENCH_MPI
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the batches of --changes on q, on the runtime Executor, the changes
// drawn from seed; throws std::runtime_error if a value differs from that
// of the search from the root

template< class Executor , class Q >
static void incremental( const std::string & instance , Q q ,
                         std::uint64_t seed )
{
 using V = bb_value_t< Q >;
 const auto f = [ & ] {
  std::vector< std::string > v;
  std::istringstream in( opt[ "changes" ] );
  for( std::string x ; std::getline( in , x , ':' ) ; )
   v.push_back( x );
  if( v.size() != 2 )
   throw( std::invalid_argument( "--changes wants <batches>:<changes>" ) );
  return( v );
  }();
 const std::size_t batches = std::stoul( f[ 0 ] ) , k = std::stoul( f[ 1 ] );
 const auto o = bb_options< V >();
 const BBScheme s = bb_scheme( opt[ "algo" ] );
 IncrementalBranchAndBound< Q , Executor > a( q , o , s );
 IncrementalBranchAndBound< Q , Executor > b( q , o , s ,
                                             BBRepair::per_batch );
 std::mt19937_64 gen( seed );
 const auto line = [ & ]( std::size_t t , const char * repair ,
                          const auto & sol , const BBRepairStats * r ,
                          std::size_t leaves ) {
  std::cout << opt[ "domain" ] << ',' << instance << ',' << opt[ "algo" ]
            << ',' << opt[ "runtime" ] << ',' << opt[ "select" ] << ','
            << opt[ "threads" ] << ',' << t << ',' << repair << ','
            << sol.value << ',' << sol.stats.evaluated << ','
            << sol.stats.branched << ',' << sol.stats.generated << ',';
  if( r )
   std::cout << r->seeds << ',' << r->closed << ',' << leaves << ','
             << r->restarted;
  else
   std::cout << ",,,";
  std::cout << std::endl;
  };
 for( std::size_t t = 0 ; t <= batches ; ++t ) {
  if( t > 0 )
   for( const auto & e : q.random_changes( gen , k ) ) {
    a.on( e );
    b.on( e );
    }
  if constexpr( requires( const typename Q::node_type & n ) {
                 q.revalue( n ); } )
   if( t > 0 )
    for( auto * x : { & a , & b } )
     if( const auto & n = x->incumbent_node() )
      if( const std::optional< V > v = q.revalue( *n ) )
       x->on( BBIncumbentRevalued< V >{ *v } );
  const std::size_t la = a.size() , lb = b.size();
  const auto sa = a.solve();
  const auto sb = b.solve();
  const auto sr = parallel_branch_and_bound< Q , Executor >( q , s , o );
  line( t , "leaf" , sa , & a.repair_stats() , la );
  line( t , "batch" , sb , & b.repair_stats() , lb );
  line( t , "root" , sr , nullptr , 0 );
  if( ( sa.feasible() != sr.feasible() ) ||
      ( sb.feasible() != sr.feasible() ) ||
      ( sr.feasible() && ( ( sa.value != sr.value ) ||
                           ( sb.value != sr.value ) ) ) )
   throw( std::runtime_error( "the incremental value differs from the "
                              "root one" ) );
  }
 }
#endif

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs q --repeat times, the line labeled by instance, the optimum of
// the instance being best, if known

template< class Q >
static void run( const std::string & instance , const Q & q ,
                 std::optional< bb_value_t< Q > > best = std::nullopt ,
                 std::uint64_t seed = 1 )
{
 static_cast< void >( seed );            // unused over MPI
 if( ! opt[ "changes" ].empty() ) {
  #ifndef PBEFS_BENCH_MPI
   if constexpr( requires( Q & x , std::mt19937_64 & g ) {
                  x.random_changes( g , 1 ); } ) {
    const std::string & r = opt[ "runtime" ];
    if( r == "thread" )
     return( incremental< ADS::ThreadPool >( instance , q , seed ) );
    #ifdef PBEFS_HAS_OPENMP
    if( r == "openmp" )
     return( incremental< ADS::OpenMPExecutor >( instance , q , seed ) );
    #endif
    #ifdef PBEFS_HAS_FASTFLOW
    if( r == "fastflow" )
     return( incremental< ADS::FastFlowExecutor >( instance , q , seed ) );
    #endif
    throw( std::invalid_argument( "unknown or unavailable runtime " + r ) );
    }
  #endif
  throw( std::invalid_argument( "--changes is for knapsack, clique and "
                                "flowshop, without MPI" ) );
  }
 const int repeat = std::stoi( opt[ "repeat" ] );
 const unsigned long work = std::stoul( opt[ "slow" ] );
 for( int r = 0 ; r < repeat ; ++r )
  if( work == 0 )
   print( instance , bench::measured( [ & ] {
    return( solve( q , best ) ); } ) );
  else
   if constexpr( requires( const Q & x , typename Q::node_type & n ) {
                  x.branch( n , detail::bb_sink< typename Q::node_type ,
                                                 bb_value_t< Q > >{} );
                  x.hash( n ); x.estimate( n ); } )
    print( instance , bench::measured( [ & ] {
     return( solve( SlowProblem< Q >{ q , work } , best ) ); } ) );
   else
    throw( std::invalid_argument( "--slow is for knapsack and tsp" ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the knapsack of the fields f of --size and of the seed, with values of
// type V

template< class V >
static BasicKnapsack< V > random_knapsack(
                              const std::vector< std::string > & f , int seed )
{
 auto kp = BasicKnapsack< V >::random( std::stoi( f[ 0 ] ) ,
                                       std::stoul( f[ 1 ] ) ,
                                       std::stol( f[ 2 ] ) ,
                                       std::uint64_t( seed ) );
 kp.martello_toth = opt[ "kbound" ] == "mt";
 kp.nary = opt[ "kbranch" ] == "nary";
 return( kp );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the tree of UTS of the fields f of --size: t1, t2, t3, or
// geo:<shape>:<b>:<g>:<seed> (the shape 0 linear, 1 exponential, 2 cyclic,
// 3 fixed) or bin:<b>:<m>:<q>:<seed>

static UTS uts_tree( const std::vector< std::string > & f )
{
 if( f.size() == 1 ) {
  if( f[ 0 ] == "t1" )
   return( UTS::t1() );
  if( f[ 0 ] == "t2" )
   return( UTS::t2() );
  if( f[ 0 ] == "t3" )
   return( UTS::t3() );
  }
 if( ( f.size() == 5 ) && ( f[ 0 ] == "geo" ) )
  return( UTS::geometric( UTS::Shape( std::stoi( f[ 1 ] ) ) ,
                          std::stod( f[ 2 ] ) , std::stoi( f[ 3 ] ) ,
                          std::stoi( f[ 4 ] ) ) );
 if( ( f.size() == 5 ) && ( f[ 0 ] == "bin" ) )
  return( UTS::binomial_tree( std::stod( f[ 1 ] ) , std::stoi( f[ 2 ] ) ,
                              std::stod( f[ 3 ] ) , std::stoi( f[ 4 ] ) ) );
 throw( std::invalid_argument( "--size of uts: t1, t2, t3, geo:... or "
                               "bin:..." ) );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------------- MAIN ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( int argc , char * argv[] )
{
 #ifdef PBEFS_BENCH_MPI
  MPI_Init( & argc , & argv );
  MPI_Comm_rank( MPI_COMM_WORLD , & rank );
  opt[ "algo" ] = "mpi";        // or hub
  opt[ "runtime" ] = "mpi";
 #endif

 int ret = 0;
 try {
  bool header = false;
  std::set< std::string > given;              // the flags given
  for( int i = 1 ; i < argc ; ++i ) {
   std::string a = argv[ i ];
   if( a == "--header" ) {
    header = true;
    continue;
    }
   if( ( a == "--help" ) || ( a == "-h" ) ) {   // the usage, and no run
    if( rank == 0 ) {
     std::cout << c_usage;
     #ifndef PBEFS_BENCH_MPI
      std::cout << "\nthe schemes of --algo:";
      for( const auto n : search_names< Knapsack >() )
       std::cout << ' ' << n;
      std::cout << "\n";
     #endif
     }
    #ifdef PBEFS_BENCH_MPI
     MPI_Finalize();
    #endif
    return( 0 );
    }
   if( ( a.rfind( "--" , 0 ) != 0 ) || ! opt.count( a.substr( 2 ) ) ||
       ( i + 1 >= argc ) )
    throw( std::invalid_argument( "bad option " + a ) );
   opt[ a.substr( 2 ) ] = argv[ ++i ];
   given.insert( a.substr( 2 ) );
   }
  #ifdef PBEFS_BENCH_MPI
   int np;
   MPI_Comm_size( MPI_COMM_WORLD , & np );
   opt[ "threads" ] = std::to_string( np );
   given.insert( "threads" );
  #endif
  if( ! opt[ "params" ].empty() ) {  // the flags not given from the file
   ParallelBBOptions po;
   read_params( po , std::filesystem::path( opt[ "params" ] ) );
   for_each_param( po , [ & ]( std::string_view n , const std::string & v ,
                               std::string_view ) {
    for( const auto & [ flag , name ] : c_alias )
     if( ( name == n ) && ! given.count( flag ) )
      opt[ flag ] = v == "true" ? "1" : v == "false" ? "0" :
                    v == "none" ? "" : v;
    } );
   }
  if( header && ( rank == 0 ) ) {
   if( opt[ "changes" ].empty() )
    std::cout << "domain,instance,algo,runtime,dist,threads,batch,flush,"
                 "open,status,cost,expanded,reexpanded,generated,duplicates,"
                 "sent,messages,stored,LB,CO,seconds,recomputed" << std::endl;
   else
    std::cout << "domain,instance,algo,runtime,dist,threads,batch,repair,"
                 "cost,evaluated,branched,generated,seeds,closed,leaves,"
                 "restart" << std::endl;
   }

  const auto f = size_fields();
  const std::string & d = opt[ "domain" ];
  for( int seed : parse_ids( opt[ "ids" ] ) ) {
   const std::string instance = opt[ "size" ] + "/" + std::to_string( seed );
   if( d == "knapsack" ) {
    const bool ex = ! opt[ "changes" ].empty();
    if( ! opt[ "file" ].empty() ) {
     long z;
     auto kp = BasicKnapsack< long >::pisinger( opt[ "file" ] ,
                                                std::size_t( seed ) , & z );
     kp.martello_toth = opt[ "kbound" ] == "mt";
     kp.explicit_children = ex;
     kp.nary = opt[ "kbranch" ] == "nary";
     if( kp.optimum() != z )
      throw( std::runtime_error( "the optimum of the file is not that of "
                                 "the dynamic program" ) );
     run( opt[ "file" ] + "/" + std::to_string( seed ) , kp ,
          std::optional< long >( z ) , std::uint64_t( seed ) );
     }
    else
     if( f.size() != 3 )
      throw( std::invalid_argument( "--size wants <class>:<n>:<r>" ) );
     else
      if( opt[ "values" ] == "double" ) {
       auto kp = random_knapsack< double >( f , seed );
       kp.explicit_children = ex;
       run( instance , kp , std::nullopt , std::uint64_t( seed ) );
       }
      else
       if( opt[ "values" ] == "long" ) {
        auto kp = random_knapsack< long >( f , seed );
        kp.explicit_children = ex;
        run( instance , kp , std::nullopt , std::uint64_t( seed ) );
        }
       else
        throw( std::invalid_argument( "unknown values " +
                                      opt[ "values" ] ) );
    }
   else
    if( d == "tsp" ) {
     if( f.size() != 1 )
      throw( std::invalid_argument( "--size wants <n>" ) );
     const TravelingSalesman t( TravelingSalesman::random_cities(
                                 std::stoi( f[ 0 ] ) ,
                                 std::uint64_t( seed ) ) );
     run( instance , TourTree{ t } );
     }
    else
     if( d == "uts" )
      run( opt[ "size" ] , uts_tree( f ) );
     else
      if( d == "clique" ) {
       const bool file = ! opt[ "file" ].empty();
       if( ( ! file ) && ( f.size() != 2 ) )
        throw( std::invalid_argument( "--size of clique wants <n>:<pct>" ) );
       const std::string & r = opt[ "order" ];
       if( ( r != "degree" ) && ( r != "degree_sum" ) &&
           ( r != "min_width" ) && ( r != "color_sort" ) )
        throw( std::invalid_argument( "unknown order " + r ) );
       const std::string & cb = opt[ "clique-bound" ];
       if( ( cb != "coloring" ) && ( cb != "infra" ) && ( cb != "maxsat" ) &&
           ( cb != "clisat" ) )
        throw( std::invalid_argument( "unknown clique bound " + cb ) );
       MaxClique mc( file ? BitGraph::dimacs( opt[ "file" ] )
                          : BitGraph::random( std::stoul( f[ 0 ] ) ,
                                              std::stoul( f[ 1 ] ) ,
                                              std::uint64_t( seed ) ) ,
                     r == "min_width" ? MaxClique::Order::min_width :
                     r == "degree_sum" ? MaxClique::Order::degree_sum :
                     r == "color_sort" ? MaxClique::Order::color_sort :
                     MaxClique::Order::degree );
       mc.renumber = opt[ "renumber" ] != "0";
       mc.bound = cb == "infra" ? MaxClique::Bound::infra_chromatic :
                  cb == "maxsat" ? MaxClique::Bound::maxsat :
                  cb == "clisat" ? MaxClique::Bound::clisat :
                  MaxClique::Bound::coloring;
       mc.start = opt[ "clique-start" ] != "0";
       mc.strict_children = ! opt[ "changes" ].empty();
       run( file ? opt[ "file" ] : instance , mc , std::nullopt ,
            std::uint64_t( seed ) );
       }
      else
       if( d == "qap" )
        run( opt[ "file" ] , QAP::qaplib( opt[ "file" ] ) );
       else
        if( d == "flowshop" ) {
         Flowshop fs = Flowshop::taillard( std::max( seed , 1 ) );
         if( f.size() == 2 )
          fs = Flowshop::random( std::stoi( f[ 0 ] ) , std::stoi( f[ 1 ] ) ,
                                 std::uint64_t( seed ) );
         fs.bound = opt[ "bound" ] == "1" ? Flowshop::Bound::one_machine
                                          : Flowshop::Bound::two_machine;
         const std::string & b = opt[ "branch" ];
         if( ( b != "forward" ) && ( b != "backward" ) &&
             ( b != "alternate" ) && ( b != "dynamic" ) &&
             ( b != "min_branch" ) && ( b != "max_sum" ) &&
             ( b != "min_min" ) )
          throw( std::invalid_argument( "unknown branching " + b ) );
         fs.branching = b == "backward" ? Flowshop::Branching::backward :
                        b == "alternate" ? Flowshop::Branching::alternate :
                        b == "max_sum" ? Flowshop::Branching::max_sum :
                        b == "min_min" ? Flowshop::Branching::min_min :
                        b == "forward" ? Flowshop::Branching::forward :
                        Flowshop::Branching::dynamic;
         fs.sort_children = opt[ "sort" ] != "0";
         const int best = Flowshop::taillard_optimum( seed );
         char name[ 8 ];
         std::snprintf( name , sizeof( name ) , "ta%03d" , seed );
         run( f.size() == 2 ? instance : std::string( name ) , fs ,
              ( best > 0 ) && ( f.size() != 2 ) ? std::optional< int >( best )
                                                : std::nullopt ,
              std::uint64_t( seed ) );
         }
        else
         if( ( d == "sip" ) || ( d == "mcs" ) ) {
          if( f.size() != 4 )
           throw( std::invalid_argument(
                   "--size wants <np>:<pp>:<nt>:<pt>" ) );
          const BitGraph a = BitGraph::random( std::stoul( f[ 0 ] ) ,
                                               std::stoul( f[ 1 ] ) ,
                                               2 * seed );
          const BitGraph b = BitGraph::random( std::stoul( f[ 2 ] ) ,
                                               std::stoul( f[ 3 ] ) ,
                                               2 * seed + 1 );
          if( d == "sip" )
           run( instance , SubgraphIsomorphism{ a , b , false } );
          else
           run( instance , MaxCommonSubgraph{ a , b } );
          }
         else
          throw( std::invalid_argument( "unknown domain " + d ) );
   if( ( d == "uts" ) || ( ( d == "clique" ) && ! opt[ "file" ].empty() ) ||
       ( d == "qap" ) )
    break;                              // a single instance
   }
  }
 catch( std::exception & e ) {
  std::cerr << "BranchAndBoundBench: " << e.what() << std::endl;
  ret = 2;
  }

 #ifdef PBEFS_BENCH_MPI
  MPI_Finalize();
 #endif
 return( ret );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- End File BranchAndBoundBench.cpp --------------------*/
/*--------------------------------------------------------------------------*/
