/*--------------------------------------------------------------------------*/
/*-------------------------- File AStarBench.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Benchmark of the searches of PBeFS: solves instances of the
 * 15-puzzle, of the 8-puzzle, of the 24-puzzle, of grid pathfinding, of
 * multiple sequence alignment or of the problems of the examples with a
 * chosen search, runtime, work distribution and number of workers, and
 * prints one line of comma-separated values per run.
 *
 * Compiled with PBEFS_BENCH_MPI defined, it is the benchmark of HDAStarMPI,
 * to be started under mpiexec; only the process of rank 0 prints.
 *
 * This file reads the instances and runs them; the searches are compiled by
 * AStarBenchPart.cpp, once for each Domain of AStarBenchDomains.h and each
 * of its variants [see AStarBench.h and AStarBenchSolve.h].
 *
 *     AStarBench [options]
 *
 *     --domain  tiles15 | tiles8 | tiles24 | grid4 | grid8 | board | msa |
 *               nav2d | queens | vacuum | missionaries | jugs | tsp |
 *               romania | pancake | burned | topspin | rubik | hanoi | road |
 *               planning | lpaworld                        (tiles15)
 *     --file    <instances or map>     korf100.txt, instances50.txt, a
 *                                      Moving AI map, a board, the
 *                                      sequences, the cities, korf10.txt,
 *                                      toh20.txt, a road graph (the
 *                                      name of its .gr without .gr), the
 *                                      map of nav2d, or the output.sas
 *                                      of a planning task
 *                                      (below)
 *     --ids     <a-b,c,...>            instances of the file (all)
 *     --random  <W>x<H>:<p>:<seed>[:<c>]  a random grid instead of a map,
 *                                      its free cells costing 1 to c (1),
 *               or <seed>[:<n>[:<total>]]  random sequences (below)
 *     --size    <size>                 the size of an example (below)
 *     --points  <sx>,<sy>,<gx>,<gy>    start and goal (bottom corners)
 *     --origin  bottom | top           the row 0 of a board   (bottom)
 *     --matrix  <scores>               the substitution matrix of msa
 *                                                          (PAM250)
 *     --gap     <penalty>              a linear gap penalty of msa (none),
 *               or the x of GAP-x of the pancakes          (0)
 *     --plane   <d> | 1/<k> | auto       the thickness of the hyperplanes
 *                                      of --dist HWD              (auto)
 *     --metric  euclidean | manhattan  the distances of tsp   (euclidean)
 *     --algo    astar | batch | ida | pida | ddd | sddd | bfs | dfs | spa |
 *               mqa | multi | hda | pra | tds | pbnf | psdd | bfpsdd |
 *               idpsdd |
 *               dynpsdd | pase | epase | pwa | mplp | farm | kbfs | awa |
 *               ara | optimistic | ios | focal | dps | lpa | ra | bidij |
 *               mm | mme | fmm | bae | bs | nbs | dvcbs | gbfhs | bibfs |
 *               pnba | pdij | pmm | pbae | pema | pemra | pemm | pembae |
 *               idd | gbfs | ehc | lama | iw | siw | bfws | pgbfs |
 *               hdgbfs | pea | epea | fringe | rbfs | beam | lrta | hpa |
 *               hdlpa | dstarlite | hddstarlite | lpa-same |
 *               dstarlite-same | gaa | sym-bfs | sym-dijkstra | sym-bdda
 *                                                          (astar)
 *     --weight  <weight w of the heuristic, or bound; inf for GBFS; that
 *               of batch and of the A* of dynpsdd>
 *                                       (1; inf for the greedy ones)
 *     --symdir  f | b | bi   the direction of sym-* (with Sylvan) (f)
 *     --images  seq | lace | executor (sym-*, on --runtime)  (seq)
 *     --lace    <workers of Lace>                          (1)
 *     --bddmem  <megabytes of Sylvan>                      (2048)
 *     --perimeter <sets of the perimeter of sym-bdda>      (0)
 *     --list    0 | 1   List BDDA* (sym-bdda)              (0)
 *     --symstats 0 | 1  the counters of sym-* on stderr     (0)
 *     --dd      0 | 1   duplicate dropping                 (0)
 *     --anytime 0 | 1   anytime search (also of epase)     (0)
 *     --schedule <w0>,<w1>,...   the weights of ARA* (w, 1) and of
 *               ARPBNF with --algo pbnf               (none: wPBNF)
 *     --optimism <weight of optimistic and ios>           (2 w - 1)
 *     --focal   d | h | opt | ees  the order of focal      (d)
 *     --paths   0 | 1   print the paths of an anytime search on stderr (0)
 *     --frontier <units of pida>                           (128 per worker)
 *     --rule    astar | breadth | depth  (the frontier of pida)   (astar)
 *               kpgbfs | puhf | puhf2 | puhf3 | puhf4 | spuhf | obat
 *               (pgbfs)                                    (kpgbfs)
 *     --units   steal | shared           (the units of pida)      (steal)
 *     --async   1 for the asynchronous scheme of pida      (0)
 *     --bounds  0 to search every unit at every bound      (1)
 *     --split   <least slack of a node given away by pida> (0: none)
 *     --table   <levels of pida looked up in the frontier> (0)
 *     --det     1 for the deterministic path of pida       (0)
 *     --pdb     the tables of rubik (korf), pancake, burned and topspin
 *               (<k>: the first k objects, then the next k, ...), hanoi
 *               (<k>+<k>+...: the ranges of disks from the smallest)
 *     --cache   <directory of the tables>                  (none)
 *     --pdbinfo 1 to print the tables of rubik on stderr     (0)
 *     --reverse 1 to search hanoi from the goal to the start  (0)
 *     --parts   <files of a bucket of ddd and pem*>        (64)
 *     --dive    0 | 1   the bucket of largest g first in sddd (1)
 *     --dir     <directory of the files of ddd, pem*, idd>
 *                                                   (the temporary one)
 *     --edge    <least edge cost of the bidirectional bounds>
 *                                                   (that of the domain)
 *     --fraction <p of fmm and of the split of gbfhs>      (0.5)
 *     --side    auto | priority | alternate | cardinality  (auto)
 *     --allbounds 0 | 1   the largest of the valid bounds  (0)
 *     --eager   0 | 1   nbs and dvcbs ready at f = LB      (0)
 *     --disk    <bytes of the files of pem* and idd>       (no cap)
 *     --slots   <places of the table of idd>               (2^20)
 *     --eval    eager | lazy (gbfs)                        (eager)
 *     --queues  <queues of gbfs, see below>                (best:0)
 *     --tie     fifo | lifo | lowg | highg | highglifo | random
 *                                                          (fifo)
 *     --boost   <boost of the preferred queues of gbfs>    (0)
 *     --epsilon <probability of epsilon-greedy>            (0.2)
 *     --reopen  0 | 1 (gbfs)                               (0)
 *     --seed    <seed of the random choices>               (1)
 *     --pref    ignore | prune | first (ehc)               (ignore)
 *     --width   <width of iw, siw and bfws>                (2)
 *     --sge     0 | 1 (pgbfs)                              (0)
 *     --rounds  0 | 1 (pgbfs, synchronous rounds)          (0)
 *     --cutoff  <cutoff C of pea>                          (0)
 *     --beam    <width of beam>                            (100)
 *     --lookahead <expansions of lrta, 1 for LRTA*>        (1)
 *     --trials  <trials of lrta, until convergence>        (1)
 *     --cluster <side of the clusters of hpa>              (10)
 *     --runtime thread | openmp | fastflow                 (thread)
 *     --dist    Z | AZ | A | P | H | R | HWD | GAZ | GRAZ | GRAZS | GRAZE |
 *               FAZ[:<x>] | OZ[:<x>] | OZP[:<x>] | DAHDA[:<x>] |
 *               AHDA[:<n>] | KZ[:<start>] | CZ[:<start>] |
 *               CZG[:<start>] | CZO[:<start>] | CZT[:<start>] | AUTO |
 *               tile:<regions>[:<tiles>]
 *                                                          (Z)
 *     --sample  <expansions of the sample of the distributions> (32768)
 *     --cost    <cost of a message over a generation>      (1)
 *     --so      1 to run A* too, for the search overhead   (0)
 *     --estimate 1 to estimate Z to R on the sample too      (0)
 *     --threads <p>                                        (1)
 *     --batch   <nodes per message, or per cycle of batch> (64)
 *     --flush   <expansions between flushes>               (64)
 *     --open    buckets | heap | lowg (the heap with the ties of f to the
 *               smaller g) | qkey (the heap with the real keys rounded
 *               to the multiples of 2^-24, the default of astar with real
 *               costs, whose heap then compares the keys as they are)
 *                                                          (buckets)
 *     --layout  compact | wide | full: the nodes and CLOSED of astar and
 *               hda, wide with the pointer to the parent and places of 16
 *               bytes, full with the costs in the cost type and the key
 *               in the nodes and the messages, as before the stored cost
 *               type (hda wide on --runtime thread and --dist Z, or H
 *               where there is no Z, only; hda full on --runtime thread
 *               and --dist Z or AZ only)
 *                                                          (compact)
 *     --block   <side of the blocks of AZH and AHDA*>   (100, msa 4)
 *     --minexp  <expansions before PBNF or BFPSDD switches nblock> (32)
 *     --safe    0 | 1: plain PBNF or SafePBNF               (1)
 *     --mult    <nblocks of a layer of BFPSDD per worker>   (4)
 *     --bound   <the bound on f of psdd and dfs>            (none)
 *     --sync    0 | 1: the synchronous sends of HDA*        (0)
 *     --recv    lockfree | locked: the inboxes of HDA*      (lockfree)
 *     --lend    <f gap at which HDA* lends a node>          (0, never)
 *     --idle    sleep | yield: an idle worker of HDA* sleeps after its
 *               backoff, or yields the processor          (yield)
 *     --stickiness <operations of a worker of mqa on the same two
 *               queues of the MultiQueue>                  (1)
 *     --pending <decrements of the shared counter gathered by a worker
 *               of mqa>                                    (1)
 *     --executor search | once: the threads started by each search, or
 *               once for all the runs, the start printed on stderr
 *                                                          (search)
 *     --syncstats 0 | 1  the locks of the nblock graph of pbnf and the
 *               sleeps of the idle workers on stderr      (0)
 *     --growth  <growth of the bounds of IDA*-CR, ida, idpsdd, tds> (0)
 *     --optimal 0 | 1: the iteration of the goal completed     (1)
 *     --nblock  <side of the nblocks of PBNF>        (20, msa 16), or for a
 *               grid <w>x<h> (w x h cells) or coarse:<c>x<r> (the map cut
 *               into c x r)
 *     --eps     <inflation of the independence of PA*SE>   (1)
 *     --scan    <states of OPEN examined by pase, epase>   (64)
 *     --gen     <1: GePA*SE>                               (0)
 *     --dispatch <0: epase without its dispatcher>         (1)
 *     --step    <decrease of the weight of anytime epase>  (0.5)
 *     --time    <seconds of epase>                         (0: none)
 *     --heur    blind | goalcount | hmax | hadd | hff | pdb | lmcut |
 *               mas | cegar | cegaradd <the heuristic of planning> (lmcut)
 *     --massize <abstract states of merge-and-shrink>      (1000)
 *     --cegarsize <abstract states of cegar and cegaradd>  (1000)
 *     --cegartime <seconds of their refinement>            (0: none)
 *     --pdbsize <abstract states of the greedy pattern>    (65536)
 *     --ignored <fraction of the variables of largest fluency left out of
 *               the AZ of planning>                        (0.3)
 *     --nblocks <most nblocks of planning>                 (10000)
 *     --nbfacts <largest fraction of the facts in the nblocks of planning,
 *               0 for no limit>                            (0)
 *     --stubborn off | on | always  <the strong stubborn sets of planning,
 *               given up by the switch-off if on>          (off)
 *     --sym     off | on | blocks | all  <the orbit space search of
 *               planning, on the symmetries of find_symmetries() if on,
 *               the blocks of find_object_blocks() if blocks, both if
 *               all>                                       (off)
 *     --deadends 0 | 1  <A* of planning on DeadEndPruningDomain, the dead
 *               ends of the Cartesian abstraction of --cegarsize and
 *               --cegartime in its store>                  (0)
 *     --gengoal 0 | 1  <the goal test of A* at the generation [see
 *               SearchOptions], honoured by astar>  (1 for planning, 0)
 *     --slow    <iterations of busy work per expansion>    (0)
 *     --edges   <cheap>:<expensive>:<share>[:<missing>[:<seed>]]
 *                                      edges made slow instead [see
 *                                      SlowEdgeDomain]     (none)
 *     --scale   <scale of the map of nav2d (5), or the side of the cells
 *               of lpaworld for a cell of the map (1)>
 *     --factors <seed of the cost factors of nav2d>        (0: none)
 *     --diag    <repetitions of the check of the diagonal
 *               motions of nav2d>                          (1)
 *     --limit   <nodes per worker>                         (none)
 *     --params  <file of the parameters of ParallelOptions, read before
 *               the flags given [see Params.h]>             (none)
 *     --expect  <nodes expected per worker>               (unknown)
 *     --repeat  <runs of each instance>                    (1)
 *     --episodes <episodes after the first of lpaworld>    (100)
 *     --change  <fraction of the arcs changed per episode> (0.006)
 *     --flips   <cells blocked and freed per episode, 0 for --change> (0)
 *     --robot   0 | 1   the start moves along the path     (0)
 *     --policy  adaptive | repair | restart  of hdlpa, lpa-same and
 *               dstarlite-same                             (adaptive)
 *     --freeze  all | parent   the rule of phase 1 of hdlpa (parent)
 *     --window  <first width of the window of hdlpa, -1 for none>
 *                                                      (that of HDLPAOptions)
 *     --rho , --gamma , --beta , --kappa  <the policy of hdlpa; --rho
 *               and --beta also of lpa-same and dstarlite-same>
 *                                                      (of HDLPAOptions)
 *     --ties    lpa | deep | automatic  the order of the overconsistent
 *               states of hdlpa, hddstarlite, lpa-same and
 *               dstarlite-same (automatic: deep from 2 workers on for
 *               hdlpa and lpa-same, from 4 for hddstarlite and
 *               dstarlite-same)
 *                                                      (of HDLPAOptions)
 *     --predictor uniform | bucket  the prediction of the repair of hdlpa
 *                                                      (of HDLPAOptions)
 *     --square  <side of the square toggled per episode of lpaworld> (0)
 *     --changes <changes per episode of lpaworld, 0 for --change> (0)
 *     --where   any | near:<r> | far:<r>  where the --changes are drawn,
 *               within r arcs of the path or farther    (any)
 *     --rgraph  <n>:<k>  a random geometric digraph for lpaworld (none)
 *     --check   0 | 1   each episode against A* from scratch (1)
 *     --dump    <file>  the worlds of lpaworld and their episodes, appended
 *               to the file, for a code of reference to replay them
 *                                                          (none)
 *     --coalesce 0 | 1  the Relax merged in the outboxes of hdlpa (1)
 *     --inline  <expansions of the inline start of each episode of hdlpa,
 *               0 for none>                                (0)
 *     --header  print the header line
 *
 * A file of the tiles domains holds one board per line, or a single
 * instance given by the cells of the tiles [see
 * SlidingTile::read_positions()]. The domain board reads a grid in the
 * format of Burns et al. (JAIR 2010) [see GridBoard], with its moves and
 * costs, the row 0 of its start and goal being the last line (bottom) or
 * the first one (top). The domain msa aligns the sequences of a FASTA file,
 * or the random ones of --random <seed>[:<n>[:<total>]] [see
 * SequenceAlignment::random_sequences()], scored by PAM250 or by the 625
 * scores of --matrix [see SequenceAlignment::read_scores()], with the gap
 * scores of the matrix or the linear gap penalty of --gap; --dist HWD is
 * its hyperplane work distribution [see HyperplaneDistribution], of the
 * thickness that --plane gives or that the rule of Kobayashi et al. gives
 * for --threads.
 *
 * The queues of gbfs are a list of kind:h[+h'] separated by commas, kind
 * being best, pref (best on the preferred successors only), type, eps or
 * pareto and h, h' the indices of the heuristics (0 the heuristic of the
 * domain, 1 the second one of the sliding-tile puzzle, the misplaced
 * tiles), e.g. best:0,pref:0 for the alternation of LAMA.
 *
 * The distributions GAZ to AUTO are built on a sample of the instance
 * [see AutoDistribution.h], for the domains with abstract features or
 * feature groups, i.e., the sliding-tile puzzle, the grids, the vacuum
 * world, the alignment of sequences and the planning tasks (not with
 * --slow or --edges), on which the overheads of any distribution are
 * estimated (the columns estCO, estLB, sparsity and effesti, with --cost
 * the cost of a message); AUTO is the one of largest estimated
 * efficiency, named in the column chosen; they run on the C++ threads (or
 * on MPI). tile:<regions> is a
 * hand-made projection of the sliding-tile puzzle (single, pair, line,
 * block, half, quad, cross, odd), of the tiles in the list <tiles> (all by
 * default), e.g., tile:block:1-4 [see SlidingTile::tile_abstraction()].
 * With --executor once, the threads of --threads are started once, before
 * the first run, and lent [see set_executor()] to the parallel searches of
 * shared memory that take an executor (spa, mqa, pbnf, the PSDDs, farm,
 * kbfs, pase, epase, pwa, mplp, hda, pra, tds), so that the column seconds
 * does not hold their start, which is printed on stderr as one line
 * start,<runtime>,<threads>,<seconds>; the other searches start their own.
 * The column LBstored is the load balance on the nodes stored by each
 * worker (the LB of Jinnai and Fukunaga), LB that on its expansions. With
 * --so 1, the column SO is the search overhead over sequential A*.
 *
 * The problems of the examples are sized by --size, and the instance of
 * the line is the size, or the size and the id after a slash: queens
 * <n>; vacuum <n>, with all the cells dirty and the robot in each cell
 * of --ids (the middle one by default, the cells counted from 0);
 * missionaries <m>:<c>:<b>; jugs <goal>:<capacity>:...; tsp <n>, with the
 * random cities of each seed of --ids (1 by default), or with the first
 * <n> cities of --file (all of them if --size is not given) [see
 * TravelingSalesman::read_cities()]; romania <from>:<to> (Arad:Bucharest
 * by default). The permutation puzzles are sized by --size too, among the
 * sizes compiled: pancake 12, 16, 20, 32, 64 and burned 8, 10, 12, 16 (a
 * random stack for each seed of --ids), topspin 12, 14, 16, 17 with a
 * turnstile of 4 (a random walk of 1000 moves for each seed); rubik takes
 * the scrambles of --file, or random walks of --size moves for each seed of
 * --ids; with --pdbinfo 1 it prints on stderr a line "pdb,all" with the
 * seconds taken to build or to load the tables of Korf, one line "pdb,<k>"
 * for each table with its entries, bytes, mean and largest value, and one
 * line "start,<instance>,<h>" with the heuristic of each start. hanoi
 * takes the lines of --file (12, 16 or 20 disks, by --size, 20
 * by default). A road graph is read from the files <file>.gr and <file>.co,
 * and searched between the nodes of --points <s>,<t>, or between random
 * nodes for each seed of --ids, with the heuristic of the coordinates
 * (--open heap suits its large costs). The instances of nav2d are the pairs
 * of points of --ids (all by default) in the files nav2d_starts.txt and
 * nav2d_goals.txt next to the map of --file. The line ends with the weight,
 * the lower bound on the optimal cost, the number of paths found, the
 * evaluations and the iterations.
 *
 * The search pra is PRA*, i.e., hda with --sync 1 and --recv locked; with
 * --dist A it is APRA*. The search tds takes --dist as hda does; tds and
 * --recv locked run on the threads only, and only hda and farm (kbfs) on
 * FastFlow.
 *
 * The domain lpaworld is the gridworld of Koenig, Likhachev and Furcy (AIJ
 * 2004, section 7) [see DynamicGraph::gridworld()], of --size <w>:<p>, w
 * x w cells blocked with probability p, one for each seed of --ids (1 by
 * default), changed --episodes times by --change or --flips [see
 * DynamicGraph::perturb()]; with --robot 1 the start moves one step along
 * the path after each episode, as the robot of D* Lite, and the searches
 * are those that let it move; with --square r, an r x r square of cells
 * drawn uniformly is blocked or, if all blocked, freed after each episode.
 * With --file, the gridworld is the Moving AI map, each of its cells made
 * --scale x --scale cells of the gridworld, its free cells costing 1, the
 * start drawn uniformly among them and the goal the farthest from it in
 * moves, and --size is ignored. The distribution is H, or, with --dist
 * CZ and hdlpa only, the table of CZHDA* for --threads workers built on a
 * sample of --sample expansions of the first gridworld. astar and hda
 * search each episode from scratch (forward, from the robot), lpa and
 * hdlpa repair the search, dstarlite and hddstarlite do it backward from
 * the goal; lpa-same and dstarlite-same are lpa and dstarlite with the
 * choice between repair and restart and the ties of hdlpa (--policy,
 * --rho, --beta and --ties, the ties automatic being those of --threads
 * workers), while lpa and dstarlite always repair in the order of LPA*;
 * gaa searches each episode forward with the heuristic learned by the
 * episodes before [see GAAStar.h], its column relaxes being the h lowered
 * by its consistency procedure. With --rgraph <n>:<k> the world is a
 * random geometric digraph of n nodes, each with arcs to and from k of its
 * neighbours on a jittered lattice, of cost the Manhattan distance of the
 * ends times 1 or 2, the goal the farthest from a start drawn uniformly.
 * With --changes k each
 * episode makes k changes instead of --change and --flips, at nodes drawn
 * among those within r arcs of the path of the episode (--where near:r),
 * beyond them (far:r) or anywhere (any), never the start nor a goal: in a
 * world with blocked cells the node is blocked or freed, otherwise an arc
 * of it gets the other of its two costs. The world is observable and the
 * incremental searches are attached to it, so that they receive the
 * changes of an episode as the typed modifications of one batch [see
 * Modifications.h]. A line for each episode, the first being 0, ends with
 * the counters of the incremental searches [see SearchStats], whose
 * seconds are timed by the tool from the close of the batch of the changes
 * of the episode to the end of the solve, so that the searches that apply
 * each change when the batch delivers it (lpa, dstarlite, gaa and their
 * -same) and those that apply them in their solve() (hdlpa, hddstarlite)
 * are timed on the same work (for astar and hda, the search from scratch,
 * the construction of hda included), the
 * messages merged in the outboxes, the critical path (the expansions of
 * the inline start and the most of a worker after it), the cost of A* from
 * scratch and 1 if the two costs are equal (with --check 0, -1 and 1),
 * then aborted, aborted_work, beyond, heads, head_place, inlined, frozen,
 * matched, excess_beyond, excess_reexpanded and excess_lowered [see
 * SearchStats]; a different cost stops the run with an error.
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

#include <optional>

#include "AStarBench.h"

/*--------------------------------------------------------------------------*/
/*------------------------ THE RUNS OF THE DOMAINS -------------------------*/
/*--------------------------------------------------------------------------*/
// runs the sliding-tile instances of the file

template< class D >
static void run_tiles( void )
{
 const std::string text = read_file();
 if( text.find( "starting positions" ) != std::string::npos ) {
  std::istringstream is( text );
  const auto [ start , goal ] = D::read_positions( is );
  run_domain( opt[ "file" ] , D( start , goal ) );
  return;
  }
 std::istringstream in( text );
 std::vector< typename D::board_type > boards;
 std::string line;
 while( std::getline( in , line ) ) {
  if( line.empty() || ( line[ 0 ] == '#' ) )
   continue;
  boards.push_back( D::parse( line ) );
  }
 const int repeat = std::stoi( opt[ "repeat" ] );
 for( int id : parse_ids( opt[ "ids" ] , int( boards.size() ) ) ) {
  const D d( boards.at( std::size_t( id - 1 ) ) );
  for( int r = 0 ; r < repeat ; ++r )
   print( std::to_string( id ) , solve_maybe_slow( d ) );
  }
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the nblocks of --nblock on the map m

static GridNBlocks grid_nblocks( const GridMap & m )
{
 const std::string & v = opt[ "nblock" ];
 if( v.empty() )
  return( GridNBlocks() );
 int a , b;
 if( std::sscanf( v.c_str() , "coarse:%dx%d" , & a , & b ) == 2 )
  return( GridNBlocks::coarse( m.width() , m.height() , a , b ) );
 if( std::sscanf( v.c_str() , "%dx%d" , & a , & b ) == 2 )
  return( GridNBlocks( a , b ) );
 return( GridNBlocks( std::stoi( v ) ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs a grid instance, from a Moving AI map or random

template< int Moves >
static void run_grid( void )
{
 GridMap m;
 std::string name;
 if( ! opt[ "random" ].empty() ) {
  int w , h , c = 1;
  double p;
  unsigned long long seed;
  if( std::sscanf( opt[ "random" ].c_str() , "%dx%d:%lf:%llu:%d" , & w , & h ,
                   & p , & seed , & c ) < 4 )
   throw( std::invalid_argument( "--random wants WxH:p:seed[:c]" ) );
  m = GridMap::random( w , h , p , seed , c );
  name = opt[ "random" ];
  }
 else {
  std::ifstream in( opt[ "file" ] );
  if( ! in )
   throw( std::invalid_argument( "cannot read " + opt[ "file" ] ) );
  m = GridMap::read_movingai( in );
  name = opt[ "file" ];
  }
 int sx = 0 , sy = m.height() - 1 , gx = m.width() - 1 , gy = m.height() - 1;
 if( ! opt[ "points" ].empty() &&
     ( std::sscanf( opt[ "points" ].c_str() , "%d,%d,%d,%d" , & sx , & sy ,
                    & gx , & gy ) != 4 ) )
  throw( std::invalid_argument( "--points wants sx,sy,gx,gy" ) );
 const Grid< Moves > g( m , sx , sy , gx , gy , option( "block" , 100 ) ,
                        grid_nblocks( m ) );
 const int repeat = std::stoi( opt[ "repeat" ] );
 #ifndef PBEFS_BENCH_MPI
 if( opt[ "algo" ] == "hpa" ) {
  HPAOptions o;
  o.cluster = std::stoi( opt[ "cluster" ] );
  for( int r = 0 ; r < repeat ; ++r )
   print( name , HPAStar< Moves >( m , o ).solve( sx , sy , gx , gy ) );
  return;
  }
 #endif
 for( int r = 0 ; r < repeat ; ++r )
  print( name , solve_maybe_slow( g ) );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the planning task of --file, its state in 2 words if they hold it
// and in 16 otherwise (two sizes only, since each one instantiates every
// search, and the build of the coverage runs out of memory with three)

static void run_planning( void )
{
 SASTask t = SASTask::read_file( opt[ "file" ] );
 PlanningOptions o;
 o.heuristic = planning_heuristic( opt[ "heur" ] );
 o.pdb_size = std::stoul( opt[ "pdbsize" ] );
 o.mas_size = std::stoul( opt[ "massize" ] );
 o.cegar_size = std::stoul( opt[ "cegarsize" ] );
 o.cegar_time = std::stod( opt[ "cegartime" ] );
 o.ignored = std::stod( opt[ "ignored" ] );
 o.max_nblocks = std::stoul( opt[ "nblocks" ] );
 o.nblock_facts = std::stod( opt[ "nbfacts" ] );
 const std::string & ss = opt[ "stubborn" ];
 if( ( ss != "off" ) && ( ss != "on" ) && ( ss != "always" ) )
  throw( std::invalid_argument( "run_planning: --stubborn is not off, on or "
                                "always" ) );
 o.stubborn_sets = ss != "off";
 o.stubborn_switch_off = ss == "on";
 const std::string & sy = opt[ "sym" ];
 if( ( sy != "off" ) && ( sy != "on" ) && ( sy != "blocks" ) &&
     ( sy != "all" ) )
  throw( std::invalid_argument( "run_planning: --sym is not off, on, "
                                "blocks or all" ) );
 o.symmetries = ( sy == "on" ) || ( sy == "all" );
 if( ( sy == "blocks" ) || ( sy == "all" ) )
  o.blocks = find_object_blocks( t );
 if( ( opt[ "deadends" ] != "0" ) && ( opt[ "deadends" ] != "1" ) )
  throw( std::invalid_argument( "run_planning: --deadends is not 0 or 1" ) );
 if( ( opt[ "deadends" ] == "1" ) && ( opt[ "algo" ] != "astar" ) )
  throw( std::invalid_argument( "run_planning: --deadends 1 wants --algo "
                                "astar" ) );
 const std::size_t w = PlanningBase::words_for( t );
 const int repeat = std::stoi( opt[ "repeat" ] );
 const auto run = [ & ]( const auto & d ) {
  if( opt[ "deadends" ] == "1" ) {
   // the dead ends of the Cartesian abstraction, as the source of the two
   // abstract states "alive" and "dead"
   using P = std::remove_cvref_t< decltype( d ) >;
   SASCartesianAbstraction::Limits l;
   l.max_states = o.cegar_size;
   l.max_time = o.cegar_time;
   const SASCartesianAbstraction a( d.task() , l );
   DeadEndStore< state_t< P > > store;
   store.publish( [ & a , & d ]( const state_t< P > & s ) {
                   thread_local std::vector< int > x;
                   d.unpack( s , x );
                   return( std::uint64_t( a( x ) == dead_end ) );
                   } , { 0 , 1 } );
   const DeadEndPruningDomain< P > e( d , store );
   for( int r = 0 ; r < repeat ; ++r )
    print( opt[ "file" ] , astar( e , open_option() , parallel_options() ,
                                  layout_option() ) );
   }
  else
   for( int r = 0 ; r < repeat ; ++r )
    print( opt[ "file" ] , solve_maybe_slow( d ) );
  if( d.stubborn_sets() ) {
   const auto s = d.stubborn_stats();
   std::cerr << "# stubborn sets: " << s.kept << " of " << s.applicable
             << " applicable operators kept in " << s.states << " states"
             << ( s.off ? ", then given up" : "" ) << std::endl;
   }
  };
 if( w <= 2 )
  run( Planning< 2 >( std::move( t ) , o ) );
 else
  run( Planning< 16 >( std::move( t ) , o ) );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs a grid in the format of Burns et al., with its moves

static void run_board( void )
{
 const std::string & o = opt[ "origin" ];
 if( ( o != "bottom" ) && ( o != "top" ) )
  throw( std::invalid_argument( "--origin wants bottom or top" ) );
 std::istringstream in( read_file() );
 const GridBoard b = GridBoard::read( in , o == "bottom" );
 const int block = option( "block" , 100 );
 const GridNBlocks nb = grid_nblocks( b.map );
 if( b.moves == 4 )
  run_domain( opt[ "file" ] , Grid< 4 >( b , block , nb ) );
 else
  run_domain( opt[ "file" ] , Grid< 8 >( b , block , nb ) );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the alignment of the sequences of the file

static void run_msa( void )
{
 std::vector< std::string > seqs;
 std::string name = opt[ "file" ];
 if( ! opt[ "random" ].empty() ) {
  unsigned long long seed;
  int n = 0 , total = 5000;
  if( std::sscanf( opt[ "random" ].c_str() , "%llu:%d:%d" , & seed , & n ,
                   & total ) < 1 )
   throw( std::invalid_argument( "--random wants seed[:n[:total]]" ) );
  seqs = SequenceAlignment<>::random_sequences( seed , n , total );
  name = opt[ "random" ];
  }
 else {
  std::istringstream in( read_file() );
  seqs = SequenceAlignment<>::read_fasta( in );
  }
 ScoreMatrix scores = pam250;
 if( ! opt[ "matrix" ].empty() ) {
  std::ifstream ms( opt[ "matrix" ] );
  if( ! ms )
   throw( std::invalid_argument( "cannot read " + opt[ "matrix" ] ) );
  scores = SequenceAlignment<>::read_scores( ms );
  }
 run_domain( name , SequenceAlignment<>(
              seqs , scores , option( "block" , 4 ) ,
              option( "nblock" , 16 ) , std::stoi( opt[ "gap" ] ) ) );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the 2D navigation on the map of --file and its pairs of points

static void run_nav2d( void )
{
 const std::string & file = opt[ "file" ];
 const int scale = option( "scale" , 5 );
 std::ifstream in( file );
 if( ! in )
  throw( std::invalid_argument( "cannot read " + file ) );
 const NavMap m = NavMap::read_movingai( in , scale );
 const auto slash = file.find_last_of( "/\\" );
 const std::string dir = slash == std::string::npos ? std::string( "" )
                                                    : file.substr( 0 ,
                                                                   slash + 1 );
 std::ifstream fs( dir + "nav2d_starts.txt" ) , fg( dir + "nav2d_goals.txt" );
 const auto pts = RobotNav2D::read_points( fs , fg , scale );
 NavOptions no;
 no.seed = std::stoull( opt[ "factors" ] );
 no.factors = no.seed != 0;
 no.repeat = unsigned( std::stoul( opt[ "diag" ] ) );
 const int repeat = std::stoi( opt[ "repeat" ] );
 for( int id : parse_ids( opt[ "ids" ] , int( pts.size() ) ) ) {
  const auto & q = pts.at( std::size_t( id - 1 ) );
  const RobotNav2D d( m , q[ 0 ] , q[ 1 ] , q[ 2 ] , q[ 3 ] , no );
  for( int r = 0 ; r < repeat ; ++r )
   print( std::to_string( id ) , solve_maybe_slow( d ) );
  }
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the pancakes of N, burned or not, a random stack for each seed

template< int N , bool Burned >
static void run_pancake( void )
{
 const auto ids = opt[ "ids" ].empty() ? std::vector< int >{ 1 }
                                       : parse_ids( opt[ "ids" ] , 0 );
 for( int seed : ids ) {
  const std::string name = std::to_string( N ) + "/" + std::to_string( seed );
  if constexpr( Burned ) {
   const BurnedPancakePuzzle< N > d( BurnedPancakePuzzle< N >::random(
                                      std::uint64_t( seed ) ) );
   run_permutation( name , d , N );
   }
  else {
   const PancakePuzzle< N > d( PancakePuzzle< N >::random(
                                std::uint64_t( seed ) ) ,
                               unsigned( std::stoul( opt[ "gap" ] ) ) );
   run_permutation( name , d , N );
   }
  }
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs TopSpin( N , 4 ), a random walk of 1000 moves for each seed

template< int N >
static void run_topspin( void )
{
 const auto ids = opt[ "ids" ].empty() ? std::vector< int >{ 1 }
                                       : parse_ids( opt[ "ids" ] , 0 );
 for( int seed : ids ) {
  const TopSpin< N , 4 > d( TopSpin< N , 4 >::random( std::uint64_t( seed ) ,
                                                      1000 ) );
  run_permutation( std::to_string( N ) + "/" + std::to_string( seed ) , d ,
                   N );
  }
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs Rubik's cube: the scrambles of --file, or random walks

static void run_rubik( void )
{
 std::vector< std::pair< std::string , RubiksCube::state_type > > v;
 if( ! opt[ "file" ].empty() ) {
  std::ifstream in( opt[ "file" ] );
  if( ! in )
   throw( std::invalid_argument( "cannot read " + opt[ "file" ] ) );
  std::vector< RubiksCube::state_type > all;
  for( std::string line ; std::getline( in , line ) ; )
   if( ! line.empty() && ( line[ 0 ] != '#' ) )
    all.push_back( RubiksCube::scramble( line ) );
  for( int id : parse_ids( opt[ "ids" ] , int( all.size() ) ) )
   v.emplace_back( std::to_string( id ) , all.at( std::size_t( id - 1 ) ) );
  }
 else {
  const int moves = std::stoi( size_fields()[ 0 ] );
  const auto ids = opt[ "ids" ].empty() ? std::vector< int >{ 1 }
                                        : parse_ids( opt[ "ids" ] , 0 );
  for( int seed : ids )
   v.emplace_back( std::to_string( moves ) + "/" + std::to_string( seed ) ,
                   RubiksCube::random_walk( moves , std::uint64_t( seed ) ) );
  }
 const RubiksCube base;
 std::unique_ptr< RubikPDBHeuristic > h;
 const bool info = opt[ "pdbinfo" ] == "1";
 if( opt[ "pdb" ] == "korf" ) {
  const auto t0 = std::chrono::steady_clock::now();
  h = std::make_unique< RubikPDBHeuristic >(
       base , unsigned( std::stoul( opt[ "threads" ] ) ) , opt[ "cache" ] );
  const std::chrono::duration< double > sec =
   std::chrono::steady_clock::now() - t0;
  if( info && ( rank == 0 ) ) {
   std::cerr << "pdb,all," << sec.count() << std::endl;
   std::size_t k = 0;
   for( const auto & p : h->pdbs() ) {
    const auto & t = p.table();
    std::uint64_t sum = 0;
    unsigned top = 0;
    for( std::uint64_t r = 0 ; r < t.size() ; ++r ) {
     sum += t[ r ];
     top = std::max( top , t[ r ] );
     }
    std::cerr << "pdb," << k++ << ',' << t.size() << ',' << t.bytes() << ','
              << double( sum ) / double( t.size() ) << ',' << top
              << std::endl;
    }
   }
  }
 else
  if( ! opt[ "pdb" ].empty() )
   throw( std::invalid_argument( "rubik knows --pdb korf only" ) );
 for( const auto & [ name , s ] : v ) {
  const RubiksCube d( s );
  if( info && h && ( rank == 0 ) )
   std::cerr << "start," << name << ',' << ( *h )( s ) << std::endl;
  if( h )
   run_domain( name , PDBDomain< RubiksCube , RubikPDBHeuristic >( d , *h ) );
  else
   run_domain( name , d );
  }
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the Towers of Hanoi of D disks on the lines of --file, with the
// additive tables of --pdb (the ranges of disks, k+k+...)

template< int D >
static void run_hanoi( void )
{
 std::ifstream in( opt[ "file" ] );
 if( ! in )
  throw( std::invalid_argument( "cannot read " + opt[ "file" ] ) );
 std::vector< std::pair< std::uint64_t , std::uint64_t > > all;
 for( std::string line ; std::getline( in , line ) ; ) {
  if( line.empty() || ( line[ 0 ] != '(' ) )
   continue;
  std::istringstream is( line );
  const auto s = TowersOfHanoi< D >::read( is );
  all.emplace_back( s , TowersOfHanoi< D >::read( is ) );
  }
 std::vector< unsigned > ks;
 {
  std::istringstream is( opt[ "pdb" ].empty() ? std::to_string( D / 2 ) +
                         "+" + std::to_string( D - D / 2 ) : opt[ "pdb" ] );
  for( std::string part ; std::getline( is , part , '+' ) ; )
   ks.push_back( unsigned( std::stoul( part ) ) );
 }
 for( int id : parse_ids( opt[ "ids" ] , int( all.size() ) ) ) {
  auto [ s , g ] = all.at( std::size_t( id - 1 ) );
  if( opt[ "reverse" ] != "0" )
   std::swap( s , g );
  const TowersOfHanoi< D > d( s , g );
  const HanoiPDB h( ks , g , unsigned( std::stoul( opt[ "threads" ] ) ) ,
                    opt[ "cache" ] );
  run_domain( std::to_string( id ) , PDBDomain< TowersOfHanoi< D > ,
                                               HanoiPDB >( d , h ) );
  }
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs a road graph of DIMACS, between --points or random pairs

static void run_road( void )
{
 std::ifstream gr( opt[ "file" ] + ".gr" ) , co( opt[ "file" ] + ".co" );
 if( ! gr || ! co )
  throw( std::invalid_argument( "cannot read " + opt[ "file" ] +
                                ".gr and .co" ) );
 auto g = read_dimacs_graph< std::int64_t >( gr );
 const auto c = read_dimacs_coordinates( co , g.size() );
 const double kappa = dimacs_scale( g , c );
 std::vector< std::pair< std::uint32_t , std::uint32_t > > pairs;
 if( ! opt[ "points" ].empty() ) {
  unsigned long s , t;
  if( std::sscanf( opt[ "points" ].c_str() , "%lu,%lu" , & s , & t ) != 2 )
   throw( std::invalid_argument( "--points wants s,t for a road graph" ) );
  pairs.emplace_back( std::uint32_t( s - 1 ) , std::uint32_t( t - 1 ) );
  }
 else
  for( int seed : opt[ "ids" ].empty() ? std::vector< int >{ 1 }
                                       : parse_ids( opt[ "ids" ] , 0 ) ) {
   std::mt19937_64 gen{ std::uint64_t( seed ) };
   const auto s = std::uint32_t( random_below( gen , g.size() ) );
   pairs.emplace_back( s , std::uint32_t( random_below( gen , g.size() ) ) );
   }
 for( const auto & [ s , t ] : pairs ) {
  g.set_source( s );
  g.set_target( t );
  set_dimacs_heuristic( g , c , kappa );
  run_domain( std::to_string( s + 1 ) + ":" + std::to_string( t + 1 ) , g );
  }
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the pancakes, the burned pancakes or TopSpin of the size --size

static void run_permutation_sized( void )
{
 const std::string & d = opt[ "domain" ];
 const int n = std::stoi( size_fields()[ 0 ] );
 if( d == "pancake" )
  switch( n ) {
   case 12: run_pancake< 12 , false >(); return;
   case 16: run_pancake< 16 , false >(); return;
   case 20: run_pancake< 20 , false >(); return;
   case 32: run_pancake< 32 , false >(); return;
   case 64: run_pancake< 64 , false >(); return;
   default: throw( std::invalid_argument( "pancake: 12, 16, 20, 32, 64" ) );
   }
 if( d == "burned" )
  switch( n ) {
   case 8: run_pancake< 8 , true >(); return;
   case 10: run_pancake< 10 , true >(); return;
   case 12: run_pancake< 12 , true >(); return;
   case 16: run_pancake< 16 , true >(); return;
   default: throw( std::invalid_argument( "burned: 8, 10, 12, 16" ) );
   }
 switch( n ) {
  case 12: run_topspin< 12 >(); return;
  case 14: run_topspin< 14 >(); return;
  case 16: run_topspin< 16 >(); return;
  case 17: run_topspin< 17 >(); return;
  default: throw( std::invalid_argument( "topspin: 12, 14, 16, 17" ) );
  }
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the Towers of Hanoi of --size disks (20 by default)

static void run_hanoi_sized( void )
{
 switch( opt[ "size" ].empty() ? 20 : std::stoi( opt[ "size" ] ) ) {
  case 12: run_hanoi< 12 >(); return;
  case 16: run_hanoi< 16 >(); return;
  case 20: run_hanoi< 20 >(); return;
  default: throw( std::invalid_argument( "hanoi: 12, 16, 20 disks" ) );
  }
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs a problem of the examples, sized by --size

static void run_example( void )
{
 const std::string & dom = opt[ "domain" ];
 if( ( dom == "tsp" ) && ! opt[ "file" ].empty() ) {
  const std::string & m = opt[ "metric" ];
  if( ( m != "euclidean" ) && ( m != "manhattan" ) )
   throw( std::invalid_argument( "--metric wants euclidean or manhattan" ) );
  std::istringstream in( read_file() );
  run_domain( opt[ "file" ] + "/" + opt[ "size" ] , TravelingSalesman(
               TravelingSalesman::read_cities(
                in , m == "euclidean" ? TravelingSalesman::Metric::euclidean
                                     : TravelingSalesman::Metric::manhattan ,
                option( "size" , 0 ) ) ) );
  return;
  }
 if( dom == "romania" ) {
  if( opt[ "size" ].empty() )
   opt[ "size" ] = "Arad:Bucharest";
  const auto f = size_fields();
  const auto from = Romania::find( f[ 0 ] );
  const auto to = Romania::find( f.size() > 1 ? f[ 1 ] : "Bucharest" );
  if( ( from == Romania::NCities ) || ( to == Romania::NCities ) )
   throw( std::invalid_argument( "unknown city in " + opt[ "size" ] ) );
  run_domain( opt[ "size" ] , Romania( from , to ) );
  return;
  }
 const auto f = size_fields();
 const int n = std::stoi( f[ 0 ] );
 if( dom == "queens" )
  run_domain( opt[ "size" ] , NQueens( n ) );
 else
  if( dom == "vacuum" ) {
   const std::uint32_t dirty = n >= 32 ? ~std::uint32_t( 0 )
                                       : ( std::uint32_t( 1 ) << n ) - 1;
   const auto ids = opt[ "ids" ].empty()
                    ? std::vector< int >{ n / 2 } : parse_ids( opt[ "ids" ] ,
                                                               0 );
   for( int start : ids )
    run_domain( opt[ "size" ] + "/" + std::to_string( start ) ,
                VacuumWorld( n , start , dirty ) );
   }
  else
   if( dom == "missionaries" ) {
    if( f.size() != 3 )
     throw( std::invalid_argument( "--size wants <m>:<c>:<b>" ) );
    run_domain( opt[ "size" ] , MissionariesCannibals(
                 n , std::stoi( f[ 1 ] ) , std::stoi( f[ 2 ] ) ) );
    }
   else
    if( dom == "jugs" ) {
     std::vector< int > cap;
     for( std::size_t i = 1 ; i < f.size() ; ++i )
      cap.push_back( std::stoi( f[ i ] ) );
     run_domain( opt[ "size" ] , WaterJugs( cap , n ) );
     }
    else
     if( dom == "tsp" ) {
      const auto ids = opt[ "ids" ].empty() ? std::vector< int >{ 1 }
                                           : parse_ids( opt[ "ids" ] , 0 );
      for( int seed : ids )
       run_domain( opt[ "size" ] + "/" + std::to_string( seed ) ,
                   TravelingSalesman( TravelingSalesman::random_cities(
                                       n , std::uint64_t( seed ) ) ) );
      }
     else
      throw( std::invalid_argument( "unknown domain " + dom ) );
 }

#ifndef PBEFS_BENCH_MPI

using LPAWorld = DynamicGraph< int , ADS::Dynamic<> >;   // observable

// the fields of s separated by colons
static std::vector< std::string > split_colons( const std::string & s )
{
 std::vector< std::string > f( 1 );
 for( const char c : s )
  if( c == ':' )
   f.emplace_back();
  else
   f.back() += c;
 return( f );
 }

static int lpa_side = 0;               // the width of the lpaworld

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// prints the line of an episode of lpaworld, ref being the cost of A* from
// scratch (-1 if not computed)

template< class S >
static void print_episode( const std::string & instance , int episode ,
                           const S & s , double ref )
{
 const auto & st = s.stats;
 std::uint64_t crit = st.expanded;
 if( ! st.expanded_by.empty() )
  crit = st.inlined + *std::max_element( st.expanded_by.begin() ,
                                         st.expanded_by.end() );
 const bool ok = ( ref < 0 ) ||
                 ( s.solved() ? double( s.cost ) == ref : ref == HUGE_VAL );
 std::cout.precision( 12 );
 std::cout << opt[ "domain" ] << ',' << instance << ',' << opt[ "algo" ]
           << ',' << opt[ "runtime" ] << ',' << opt[ "dist" ] << ','
           << opt[ "threads" ] << ',' << opt[ "batch" ] << ','
           << opt[ "flush" ] << ',' << opt[ "policy" ] << ','
           << opt[ "freeze" ] << ',' << episode << ','
           << status_name( s.status ) << ',' << s.cost << ','
           << st.expanded << ',' << st.reexpanded << ',' << st.under << ','
           << st.generated << ',' << st.sent << ',' << st.messages << ','
           << st.relaxes << ',' << st.invalidates << ',' << st.wakes << ','
           << st.rescans << ',' << st.remote_reads << ',' << st.phases << ','
           << st.restarts << ',' << st.delta << ',' << st.stored << ','
           << st.waits << ',' << st.seconds << ',' << st.merged << ','
           << crit << ',' << ref << ',' << ( ok ? 1 : 0 ) << ','
           << st.aborts << ',' << st.aborted_work << ',' << st.beyond << ','
           << st.heads << ',' << st.head_place << ',' << st.inlined << ','
           << st.frozen << ',' << st.matched << ',' << st.excess_beyond
           << ',' << st.excess_reexpanded << ',' << st.excess_lowered
           << std::endl;
 if( ! ok )
  throw( std::logic_error( "episode " + std::to_string( episode ) +
                           ": a cost other than that of A*" ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the options of HD-LPA* from the command line

static HDLPAOptions hdlpa_options( void )
{
 HDLPAOptions o;
 static_cast< ParallelOptions & >( o ) = parallel_options();
 const std::string & p = opt[ "policy" ];
 o.policy = p == "repair" ? IncrementalOptions::Policy::repair
            : p == "restart" ? IncrementalOptions::Policy::restart
            : IncrementalOptions::Policy::adaptive;
 using F = HDLPAOptions::Freeze;
 o.freeze = opt[ "freeze" ] == "all" ? F::all : F::raised_parent;
 if( opt[ "ties" ] != "default" )
  o.ties = opt[ "ties" ] == "lpa"  ? IncrementalOptions::Ties::lpa
         : opt[ "ties" ] == "deep" ? IncrementalOptions::Ties::deep
                                   : IncrementalOptions::Ties::automatic;
 if( opt[ "predictor" ] != "default" )
  o.predictor = opt[ "predictor" ] == "uniform"
                ? IncrementalOptions::Predictor::uniform
                : IncrementalOptions::Predictor::bucket;
 if( opt[ "kappa" ] != "default" )
  o.kappa = std::stod( opt[ "kappa" ] );
 if( opt[ "window" ] != "default" )
  o.window = std::stod( opt[ "window" ] );
 if( opt[ "rho" ] != "default" )
  o.rho = std::stod( opt[ "rho" ] );
 if( opt[ "gamma" ] != "default" )
  o.gamma = std::stod( opt[ "gamma" ] );
 if( opt[ "beta" ] != "default" )
  o.beta = std::stod( opt[ "beta" ] );
 o.coalesce = opt[ "coalesce" ] != "0";
 o.inline_work = std::stod( opt[ "inline" ] );
 o.audit = false;
 return( o );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the choice between repair and restart and the ties of the sequential
// algo: those of hdlpa for lpa-same and dstarlite-same, the ties automatic
// made those of --threads workers of hdlpa and hddstarlite respectively,
// always the repair in the order of LPA* for lpa and dstarlite

static IncrementalOptions lpa_options( const std::string & algo )
{
 using I = IncrementalOptions;
 I o = static_cast< const I & >( hdlpa_options() );
 const auto p = unsigned( std::stoi( opt[ "threads" ] ) );
 const bool same = algo.ends_with( "-same" );
 o.policy = same ? o.policy : I::Policy::repair;
 const unsigned from = algo.starts_with( "dstarlite" )
                      ? HDDStarLite< LPAWorld >::deep_ties_from
                      : HDLPAStar< LPAWorld >::deep_ties_from;
 o.ties = ( same && detail::lpa_deep_ties< int >( o , p , from ) )
          ? I::Ties::deep : I::Ties::lpa;
 return( o );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// an r x r square of the gridworld g drawn by rng, blocked or, if all its
// cells are blocked, freed, but the start and the goals

static void toggle_square( LPAWorld & g , int r , std::mt19937_64 & rng )
{
 const int w = lpa_side , h = int( g.size() ) / w;
 const int x0 = int( random_below( rng , std::uint64_t( w - r + 1 ) ) );
 const int y0 = int( random_below( rng , std::uint64_t( h - r + 1 ) ) );
 bool all = true;
 for( int y = y0 ; y < y0 + r ; ++y )
  for( int x = x0 ; x < x0 + r ; ++x )
   all = all && g.blocked( std::uint32_t( y * w + x ) );
 for( int y = y0 ; y < y0 + r ; ++y )
  for( int x = x0 ; x < x0 + r ; ++x ) {
   const auto v = std::uint32_t( y * w + x );
   if( ( v != g.initial_state() ) && ! g.is_goal( v ) )
    g.set_blocked( v , ! all );
   }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the goal of g: the last node that a visit in breadth from the start
// reaches

static void farthest_goal( LPAWorld & g )
{
 const auto s0 = g.initial_state();
 std::vector< char > seen( g.size() , 0 );
 std::vector< std::uint32_t > q{ s0 };
 seen[ s0 ] = 1;
 for( std::size_t i = 0 ; i < q.size() ; ++i )
  g.for_each_successor( q[ i ] , 0 , [ & ]( std::uint32_t t , int , int ) {
   if( ! seen[ t ] ) {
    seen[ t ] = 1;
    q.push_back( t );
    }
   } );
 g.set_goal( q.back() , true );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the gridworld of the Moving AI map of --file, each cell made s x s cells,
// with the start drawn by rng among the free cells and the goal the last
// one that a visit in breadth from it reaches

static LPAWorld map_world( int s , std::mt19937_64 & rng )
{
 std::ifstream in( opt[ "file" ] );
 if( ! in )
  throw( std::invalid_argument( "cannot read " + opt[ "file" ] ) );
 const GridMap m = GridMap::read_movingai( in );
 const int w = m.width() * s , h = m.height() * s;
 lpa_side = w;
 auto g = LPAWorld::grid( w , h , 1 , 0 );
 std::vector< std::uint32_t > free;
 for( int y = 0 ; y < h ; ++y )
  for( int x = 0 ; x < w ; ++x ) {
   const auto v = std::uint32_t( y * w + x );
   if( m.cost( x / s , y / s ) )
    free.push_back( v );
   else
    g.set_blocked( v , true );
   }
 if( free.empty() )
  throw( std::invalid_argument( "no free cell in " + opt[ "file" ] ) );
 g.set_start( free[ random_below( rng , free.size() ) ] );
 farthest_goal( g );
 return( g );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the random geometric digraph of --rgraph <n>:<k>: n nodes on a jittered
// lattice of step 4 (the node i near ( 4 ( i mod s ) , 4 ( i / s ) ), s the
// side), each with arcs to k of the nodes of the 5 x 5 lattice points
// around it and from them, each of cost the Manhattan distance of its ends
// times 1 or 2, so that the Manhattan distance to the goal is consistent;
// the start drawn by rng, the goal the farthest from it in arcs

static LPAWorld random_world( std::mt19937_64 & rng )
{
 const auto f = split_colons( opt[ "rgraph" ] );
 const int n = std::stoi( f.at( 0 ) );
 const int k = f.size() > 1 ? std::stoi( f[ 1 ] ) : 4;
 const int s = int( std::ceil( std::sqrt( double( n ) ) ) );
 lpa_side = 0;
 LPAWorld g( std::size_t( n ) , 0 );
 std::vector< int > x( n ) , y( n );
 for( int i = 0 ; i < n ; ++i ) {
  x[ i ] = 4 * ( i % s ) + int( random_below( rng , 4 ) );
  y[ i ] = 4 * ( i / s ) + int( random_below( rng , 4 ) );
  g.set_position( std::uint32_t( i ) , x[ i ] , y[ i ] );
  }
 for( int i = 0 ; i < n ; ++i ) {
  std::vector< int > near;
  for( int dy = -2 ; dy <= 2 ; ++dy )
   for( int dx = -2 ; dx <= 2 ; ++dx ) {
    const int cx = i % s + dx , cy = i / s + dy , j = cy * s + cx;
    if( ( dx || dy ) && ( cx >= 0 ) && ( cx < s ) && ( cy >= 0 ) &&
        ( j < n ) )
     near.push_back( j );
    }
  for( int a = 0 ; ( a < k ) && ! near.empty() ; ++a ) {
   const auto c = std::size_t( random_below( rng , near.size() ) );
   const int j = near[ c ];
   near.erase( near.begin() + std::ptrdiff_t( c ) );
   const int d = std::abs( x[ i ] - x[ j ] ) + std::abs( y[ i ] - y[ j ] );
   g.add_edge( std::uint32_t( i ) , std::uint32_t( j ) ,
               d * int( 1 + random_below( rng , 2 ) ) );
   g.add_edge( std::uint32_t( j ) , std::uint32_t( i ) ,
               d * int( 1 + random_below( rng , 2 ) ) );
   }
  }
 g.set_start( std::uint32_t( random_below( rng , std::uint64_t( n ) ) ) );
 farthest_goal( g );
 return( g );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the k changes of an episode of g, drawn by rng among the nodes at most r
// arcs (in either direction, blocked or not) from the path (near) or more
// than r (far), or among all of them (any): a node drawn is blocked or
// freed if the world has blocked nodes, otherwise one of its arcs, drawn,
// gets the other of its two costs (1 and 2 in a gridworld, the Manhattan
// distance of its ends times 1 and 2 in a random digraph); never the start
// nor a goal

class Changer {

 public:

 Changer( LPAWorld & g , bool blocks ) : f_g( g ) , f_blocks( blocks ) ,
  v_adj( g.size() ) , v_arcs( g.size() ) , v_dist( g.size() ) {
  for( std::size_t e = 0 ; e < g.edges() ; ++e ) {
   v_adj[ g.tail( e ) ].push_back( g.head( e ) );
   v_adj[ g.head( e ) ].push_back( g.tail( e ) );
   v_arcs[ g.tail( e ) ].push_back( e );
   v_arcs[ g.head( e ) ].push_back( e );
   }
  }

 void change( int k , const std::string & where , int r ,
              const std::vector< std::uint32_t > & path ,
              std::mt19937_64 & rng ) {
  std::vector< std::uint32_t > pool;
  if( where == "any" ) {
   for( std::uint32_t v = 0 ; v < f_g.size() ; ++v )
    pool.push_back( v );
   }
  else {
   std::fill( v_dist.begin() , v_dist.end() , -1 );
   std::vector< std::uint32_t > q;
   for( const auto v : path ) {
    v_dist[ v ] = 0;
    q.push_back( v );
    }
   for( std::size_t i = 0 ; i < q.size() ; ++i )
    if( v_dist[ q[ i ] ] < r )
     for( const auto t : v_adj[ q[ i ] ] )
      if( v_dist[ t ] < 0 ) {
       v_dist[ t ] = v_dist[ q[ i ] ] + 1;
       q.push_back( t );
       }
   const bool near = where == "near";
   for( std::uint32_t v = 0 ; v < f_g.size() ; ++v )
    if( ( v_dist[ v ] >= 0 ) == near )
     pool.push_back( v );
   }
  for( int j = 0 , tries = 0 ; ( j < k ) && ! pool.empty() &&
                               ( tries < 100 * k + 100 ) ; ++tries ) {
   const auto v = pool[ random_below( rng , pool.size() ) ];
   if( ( v == f_g.initial_state() ) || f_g.is_goal( v ) )
    continue;
   if( f_blocks )
    f_g.set_blocked( v , ! f_g.blocked( v ) );
   else {
    if( v_arcs[ v ].empty() )
     continue;
    const auto e = v_arcs[ v ][ random_below( rng , v_arcs[ v ].size() ) ];
    const int lo = std::max( 1 , f_g.pairwise_heuristic( f_g.tail( e ) ,
                                                         f_g.head( e ) ) );
    f_g.set_cost( e , f_g.cost( e ) == lo ? 2 * lo : lo );
    }
   ++j;
   }
  }

 private:

 LPAWorld & f_g;
 bool f_blocks;
 std::vector< std::vector< std::uint32_t > > v_adj;
 std::vector< std::vector< std::size_t > > v_arcs;
 std::vector< int > v_dist;

 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the episodes of the world g, whose instance is named instance, with the
// search S built on g and attached to it, the changes drawn by rng in a
// batch: solve() each episode, against A* from scratch with --check 1;
// with --robot 1 the start moves one step along the path of A* after each
// episode (that of the search with --check 0); the column seconds is the
// time from the close of the batch of the changes of the episode, which
// delivers them to the searches attached, to the end of run( e )

template< class Run >
static void run_episodes( const std::string & instance , LPAWorld & g ,
                          std::mt19937_64 & rng , bool blocks , Run && run )
{
 const int episodes = std::stoi( opt[ "episodes" ] );
 const double change = std::stod( opt[ "change" ] );
 const int flips = std::stoi( opt[ "flips" ] );
 const int k = std::stoi( opt[ "changes" ] );
 const bool robot = opt[ "robot" ] == "1";
 const bool check = opt[ "check" ] != "0";
 const auto wf = split_colons( opt[ "where" ] );
 const int radius = wf.size() > 1 ? std::stoi( wf[ 1 ] ) : 5;
 if( ( k > 0 ) && ( wf[ 0 ] != "any" ) && ! check )
  throw( std::invalid_argument( "--where near or far needs --check 1" ) );
 Changer ch( g , blocks );
 // --dump: the world (side, start, goal, blocked cells), then after each
 // episode the start and the cells blocked and freed for the next one
 std::ofstream dump;
 std::vector< char > was;
 if( ! opt[ "dump" ].empty() ) {
  if( ! blocks )
   throw( std::invalid_argument( "--dump needs a world of blocked cells" ) );
  dump.open( opt[ "dump" ] , std::ios::app );
  if( ! dump )
   throw( std::invalid_argument( "cannot write " + opt[ "dump" ] ) );
  was.resize( g.size() );
  dump << "world " << instance << ' ' << lpa_side << ' '
       << g.size() / std::size_t( lpa_side ) << ' ' << g.initial_state()
       << ' ' << g.goals().front();
  for( std::uint32_t v = 0 ; v < g.size() ; ++v )
   if( ( was[ v ] = g.blocked( v ) ) )
    dump << ' ' << v;
  dump << '\n';
  }
 std::optional< decltype( ADS::batch( g ) ) > b;  // the changes of the next
 for( int e = 0 ; e <= episodes ; ++e ) {         // episode, held
  Solution< std::uint32_t , int > a;
  if( check )
   a = astar( g );                // on the data, changed before the close
  Stopwatch clock;
  if( b )
   b->close();                    // the changes delivered, timed
  auto s = run( e );
  s.stats.seconds = clock.seconds();
  b.reset();
  print_episode( instance , e , s , ! check ? -1.0 : a.solved() ?
                 double( a.cost ) : HUGE_VAL );
  const auto & path = check ? a.path : s.path;
  b.emplace( ADS::batch( g ) );
  if( robot ) {
   if( ! s.solved() || ( path.size() < 2 ) )
    break;
   g.set_start( path[ 1 ] );
   }
  if( k > 0 )
   ch.change( k , wf[ 0 ] , radius , path , rng );
  else
   g.perturb( change , flips , rng );
  if( const int r = std::stoi( opt[ "square" ] ) )
   toggle_square( g , r , rng );
  if( dump.is_open() && ( e < episodes ) ) {
   std::string on , off;
   for( std::uint32_t v = 0 ; v < g.size() ; ++v )
    if( char( g.blocked( v ) ) != was[ v ] ) {
     ( g.blocked( v ) ? on : off ) += ' ' + std::to_string( v );
     was[ v ] = g.blocked( v );
     }
   dump << "episode " << e + 1 << ' ' << g.initial_state() << " blocked"
        << on << " freed" << off << '\n';
   }
  }
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the worlds of lpaworld with the search of --algo, attached to the
// subject of the world (but astar and hda), on the runtime of --runtime
// for hda, hdlpa and hddstarlite

template< class Executor >
static void run_lpaworld_on( const std::string & instance , LPAWorld & g ,
                             std::mt19937_64 & rng , bool blocks )
{
 using G = LPAWorld;
 const std::string & algo = opt[ "algo" ];
 const StateHashDistribution< G > dist( g );
 const auto goal = g.goals().front();
 const unsigned p = unsigned( std::stoi( opt[ "threads" ] ) );
 const auto attached = [ & ]( auto & s , auto && go ) {
  const int id = g.subject().attach( s );
  run_episodes( instance , g , rng , blocks , go );
  g.subject().detach( id );
  };
 if( algo == "astar" ) {
  run_episodes( instance , g , rng , blocks , [ & ]( int ) {
   return( astar( g , open_option() , parallel_options() ,
                  layout_option() ) );
   } );
  }
 else
  if( algo == "hda" ) {
   Executor ex( p );
   run_episodes( instance , g , rng , blocks , [ & ]( int ) {
    HDAStar< G , StateHashDistribution< G > , Executor > s(
     g , dist , parallel_options() );
    s.set_executor( ex );
    return( s.solve() );
    } );
   }
  else
   if( ( algo == "lpa" ) || ( algo == "lpa-same" ) ) {
    LPAStar< G > s( g , parallel_options() , lpa_options( algo ) );
    attached( s , [ & ]( int ) { return( s.solve() ); } );
    }
   else
    if( algo == "hdlpa" ) {
     Executor ex( p );
     if( opt[ "dist" ] == "CZ" ) {
      const auto o = hdlpa_options();
      const auto x = make_distribution( FeatureModel< G >(
                      g , std::stoul( opt[ "sample" ] ) ) , "CZ" ,
                      std::stod( opt[ "cost" ] ) , 1 , o.threads );
      HDLPAStar< G , TableZobristDistribution< G > , Executor > s( g , x ,
                                                                   o );
      s.set_executor( ex );
      attached( s , [ & ]( int ) { return( s.solve() ); } );
      return;
      }
     HDLPAStar< G , StateHashDistribution< G > , Executor > s(
      g , dist , hdlpa_options() );
     s.set_executor( ex );
     attached( s , [ & ]( int ) { return( s.solve() ); } );
     }
    else
     if( ( algo == "dstarlite" ) || ( algo == "dstarlite-same" ) ) {
      DStarLite< G > s( g , goal , g.initial_state() , parallel_options() ,
                        lpa_options( algo ) );
      attached( s , [ & ]( int ) { return( s.solve() ); } );
      }
     else
      if( algo == "hddstarlite" ) {
       Executor ex( p );
       HDDStarLite< G , StateHashDistribution< G > , Executor > s(
        g , dist , goal , g.initial_state() , hdlpa_options() );
       s.set_executor( ex );
       attached( s , [ & ]( int ) { return( s.solve() ); } );
       }
      else
       if( algo == "gaa" ) {
        GAAStar< G > s( g , parallel_options() );
        attached( s , [ & ]( int ) { return( s.solve() ); } );
        }
       else
        throw( std::invalid_argument( "no search " + algo +
                                      " of lpaworld" ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// runs the worlds of lpaworld [see the head of the file]

static void run_lpaworld( void )
{
 if( opt[ "size" ].empty() )
  opt[ "size" ] = "51:0";
 const auto f = size_fields();
 const int w = std::stoi( f[ 0 ] );
 const double block = f.size() > 1 ? std::stod( f[ 1 ] ) : 0;
 const auto ids = opt[ "ids" ].empty() ? std::vector< int >{ 1 }
                                      : parse_ids( opt[ "ids" ] , 0 );
 const std::string & r = opt[ "runtime" ];
 const std::string & a = opt[ "algo" ];
 if( ( opt[ "robot" ] == "1" ) &&
     ( ( a == "lpa" ) || ( a == "lpa-same" ) || ( a == "hdlpa" ) ) )
  throw( std::invalid_argument( a + " keeps its start: no --robot 1" ) );
 if( ( opt[ "dist" ] == "CZ" ) && ( a != "hdlpa" ) )
  throw( std::invalid_argument( "--dist CZ of lpaworld is for hdlpa only" ) );
 if( opt[ "dist" ] != "CZ" )
  opt[ "dist" ] = "H";
 const bool map = ! opt[ "file" ].empty();
 const bool rgraph = ! opt[ "rgraph" ].empty();
 const int scale = option( "scale" , 1 );
 for( int id : ids ) {
  std::mt19937_64 rng( static_cast< std::uint64_t >( id ) );
  lpa_side = w;
  auto g = rgraph ? random_world( rng )
           : map ? map_world( scale , rng )
                 : LPAWorld::gridworld( w , block , rng );
  const bool blocks = map || ( ! rgraph && ( block > 0 ) );
  const std::string instance = ( rgraph ? "rgraph:" + opt[ "rgraph" ] :
                                 map ? opt[ "file" ] + "*" +
                                       std::to_string( scale ) :
                                       opt[ "size" ] ) +
                               "/" + std::to_string( id );
  if( r == "thread" )
   run_lpaworld_on< ADS::ThreadPool >( instance , g , rng , blocks );
  #ifdef PBEFS_HAS_OPENMP
  else
   if( r == "openmp" )
    run_lpaworld_on< ADS::OpenMPExecutor >( instance , g , rng , blocks );
  #endif
  #ifdef PBEFS_HAS_FASTFLOW
  else
   if( r == "fastflow" )
    run_lpaworld_on< ADS::FastFlowExecutor >( instance , g , rng , blocks );
  #endif
  else
   throw( std::invalid_argument( "unknown or unavailable runtime " + r ) );
  }
 }

#endif  /* PBEFS_BENCH_MPI */

/*--------------------------------------------------------------------------*/
/*---------------------------------- MAIN ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( int argc , char * argv[] )
{
 #ifdef PBEFS_BENCH_MPI
  MPI_Init( & argc , & argv );
  MPI_Comm_rank( MPI_COMM_WORLD , & rank );
  opt[ "algo" ] = "hda";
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
  params_to_flags( given );
  const std::string & d = opt[ "domain" ];
  if( header && ( rank == 0 ) ) {
   if( d == "lpaworld" )
    std::cout << "domain,instance,algo,runtime,dist,threads,batch,flush,"
                 "policy,freeze,episode,status,cost,expanded,reexpanded,"
                 "under,generated,sent,messages,relaxes,invalidates,wakes,"
                 "rescans,remote_reads,phases,restarts,delta,stored,waits,"
                 "seconds,merged,critical,astar_cost,ok,aborted,"
                 "aborted_work,beyond,heads,head_place,inlined,frozen,"
                 "matched,excess_beyond,excess_reexpanded,excess_lowered"
              << std::endl;
   else
    std::cout << "domain,instance,algo,runtime,dist,threads,batch,flush,"
                 "open,status,cost,expanded,reexpanded,generated,duplicates,"
                 "sent,messages,stored,LB,CO,seconds,weight,bound,paths,"
                 "evaluated,iterations,LBstored,SO,estCO,estLB,sparsity,"
                 "effesti,chosen,layout,bytes,sent_bytes,bytes_nodes,"
                 "bytes_closed,bytes_open" << std::endl;
   }

  if( d == "lpaworld" ) {
   #ifdef PBEFS_BENCH_MPI
    throw( std::invalid_argument( "lpaworld is not a domain of MPI" ) );
   #else
    run_lpaworld();
   #endif
   }
  else
   if( d == "tiles15" )
    run_tiles< FifteenPuzzle >();
   else
    if( d == "tiles8" )
     run_tiles< EightPuzzle >();
    else
     if( d == "tiles24" )
      run_tiles< TwentyFourPuzzle >();
     else
      if( d == "grid4" )
       run_grid< 4 >();
      else
       if( d == "grid8" )
        run_grid< 8 >();
       else
        if( d == "board" )
         run_board();
        else
         if( d == "msa" )
          run_msa();
         else
          if( ( d == "pancake" ) || ( d == "burned" ) || ( d == "topspin" ) )
           run_permutation_sized();
          else
           if( d == "rubik" )
            run_rubik();
           else
            if( d == "hanoi" )
             run_hanoi_sized();
            else
             if( d == "road" )
              run_road();
             else
              if( d == "nav2d" )
               run_nav2d();
              else
               if( d == "planning" )
                run_planning();
               else
                run_example();
  }
 catch( std::exception & e ) {
  std::cerr << "AStarBench: " << e.what() << std::endl;
  ret = 2;
  }

 #ifdef PBEFS_BENCH_MPI
  MPI_Finalize();
 #endif
 return( ret );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ End File AStarBench.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
