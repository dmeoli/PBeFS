/*--------------------------------------------------------------------------*/
/*------------------------------ File astar.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file that includes the graph searches of PBeFS save those that
 * need MPI, HDAStarMPI.h and ParallelIDAStarMPI.h.
 *
 * The searches look for a path of least cost in a Domain [see Domain.h],
 * i.e., an implicit graph given by an initial state, a goal test and an
 * expansion procedure, with:
 *
 * - AStar, the sequential A* [see AStar.h], and BatchAStar, the batch
 *   weighted A*, which expands K nodes at a time and computes the heuristic
 *   of their successors in one batch [see BatchAStar.h];
 *
 * - IDAStar, the iterative-deepening A*, which holds only the current path,
 *   and its single iteration, the cost-bounded depth-first search [see
 *   IDAStar.h];
 *
 * - BreadthFirst, the breadth-first search, the baseline that ignores the
 *   costs and the heuristic [see BreadthFirst.h];
 *
 * - ParallelIDAStar, the iterations of IDA* below a frontier of units
 *   built by A*, by uniform-cost search or by depth, on the workers of an
 *   executor of ADS, synchronous or asynchronous, with work stealing and
 *   the splitting of the stacks, and ParallelIDAStarMPI on the processes
 *   of MPI [see ParallelIDAStar.h and ParallelIDAStarMPI.h];
 *
 * - DDDAStar, the A* with delayed duplicate detection, whose OPEN and
 *   CLOSED lists are files on the disk [see DDDAStar.h];
 *
 * - SortedDDDAStar, the A* with delayed duplicate detection by sorting, in
 *   memory, whose CLOSED list is compressed [see SortedDDDAStar.h]; both
 *   take the buckets of OPEN in the order of LayerBuckets, by the driver
 *   layers() [see Layers.h];
 *
 * - SPAStar, Simple Parallel A*, with one OPEN list shared by the workers
 *   [see SPAStar.h];
 *
 * - MQAStar, MultiQueue A*, as SPAStar with a relaxed OPEN list, the
 *   MultiQueue of ADS [see MQAStar.h];
 *
 * - MultiAStar, a portfolio of A* searches with their own ties, the first
 *   one to end winning [see MultiAStar.h];
 *
 * - HDAStar, Hash Distributed A*, in which a distribution function
 *   [see Distribution.h, and AutoDistribution.h for those built from the
 *   structure of the Domain] assigns every state to the worker that owns
 *   it, on an executor of ADS, with PRA* and APRA* as its synchronous
 *   forms, and HDAStarMPI on the processes of MPI [see HDAStarMPI.h];
 *
 * - TDS, Transposition-table Driven Scheduling, the parallel IDA* that
 *   sends each node to the worker that owns its entry of the table [see
 *   TDS.h];
 *
 * - SafePBNF, Parallel Best-NBlock-First search, and plain PBNF [see
 *   SafePBNF.h];
 *
 * - PSDD, BFPSDD, IDPSDD and DynamicBoundedPSDD, the searches by parallel
 *   structured duplicate detection on the nblocks [see PSDD.h];
 *
 * - PASE, Parallel A* for Slow Expansions, and wPA*SE [see PASE.h];
 *
 * - EPASE, Edge-based Parallel A* for Slow Evaluations, with GePA*SE and
 *   the anytime A-ePA*SE [see EPASE.h], PWAStar, weighted A* with the
 *   edges of an expansion evaluated in parallel [see PWAStar.h], and MPLP,
 *   the parallel lazy search [see MPLP.h];
 *
 * - FarmAStar, a master-worker A* on a farm with feedback, and KBFS as
 *   its synchronous form [see FarmAStar.h];
 *
 * - IDDAStar, the A* with immediate duplicate detection, whose CLOSED list
 *   is a table on the disk [see IDDAStar.h];
 *
 * - the front-to-end bidirectional searches of a BidirectionalDomain, with
 *   their common parts in Bidirectional.h: BiBestFirst (the bidirectional
 *   Dijkstra's algorithm, MM, MMe, fMM and BAE*) [see BiBestFirst.h], NBS
 *   [see NBS.h], DVCBS [see DVCBS.h] and GBFHS with the bidirectional
 *   breadth-first search [see GBFHS.h];
 *
 * - ParallelBidirectional, the two directions on two workers, PNBA* among
 *   them [see ParallelBidirectional.h];
 *
 * - PEMSearch, the parallel external-memory searches PEM-A*, PEMM and
 *   PEM-BAE* [see PEMSearch.h];
 *
 * - GreedySearch, greedy best-first search with the OPEN lists of the
 *   planners, EnforcedHillClimbing and IteratedSearch [see GreedySearch.h,
 *   EnforcedHillClimbing.h and IteratedSearch.h], and the width-based
 *   searches IW, SIW and BFWS [see WidthSearch.h];
 *
 * - ParallelGreedy, the parallel greedy searches KPGBFS, PUHF, SPUHF and
 *   OBAT, and HDGBFS [see ParallelGreedy.h];
 *
 * - PEAStar and EPEAStar, partial expansion A* [see PartialExpansion.h],
 *   FringeSearch, RBFS, BeamSearch, the real-time RealTimeSearch (LRTA*
 *   and LSS-LRTA*) and HPAStar on the grids [see their headers];
 *
 * - HDLPAStar, the Lifelong Planning A* of LPAStar repaired by the owners
 *   of HDA*, and HDDStarLite, its D* Lite [see HDLPAStar.h], which observe
 *   the typed modifications of an observable Domain [see
 *   Modifications.h], as does GAAStar, the Generalized Adaptive A*, whose
 *   searches of A* learn the heuristic [see GAAStar.h].
 *
 * - the multi-objective searches of a MultiObjectiveDomain, which return
 *   the Pareto front of the paths [see MultiObjective.h]: MOAStar, the
 *   framework of BOA*, EMOA* and LTMOA* with their lazy variants, and
 *   NAMOAStarDR [see MOAStar.h], and the parallel MOAStarPar, the searches
 *   on different orders of the objectives sharing their upper bounds, and
 *   HDMOAStar, distributed by the hash of the states [see
 *   ParallelMOAStar.h], on MultiObjectiveGraph, with the road graphs of
 *   DIMACS of several costs [see MultiObjectiveGraph.h], and on
 *   MultiObjectiveGrid [see MultiObjectiveGrid.h].
 *
 * The domains are SlidingTile (the puzzle of \f$ W H - 1 \f$ tiles),
 * SequenceScore (the same with the heuristic of Nilsson), Grid (pathfinding
 * on a GridMap with 4 or 8 moves, or on a GridBoard with unit or life
 * costs), SequenceAlignment (the optimal alignment of several sequences of
 * amino acids), ExplicitGraph (a weighted graph given by adjacency lists),
 * DynamicGraph (a directed graph whose costs change) and Romania (the road
 * map of Romania as one of them), and
 * the problems of the textbook of Russell and Norvig that the examples
 * solve, i.e., NQueens, VacuumWorld, MissionariesCannibals, WaterJugs and
 * TravelingSalesman; SlowDomain slows down the expansions of any of them,
 * and SlowEdgeDomain the evaluation of their edges. RobotNav2D is the
 * navigation of a square robot on a NavMap, the domain of the searches by
 * edges.
 * SlidingTilePDB is SlidingTile with the additive pattern databases of
 * PatternDatabase.h in place of the Manhattan distance. The permutation
 * puzzles PancakePuzzle and BurnedPancakePuzzle (with the gap heuristic),
 * TopSpin and RubiksCube, and the Towers of Hanoi with four pegs
 * (TowersOfHanoi), take the pattern databases of any abstraction of
 * AbstractionPDB.h and PermutationPDB.h [see Permutation.h for the
 * rankings], and DimacsGraph.h reads the road graphs of DIMACS into an
 * ExplicitGraph. CostPartitioning.h sums the tables of abstractions that
 * share moves by cost partitionings, over labelled abstractions such as
 * the projections of a FactoredDomain [see FactoredDomain.h] and its
 * Cartesian abstractions refined by counterexamples [see
 * CartesianAbstraction.h]; DeadEndStore.h keeps the dead ends that any
 * heuristic proves.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Università di Pisa \n
 *
 * \copyright &copy; by Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ DEFINITIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __PBeFS_astar
 #define __PBeFS_astar
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include "PBeFS/core.h"

#include "PBeFS/astar/AbstractionPDB.h"

#include "PBeFS/astar/AnytimeAStar.h"

#include "PBeFS/astar/AStar.h"

#include "PBeFS/astar/AStarScheme.h"

#include "PBeFS/astar/AutoDistribution.h"

#include "PBeFS/astar/BatchAStar.h"

#include "PBeFS/astar/BeamSearch.h"

#include "PBeFS/astar/BiBestFirst.h"

#include "PBeFS/astar/Bidirectional.h"

#include "PBeFS/astar/BreadthFirst.h"

#include "PBeFS/astar/CartesianAbstraction.h"

#include "PBeFS/astar/CostPartitioning.h"

#include "PBeFS/astar/DDDAStar.h"

#include "PBeFS/astar/DeadEndStore.h"

#include "PBeFS/astar/DimacsGraph.h"

#include "PBeFS/astar/Distribution.h"

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/DomainModel.h"

#include "PBeFS/astar/DVCBS.h"

#include "PBeFS/astar/DynamicGraph.h"

#include "PBeFS/astar/EnforcedHillClimbing.h"

#include "PBeFS/astar/EPASE.h"

#include "PBeFS/astar/ExplicitGraph.h"

#include "PBeFS/astar/FactoredDomain.h"

#include "PBeFS/astar/FarmAStar.h"

#include "PBeFS/astar/FocalSearch.h"

#include "PBeFS/astar/FringeSearch.h"

#include "PBeFS/astar/GAAStar.h"

#include "PBeFS/astar/GBFHS.h"

#include "PBeFS/astar/GreedySearch.h"

#include "PBeFS/astar/Grid.h"

#include "PBeFS/astar/HDAStar.h"

#include "PBeFS/astar/HDLPAStar.h"

#include "PBeFS/astar/HPAStar.h"

#include "PBeFS/astar/IDAStar.h"

#include "PBeFS/astar/IDDAStar.h"

#include "PBeFS/astar/ImprovedOptimisticSearch.h"

#include "PBeFS/astar/IteratedSearch.h"

#include "PBeFS/astar/LPAStar.h"

#include "PBeFS/astar/Layers.h"

#include "PBeFS/astar/MissionariesCannibals.h"

#include "PBeFS/astar/Modifications.h"

#include "PBeFS/astar/MOAStar.h"

#include "PBeFS/astar/MPLP.h"

#include "PBeFS/astar/MQAStar.h"

#include "PBeFS/astar/MultiObjectiveGraph.h"

#include "PBeFS/astar/MultiObjectiveGrid.h"

#include "PBeFS/astar/NBS.h"

#include "PBeFS/astar/NQueens.h"

#include "PBeFS/astar/OptimisticSearch.h"

#include "PBeFS/astar/Pancake.h"

#include "PBeFS/astar/ParallelBidirectional.h"

#include "PBeFS/astar/ParallelGreedy.h"

#include "PBeFS/astar/ParallelIDAStar.h"

#include "PBeFS/astar/ParallelMOAStar.h"

#include "PBeFS/astar/PartialExpansion.h"

#include "PBeFS/astar/PASE.h"

#include "PBeFS/astar/MultiAStar.h"

#include "PBeFS/astar/PatternDatabase.h"

#include "PBeFS/astar/PEMSearch.h"

#include "PBeFS/astar/PortfolioSearch.h"

#include "PBeFS/astar/Permutation.h"

#include "PBeFS/astar/PermutationPDB.h"

#include "PBeFS/astar/Planning.h"

#include "PBeFS/astar/PotentialSearch.h"

#include "PBeFS/astar/PSDD.h"

#include "PBeFS/astar/PWAStar.h"

#include "PBeFS/astar/RBFS.h"

#include "PBeFS/astar/RealTimeSearch.h"

#include "PBeFS/astar/RobotNav2D.h"

#include "PBeFS/astar/Romania.h"

#include "PBeFS/astar/RubiksCube.h"

#include "PBeFS/astar/SafePBNF.h"

#include "PBeFS/astar/SASHeuristics.h"

#include "PBeFS/astar/SASTask.h"

#include "PBeFS/astar/SequenceAlignment.h"

#include "PBeFS/astar/SequenceScore.h"

#include "PBeFS/astar/TDS.h"

#include "PBeFS/astar/SlidingTile.h"

#include "PBeFS/astar/SlowDomain.h"

#include "PBeFS/astar/SortedDDDAStar.h"

#include "PBeFS/astar/SPAStar.h"

#include "PBeFS/astar/TopSpin.h"

#include "PBeFS/astar/TowersOfHanoi.h"

#include "PBeFS/astar/TravelingSalesman.h"

#include "PBeFS/astar/VacuumWorld.h"

#include "PBeFS/astar/WaterJugs.h"

#include "PBeFS/astar/Weight.h"

#include "PBeFS/astar/WidthSearch.h"

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_astar */

/*--------------------------------------------------------------------------*/
/*---------------------------- End File astar.h ----------------------------*/
/*--------------------------------------------------------------------------*/
