/*--------------------------------------------------------------------------*/
/*---------------------------- File Planning.h -----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template Planning, which implements the Domain
 * concept [see Domain.h] for classical planning on a SAS+ task [see
 * SASTask.h], with the heuristics of SASHeuristics.h, the features of
 * Zobrist hashing, an abstraction of the features for Abstract Zobrist
 * hashing, the nblocks of PBNF and the operators of OperatorDomain, and
 * for its base PlanningBase, which holds what does not depend on the size
 * of the state.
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

#ifndef __PBeFS_Planning
 #define __PBeFS_Planning
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <array>

#include <cstddef>

#include <cstdint>

#include <functional>

#include <memory>

#include <mutex>

#include <span>

#include <stdexcept>

#include <string>

#include <vector>

#include "PBeFS/astar/Domain.h"

#include "PBeFS/astar/ObjectBlocks.h"

#include "PBeFS/astar/SASHeuristics.h"

#include "PBeFS/astar/SASTask.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
//! [planning-sig-options]
/// the heuristic of a Planning domain

enum class PlanningHeuristic {
 blind ,        ///< 0, admissible
 goal_count ,   ///< the goal facts that do not hold, not admissible
 hmax ,         ///< h^max, admissible
 hadd ,         ///< h^add, not admissible
 hff ,          ///< h^FF, not admissible
 pdb ,          ///< a pattern database, admissible
 lmcut ,        ///< the landmark-cut heuristic, admissible
 mas ,          ///< merge-and-shrink, admissible
 cegar ,        ///< a Cartesian abstraction refined by CEGAR, admissible
 cegar_add ,    ///< the Cartesian abstractions of the goal facts under
                ///< saturated cost partitioning, admissible
 external       ///< PlanningOptions::external, admissible if it is
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the heuristic of the given name: blind, goalcount, hmax, hadd, hff, pdb,
/// lmcut, mas, cegar or cegaradd; throws std::invalid_argument on another
/// name

[[nodiscard]] PlanningHeuristic planning_heuristic( const std::string & n );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// a permutation of the facts of a SAS+ task that maps the facts of a
/// variable onto those of a variable: the fact \f$ v = d \f$ goes to
/// \f$ \mathrm{var}[ v ] = \mathrm{val}[ v ][ d ] \f$

struct PlanningSymmetry {
 std::vector< int > var;                   ///< the image of each variable
 std::vector< std::vector< int > > val;    ///< that of each of its values
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the generators of a group of structural symmetries of the task t,
/// found by bliss on its problem description graph [see Shleyfman et al.,
/// AAAI 2015]; throws std::logic_error if PBeFS was built without bliss

[[nodiscard]] std::vector< PlanningSymmetry > find_symmetries(
                                                       const SASTask & t );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the blocks of interchangeable objects of the task t, found from the
/// names of its values [see ObjectBlocks]
/** The objects are the arguments of the atoms that name the values, as
 * "Atom p(a, b)", and two of them are in one class if the renaming that
 * exchanges them in the names maps the variables onto variables and is a
 * structural symmetry of the task [see PlanningBase::is_symmetry()]; since
 * \f$ ( a\,c ) = ( a\,b ) ( b\,c ) ( a\,b ) \f$, this is an equivalence.
 * The row of an object holds the variables that its exchange with another
 * object of the class moves and whose values name it, and the references
 * of the class are the variables that the exchange does not move but whose
 * values it renames. A class becomes a block if the exchanges of its
 * objects are the permutations of the block, and if the blocks taken
 * before it and the block form a forest [see ObjectBlocks]. */

[[nodiscard]] std::vector< ObjectBlock > find_object_blocks(
                                                       const SASTask & t );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// the options of a Planning domain

struct PlanningOptions {

 PlanningHeuristic heuristic = PlanningHeuristic::lmcut;  ///< the heuristic

 /// the pattern of the pattern database, the greedy one of
 /// SASPatternDatabase if empty
 std::vector< int > pattern;

 /// the most abstract states of the greedy pattern
 std::size_t pdb_size = std::size_t( 1 ) << 16;

 /// the most abstract states of merge-and-shrink, the size of the
 /// experiments of Jinnai and Fukunaga (JAIR 2017, section 6.3)
 std::size_t mas_size = 1000;

 /// the most abstract states of cegar, and of all the abstractions of
 /// cegar_add together
 std::size_t cegar_size = 1000;

 /// the most seconds of the refinement of cegar and cegar_add, 0 for no
 /// limit
 double cegar_time = 0;

 /// the fraction of the variables, those of largest fluency, that
 /// Abstract Zobrist hashing leaves out [see PlanningBase]; 0 leaves out
 /// none
 double ignored = 0.3;

 /// the most nblocks of the abstraction of PBNF and of AHDA*
 std::size_t max_nblocks = 10000;

 /// if positive, the largest fraction of the facts that the variables of
 /// the abstraction of the nblocks may hold
 double nblock_facts = 0;

 /// the heuristic external: the value of a state from the values of its
 /// variables, one per variable, or dead_end; the searches call it from
 /// several threads at once, hence it has to be safe for that
 std::function< int( const std::vector< int > & ) > external;

 /// whether the successors of a state are only those of the applicable
 /// operators of a strong stubborn set of it [see PlanningBase::stubborn()]
 bool stubborn_sets = false;

 /// whether the stubborn sets are given up for good when, after the first
 /// stubborn_after states, they have kept more than 1 - stubborn_min_pruned
 /// of the applicable operators [see Röger et al., SoCS 2020, section 6]
 bool stubborn_switch_off = true;

 /// the least fraction of the applicable operators pruned that keeps the
 /// stubborn sets [see stubborn_switch_off]
 double stubborn_min_pruned = 0.2;

 /// the states after which the stubborn sets may be given up
 std::uint64_t stubborn_after = 1000;

 /// whether the stubborn sets are given up only if they prune less than
 /// stubborn_min_pruned, not when they prune exactly that much [see
 /// PruningSwitchOff]
 bool stubborn_strict = false;

 /// whether the states are the canonical representatives of their orbits
 /// under the symmetries of the task [see PlanningBase::canonical()]; the
 /// heuristic is then computed on canonical states, which need not be
 /// reachable from the initial state, and merge-and-shrink keeps the
 /// abstract states not reachable from the abstract initial one [see
 /// SASMergeAndShrink]
 bool symmetries = false;

 /// the generators of the symmetries; if empty, those that bliss finds
 /// [see find_symmetries()]
 std::vector< PlanningSymmetry > generators;

 /// the blocks of interchangeable objects [see ObjectBlocks]; if not
 /// empty, the states are canonical under their group too, with or
 /// without the symmetries, and the generators within that group are
 /// dropped
 std::vector< ObjectBlock > blocks;

 };  // end( struct( PlanningOptions ) )
//! [planning-sig-options]

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS PlanningBase --------------------------*/
/*--------------------------------------------------------------------------*/
/// the part of a Planning domain that does not depend on the state type
/** It packs the variables into words, each in a field of the bits its
 * range needs and none across two words, builds the successor generator,
 * the heuristic and the abstractions, and evaluates the heuristic on the
 * values of the variables. The successor generator is a decision tree over
 * the variables in the order of their indices [see Helmert, JAIR 2006]: a
 * node tests a variable, has a child for each of its values and one for
 * the operators that ask nothing of it, and lists the operators whose
 * preconditions have all been tested on the way to it.
 *
 * The features of Zobrist hashing are the facts \f$ v = d \f$. The
 * abstraction of Abstract Zobrist hashing is that of FAZHDA* [see Jinnai
 * and Fukunaga, ICAPS 2016, section 3, and JAIR 2017, section 4.2]: the
 * \f$ \lfloor \mathrm{ignored} \cdot n \rfloor \f$ of the \f$ n \f$
 * variables of largest fluency, ignored being PlanningOptions::ignored
 * and the fluency of a variable the number of the operators with an
 * effect that changes it (i.e., whose precondition on it, if any, differs
 * from the value set), ties to the lower index, are left out, all their
 * facts mapped to one abstract feature, so that their moves never change
 * the owner of a state, and the values of each other variable are split
 * in two abstract features by GreedyAFG, i.e., its undirected domain
 * transition graph is bisected by starting from a value of least degree
 * and adding the value with the most edges into the first half until it
 * holds \f$ \lceil r / 2 \rceil \f$ of the \f$ r \f$
 * values (ties to the lower value). With ignored = 0 the abstraction is
 * that of GAZHDA*.
 *
 * The nblocks of PBNF, which are also the abstract states of AHDA*, are the
 * states of the projection onto a set of variables, chosen by the greedy
 * abstraction of structured duplicate detection [see Zhou and Hansen,
 * AAAI 2006, and Burns et al., JAIR 2010]: the variable added at each step
 * is the one whose abstract graph has the least largest number of
 * successors of a node (the larger graph on a tie), as long as the graph
 * has at most PlanningOptions::max_nblocks nodes and, if
 * PlanningOptions::nblock_facts is positive, the variables hold at most
 * that fraction of the facts, which is the dynamic threshold of DAHDA*
 * [see Jinnai and Fukunaga, ICAPS 2016, section 5]. The abstract graph is
 * then taken undirected, its edges in both directions, since the
 * interference scopes of SafePBNF count the successors of an nblock among
 * its predecessors; the abstraction is built at its first use.
 *
 * The operator that generated a state is given as a code of 8 bits:
 * \f$ o' \f$ is an inverse of \f$ o \f$ if it changes the same variables,
 * sets each of them back to the value that \f$ o \f$ asks before, and its
 * preconditions hold after \f$ o \f$ whatever the state, so that
 * \f$ o' ( o ( s ) ) = s \f$. The first 255 operators with an inverse get
 * the codes \f$ 0 , \ldots , 254 \f$, the others no_op, and a state
 * generated by a coded operator skips the inverses of that operator
 * [see OperatorDomain]. */

class PlanningBase {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ CONSTRUCTOR -------------------------------*/
 //! [planning-sig-base]
 /// constructor, packing the variables into at most max_words words of 64
 /// bits; throws std::invalid_argument if they do not fit

 PlanningBase( SASTask task , const PlanningOptions & o ,
               std::size_t max_words );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the words of 64 bits that the state of the task t needs

 [[nodiscard]] static std::size_t words_for( const SASTask & t );
 //! [planning-sig-base]

/*------------------------------ THE TASK ----------------------------------*/

 /// the task

 [[nodiscard]] const SASTask & task( void ) const noexcept {
  return( *p_task );
  }

 /// its STRIPS view

 [[nodiscard]] const StripsTask & strips( void ) const noexcept {
  return( *p_strips );
  }

 /// the words of the packed state actually used

 [[nodiscard]] std::size_t words( void ) const noexcept { return( f_words ); }

 /// the heuristic of the values s, one per variable; dead_end if no goal
 /// can be reached

 [[nodiscard]] int evaluate( const std::vector< int > & s ) const;

 /// the pattern database, if the heuristic is one

 [[nodiscard]] const SASPatternDatabase * pdb( void ) const noexcept {
  return( p_pdb.get() );
  }

/*---------------------- FEATURES FOR ZOBRIST HASHING ----------------------*/
 /// the number of features: the facts

 [[nodiscard]] std::size_t num_features( void ) const noexcept {
  return( std::size_t( p_strips->num_facts ) );
  }

 /// the number of abstract features

 [[nodiscard]] std::size_t num_abstract_features( void ) const noexcept {
  return( f_num_abstract );
  }

 /// the abstract feature of the fact i

 [[nodiscard]] std::size_t abstract_feature( std::size_t i ) const noexcept
 {
  return( v_abstract[ i ] );
  }

/*----------------------- GROUPS AND TRANSITIONS ---------------------------*/
 /// the number of groups of features: the variables

 [[nodiscard]] std::size_t num_feature_groups( void ) const noexcept {
  return( p_task->num_vars() );
  }

 /// the group of the fact i: its variable

 [[nodiscard]] std::size_t feature_group( std::size_t i ) const noexcept {
  return( v_fact_var[ i ] );
  }

 /// calls f( i , j ) for each operator, each fact i that it deletes and the
 /// fact j of the same variable that it adds: the arcs of the domain
 /// transition graphs, each once per operator realizing it

 template< class F >
 void for_each_feature_transition( F && f ) const {
  for( const auto & op : p_task->ops )
   for( const auto & e : op.effects ) {
    const auto o = std::size_t( p_strips->offset[ std::size_t( e.var ) ] );
    for( int d = 0 ; d < p_task->range[ std::size_t( e.var ) ] ; ++d )
     if( ( d != e.post ) && ( ( e.pre < 0 ) || ( e.pre == d ) ) )
      f( o + std::size_t( d ) , o + std::size_t( e.post ) );
    }
  }

/*-------------------------------- NBLOCKS ---------------------------------*/
 /// the number of nblocks

 [[nodiscard]] std::size_t num_nblocks( void ) const {
  return( nblocks().first.size() - 1 );
  }

 /// the variables of the abstraction of the nblocks

 [[nodiscard]] const std::vector< int > & nblock_vars( void ) const {
  return( nblocks().vars );
  }

 /// calls f( b' ) for each nblock b' reached from b by one operator, or
 /// reaching b by one operator; throws std::invalid_argument with the
 /// symmetries, since the canonical successor of a state need not lie in
 /// a successor of its nblock, which Safe PBNF and PSDD rely on

 template< class F >
 void for_each_nblock_successor( std::size_t b , F && f ) const {
  if( p_sym )
   throw( std::invalid_argument( "Planning: the graph of the nblocks does "
                                 "not hold on the orbits of the "
                                 "symmetries" ) );
  const NBlocks & x = nblocks();
  for( auto k = x.first[ b ] ; k < x.first[ b + 1 ] ; ++k )
   f( std::size_t( x.succ[ k ] ) );
  }

/*------------------------------- OPERATORS --------------------------------*/
 /// the code of the operator o [see OperatorDomain], no_op if none

 [[nodiscard]] std::uint8_t code( std::size_t o ) const noexcept {
  return( v_code[ o ] );
  }

 /// true if the operator o is an inverse of the operator of code c

 [[nodiscard]] bool undoes( std::uint8_t c , std::uint32_t o ) const
  noexcept {
  if( c == no_op )
   return( false );
  for( auto k = v_inv_first[ c ] ; k < v_inv_first[ c + 1u ] ; ++k )
   if( v_inv[ k ] == o )
    return( true );
  return( false );
  }

/*----------------------------- STUBBORN SETS ------------------------------*/
 /// the counters of the stubborn sets [see stubborn()]

 using StubbornStats = PruningStats;

 /// the strong stubborn sets as the pruning object of a Planning domain
 /** The achievers and the dependers of each fact and the switch-off,
  * shared by the copies of the domain; select( d , s , out ) is
  * d.stubborn() on the values of s [see SuccessorPruning]. */

 struct StubbornSets {
  std::vector< std::uint32_t > ach_first;          ///< CSR of the
  std::vector< std::uint32_t > ach;                ///< achievers by fact
  std::vector< std::uint32_t > dep_first;          ///< CSR of the
  std::vector< std::uint32_t > dep;                ///< dependers by fact
  PruningSwitchOff switch_off;                     ///< the switch-off

  /// constructor, taking the options of the switch-off
  StubbornSets( bool on , double min_pruned , std::uint64_t after ,
                bool strict )
   : switch_off( on , min_pruned , after , strict ) {}

  /// the operators of s in a strong stubborn set of s, computed from the
  /// facts; the applicable operators of app are generated only to count
  /// them for the switch-off, until it decides
  template< class D >
  bool select( const D & d , const typename D::state_type & s ,
               const ApplicableOperators< D > & app ,
               std::vector< std::uint32_t > & out ) const {
   out.clear();
   if( switch_off.off() )
    return( false );
   thread_local std::vector< int > x;
   d.unpack( s , x );
   if( ! d.stubborn_set( x , out ) )
    return( false );
   if( switch_off.counting() )
    switch_off.record( app.get().size() , out.size() );
   return( true );
   }

  /// the counters
  [[nodiscard]] PruningStats stats( void ) const noexcept {
   return( switch_off.stats() );
   }
  };

 /// whether the successors are pruned by the stubborn sets

 [[nodiscard]] bool stubborn_sets( void ) const noexcept {
  return( p_ss != nullptr );
  }

 /// the pruning object, the stubborn sets, nullptr if off [see
 /// PruningDomain]

 [[nodiscard]] const StubbornSets * pruning( void ) const noexcept {
  return( p_ss.get() );
  }

 /// the operators applicable where the variables have the values x, one
 /// per variable, that are in a strong stubborn set of that state
 /** A set \f$ T \f$ of operators is a strong stubborn set of a state
  * \f$ s \f$ that is not a goal if it holds all the achievers of a fact of
  * the goal false in \f$ s \f$, all the achievers of a false precondition
  * of each of its operators not applicable in \f$ s \f$, and all the
  * operators that interfere with each of its operators applicable in
  * \f$ s \f$ (that set a variable of a precondition of it to another value,
  * that have a precondition on a variable it sets to another value, or that
  * set a variable it sets to another value); A* that applies only the
  * operators of \f$ T \f$ applicable in \f$ s \f$ stays optimal [see
  * Alkhazraji et al., ECAI 2012, Theorem 1, and Wehrle and Helmert, ICAPS
  * 2014, Theorem 1, with the operators of cost 0]. The set is computed
  * from the facts, not from the operators [see Röger et al., SoCS 2020,
  * Algorithm 2]: an operator added asks for the achievers or the dependers
  * (the operators with a fact as precondition) of some facts, each fact
  * served once, in time \f$ O( |A| ( p\,d + 1 ) ) \f$ per state, \f$ p \f$
  * being the most preconditions and effects of an operator and \f$ d \f$
  * the largest domain. The goal fact is the false one of the first
  * variable, and the false precondition is the first one, in the order of
  * the variables, whose achievers are already asked for, else the first
  * one [see Wehrle and Helmert, section 5, and Röger et al., quick skip].
  *
  * Returns false, filling nothing, if x satisfies the goal or if the
  * stubborn sets are off or have been given up: by the options [see
  * PlanningOptions::stubborn_switch_off], after the first stubborn_after
  * states (the states of all the copies of the domain, which share the
  * counters, and therefore of all the workers of a search) if the
  * operators kept were more than 1 - stubborn_min_pruned of those
  * applicable; until then, it also counts the applicable operators by the
  * successor generator. */

 bool stubborn( const std::vector< int > & x ,
                std::vector< std::uint32_t > & out ) const;

 /// as stubborn(), without counting the state for the switch-off

 bool stubborn_set( const std::vector< int > & x ,
                    std::vector< std::uint32_t > & out ) const;

 /// the counters of the stubborn sets, zero if they are off

 [[nodiscard]] StubbornStats stubborn_stats( void ) const {
  return( p_ss ? p_ss->stats() : StubbornStats{} );
  }

/*------------------------------ SYMMETRIES --------------------------------*/
 /// whether the states are the canonical ones of their orbits

 [[nodiscard]] bool symmetries( void ) const noexcept {
  return( p_sym != nullptr );
  }

 /// false if the symmetries make the heuristic inconsistent, which makes
 /// the domain a ConsistencyDomain
 /** With the symmetries an edge leads from \f$ s \f$ to the canonical
  * state \f$ \sigma( o( s ) ) \f$ of \f$ o( s ) \f$, and \f$ h \f$ is
  * consistent there only if \f$ h( \sigma( t ) ) = h( t ) \f$ for every
  * symmetry \f$ \sigma \f$ of the group: blind and \f$ h^{\max} \f$
  * are, which a structural symmetry maps onto themselves, while the
  * abstractions depend on the variables they take, and LM-cut on its
  * tie-breaking; for them it is false. Without the symmetries it is true
  * for every heuristic, so that the searches keep the duplicate dropping
  * that the options ask, even if the heuristic, such as LM-cut, is not
  * consistent and the bound \f$ w C^* \f$ may then fail [see Weight]. */

 [[nodiscard]] bool consistent_heuristic( void ) const noexcept;

 /// the generators of the symmetries, none if they are off, without those
 /// within the group of the blocks

 [[nodiscard]] const std::vector< PlanningSymmetry > & generators( void )
  const noexcept;

 /// the blocks of interchangeable objects, nullptr if none

 [[nodiscard]] const ObjectBlocks * object_blocks( void ) const noexcept {
  return( p_blocks.get() );
  }

 /// true if g maps the variables onto variables of the same range, the
 /// goal onto itself and the operators onto operators with the same
 /// preconditions, effects and cost, all mapped by g
 /** These are the structural symmetries of Shleyfman et al. (AAAI 2015),
  * under which the cost of an optimal plan of a state is that of its
  * image; the initial state need not be mapped onto itself. */

 [[nodiscard]] bool is_symmetry( const PlanningSymmetry & g ) const;

 /// replaces the values x, one per variable, by the canonical ones of
 /// their orbit, and if p is not nullptr composes into it the symmetry
 /// that maps the old x onto the new one
 /** The canonical state is that of the greedy search of Pochter et al.
  * (AAAI 2011): while a generator maps x onto values lexicographically
  * smaller, x becomes them. Two states with the same canonical state are
  * in the same orbit, though two states of an orbit may have different
  * canonical states, which costs pruning and not correctness; the search
  * on the canonical states is the orbit space search, optimal with every
  * admissible heuristic, and with the stubborn sets as well [see Wehrle
  * et al., IJCAI 2015]. With the blocks, B being the canonical state of
  * ObjectBlocks, x becomes B( x ), and then B( g( x ) ) while a generator
  * g gives one smaller than x: the canonical state is exact for the group
  * H of the blocks, and an orbit of the group G of the blocks and the
  * generators has at most \f$ [ G : H ] \f$ canonical states. */

 void canonical( std::vector< int > & x ,
                 PlanningSymmetry * p = nullptr ) const;

 /// the identity of the facts of the task

 [[nodiscard]] PlanningSymmetry identity( void ) const;

 /// the symmetry that undoes g

 [[nodiscard]] static PlanningSymmetry invert( const PlanningSymmetry & g );

 /// the symmetry a after b

 [[nodiscard]] static PlanningSymmetry compose( const PlanningSymmetry & a ,
                                                const PlanningSymmetry & b );

 /// the values of the image under g of the values x, one per variable

 [[nodiscard]] static std::vector< int > image( const PlanningSymmetry & g ,
                                                const std::vector< int > & x );

/*----------------------- PROTECTED PART OF THE CLASS ----------------------*/

 protected:

 /// a node of the successor generator
 struct GenNode {
  int var;                      ///< the variable tested, -1 at a leaf
  std::uint32_t ops_begin;      ///< the operators listed here, in v_gen_ops
  std::uint32_t ops_end;
  std::uint32_t child_begin;    ///< the children by value, in v_gen_child
  int dont_care;                ///< the child asking nothing, or -1
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( o ) for each operator o applicable where the variable v has
 /// the value get( v ), from the node n of the generator

 template< class Get , class F >
 void visit( int n , const Get & get , F & f ) const {
  const GenNode & x = v_gen[ std::size_t( n ) ];
  for( auto k = x.ops_begin ; k < x.ops_end ; ++k )
   f( v_gen_ops[ k ] );
  if( x.var < 0 )
   return;
  const int c = v_gen_child[ x.child_begin + unsigned( get( x.var ) ) ];
  if( c >= 0 )
   visit( c , get , f );
  if( x.dont_care >= 0 )
   visit( x.dont_care , get , f );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 std::shared_ptr< const SASTask > p_task;          ///< the task
 std::shared_ptr< const StripsTask > p_strips;     ///< its STRIPS view
 PlanningHeuristic f_heuristic;                    ///< the heuristic
 std::function< int( const std::vector< int > & ) > f_external;
                                                   ///< the external one
 std::shared_ptr< const RelaxedHeuristic > p_relaxed;
                                                   ///< h^max, h^add, h^FF
 std::shared_ptr< const LMCut > p_lmcut;           ///< LM-cut
 std::shared_ptr< const SASPatternDatabase > p_pdb;
                                                   ///< the PDB
 std::shared_ptr< const SASMergeAndShrink > p_mas; ///< merge-and-shrink
 std::shared_ptr< const SASCartesianAbstraction > p_cegar;
                                                   ///< the CEGAR one
 std::shared_ptr< const SASAdditiveCartesian > p_cegar_add;
                                                   ///< the additive ones

 std::size_t f_words;                              ///< the words used
 std::vector< std::uint32_t > v_word;              ///< the word of each v
 std::vector< std::uint32_t > v_shift;             ///< its first bit
 std::vector< std::uint64_t > v_mask;              ///< its mask, unshifted
 std::vector< std::vector< int > > v_word_vars;    ///< the vars of a word
 std::vector< std::uint64_t > v_init;              ///< the packed init

 std::vector< GenNode > v_gen;                     ///< the generator
 std::vector< std::uint32_t > v_gen_ops;           ///< its operators
 std::vector< int > v_gen_child;                   ///< its children

 std::vector< std::uint32_t > v_eff_first;         ///< CSR of the effects
 std::vector< std::uint32_t > v_eff_var;           ///< the variable
 std::vector< std::uint64_t > v_eff_post;          ///< the value after
 std::vector< int > v_cost;                        ///< the cost of each o

 std::vector< std::uint8_t > v_code;               ///< the code of each o
 std::vector< std::uint32_t > v_inv_first;         ///< CSR of the inverses
 std::vector< std::uint32_t > v_inv;               ///< of each code

 std::vector< std::size_t > v_fact_var;            ///< by fact
 std::vector< std::size_t > v_abstract;            ///< by fact
 std::size_t f_num_abstract;                       ///< abstract features

 /// the abstraction of the nblocks, built at its first use
 struct NBlocks {
  std::once_flag once;                             ///< for the building
  std::size_t max_nblocks;                         ///< the options
  double max_facts;
  std::vector< int > vars;                         ///< the variables
  std::vector< std::size_t > mult;                 ///< their multipliers
  std::vector< std::size_t > first;                ///< CSR of the graph
  std::vector< std::uint32_t > succ;
  };

 /// the abstraction of the nblocks, built if not yet

 [[nodiscard]] const NBlocks & nblocks( void ) const {
  std::call_once( p_nb->once , [ this ] { build_nblocks(); } );
  return( *p_nb );
  }

 /// builds the abstraction of the nblocks

 void build_nblocks( void ) const;

 std::shared_ptr< NBlocks > p_nb;                  ///< the nblocks

 std::shared_ptr< StubbornSets > p_ss;             ///< the stubborn sets,
                                                   ///< nullptr if off

 /// the generators of the symmetries, nullptr if off
 std::shared_ptr< const std::vector< PlanningSymmetry > > p_sym;

 /// the blocks of interchangeable objects, nullptr if none
 std::shared_ptr< const ObjectBlocks > p_blocks;

 };  // end( class( PlanningBase ) )

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS Planning -----------------------------*/
/*--------------------------------------------------------------------------*/
/// classical planning on a SAS+ task, the state in W words of 64 bits
/** A state is the array of W words into which the values of the variables
 * are packed [see PlanningBase], compared and hashed as a whole; the cost
 * of a move is that of its operator, and a successor on which the
 * heuristic finds a dead end is not generated by for_each_successor() [see
 * heuristic()]. The class is a Domain, an IncrementalFeatureDomain, an
 * AbstractFeatureDomain, an AbstractStateDomain, an NBlockDomain, an
 * OperatorDomain, a DeferredOperatorDomain (the successors without their
 * heuristic, which A* then computes only for the states it has not seen)
 * a DeadEndDomain, a ConsistencyDomain and a PruningDomain (the stubborn
 * sets, applied by the searches), and with W = 1 a
 * PerfectHashDomain too (the packed word), so that every search and every
 * distribution of the library runs on it. */

template< std::size_t W = 4 >
class Planning : public PlanningBase {

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using state_type = std::array< std::uint64_t , W >;  ///< a packed state
 using operator_type = std::uint32_t;     ///< an operator, by its index
 using cost_type = int;                               ///< the cost type

/*------------------------------ CONSTRUCTOR -------------------------------*/
 /// constructor, taking the task and the options; throws
 /// std::invalid_argument if the state does not fit in W words

 explicit Planning( SASTask task , const PlanningOptions & o = {} )
  : PlanningBase( std::move( task ) , o , W ) {
  for( std::size_t i = 0 ; i < W ; ++i )
   f_init[ i ] = i < f_words ? v_init[ i ] : 0;
  f_start = canonical( f_init );
  }

/*----------------------------- PACKED STATES ------------------------------*/
 /// the value of the variable v in the state s

 [[nodiscard]] int value( const state_type & s , int v ) const noexcept {
  const auto x = std::size_t( v );
  return( int( ( s[ v_word[ x ] ] >> v_shift[ x ] ) & v_mask[ x ] ) );
  }

 /// the values of the variables in s

 [[nodiscard]] std::vector< int > unpack( const state_type & s ) const {
  std::vector< int > x( p_task->num_vars() );
  for( std::size_t v = 0 ; v < x.size() ; ++v )
   x[ v ] = value( s , int( v ) );
  return( x );
  }

 /// writes into x the values of the variables in s

 void unpack( const state_type & s , std::vector< int > & x ) const {
  x.resize( p_task->num_vars() );
  for( std::size_t v = 0 ; v < x.size() ; ++v )
   x[ v ] = value( s , int( v ) );
  }

 /// the state of the values x, one per variable

 [[nodiscard]] state_type pack( const std::vector< int > & x ) const {
  state_type s{};
  for( std::size_t v = 0 ; v < x.size() ; ++v )
   s[ v_word[ v ] ] |= std::uint64_t( x[ v ] ) << v_shift[ v ];
  return( s );
  }

/*------------------------- METHODS OF THE DOMAIN --------------------------*/

 [[nodiscard]] state_type initial_state( void ) const noexcept {
  return( f_start );
  }

 /// the canonical state of the orbit of s, s if the symmetries are off
 /// [see PlanningBase::canonical()]

 [[nodiscard]] state_type canonical( const state_type & s ) const {
  if( ! p_sym )
   return( s );
  thread_local std::vector< int > x;
  unpack( s , x );
  PlanningBase::canonical( x );
  return( pack( x ) );
  }

 [[nodiscard]] bool is_goal( const state_type & s ) const noexcept {
  for( const auto & g : p_task->goal )
   if( value( s , g.var ) != g.val )
    return( false );
  return( true );
  }

 [[nodiscard]] std::uint64_t hash( const state_type & s ) const noexcept {
  std::uint64_t h = ADS::splitmix64( s[ 0 ] );
  for( std::size_t i = 1 ; i < W ; ++i )
   h = ADS::splitmix64( h ^ s[ i ] );
  return( h );
  }

 /// the heuristic of the options, 0 on a dead end
 /** A dead end (a state that the heuristic proves to reach no goal) is
  * never generated as a successor, and only the initial state can be one:
  * its value 0 is admissible, and since the successors of a dead end are
  * dead ends too for each heuristic that finds them (the facts reachable
  * in the relaxation, or the abstract states reachable in the projection,
  * of a successor are among those of its parent), the search expands it
  * alone and ends without a goal. Keeping the value finite keeps f within
  * the range of the bucket queues. */

 [[nodiscard]] int heuristic( const state_type & s ) const {
  const int h = heuristic_or_dead( s );
  return( h == dead_end ? 0 : h );
  }

 /// the heuristic of the options, dead_end on a dead end

 [[nodiscard]] int heuristic_or_dead( const state_type & s ) const {
  thread_local std::vector< int > x;
  x.resize( p_task->num_vars() );
  for( std::size_t v = 0 ; v < x.size() ; ++v )
   x[ v ] = value( s , int( v ) );
  return( evaluate( x ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// calls f( t , c , h( t ) ) for each successor t of s that is not a
 /// dead end

 template< class F >
 void for_each_successor( const state_type & s , int h , F && f ) const {
  for_each_successor( s , h , no_op , [ & ]( const state_type & t , int c ,
                                             int ht , std::uint8_t ) {
   f( t , c , ht );
   } );
  }

 /// calls f( t , c , h( t ) , op_t ) for each successor t of s that is not
 /// a dead end, except those of the inverses of the operator of code op

 template< class F >
 void for_each_successor( const state_type & s , int , std::uint8_t op ,
                          F && f ) const {
  for_each_successor_state( s , op , [ & ]( const state_type & t , int c ,
                                            std::uint8_t ot ) {
   const int ht = heuristic_or_dead( t );
   if( ht != dead_end )
    f( t , c , ht , ot );
   } );
  }

 /// calls f( t , c ) for each successor t of s, without its heuristic,
 /// dead ends included [see DeferredDomain]

 template< class F >
 void for_each_successor_state( const state_type & s , F && f ) const {
  for_each_successor_state( s , no_op , [ & ]( const state_type & t , int c ,
                                               std::uint8_t ) {
   f( t , c );
   } );
  }

 /// calls f( t , c , op_t ) for each successor t of s, without its
 /// heuristic, except those of the inverses of the operator of code op
 /// [see DeferredOperatorDomain]; all of them, the stubborn sets being
 /// applied by the searches [see PruningDomain]

 template< class F >
 void for_each_successor_state( const state_type & s , std::uint8_t op ,
                                F && f ) const {
  const auto get = [ & ]( int v ) { return( value( s , v ) ); };
  auto each = [ & ]( std::uint32_t o ) { successor( s , op , o , f ); };
  visit( 0 , get , each );
  }

 /// calls f( t , c , op_t ) for the successor t of s by each operator of
 /// ops, applicable in s, except those of the inverses of the operator of
 /// code op [see PruningDomain]

 template< class F >
 void for_each_successor_of( const state_type & s , std::uint8_t op ,
                             std::span< const std::uint32_t > ops ,
                             F && f ) const {
  for( const std::uint32_t o : ops )
   successor( s , op , o , f );
  }

 /// appends to ops the operators applicable in s, in the order of the
 /// successor generator [see PruningDomain]

 void applicable_operators( const state_type & s ,
                            std::vector< std::uint32_t > & ops ) const {
  const auto get = [ & ]( int v ) { return( value( s , v ) ); };
  auto each = [ & ]( std::uint32_t o ) { ops.push_back( o ); };
  visit( 0 , get , each );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the state reached from s by the operator o, applicable in s

 [[nodiscard]] state_type apply( const state_type & s , std::uint32_t o )
  const noexcept {
  state_type t = s;
  for( auto k = v_eff_first[ o ] ; k < v_eff_first[ o + 1 ] ; ++k ) {
   const auto v = v_eff_var[ k ];
   auto & w = t[ v_word[ v ] ];
   w = ( w & ~( v_mask[ v ] << v_shift[ v ] ) ) |
       ( v_eff_post[ k ] << v_shift[ v ] );
   }
  return( t );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the names of the operators of a cheapest plan along the states of
 /// path, which must be a path of the Domain

 [[nodiscard]] std::vector< std::string > plan(
                                 const std::vector< state_type > & path ) const
 {
  // the cheapest operator from s whose state, made canonical if canon,
  // is t; -1 if none
  const auto step = [ & ]( const state_type & s , const state_type & t ,
                           bool canon ) {
   long best = -1;
   const auto get = [ & ]( int v ) { return( value( s , v ) ); };
   auto each = [ & ]( std::uint32_t o ) {
    const state_type u = canon ? canonical( apply( s , o ) ) : apply( s , o );
    if( ( u == t ) &&
        ( ( best < 0 ) || ( v_cost[ o ] < v_cost[ std::size_t( best ) ] ) ) )
     best = long( o );
    };
   visit( 0 , get , each );
   if( best < 0 )
    throw( std::invalid_argument( "Planning::plan: not a path" ) );
   return( std::uint32_t( best ) );
   };
  std::vector< std::string > p;
  if( ! p_sym ) {
   for( std::size_t i = 1 ; i < path.size() ; ++i )
    p.push_back( p_task->ops[ step( path[ i - 1 ] , path[ i ] ,
                                    false ) ].name );
   return( p );
   }
  // the trace-forward [see Domshlak et al., ICAPS 2012]: r is the real
  // state, and pi maps it onto the canonical path[ i ]
  if( path.empty() )
   return( p );
  std::vector< int > r = unpack( f_init );
  PlanningSymmetry pi = identity();
  {
   std::vector< int > c = r;
   PlanningBase::canonical( c , & pi );
   if( pack( c ) != path[ 0 ] )
    throw( std::invalid_argument( "Planning::plan: not a path" ) );
   }
  for( std::size_t i = 1 ; i < path.size() ; ++i ) {
   const std::uint32_t o = step( path[ i - 1 ] , path[ i ] , true );
   std::vector< int > t = unpack( apply( path[ i - 1 ] , o ) );
   PlanningSymmetry rho = identity();
   std::vector< int > c = t;
   PlanningBase::canonical( c , & rho );
   const std::vector< int > next = image( invert( pi ) , t );
   p.push_back( p_task->ops[ step( pack( r ) , pack( next ) ,
                                   false ) ].name );
   pi = compose( rho , pi );
   r = next;
   }
  return( p );
  }

/*---------------------- FEATURES FOR ZOBRIST HASHING ----------------------*/
 /// calls f( i ) for the fact i of each variable in s

 template< class F >
 void for_each_feature( const state_type & s , F && f ) const {
  for( std::size_t v = 0 ; v < v_word.size() ; ++v )
   f( std::size_t( p_strips->offset[ v ] + value( s , int( v ) ) ) );
  }

 /// calls f( i ) for each fact i that holds in exactly one of s and t

 template< class F >
 void for_each_feature_change( const state_type & s , const state_type & t ,
                               F && f ) const {
  for( std::size_t w = 0 ; w < f_words ; ++w ) {
   const std::uint64_t d = s[ w ] ^ t[ w ];
   if( ! d )
    continue;
   for( int v : v_word_vars[ w ] )
    if( ( d >> v_shift[ std::size_t( v ) ] ) & v_mask[ std::size_t( v ) ] ) {
     const int o = p_strips->offset[ std::size_t( v ) ];
     f( std::size_t( o + value( s , v ) ) );
     f( std::size_t( o + value( t , v ) ) );
     }
   }
  }

/*------------------------------ OTHER HASHES ------------------------------*/
 /// the perfect hash: the packed state, when it is one word

 [[nodiscard]] std::uint64_t perfect_hash( const state_type & s ) const
  noexcept requires( W == 1 ) {
  return( s[ 0 ] );
  }

/*------------------------------ ABSTRACTIONS ------------------------------*/
 /// the nblock of s: its index in the projection onto nblock_vars()

 [[nodiscard]] std::size_t nblock( const state_type & s ) const {
  const NBlocks & x = nblocks();
  std::size_t b = 0;
  for( std::size_t k = 0 ; k < x.vars.size() ; ++k )
   b += std::size_t( value( s , x.vars[ k ] ) ) * x.mult[ k ];
  return( b );
  }

 /// the abstract state of AHDA*: the nblock

 [[nodiscard]] std::uint64_t abstract_state( const state_type & s ) const
 {
  return( nblock( s ) );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 /// calls f( t , c , op_t ) for the successor t of s by the operator o,
 /// canonical if the symmetries are on, unless o is an inverse of the
 /// operator of code op

 template< class F >
 void successor( const state_type & s , std::uint8_t op , std::uint32_t o ,
                 F & f ) const {
  if( undoes( op , o ) )
   return;
  if( ! p_sym ) {
   f( apply( s , o ) , v_cost[ o ] , v_code[ o ] );
   return;
   }
  // the inverses of o lead back to s only if the successor is canonical
  const state_type t = apply( s , o );
  const state_type c = canonical( t );
  f( c , v_cost[ o ] , c == t ? v_code[ o ] : std::uint8_t( no_op ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 state_type f_init;                               ///< the initial state
 state_type f_start;                              ///< its canonical one

 };  // end( class( Planning ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Planning */

/*--------------------------------------------------------------------------*/
/*---------------------------- End File Planning.h -------------------------*/
/*--------------------------------------------------------------------------*/
