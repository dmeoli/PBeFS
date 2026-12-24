/*--------------------------------------------------------------------------*/
/*--------------------------- File HDAStarMPI.h ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class template HDAStarMPI, Hash Distributed A* on a
 * distributed-memory machine, with one MPI process per worker.
 *
 * The search is HDA* [see HDAStar.h] on the process \f$ i \f$ of
 * \f$ p \f$, with the notation of the page "Best-first search and A*" of the
 * documentation; a node records the state of its parent instead of a
 * pointer, since the parent may be stored by another process (or only its
 * operator, on a ReversibleDomain), and
 * \f$ z \f$ is the incumbent known to the process:
 *
 * \code{.unparsed}
 *  1  procedure HDA*-MPI(s₀) on the process i
 *  2     z ← ∞;  if owner(s₀) = i then INSERT(s₀, 0, nil)
 *  3     loop
 *  4        for each message m received do
 *  5           if m is a batch of nodes then INSERT each of them
 *  6           else if m is an incumbent z' then z ← min(z, z')
 *  7           else if m is a stop then stop expanding
 *  8        if OPEN_i has a node of f < z then
 *  9           expand it as at lines 7 to 15 of HDA*, a goal that lowers z
 *                 sending z to all the other processes
 * 10        else send all the outboxes
 * 11        if OPEN_i has no node of f < z and the mailbox detects the end
 * 12           then break
 * 13     the process of the least goal broadcasts it, and the path is rebuilt
 *           from it, each state broadcast with its parent by its owner
 * 14     the sends in progress complete
 * \endcode
 *
 * The nodes and the incumbents travel through the mailbox of the processes
 * of ADS, packed in batches of batch messages and sent with non-blocking
 * sends, and the end is detected by the four-counter method of Mattern,
 * which by line 11 a process joins only when it has no node of
 * \f$ f < z \f$ and nothing to send. A process that reaches the node limit
 * (or the time limit, or whose stop flag is set) stops the mailbox of all
 * the processes (line 7), after which they only wait for the end. The
 * path is
 * rebuilt by asking the owner of each state for its parent (line 13), which
 * is why the distribution has to be deterministic. The weight, the
 * duplicate dropping and the anytime search change lines 8 and 9 as in
 * HDAStar [see HDAStar.h]; with duplicate dropping, the heuristic of the
 * parent, which the test of Weight::improves() needs, is computed again from
 * its state, which the node carries or its operator gives.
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

#ifndef __PBeFS_HDAStarMPI
 #define __PBeFS_HDAStarMPI
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <array>

#include <stdexcept>

#include <type_traits>

#include <variant>

#include <vector>

#include <mpi.h>

#include "ADS/Portable.h"

#include "PBeFS/astar/HDAStar.h"

#include "PBeFS/core/SearchUtils.h"

#include "ADS/distributed/MPIMailbox.h"

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*---------------------------- CLASS HDAStarMPI ----------------------------*/
/*--------------------------------------------------------------------------*/
/// Hash Distributed A* with one MPI process per worker
/** The original HDA* of Kishimoto, Fukunaga and Botea (AIJ 2013): each
 * process owns the states that Dist assigns to it, keeps their nodes in its
 * own memory, and sends the nodes it generates for the other processes in
 * batches with non-blocking sends, checking for incoming batches between
 * two expansions. State and Cost have to be trivially copyable, since the
 * nodes travel as bytes, and Dist deterministic, since the path is rebuilt
 * by asking the owner of each state for its parent.
 *
 * A node records the state of its parent instead of a pointer, and on a
 * ReversibleDomain only the operator that generated it, whose predecessor
 * is the parent: a node and a message of the 15-puzzle then take 24 bytes
 * instead of 32. The successors that a process keeps are inserted after
 * it has generated them all, their slots prefetched. A process
 * that improves the incumbent sends its cost to all the others. The end is
 * detected with the four-counter method of Mattern by the mailbox of ADS, a
 * process joining a wave only when it has no node with f below the
 * incumbent and no batch to send. If a process reaches the node limit (or
 * the time limit, or its stop flag is set), it tells the others, and all
 * of them stop expanding and only drain the messages until the end is
 * detected.
 *
 * MPI must be initialized by the caller, with at least MPI_THREAD_FUNNELED
 * if the Domain uses threads; all the processes of the communicator call
 * solve(), and all of them get the same Solution. */

template< Domain D , class Dist = StateHashDistribution< D > >
class HDAStarMPI {

 static_assert( std::is_trivially_copyable_v< state_t< D > > ,
                "HDAStarMPI: the states have to be trivially copyable" );
 static_assert( ! requires { requires Dist::per_worker; } ,
                "HDAStarMPI: the distribution has to be deterministic" );

/*------------------------ PUBLIC PART OF THE CLASS ------------------------*/

 public:

/*------------------------------ PUBLIC TYPES ------------------------------*/

 using State = state_t< D >;                       ///< the state type
 using Cost = cost_t< D >;                         ///< the cost type
 using SolutionT = Solution< State , Cost >;       ///< the solution type

/*------------------------------ CONSTRUCTOR -------------------------------*/

 /// constructor, taking the Domain, the distribution and the communicator

 HDAStarMPI( const D & domain , const Dist & dist ,
             const ParallelOptions & options = {} ,
             MPI_Comm comm = MPI_COMM_WORLD )
  : f_domain( domain ) , f_dist( dist ) , f_options( options ) ,
    f_comm( comm ) , f_w( domain , options ) {
  f_options.normalize();
  }

/*------------------------- OTHER INITIALIZATIONS --------------------------*/
 /// sets the flag, nullptr for none, read with the time limit: once
 /// another thread of this process sets it, the search ends on every
 /// process with Status::time_limit [see SearchOptions::time_limit]; the
 /// flag must outlive the searches

 void set_stop( const std::atomic< bool > * stop ) noexcept {
  f_stop = stop;
  }

/*-------------------------------- SOLVING ---------------------------------*/
 /// searches the Domain, returning the Solution (on every process)

 [[nodiscard]] SolutionT solve( void ) const
 {
  Stopwatch clock;
  Process w( *this , clock );
  if( f_w.unit() )               // the weight 1 known at compile time
   w.run( UnitWeight< Cost >( f_w.tolerance() ) );
  else
   w.run( f_w );
  SolutionT sol;
  w.gather( sol );
  sol.stats.seconds = clock.seconds();
  return( sol );
  }

/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/

 private:

 // the state of the parent of a node, owned by another process maybe
 struct ParentState {
  State parent;
  bool has_parent;
  };

 // nothing on a ReversibleDomain, whose operator gives the parent
 struct NoParentState {
  };

 // the parent of a node, by its state or by the operator of the node
 using ParentOf = std::conditional_t< ReversibleDomain< D > , NoParentState ,
                                      ParentState >;

 // a node
 struct MNode {
  State state;
  Cost g;
  Cost h;
  ADS_NO_UNIQUE_ADDRESS ParentOf p;                // its parent
  bool closed;
  bool expanded;
  ADS_NO_UNIQUE_ADDRESS OperatorOf< D > o;
  std::uint32_t key;                                // the key of state
  };

 // a node traveling to its owner
 struct Msg {
  State s;
  Cost g;
  Cost h;
  ADS_NO_UNIQUE_ADDRESS ParentOf p;                // its parent
  ADS_NO_UNIQUE_ADDRESS OperatorOf< D > o;
  std::uint32_t key;                                // the key of s
  };

 // the parent of the node of the state s, reached by the operator o from
 // the parent p
 static ParentOf parent_of( const State & s , const OperatorOf< D > & o ,
                            const State & parent ) noexcept {
  if constexpr( ReversibleDomain< D > ) {
   static_cast< void >( s );
   static_cast< void >( o );
   static_cast< void >( parent );
   return( ParentOf{} );
   }
  else
   return( ParentOf{ parent , true } );
  }

 // whether the node of s, of operator o and parent p, has a parent
 static bool has_parent_state( const ParentOf & p ,
                               const OperatorOf< D > & o ) noexcept {
  if constexpr( ReversibleDomain< D > ) {
   static_cast< void >( p );
   return( o.op != no_op );
   }
  else {
   static_cast< void >( o );
   return( p.has_parent );
   }
  }

 // the state of the parent of the node of s, of operator o and parent p
 State parent_state( const State & s , const ParentOf & p ,
                     const OperatorOf< D > & o ) const {
  if constexpr( ReversibleDomain< D > ) {
   static_cast< void >( p );
   return( f_domain.predecessor( s , o.op ) );
   }
  else {
   static_cast< void >( s );
   static_cast< void >( o );
   return( p.parent );
   }
  }

 // a cost of a goal, sent to every process
 struct Incumbent {
  Cost c;
  };

 // the messages: the nodes and the incumbents
 using Mail = std::variant< Msg , Incumbent >;

 // the OPEN list: buckets for integer costs, the heap otherwise
 using Open_t = std::conditional_t< std::is_integral_v< Cost > ,
                                    BucketOpenList< MNode > ,
                                    HeapOpenList< MNode > >;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 // the search on one process

 struct Process {

  Process( const HDAStarMPI & a , const Stopwatch & clock )
   : f_a( a ) , f_comm( a.f_comm ) ,
     f_mail( a.f_comm , a.f_options.batch ) , f_dist( a.f_dist ) ,
     f_clock( clock ) , f_budget( a.f_options , a.f_stop , clock ) {
   MPI_Comm_rank( f_comm , & f_rank );
   int np;
   MPI_Comm_size( f_comm , & np );
   f_p = unsigned( np );
   }

  // the main loop
  template< class W >
  void run( const W & w ) {
   const State s0 = f_a.f_domain.initial_state();
   f_h0 = Cost( f_a.f_domain.heuristic( s0 ) );
   if( f_dist.owner( s0 , f_p ) == unsigned( f_rank ) )
    insert( w , Msg{ s0 , Cost( 0 ) , f_h0 , ParentOf{} , no_op ,
                 distribution_key< D >( f_dist , s0 ) } ,
            f_a.f_domain.hash( s0 ) );

   unsigned since_flush = 0;
   for( ;; ) {
    receive( w );
    if( MNode * n = next( w ) ) {
     expand( w , n );
     if( ++since_flush >= f_a.f_options.flush_period ) {
      since_flush = 0;
      f_mail.flush();
      }
     if( ! f_mail.stopped() && f_budget.exhausted( f_pool.size() ) ) {
      f_limit_hit = true;
      f_mail.stop();
      }
     continue;
     }
    if( f_mail.quiescent() )      // nothing to expand nor to send
     break;
    }
   }

  // the best node of OPEN with f' < incumbent (any node, if anytime) not
  // pruned, not removed; nullptr if none
  template< class W >
  MNode * next_peek( const W & w ) {
   if( f_mail.stopped() )
    return( nullptr );
   while( ! f_open.empty() ) {
    const OpenEntry< MNode > e = f_open.top();
    if( e.node->closed || ( e.node->g != e.g ) ) {
     f_open.pop();
     continue;
     }
    if( ! w.live( w.key( e.g , e.node->h ) , f_incumbent ) )
     return( nullptr );
    if( ! w.unit() && w.prunes( e.g , e.node->h , f_incumbent ) ) {
     f_open.pop();
     continue;
     }
    return( e.node );
    }
   return( nullptr );
   }

  // the best node of OPEN with f < incumbent, removed; nullptr if none
  template< class W >
  MNode * next( const W & w ) {
   MNode * n = next_peek( w );
   if( n )
    f_open.pop();
   return( n );
   }

  // expands n, or records it as the incumbent if it is a goal
  template< class W >
  void expand( const W & w , MNode * n ) {
   n->closed = true;
   ++f_st.expanded;
   if( n->expanded )
    ++f_st.reexpanded;
   n->expanded = true;

   if( f_a.f_domain.is_goal( n->state ) ) {
    if( n->g < f_incumbent ) {
     f_incumbent = n->g;
     f_goal = n;
     if( f_a.f_w.anytime() )
      v_impr.push_back( { double( n->g ) , f_clock.seconds() ,
                          double( f_st.expanded ) } );
     for( unsigned q = 0 ; q < f_p ; ++q )
      if( q != unsigned( f_rank ) )
       f_mail.send( q , Mail( Incumbent{ n->g } ) );
     f_mail.flush();
     }
    return;
    }

   const auto owner = successor_owners< D >( f_dist , n->state , n->key ,
                                             f_p );
   for_each_child( f_a.f_domain , n->state , n->h , n->o.op ,
                   [ & ]( const State & t , Cost c , Cost ht ,
                          std::uint8_t ot ) {
    ++f_st.generated;
    const Cost g = n->g + c;
    if( w.prunes( g , ht , f_incumbent ) )
     return;
    const auto [ dst , key ] = owner( t );
    const Msg m{ t , g , ht , parent_of( t , ot , n->state ) , ot , key };
    if( dst == unsigned( f_rank ) ) {
     const std::uint64_t hk = f_a.f_domain.hash( t );
     f_table.prefetch( hk );
     v_local.push_back( m );
     v_lhash.push_back( hk );
     return;
     }
    f_mail.send( dst , Mail( m ) );
    ++f_st.sent;
    } );
   // the successors kept, whose slots are now prefetched
   for( std::size_t k = 0 ; k < v_local.size() ; ++k )
    insert( w , v_local[ k ] , v_lhash[ k ] );
   v_local.clear();
   v_lhash.clear();
   }

  // adds the node of m, whose state has hash h, to OPEN, unless it is a
  // duplicate
  template< class W >
  void insert( const W & w , const Msg & m , std::uint64_t h ) {
   if( f_mail.stopped() || w.prunes( m.g , m.h , f_incumbent ) )
    return;
   auto [ x , fresh ] = f_table.find_or_insert( m.s , h , [ & ] {
    MNode * y = f_pool.allocate();
    *y = MNode{ m.s , m.g , m.h , m.p , false , false , m.o , m.key };
    return( y );
    } );
   if( fresh )
    f_open.push( x , m.g , w.key( m.g , m.h ) );
   else
    if( w.improves( x->g , m.g , x->closed , [ & ] {
                     return( Cost( f_a.f_domain.heuristic(
                                    f_a.parent_state( m.s , m.p , m.o ) ) ) );
                     } , m.h ) ) {
     x->g = m.g;
     x->p = m.p;
     x->o = m.o;
     x->closed = false;
     f_open.push( x , m.g , w.key( m.g , m.h ) );
     }
    else
     ++f_st.duplicates;
   }

  // receives and processes all the messages that have arrived, the nodes
  // of a batch hashed and prefetched first
  template< class W >
  void receive( const W & w ) {
   v_msg.clear();
   f_mail.poll( [ & ]( const Mail & x ) {
    if( const Msg * m = std::get_if< Msg >( & x ) )
     v_msg.push_back( *m );
    else
     f_incumbent = std::min( f_incumbent , std::get< Incumbent >( x ).c );
    } );
   const std::size_t k = v_msg.size();
   v_hash.resize( k );
   for( std::size_t i = 0 ; i < k ; ++i ) {
    v_hash[ i ] = f_a.f_domain.hash( v_msg[ i ].s );
    f_table.prefetch( v_hash[ i ] );
    }
   for( std::size_t i = 0 ; i < k ; ++i )
    insert( w , v_msg[ i ] , v_hash[ i ] );
   }

  // fills the Solution on every process: counters, status, path
  void gather( SolutionT & sol ) {
   SearchStats & st = sol.stats;
   unsigned long long mine[ 7 ] = { f_st.expanded , f_st.reexpanded ,
                                    f_st.generated , f_st.duplicates ,
                                    f_st.sent , f_mail.batches() ,
                                    f_pool.size() };
   std::vector< unsigned long long > all( 7 * std::size_t( f_p ) );
   MPI_Allgather( mine , 7 , MPI_UNSIGNED_LONG_LONG , all.data() , 7 ,
                  MPI_UNSIGNED_LONG_LONG , f_comm );
   for( unsigned q = 0 ; q < f_p ; ++q ) {
    const auto * x = all.data() + 7 * std::size_t( q );
    st.expanded += x[ 0 ];
    st.reexpanded += x[ 1 ];
    st.generated += x[ 2 ];
    st.duplicates += x[ 3 ];
    st.sent += x[ 4 ];
    st.messages += x[ 5 ];
    st.stored += x[ 6 ];
    st.expanded_by.push_back( x[ 0 ] );
    st.stored_by.push_back( x[ 6 ] );
    }
   st.sent_bytes = st.sent * sizeof( Msg );

   // the incumbents of all the processes, by time, those that lower it
   const int mine_impr = int( v_impr.size() );
   std::vector< int > count( f_p ) , disp( f_p );
   MPI_Allgather( & mine_impr , 1 , MPI_INT , count.data() , 1 , MPI_INT ,
                  f_comm );
   int total = 0;
   for( unsigned q = 0 ; q < f_p ; ++q ) {
    disp[ q ] = 3 * total;
    total += count[ q ];
    count[ q ] *= 3;
    }
   std::vector< double > impr( 3 * std::size_t( total ) );
   MPI_Allgatherv( v_impr.empty() ? nullptr : v_impr.front().data() ,
                   3 * mine_impr , MPI_DOUBLE , impr.data() ,
                   count.data() , disp.data() , MPI_DOUBLE , f_comm );
   std::vector< std::array< double , 3 > > by_time(
    static_cast< std::size_t >( total ) );
   for( std::size_t i = 0 ; i < by_time.size() ; ++i )
    by_time[ i ] = { impr[ 3 * i + 1 ] , impr[ 3 * i ] , impr[ 3 * i + 2 ] };
   std::sort( by_time.begin() , by_time.end() );
   for( const auto & [ s , c , e ] : by_time )
    if( sol.improvements.empty() ||
        ( Cost( c ) < sol.improvements.back().cost ) )
     sol.improvements.push_back( { Cost( c ) , f_h0 , std::uint64_t( e ) ,
                                   s } );

   // 1 for the node limit, 2 for the time or the flag, which wins
   int limit = f_limit_hit
               ? ( f_budget.status() == Status::time_limit ? 2 : 1 ) : 0;
   int any_limit = 0;
   MPI_Allreduce( & limit , & any_limit , 1 , MPI_INT , MPI_MAX , f_comm );
   if( any_limit ) {
    sol.status = any_limit == 2 ? Status::time_limit : Status::node_limit;
    if( ! f_a.f_w.anytime() )
     return;
    }

   struct { double c; int r; } best{ f_goal ? double( f_goal->g )
                                            : infinite_cost< double >() ,
                                     f_rank } , win{};
   MPI_Allreduce( & best , & win , 1 , MPI_DOUBLE_INT , MPI_MINLOC ,
                  f_comm );
   if( win.c == infinite_cost< double >() )
    return;                                    // no goal: unsolvable

   // the path, from the goal back to the root, one owner at a time
   struct Step {
    State s;
    Cost g;
    ParentOf p;
    OperatorOf< D > o;
    } step{};
   if( f_rank == win.r )
    step = Step{ f_goal->state , f_goal->g , f_goal->p , f_goal->o };
   MPI_Bcast( & step , int( sizeof( Step ) ) , MPI_BYTE , win.r , f_comm );
   if( any_limit )
    sol.bound = f_h0;
   else {
    sol.status = Status::solved;
    sol.bound = f_a.f_w.proven( step.g );
    }
   sol.cost = step.g;
   std::vector< State > path{ step.s };
   while( has_parent_state( step.p , step.o ) ) {
    const State s = f_a.parent_state( step.s , step.p , step.o );
    const int owner = int( f_dist.owner( s , f_p ) );
    if( f_rank == owner ) {
     const MNode * x = f_table.find( s , f_a.f_domain.hash( s ) );
     if( ! x )
      throw( std::logic_error( "HDAStarMPI::solve: lost node" ) );
     step = Step{ x->state , x->g , x->p , x->o };
     }
    MPI_Bcast( & step , int( sizeof( Step ) ) , MPI_BYTE , owner , f_comm );
    path.push_back( step.s );
    }
   sol.path.assign( path.rbegin() , path.rend() );
   sol.cost = std::min( sol.cost , Cost( path_cost( f_a.f_domain ,
                                                    sol.path ) ) );
   settle_improvements( sol );
   }

  const HDAStarMPI & f_a;                       // the search
  MPI_Comm f_comm;                              // the communicator
  ADS::MPIMailbox< Mail > f_mail;               // its messages
  int f_rank;                                   // this process
  unsigned f_p;                                 // the number of processes
  Dist f_dist;                                  // the distribution
  NodePool< MNode > f_pool;                     // its nodes
  // its CLOSED list, sized for the expected nodes of a process, if any
  NodeTable< MNode > f_table{
   f_a.f_options.expected_nodes
   ? NodeTable< MNode >::slots_for( f_a.f_options.expected_nodes )
   : 1024 };
  Open_t f_open;                                // its OPEN list
  std::vector< Msg > v_msg;                     // the nodes received
  std::vector< std::uint64_t > v_hash;          // their hashes
  std::vector< Msg > v_local;         // the successors kept by the process
  std::vector< std::uint64_t > v_lhash;        // the hashes of v_local
  Cost f_incumbent = infinite_cost< Cost >();   // the best cost known
  MNode * f_goal = nullptr;                     // its best goal
  bool f_limit_hit = false;                     // it hit a limit
  SearchStats f_st;                             // its counters
  const Stopwatch & f_clock;                    // started at the start
  detail::SearchBudget f_budget;                // its limits
  Cost f_h0{};                                  // the h of the root
  std::vector< std::array< double , 3 > > v_impr;  // its incumbents: cost,
                                                   // time, expansions
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 const D & f_domain;                                   ///< the Domain
 const Dist & f_dist;                    ///< the work distribution
 ParallelOptions f_options;                            ///< the options
 MPI_Comm f_comm;                                      ///< the processes
 Weight< Cost > f_w;                                   ///< the weight
 const std::atomic< bool > * f_stop = nullptr;         ///< the stop, if any

 };  // end( class( HDAStarMPI ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_HDAStarMPI */

/*--------------------------------------------------------------------------*/
/*------------------------- End File HDAStarMPI.h --------------------------*/
/*--------------------------------------------------------------------------*/
