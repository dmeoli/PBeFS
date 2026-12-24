/*--------------------------------------------------------------------------*/
/*--------------------------- File planning.cpp ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * The cases of the tester of PBeFS [see test.cpp] for classical planning:
 * the reader of the SAS+ tasks, their heuristics and the searches on the
 * tasks of IPC of data/planning.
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

#include "test.h"

#include "PBeFS/astar/DeadEndStore.h"

/*--------------------------------------------------------------------------*/
/*--------------------------------- CASES ----------------------------------*/
/*--------------------------------------------------------------------------*/
// a task in the format output.sas, from its lines

static SASTask sas( std::initializer_list< const char * > lines )
{
 std::ostringstream os;
 for( const char * l : lines )
  os << l << '\n';
 std::istringstream is( os.str() );
 return( SASTask::read( is ) );
 }

// the header of a task with one variable of three values and metric m

static std::vector< const char * > sas_head( const char * m )
{
 return( std::vector< const char * >{
          "begin_version" , "3" , "end_version" , "begin_metric" , m ,
          "end_metric" , "1" , "begin_variable" , "x" , "-1" , "3" , "a" ,
          "b" , "c" , "end_variable" , "0" , "begin_state" , "0" ,
          "end_state" , "begin_goal" , "1" , "0 2" , "end_goal" } );
 }

// the task of sas_head( m ) and the lines of rest

static SASTask sas_with( const char * m ,
                         std::initializer_list< const char * > rest )
{
 std::ostringstream os;
 for( const char * l : sas_head( m ) )
  os << l << '\n';
 for( const char * l : rest )
  os << l << '\n';
 std::istringstream is( os.str() );
 return( SASTask::read( is ) );
 }

// true if reading the task of sas_head( m ) and rest throws

static bool sas_refused( const char * m ,
                         std::initializer_list< const char * > rest )
{
 try {
  ( void ) sas_with( m , rest );
  }
 catch( std::invalid_argument & ) {
  return( true );
  }
 return( false );
 }
// the symmetry of the task t that swaps the objects a and b in the names
// of the values, if the variables and the values so renamed are those of
// the task; else one that is not a symmetry (all the variables onto 0)

static PlanningSymmetry rename_symmetry( const SASTask & t ,
                                         const std::string & a ,
                                         const std::string & b )
{
 const auto swap = [ & ]( std::string s ) {
  std::string r;
  for( std::size_t i = 0 ; i < s.size() ; ) {
   bool done = false;
   for( const auto & [ x , y ] : { std::pair{ a , b } , std::pair{ b , a } } )
    if( ( s.compare( i , x.size() , x ) == 0 ) &&
        ( ( i + x.size() == s.size() ) ||
          ( s[ i + x.size() ] == ',' ) || ( s[ i + x.size() ] == ')' ) ) ) {
     r += y;
     i += x.size();
     done = true;
     break;
     }
   if( ! done )
    r += s[ i++ ];
   }
  return( r );
  };
 const std::size_t n = t.num_vars();
 PlanningSymmetry g;
 g.var.assign( n , 0 );
 g.val.resize( n );
 for( std::size_t v = 0 ; v < n ; ++v ) {
  std::vector< std::string > names;
  for( const auto & x : t.values[ v ] )
   names.push_back( swap( x ) );
  for( std::size_t w = 0 ; w < n ; ++w ) {
   std::vector< int > m;
   for( const auto & x : names ) {
    const auto it = std::find( t.values[ w ].begin() , t.values[ w ].end() ,
                               x );
    if( it == t.values[ w ].end() )
     break;
    m.push_back( int( it - t.values[ w ].begin() ) );
    }
   if( ( m.size() == names.size() ) &&
       ( names.size() == t.values[ w ].size() ) ) {
    g.var[ v ] = int( w );
    g.val[ v ] = m;
    break;
    }
   }
  if( g.val[ v ].empty() ) {
   g.var.assign( n , 0 );
   return( g );
   }
  }
 return( g );
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the reader, the heuristics and the sequential searches on the planning
// tasks, against their optimal costs

void test_planning( const std::string & data )
{
 SearchOptions gen;                       // the goal tested when generated
 gen.goal_at_generation = true;

 // the reader: the costs, the effects with no value before, the refusals
 const auto t3 = sas_with( "1" , {
  "3" ,
  "begin_operator" , "ab" , "0" , "1" , "0 0 0 1" , "5" , "end_operator" ,
  "begin_operator" , "bc" , "0" , "1" , "0 0 1 2" , "1" , "end_operator" ,
  "begin_operator" , "any-c" , "0" , "1" , "0 0 -1 2" , "7" ,
  "end_operator" , "0" } );
 check( ( t3.num_vars() == 1 ) && ( t3.ops.size() == 3 ) && t3.use_costs &&
        ( t3.ops[ 2 ].effects[ 0 ].pre == -1 ) , "a task with costs is read" );
 for( auto h : { PlanningHeuristic::blind , PlanningHeuristic::hmax ,
                 PlanningHeuristic::lmcut , PlanningHeuristic::pdb ,
                 PlanningHeuristic::mas , PlanningHeuristic::cegar ,
                 PlanningHeuristic::cegar_add } ) {
  PlanningOptions o;
  o.heuristic = h;
  const PlanningD d( t3 , o );
  check_plan( d , astar( d ) , 6 , "the costs 5 + 1 against 7" );
  }
 const auto u3 = sas_with( "0" , {
  "1" , "begin_operator" , "ab" , "0" , "1" , "0 0 0 1" , "5" ,
  "end_operator" , "0" } );
 check( ! u3.use_costs && ( u3.ops[ 0 ].cost == 1 ) ,
        "with no metric every operator costs 1" );
 {
  PlanningOptions o;
  o.heuristic = PlanningHeuristic::hmax;
  const PlanningD d( u3 , o );
  const auto sol = astar( d );
  check( ( d.heuristic_or_dead( d.initial_state() ) == dead_end ) &&
         ( d.heuristic( d.initial_state() ) == 0 ) &&
         ( sol.status == Status::unsolvable ) && ( sol.stats.expanded == 1 ) ,
         "a goal that no operator reaches is a dead end" );
  SASCartesianAbstraction::Limits l;
  const SASCartesianAbstraction c( u3 , l );
  const SASAdditiveCartesian a( u3 , l );
  check( ( c( u3.init ) == dead_end ) && ( a( u3.init ) == dead_end ) &&
         ( c.size() == 2 ) && ! c.exact_init() ,
         "the Cartesian abstractions find the dead end" );
  check( ( planning_heuristic( "cegar" ) == PlanningHeuristic::cegar ) &&
         ( planning_heuristic( "cegaradd" ) ==
           PlanningHeuristic::cegar_add ) ,
         "the names of the Cartesian abstractions" );
  }
 check( sas_refused( "1" , { "1" , "begin_operator" , "c" , "0" , "1" ,
                             "1 0 1 0 0 2" , "1" , "end_operator" , "0" } ) ,
        "a conditional effect is refused" );
 check( sas_refused( "1" , { "0" , "1" } ) , "an axiom is refused" );
 check( sas_refused( "1" , { "1" , "begin_operator" , "n" , "0" , "1" ,
                             "0 0 0 2" , "-1" , "end_operator" , "0" } ) ,
        "a negative cost is refused" );
 check( sas_refused( "1" , { "1" , "begin_operator" , "n" , "0" , "1" ,
                             "0 0 0 3" , "1" , "end_operator" , "0" } ) ,
        "a value out of range is refused" );
 check( sas_refused( "1" , { "1" , "begin_operator" , "w" , "0" , "2" ,
                             "0 0 0 1" , "0 0 0 2" , "1" , "end_operator" ,
                             "0" } ) &&
        ! sas_refused( "1" , { "1" , "begin_operator" , "w" , "0" , "1" ,
                               "0 0 0 1" , "1" , "end_operator" , "0" } ) ,
        "two effects on a variable are refused" );
 bool axiom_var = false , version = false;
 try {
  ( void ) sas( { "begin_version" , "3" , "end_version" , "begin_metric" ,
                  "0" , "end_metric" , "1" , "begin_variable" , "x" , "0" ,
                  "2" , "a" , "b" , "end_variable" } );
  }
 catch( std::invalid_argument & ) { axiom_var = true; }
 try {
  ( void ) sas( { "begin_version" , "2" , "end_version" } );
  }
 catch( std::invalid_argument & ) { version = true; }
 check( axiom_var && version ,
        "a derived variable and the version 2 are refused" );
 {
  // 65 binary variables need 2 words; the goal is reached by one operator
  SASTask big;
  for( int v = 0 ; v < 65 ; ++v ) {
   big.var_names.push_back( "v" + std::to_string( v ) );
   big.range.push_back( 2 );
   big.values.push_back( { "0" , "1" } );
   big.init.push_back( 0 );
   }
  big.goal = { { 64 , 1 } };
  big.ops.push_back( { "set" , {} , { { 64 , 0 , 1 } } , 1 } );
  bool too_big = false;
  try {
   ( void ) Planning< 1 >( big );
   }
  catch( std::invalid_argument & ) { too_big = true; }
  const Planning< 2 > d2( big );
  check( too_big && ( PlanningBase::words_for( big ) == 2 ) &&
         ( astar( d2 ).cost == 1 ) && ( d2.value( d2.initial_state() , 64 )
                                       == 0 ) ,
         "a state that does not fit in the words is refused" );
  }

 // the optimal costs with every admissible heuristic and the plans of the
 // inadmissible ones, but where A* expands more than a few thousand nodes
 // (thousands of evaluations of LM-cut or h^FF take minutes in the build
 // of the coverage, which is not optimized); the expansions of all the
 // pairs are in the logs of the comparisons with the reference codes
 const std::map< PlanningHeuristic , std::set< std::string > > heavy = {
  { PlanningHeuristic::blind , { "gripper-03.sas" , "gripper-04.sas" ,
    "blocks-7-0.sas" , "blocks-7-1.sas" , "blocks-7-2.sas" ,
    "driverlog-02.sas" , "driverlog-03.sas" , "logistics-4-0.sas" ,
    "logistics-4-1.sas" , "logistics-4-2.sas" , "logistics-5-0.sas" ,
    "logistics-5-1.sas" , "logistics-6-0.sas" , "logistics-6-1.sas" ,
    "logistics-6-2.sas" } } ,
  { PlanningHeuristic::hmax , { "gripper-03.sas" , "gripper-04.sas" ,
    "blocks-7-0.sas" , "blocks-7-1.sas" , "blocks-7-2.sas" ,
    "driverlog-02.sas" , "logistics-4-0.sas" , "logistics-4-1.sas" ,
    "logistics-4-2.sas" , "logistics-5-0.sas" , "logistics-5-1.sas" ,
    "logistics-6-0.sas" , "logistics-6-2.sas" } } ,
  { PlanningHeuristic::lmcut , { "gripper-03.sas" , "gripper-04.sas" ,
    "driverlog-02.sas" } } ,
  { PlanningHeuristic::pdb , { "gripper-04.sas" } } ,
  { PlanningHeuristic::mas , { "gripper-04.sas" } } ,
  { PlanningHeuristic::cegar , { "blocks-7-1.sas" , "driverlog-02.sas" ,
    "gripper-04.sas" , "logistics-5-0.sas" , "logistics-6-0.sas" ,
    "logistics-6-2.sas" } } ,
  { PlanningHeuristic::cegar_add , { "blocks-7-1.sas" , "blocks-7-2.sas" ,
    "driverlog-02.sas" , "gripper-04.sas" } } };
 const std::set< std::string > light_inadmissible = {
  "blocks-4-0.sas" , "blocks-5-1.sas" , "blocks-6-0.sas" , "gripper-01.sas" ,
  "driverlog-01.sas" , "driverlog-03.sas" , "logistics-5-2.sas" ,
  "logistics-6-1.sas" };
 const auto tasks = planning_tasks( data );
 check( tasks.size() == 28 , "the 28 planning tasks are listed" );
 for( const auto & [ name , opt ] : tasks ) {
  for( const auto & [ h , skip ] : heavy ) {
   // in a light run, the Cartesian abstractions only on the tasks light
   // for h^max as well
   const bool cartesian = ( h == PlanningHeuristic::cegar ) ||
                          ( h == PlanningHeuristic::cegar_add );
   if( skip.count( name ) || ( cartesian && light_run() &&
       heavy.at( PlanningHeuristic::hmax ).count( name ) ) )
    continue;
   const auto d = planning( data , name , h );
   check_plan( d , astar( d , OpenKind::automatic , gen ) , opt ,
               "A* " + name );
   }
  if( ! light_inadmissible.count( name ) )
   continue;
  // the inadmissible heuristics: a valid plan, not cheaper than the optimum
  for( auto h : { PlanningHeuristic::hadd , PlanningHeuristic::hff ,
                  PlanningHeuristic::goal_count } ) {
   const auto d = planning( data , name , h );
   const auto sol = astar( d );
   check( sol.solved() && ( sol.cost >= opt ) &&
          ( simulate( d.task() , d.plan( sol.path ) ) == sol.cost ) ,
          "A* with an inadmissible heuristic, " + name );
   }
  }

 // the expansions of A* with LM-cut, the same in two runs, and with the
 // OPEN list of ADS those of its order of the ties, with the goal tested at
 // the selection (the default) and at the generation
 for( const auto & [ name , exp , exp_gen ] :
      std::vector< std::tuple< std::string , std::size_t , std::size_t > >{
       { "blocks-6-2.sas" , 287 , 286 } , { "logistics-4-0.sas" , 77 , 76 } ,
       { "driverlog-03.sas" , 23 , 22 } ,
       { "gripper-01.sas" , 103 , 102 } } ) {
  const auto d = planning( data , name , PlanningHeuristic::lmcut );
  const std::size_t e = astar( d ).stats.expanded;
  const std::size_t eg = astar( d , OpenKind::automatic , gen ).stats.expanded;
  bool ok = ( e == astar( d ).stats.expanded ) &&
            ( eg == astar( d , OpenKind::automatic , gen ).stats.expanded ) &&
            ( eg <= e );
  #ifdef PBEFS_STRUCTURES_ADS
   ok = ok && ( e == exp ) && ( eg == exp_gen );
  #else
   ( void ) exp;
   ( void ) exp_gen;
  #endif
  check( ok , "the expansions of A* with LM-cut on " + name + " (" +
              std::to_string( e ) + " and " + std::to_string( eg ) + ")" );
  }

 // A* computes the heuristic of a state only when it is new: once per node
 // stored but the initial one, and fewer times than the states generated
 for( const std::string name : { "blocks-6-2.sas" , "logistics-4-0.sas" } ) {
  const auto r = astar( planning( data , name , PlanningHeuristic::lmcut ) );
  check( r.solved() && ( r.stats.evaluated + 1 == r.stats.stored ) &&
         ( r.stats.evaluated < r.stats.generated ) ,
         "A* evaluates only the new states on " + name );
  }

 // the lazy A*, with the f of the parent as the bound of a new state
 // (Planning has no cheap heuristic): the same cost, with no more
 // evaluations than A*
 SearchOptions lazy;
 lazy.lazy_heuristic = true;
 for( const std::string name : { "blocks-6-2.sas" , "logistics-4-0.sas" ,
                                  "driverlog-03.sas" , "gripper-01.sas" } ) {
  const auto d = planning( data , name , PlanningHeuristic::lmcut );
  const auto r = astar( d );
  const auto z = astar( d , OpenKind::automatic , lazy );
  check( z.solved() && ( z.cost == r.cost ) &&
         ( z.stats.evaluated <= r.stats.evaluated ) &&
         ( z.stats.evaluated < z.stats.stored ) ,
         "the lazy A* on " + name + " (" +
         std::to_string( z.stats.evaluated ) + " evaluations, A* " +
         std::to_string( r.stats.evaluated ) + ")" );
  check_plan( d , z , r.cost , "the lazy A* on " + name );
  }

 // the strong stubborn sets: with A* and LM-cut, the optimal cost on every
 // task light for LM-cut and fewer expansions in all, the pruning kept
 // throughout (on a task where the sets keep almost every operator, as in
 // blocks, only the order of the successors changes, and with it the ties
 // at the optimal f, so that a task may expand a few states more); with
 // the switch-off of the options, the optimal cost
 {
  std::uint64_t e_all = 0 , e_ss = 0;
  for( const auto & [ name , opt ] : tasks ) {
   if( heavy.at( PlanningHeuristic::lmcut ).count( name ) )
    continue;
   PlanningOptions so;
   so.stubborn_sets = true;
   so.stubborn_switch_off = false;
   const PlanningD ds( SASTask::read_file( data + "/planning/" + name ) ,
                       so );
   const auto r = astar( planning( data , name , PlanningHeuristic::lmcut ) );
   const auto z = astar( ds );
   check_plan( ds , z , opt , "A* with stubborn sets on " + name +
               " (A* " + std::to_string( r.stats.expanded ) +
               " expansions)" );
   e_all += r.stats.expanded;
   e_ss += z.stats.expanded;
   so.stubborn_switch_off = true;
   const PlanningD dw( SASTask::read_file( data + "/planning/" + name ) ,
                       so );
   check_plan( dw , astar( dw ) , opt ,
               "A* with stubborn sets and the switch-off on " + name );
   }
  check( e_ss < e_all , "the stubborn sets expand fewer states in all (" +
                        std::to_string( e_ss ) + " and " +
                        std::to_string( e_all ) + ")" );
  PlanningOptions so;
  so.stubborn_sets = true;
  so.stubborn_after = 10;
  so.stubborn_min_pruned = 1;          // given up after 10 states
  const PlanningD dw( SASTask::read_file( data +
                                          "/planning/logistics-4-0.sas" ) ,
                      so );
  const auto z = astar( dw );
  const auto s = dw.stubborn_stats();
  check( z.solved() && s.off && ( s.states == 10 ) &&
         ( s.kept <= s.applicable ) , "the stubborn sets are given up" );
  // the stubborn sets are the pruning object of the domain, which gives
  // all the successors by itself [see PruningDomain]
  const auto dp = planning( data , "logistics-4-0.sas" ,
                            PlanningHeuristic::lmcut );
  std::size_t all = 0 , own = 0;
  dw.for_each_successor_state( dw.initial_state() ,
                               [ & ]( const auto & , int ) { ++own; } );
  dp.for_each_successor_state( dp.initial_state() ,
                               [ & ]( const auto & , int ) { ++all; } );
  check( ( dw.pruning() != nullptr ) && ( dp.pruning() == nullptr ) &&
         ( dw.pruning()->stats().states == s.states ) && ( own == all ) ,
         "the stubborn sets are the pruning object of the domain" );
  bool thrown = false;
  try {
   so.stubborn_min_pruned = 2;
   const PlanningD d( SASTask::read_file( data + "/planning/gripper-01.sas" ) ,
                      so );
   }
  catch( const std::invalid_argument & ) { thrown = true; }
  check( thrown , "the stubborn sets want a fraction in [ 0 , 1 ]" );
  }

 // the stubborn sets with the skip of the inverses, on operators of cost
 // 0 that are inverses of each other: x and z flip at no cost, y advances
 // by 1 with x = 1 and then with x = 0, so that the plan flips x twice
 {
  const SASTask t = sas( {
   "begin_version" , "3" , "end_version" , "begin_metric" , "1" ,
   "end_metric" , "3" ,
   "begin_variable" , "x" , "-1" , "2" , "x0" , "x1" , "end_variable" ,
   "begin_variable" , "y" , "-1" , "3" , "y0" , "y1" , "y2" ,
   "end_variable" ,
   "begin_variable" , "z" , "-1" , "2" , "z0" , "z1" , "end_variable" ,
   "0" , "begin_state" , "0" , "0" , "0" , "end_state" ,
   "begin_goal" , "1" , "1 2" , "end_goal" , "6" ,
   "begin_operator" , "x01" , "0" , "1" , "0 0 0 1" , "0" , "end_operator" ,
   "begin_operator" , "x10" , "0" , "1" , "0 0 1 0" , "0" , "end_operator" ,
   "begin_operator" , "y01" , "1" , "0 1" , "1" , "0 1 0 1" , "1" ,
   "end_operator" ,
   "begin_operator" , "y12" , "1" , "0 0" , "1" , "0 1 1 2" , "1" ,
   "end_operator" ,
   "begin_operator" , "z01" , "0" , "1" , "0 2 0 1" , "0" , "end_operator" ,
   "begin_operator" , "z10" , "0" , "1" , "0 2 1 0" , "0" , "end_operator" ,
   "0" } );
  for( const auto h : { PlanningHeuristic::blind ,
                        PlanningHeuristic::lmcut } ) {
   PlanningOptions so;
   so.heuristic = h;
   so.stubborn_sets = true;         // counted, never given up here
   const PlanningD ds( t , so );
   const auto z = astar( ds );
   const auto s = ds.stubborn_stats();
   check_plan( ds , z , 2 , "A* with stubborn sets and inverses of cost 0" );
   check( ! s.off && ( s.kept < s.applicable ) ,
          "the stubborn sets prune the flips" );
   check_plan( ds , idastar( ds ) , 2 ,
               "IDA* with stubborn sets and inverses of cost 0" );
   }
  }

 // the stubborn sets with a DeadEndPruningDomain: the operators, the
 // pruning object and the stored costs of the domain, and its nodes; on
 // two counters x and y to bring from 0 to 3, with two traps that set z1
 // or z2 to 1 for good at x = 1 or y = 1 (a dead end, the goal wanting
 // both at 0, which the blind heuristic does not see) and interfere with
 // the moves of x and y from 1 (so that the stubborn sets keep them), the
 // dead ends published as the projection on z1 and z2: the optimal cost of
 // the task, the expansions of A* with both not above those with either,
 // also with the lazy A*
 {
  using W = DeadEndPruningDomain< PlanningD >;
  static_assert( PruningDomain< W > && DeadEndDomain< W > &&
                 DeferredOperatorDomain< W > &&
                 std::is_same_v< operator_t< W > , operator_t< PlanningD > >
                 && std::is_same_v< stored_cost_t< W > ,
                                    stored_cost_t< PlanningD > > &&
                 ( sizeof( search_node_t< W > ) ==
                   sizeof( search_node_t< PlanningD > ) ) );
  using WE = DeadEndPruningDomain< EightPuzzle >;
  static_assert( std::is_same_v< stored_cost_t< WE > , std::uint16_t > &&
                 ( sizeof( search_node_t< WE > ) ==
                   sizeof( search_node_t< EightPuzzle > ) ) &&
                 ! PruningDomain< WE > && ! DeferredDomain< WE > &&
                 ! DeferredDomain< EightPuzzle > );
  const SASTask t = sas( {
   "begin_version" , "3" , "end_version" , "begin_metric" , "1" ,
   "end_metric" , "4" ,
   "begin_variable" , "x" , "-1" , "4" , "x0" , "x1" , "x2" , "x3" ,
   "end_variable" ,
   "begin_variable" , "y" , "-1" , "4" , "y0" , "y1" , "y2" , "y3" ,
   "end_variable" ,
   "begin_variable" , "z1" , "-1" , "2" , "a0" , "a1" , "end_variable" ,
   "begin_variable" , "z2" , "-1" , "2" , "b0" , "b1" , "end_variable" ,
   "0" , "begin_state" , "0" , "0" , "0" , "0" , "end_state" ,
   "begin_goal" , "4" , "0 3" , "1 3" , "2 0" , "3 0" , "end_goal" , "8" ,
   "begin_operator" , "x01" , "0" , "1" , "0 0 0 1" , "1" , "end_operator" ,
   "begin_operator" , "x12" , "0" , "1" , "0 0 1 2" , "1" , "end_operator" ,
   "begin_operator" , "x23" , "0" , "1" , "0 0 2 3" , "1" , "end_operator" ,
   "begin_operator" , "y01" , "0" , "1" , "0 1 0 1" , "1" , "end_operator" ,
   "begin_operator" , "y12" , "0" , "1" , "0 1 1 2" , "1" , "end_operator" ,
   "begin_operator" , "y23" , "0" , "1" , "0 1 2 3" , "1" , "end_operator" ,
   "begin_operator" , "trap1" , "1" , "0 1" , "1" , "0 2 0 1" , "1" ,
   "end_operator" ,
   "begin_operator" , "trap2" , "1" , "1 1" , "1" , "0 3 0 1" , "1" ,
   "end_operator" ,
   "0" } );
  PlanningOptions po , so;
  po.heuristic = so.heuristic = PlanningHeuristic::blind;
  so.stubborn_sets = true;           // counted, never given up here
  const PlanningD dp( t , po ) , ds( t , so );
  DeadEndStore< state_t< PlanningD > > store;
  check( store.publish( [ & ]( const state_t< PlanningD > & x ) {
                         return( std::uint64_t( dp.value( x , 2 ) +
                                                2 * dp.value( x , 3 ) ) );
                         } , { 0 , 1 , 1 , 1 } ) == 0 ,
         "the traps published as dead ends" );
  const W wp( dp , store ) , ws( ds , store );
  check( ( wp.pruning() == nullptr ) && ( ws.pruning() != nullptr ) ,
         "the pruning object of the wrapped domain" );
  const auto u = astar( dp ) , z = astar( ds );
  const auto st = ds.stubborn_stats();
  const auto e = astar( wp ) , b = astar( ws );
  check_plan( dp , u , 6 , "the traps, A*" );
  check_plan( ds , z , 6 , "the traps, A* with stubborn sets" );
  check_plan( dp , e , 6 , "the traps, A* with the dead ends" );
  check_plan( ds , b , 6 , "the traps, A* with both" );
  check( ( b.stats.expanded <= z.stats.expanded ) &&
         ( b.stats.expanded <= e.stats.expanded ) &&
         ( z.stats.expanded < u.stats.expanded ) &&
         ( e.stats.expanded < u.stats.expanded ) &&
         ( ds.stubborn_stats().states > st.states ) &&
         ( ws.pruning()->stats().states == ds.stubborn_stats().states ) ,
         "the traps: both expand " + std::to_string( b.stats.expanded ) +
         " states, the stubborn sets " + std::to_string( z.stats.expanded ) +
         ", the dead ends " + std::to_string( e.stats.expanded ) +
         ", neither " + std::to_string( u.stats.expanded ) );
  // the same four with the lazy A* and a heuristic that counts its calls
  // (the goal facts of x and y that do not hold): the optimal cost, h
  // computed only at the selection (once for the initial state, then once
  // per evaluation of the search), and not on every state stored
  std::atomic< std::uint64_t > calls{ 0 };
  PlanningOptions pc , sc;
  pc.heuristic = sc.heuristic = PlanningHeuristic::external;
  pc.external = sc.external = [ & calls ]( const std::vector< int > & x ) {
   ++calls;
   return( int( x[ 0 ] != 3 ) + int( x[ 1 ] != 3 ) );
   };
  sc.stubborn_sets = true;
  const PlanningD cp( t , pc ) , cs( t , sc );
  const W wcp( cp , store ) , wcs( cs , store );
  SearchOptions lz;
  lz.lazy_heuristic = true;
  bool lazy_ok = true;
  const auto lazy_run = [ & ]( const auto & d ) {
   calls = 0;
   const auto r = astar( d , OpenKind::automatic , lz );
   lazy_ok = lazy_ok && r.solved() && ( r.cost == 6 ) &&
             ( calls == r.stats.evaluated + 1 ) &&
             ( r.stats.evaluated < r.stats.stored );
   return( r.stats.expanded );
   };
  const auto lu = lazy_run( cp ) , ls = lazy_run( cs ) ,
             le = lazy_run( wcp ) , lb = lazy_run( wcs );
  check( lazy_ok && ( lb <= ls ) && ( lb <= le ) && ( ls < lu ) &&
         ( le < lu ) ,
         "the traps, the lazy A*: h only at the selection, both expand " +
         std::to_string( lb ) + " states, the stubborn sets " +
         std::to_string( ls ) + ", the dead ends " + std::to_string( le ) +
         ", neither " + std::to_string( lu ) );
  }

 // the orbit space search on gripper-01, the symmetries given by the
 // renamings of its balls and grippers: the optimal cost and a plan of
 // the real task rebuilt by the trace-forward, with fewer expansions than
 // A*, alone, with the stubborn sets and with the lazy heuristic; a map
 // that is not a symmetry is refused, and so is the graph of the nblocks
 {
  const std::string name = "gripper-01.sas";
  const SASTask t = SASTask::read_file( data + "/planning/" + name );
  const int opt = std::find_if( tasks.begin() , tasks.end() ,
                                [ & ]( const auto & x ) {
                                 return( x.first == name );
                                 } )->second;
  PlanningOptions so;
  so.symmetries = true;
  for( const auto & [ a , b ] : { std::pair{ "ball1" , "ball2" } ,
                                  std::pair{ "ball2" , "ball3" } ,
                                  std::pair{ "ball3" , "ball4" } ,
                                  std::pair{ "left" , "right" } } )
   so.generators.push_back( rename_symmetry( t , a , b ) );
  const PlanningD ds( t , so );
  check( ds.symmetries() && ( ds.generators().size() == 4 ) ,
         "the renamings are symmetries of " + name );
  const auto r = astar( planning( data , name , PlanningHeuristic::lmcut ) );
  const auto z = astar( ds );
  check_plan( ds , z , opt , "the orbit space search on " + name );
  check( z.stats.expanded < r.stats.expanded ,
         "the orbit space search expands fewer states on " + name + " (" +
         std::to_string( z.stats.expanded ) + " and " +
         std::to_string( r.stats.expanded ) + ")" );
  SearchOptions lazy;
  lazy.lazy_heuristic = true;
  check_plan( ds , astar( ds , OpenKind::automatic , lazy ) , opt ,
              "the lazy orbit space search on " + name );
  PlanningOptions sb = so;
  sb.stubborn_sets = true;
  sb.stubborn_switch_off = false;
  const PlanningD db( t , sb );
  check_plan( db , astar( db ) , opt ,
              "the orbit space search with stubborn sets on " + name );
  // the heuristics that stay consistent on the orbits, and the duplicates
  // that a weighted A* reopens instead of dropping them on the others
  bool cons = ds.consistent_heuristic() == false;
  for( const auto h : { PlanningHeuristic::blind , PlanningHeuristic::hmax ,
                        PlanningHeuristic::pdb , PlanningHeuristic::mas ,
                        PlanningHeuristic::cegar_add ,
                        PlanningHeuristic::lmcut } ) {
   PlanningOptions ho = so;
   ho.heuristic = h;
   const bool invariant = ( h == PlanningHeuristic::blind ) ||
                          ( h == PlanningHeuristic::hmax );
   const PlanningD dh( t , ho );
   ho.symmetries = false;
   ho.generators.clear();
   const PlanningD dn( t , ho );
   cons = cons && ( dh.consistent_heuristic() == invariant ) &&
          dn.consistent_heuristic();
   }
  check( cons , "the heuristics consistent on the orbits of " + name );
  // a pattern database not invariant: the pattern of the variable of one
  // ball, on the states that differ by the exchange of two balls
  {
   const PlanningSymmetry & g = so.generators[ 0 ];
   std::size_t v1 = 0;
   while( std::size_t( g.var[ v1 ] ) == v1 )
    ++v1;
   const auto v2 = std::size_t( g.var[ v1 ] );
   const SASPatternDatabase p1( t , { int( v1 ) } );
   bool differ = false;
   for( int d = 0 ; d < t.range[ v2 ] ; ++d ) {
    std::vector< int > x = t.init;
    x[ v2 ] = d;
    differ = differ || ( p1( x ) != p1( PlanningBase::image( g , x ) ) );
    }
   check( differ , "a pattern database is not invariant under the "
          "symmetries of " + name );
   }
  SearchOptions wd;
  wd.weight = 2;
  wd.drop_duplicates = true;
  PlanningOptions mo = so;
  mo.heuristic = PlanningHeuristic::mas;
  const PlanningD dm( t , mo );
  mo.symmetries = false;
  mo.generators.clear();
  const PlanningD dmn( t , mo );
  check( ! Weight< int >( dm , wd ).drops() &&
         Weight< int >( dmn , wd ).drops() ,
         "the duplicates are reopened on the orbits with merge-and-shrink" );
  const auto zw = astar( dm , OpenKind::automatic , wd );
  check( zw.solved() && ( zw.cost <= 2 * opt ) ,
         "the weighted A* with duplicate dropping on the orbits of " + name +
         " (cost " + std::to_string( zw.cost ) + ")" );
  bool thrown = false;
  try {
   ds.for_each_nblock_successor( 0 , []( std::size_t ) {} );
   }
  catch( const std::invalid_argument & ) { thrown = true; }
  check( thrown , "the orbits refuse the graph of the nblocks" );
  PlanningOptions bad;
  bad.symmetries = true;
  bad.generators.push_back( ds.identity() );
  std::swap( bad.generators[ 0 ].var[ 2 ] , bad.generators[ 0 ].var[ 6 ] );
  std::swap( bad.generators[ 0 ].val[ 2 ] , bad.generators[ 0 ].val[ 6 ] );
  thrown = false;
  try {
   const PlanningD d( t , bad );
   }
  catch( const std::invalid_argument & ) { thrown = true; }
  check( thrown , "a map that is not a symmetry is refused" );
  // the generators of bliss, if PBeFS has it
  PlanningOptions bo;
  bo.symmetries = true;
  try {
   const PlanningD dk( t , bo );
   check( dk.symmetries() , "bliss finds symmetries of " + name );
   const auto zk = astar( dk );
   check_plan( dk , zk , opt , "the orbit space search with the "
               "generators of bliss on " + name + " (" +
               std::to_string( dk.generators().size() ) + " generators, " +
               std::to_string( zk.stats.expanded ) + " expansions)" );
   }
  catch( const std::invalid_argument & e ) {
   check( false , std::string( "the generators of bliss: " ) + e.what() );
   }
  catch( const std::logic_error & e ) {        // a build without bliss
   std::cout << "skipped: the generators of bliss (" << e.what() << ")"
             << std::endl;
   }
  }

 // the orbit space search with merge-and-shrink on a task whose symmetry
 // ( a <-> b ) does not fix the initial state ( 1 , 0 ): the canonical
 // initial state ( 0 , 1 ) and its successor ( 0 , 2 ) are not reachable
 // from it, and the abstraction that prunes the abstract states not
 // reachable from the initial one maps them to dead_end, so that the
 // search would find no plan; with the symmetries the domain keeps them
 {
  const SASTask t = sas( {
   "begin_version" , "3" , "end_version" , "begin_metric" , "0" ,
   "end_metric" , "2" ,
   "begin_variable" , "a" , "-1" , "3" , "a0" , "a1" , "a2" ,
   "end_variable" ,
   "begin_variable" , "b" , "-1" , "3" , "b0" , "b1" , "b2" ,
   "end_variable" , "0" , "begin_state" , "1" , "0" , "end_state" ,
   "begin_goal" , "2" , "0 2" , "1 2" , "end_goal" , "4" ,
   "begin_operator" , "inc-a-0" , "1" , "1 2" , "1" , "0 0 0 1" , "1" ,
   "end_operator" ,
   "begin_operator" , "inc-a-1" , "0" , "1" , "0 0 1 2" , "1" ,
   "end_operator" ,
   "begin_operator" , "inc-b-0" , "1" , "0 2" , "1" , "0 1 0 1" , "1" ,
   "end_operator" ,
   "begin_operator" , "inc-b-1" , "0" , "1" , "0 1 1 2" , "1" ,
   "end_operator" , "0" } );
  const SASMergeAndShrink pruned( t , 1000 ) , kept( t , 1000 , false );
  check( ( pruned( { 0 , 2 } ) == dead_end ) && ( kept( { 0 , 2 } ) == 2 ) &&
         ( pruned( { 1 , 0 } ) == 3 ) && ( kept( { 1 , 0 } ) == 3 ) ,
         "merge-and-shrink keeps the states not reachable from the initial "
         "one only if asked" );
  PlanningOptions so;
  so.heuristic = PlanningHeuristic::mas;
  so.symmetries = true;
  PlanningSymmetry g;
  g.var = { 1 , 0 };
  g.val = { { 0 , 1 , 2 } , { 0 , 1 , 2 } };
  so.generators.push_back( g );
  const PlanningD ds( t , so );
  check_plan( ds , astar( ds ) , 3 , "the orbit space search with "
              "merge-and-shrink from a state not fixed by the symmetry" );
  }

 // the external heuristic: LM-cut given as a function, the plan and the
 // expansions of LM-cut; without the function, the domain is refused
 for( const std::string name : { "blocks-6-2.sas" , "gripper-01.sas" } ) {
  SASTask t = SASTask::read_file( data + "/planning/" + name );
  const auto st = std::make_shared< const StripsTask >( t );
  const auto lm = std::make_shared< const LMCut >( *st );
  PlanningOptions o;
  o.heuristic = PlanningHeuristic::external;
  o.external = [ st , lm ]( const std::vector< int > & s ) {
   return( ( *lm )( s ) );
   };
  const PlanningD de( std::move( t ) , o );
  const auto re = astar( de );
  const auto rl = astar( planning( data , name , PlanningHeuristic::lmcut ) );
  check( re.solved() && ( re.cost == rl.cost ) &&
         ( re.stats.expanded == rl.stats.expanded ) ,
         "the external heuristic is LM-cut on " + name );
  }
 {
  PlanningOptions o;
  o.heuristic = PlanningHeuristic::external;
  bool thrown = false;
  try {
   const PlanningD d( SASTask::read_file( data + "/planning/gripper-01.sas" ) ,
                      o );
   }
  catch( const std::invalid_argument & ) { thrown = true; }
  check( thrown , "the external heuristic wants its function" );
  }

 // the goal test at generation: with the blind heuristic A* expands
 // exactly the states closer than the optimum (counted by a breadth-first
 // search, the costs being 1), and without it at least as many
 for( const char * name : { "blocks-6-2.sas" , "driverlog-01.sas" ,
                            "logistics-5-2.sas" , "gripper-02.sas" } ) {
  const auto d = planning( data , name , PlanningHeuristic::blind );
  std::unordered_map< std::uint64_t , std::vector< PlanningD::state_type > >
   seen;
  const auto known = [ & ]( const PlanningD::state_type & s ) {
   auto & b = seen[ d.hash( s ) ];
   if( std::find( b.begin() , b.end() , s ) != b.end() )
    return( true );
   b.push_back( s );
   return( false );
   };
  std::vector< PlanningD::state_type > layer{ d.initial_state() } , next;
  ( void ) known( layer[ 0 ] );
  std::size_t closer = 0;
  for( bool goal = false ; ! goal ; ) {
   for( const auto & s : layer )
    goal = goal || d.is_goal( s );
   if( goal )
    break;
   closer += layer.size();
   next.clear();
   for( const auto & s : layer )
    d.for_each_successor( s , 0 , [ & ]( const PlanningD::state_type & t ,
                                         int , int ) {
     if( ! known( t ) )
      next.push_back( t );
     } );
   layer.swap( next );
   }
  const auto early = astar( d , OpenKind::automatic , gen );
  const auto sel = astar( d );
  check( early.solved() && sel.solved() && ( early.cost == sel.cost ) &&
         ( early.stats.expanded == closer ) &&
         ( early.stats.goals_generated >= 1 ) &&
         ( sel.stats.goals_generated == 0 ) &&
         ( sel.stats.expanded >= closer ) ,
         std::string( "the goal test at generation, " ) + name + " (" +
         std::to_string( early.stats.expanded ) + " and " +
         std::to_string( sel.stats.expanded ) + " expansions, " +
         std::to_string( closer ) + " states closer than the optimum)" );
  check_plan( d , early , sel.cost , std::string( "A* " ) + name +
                                     " with the goal at generation" );
  }

 // along an optimal plan: the admissible heuristics below the cost to go,
 // LM-cut above h^max, the PDB consistent; the features, the nblocks and
 // the inverse operators on every edge out of the plan
 for( const char * name : { "blocks-6-2.sas" , "logistics-5-0.sas" ,
                            "driverlog-03.sas" , "gripper-01.sas" } ) {
  const auto hm = planning( data , name , PlanningHeuristic::hmax );
  const auto lm = planning( data , name , PlanningHeuristic::lmcut );
  const auto pd = planning( data , name , PlanningHeuristic::pdb );
  const auto ms = planning( data , name , PlanningHeuristic::mas );
  const auto sol = astar( lm );
  bool adm = sol.solved() , dom = true , cons = true , feat = true ,
       nb = true , inv = true , abs = true , mcons = true , dtg = true;
  std::set< std::pair< std::size_t , std::size_t > > arcs;
  lm.for_each_feature_transition( [ & ]( std::size_t i , std::size_t j ) {
   dtg = dtg && ( lm.feature_group( i ) == lm.feature_group( j ) );
   arcs.emplace( i , j );
   } );
  for( std::size_t i = 0 ; i < sol.path.size() ; ++i ) {
   const auto & s = sol.path[ i ];
   const int togo = int( sol.path.size() - 1 - i );  // unit costs
   const int a = hm.heuristic( s ) , b = lm.heuristic( s ) ,
             c = pd.heuristic( s ) , m = ms.heuristic( s );
   adm = adm && ( a <= togo ) && ( b <= togo ) && ( c <= togo ) &&
         ( m <= togo );
   dom = dom && ( a <= b );
   std::set< std::size_t > fs;
   lm.for_each_feature( s , [ & ]( std::size_t f ) {
    fs.insert( f );
    abs = abs && ( lm.abstract_feature( f ) < lm.num_abstract_features() );
    } );
   const std::size_t bs = lm.nblock( s );
   std::set< std::size_t > nbs;
   lm.for_each_nblock_successor( bs , [ & ]( std::size_t x ) {
    nbs.insert( x );
    bool back = false;
    lm.for_each_nblock_successor( x , [ & ]( std::size_t y ) {
     back = back || ( y == bs );
     } );
    nb = nb && back;
    } );
   std::vector< std::pair< PlanningD::state_type , std::uint8_t > > all;
   lm.for_each_successor( s , 0 , no_op , [ & ]( const auto & t , int ,
                                                 int , std::uint8_t op ) {
    all.emplace_back( t , op );
    } );
   for( const auto & [ t , op ] : all ) {
    cons = cons && ( c <= 1 + pd.heuristic( t ) );
    mcons = mcons && ( m <= 1 + ms.heuristic( t ) );
    for( int v = 0 ; v < int( lm.task().num_vars() ) ; ++v )
     if( lm.value( s , v ) != lm.value( t , v ) ) {
      const auto o = std::size_t( lm.strips().offset[ std::size_t( v ) ] );
      dtg = dtg && arcs.count( { o + std::size_t( lm.value( s , v ) ) ,
                                 o + std::size_t( lm.value( t , v ) ) } );
      }
    std::set< std::size_t > ft , diff;
    lm.for_each_feature( t , [ & ]( std::size_t f ) { ft.insert( f ); } );
    std::set_symmetric_difference( fs.begin() , fs.end() , ft.begin() ,
                                   ft.end() , std::inserter( diff ,
                                                             diff.end() ) );
    std::set< std::size_t > inc;
    lm.for_each_feature_change( s , t , [ & ]( std::size_t f ) {
     inc.insert( f );
     } );
    feat = feat && ( inc == diff );
    const std::size_t bt = lm.nblock( t );
    nb = nb && ( ( bt == bs ) || nbs.count( bt ) );
    // from t, generated by op, the successors skipped are only s
    if( op != no_op ) {
     std::size_t kept = 0 , total = 0;
     bool back = false;
     lm.for_each_successor( t , 0 , op , [ & ]( const auto & , int , int ,
                                                std::uint8_t ) { ++kept; } );
     lm.for_each_successor( t , 0 , no_op , [ & ]( const auto & x , int ,
                                                   int , std::uint8_t ) {
      ++total;
      back = back || ( x == s );
      } );
     inv = inv && back && ( ( kept == total ) || ( kept + 1 == total ) );
     }
    }
   }
  const std::string tag = std::string( ", " ) + name;
  check( adm , "h^max, LM-cut, the PDB and merge-and-shrink are "
               "admissible" + tag );
  check( mcons , "merge-and-shrink is consistent" + tag );
  check( dtg , "every move is an arc of a domain transition graph" + tag );
  check( dom , "LM-cut is not below h^max" + tag );
  check( cons , "the PDB is consistent" + tag );
  check( feat , "the features changed by each move" + tag );
  check( abs , "the abstract features are in range" + tag );
  check( nb , "the nblock graph holds every move and is undirected" + tag );
  check( inv , "a coded operator skips its parent only" + tag );
  }

 // the Cartesian abstractions refined by counterexamples, on every state
 // reachable in the smallest tasks: 0 on the goals, not above the cost to
 // go (by a Dijkstra search backward over the reachable states), dead_end
 // only on the dead ends, consistent, the additive ones too and not below
 // each of their terms, and exact on the initial state if the plan traced
 // was concrete
 for( const char * name : { "blocks-4-0.sas" , "blocks-5-1.sas" ,
                            "blocks-6-1.sas" , "driverlog-01.sas" ,
                            "gripper-01.sas" } ) {
  const auto t = SASTask::read_file( data + "/planning/" + name );
  const SASCartesianAbstraction::Limits l;
  const SASCartesianAbstraction one( t , l );
  const SASAdditiveCartesian add( t , l );
  std::map< std::vector< int > , int > id{ { t.init , 0 } };
  std::vector< std::vector< int > > st{ t.init };
  std::vector< std::vector< std::pair< int , int > > > back( 1 );
  std::vector< std::tuple< int , int , int > > edges;
  for( std::size_t i = 0 ; i < st.size() ; ++i )
   for( std::size_t o = 0 ; o < t.ops.size() ; ++o ) {
    const auto pre = t.preconditions( o );
    if( std::any_of( pre.begin() , pre.end() , [ & ]( const auto & p ) {
         return( st[ i ][ std::size_t( p.var ) ] != p.val );
         } ) )
     continue;
    auto x = st[ i ];
    for( const auto & e : t.ops[ o ].effects )
     x[ std::size_t( e.var ) ] = e.post;
    const auto [ it , fresh ] = id.emplace( x , int( st.size() ) );
    if( fresh ) {
     st.push_back( std::move( x ) );
     back.emplace_back();
     }
    edges.emplace_back( int( i ) , it->second , t.ops[ o ].cost );
    back[ std::size_t( it->second ) ].emplace_back( int( i ) ,
                                                    t.ops[ o ].cost );
    }
  std::vector< int > togo( st.size() , dead_end );
  std::priority_queue< std::pair< int , int > ,
                       std::vector< std::pair< int , int > > ,
                       std::greater<> > q;
  for( std::size_t i = 0 ; i < st.size() ; ++i )
   if( t.satisfies_goal( st[ i ] ) ) {
    togo[ i ] = 0;
    q.emplace( 0 , int( i ) );
    }
  while( ! q.empty() ) {
   const auto [ d , i ] = q.top();
   q.pop();
   if( d > togo[ std::size_t( i ) ] )
    continue;
   for( const auto & [ j , c ] : back[ std::size_t( i ) ] )
    if( d + c < togo[ std::size_t( j ) ] ) {
     togo[ std::size_t( j ) ] = d + c;
     q.emplace( d + c , j );
     }
   }
  bool zero = true , adm = true , cons = true , terms = true;
  std::vector< int > h1( st.size() ) , ha( st.size() );
  for( std::size_t i = 0 ; i < st.size() ; ++i ) {
   h1[ i ] = one( st[ i ] );
   ha[ i ] = add( st[ i ] );
   if( togo[ i ] == 0 )
    zero = zero && ( h1[ i ] == 0 ) && ( ha[ i ] == 0 );
   adm = adm && ( h1[ i ] <= togo[ i ] ) && ( ha[ i ] <= togo[ i ] );
   if( ha[ i ] != dead_end )
    for( const auto & a : add.abstractions() )
     terms = terms && ( a( st[ i ] ) <= ha[ i ] );
   }
  for( const auto & [ i , j , c ] : edges )
   for( const auto * h : { & h1 , & ha } ) {
    const int x = ( *h )[ std::size_t( i ) ] , y = ( *h )[ std::size_t( j ) ];
    cons = cons && ( ( y == dead_end ) || ( ( x != dead_end ) &&
                                            ( x <= c + y ) ) );
    }
  const std::string tag = std::string( ", " ) + name + " (" +
                          std::to_string( st.size() ) + " states)";
  check( zero , "the Cartesian abstractions are 0 on the goals" + tag );
  check( adm , "the Cartesian abstractions are admissible" + tag );
  check( cons , "the Cartesian abstractions are consistent" + tag );
  check( terms , "the additive Cartesian abstractions are not below each "
                 "of their terms" + tag );
  check( ! one.exact_init() || ( h1[ 0 ] == togo[ 0 ] ) ,
         "a concrete plan traced makes the Cartesian abstraction exact on "
         "the initial state" + tag );
  }

 // the limits of the refinement: the abstract states, those of all the
 // additive abstractions (at least one each), and the time
 {
  const auto t = SASTask::read_file( data + "/planning/logistics-6-0.sas" );
  bool ok = true;
  for( std::size_t m : { 1 , 2 , 7 , 50 , 300 } ) {
   SASCartesianAbstraction::Limits l;
   l.max_states = m;
   const SASCartesianAbstraction a( t , l );
   const SASAdditiveCartesian b( t , l );
   ok = ok && ( a.size() <= m ) &&
        ( b.size() <= std::max( m , t.goal.size() ) ) &&
        ( b.abstractions().size() == t.goal.size() ) &&
        ( ( m > 1 ) || ( a( t.init ) == 0 ) );
   }
  // the time: 1 ns, below the tick of some steady clocks (1 us on macOS),
  // stops the refinement at the first tick, far below the 300 states
  SASCartesianAbstraction::Limits l;
  l.max_states = 300;
  const SASCartesianAbstraction full( t , l );
  l.max_time = 1e-9;
  const SASCartesianAbstraction a( t , l );
  check( ok && ( a.size() < full.size() ) &&
         ( a( t.init ) <= full( t.init ) ) ,
         "the Cartesian abstractions keep within the limits (" +
         std::to_string( a.size() ) + " states in 1 ns)" );
  }

 // A* with the Cartesian abstractions: the optimal cost, and no more
 // expansions than with h^max (those of LM-cut for reference)
 for( const char * name : { "driverlog-03.sas" , "gripper-01.sas" ,
                            "logistics-5-2.sas" , "logistics-6-1.sas" } ) {
  const auto em = astar( planning( data , name , PlanningHeuristic::hmax ) );
  const auto el = astar( planning( data , name ,
                                   PlanningHeuristic::lmcut ) );
  for( auto h : { PlanningHeuristic::cegar , PlanningHeuristic::cegar_add } ) {
   const auto d = planning( data , name , h );
   const auto sol = astar( d );
   check_plan( d , sol , em.cost , std::string( "A* " ) + name );
   check( sol.solved() && ( sol.stats.expanded <= em.stats.expanded ) ,
          std::string( "A* with " ) + ( h == PlanningHeuristic::cegar ?
          "cegar" : "cegaradd" ) + " expands no more than with h^max, " +
          name + " (" + std::to_string( sol.stats.expanded ) + " against " +
          std::to_string( em.stats.expanded ) + ", LM-cut " +
          std::to_string( el.stats.expanded ) + ")" );
   }
  }

 // IDA* and the delayed duplicate detection on the disk
 // (IDA* on the tasks with few transpositions within the optimal cost,
 // DDD A* with the pattern database, since it needs a consistent heuristic
 // and LM-cut is not)
 for( const char * name : { "blocks-5-1.sas" , "gripper-02.sas" ,
                            "logistics-5-2.sas" , "driverlog-01.sas" } ) {
  const auto d = planning( data , name , PlanningHeuristic::lmcut );
  const int opt = astar( d ).cost;
  if( std::string( name ) != "gripper-02.sas" )
   check_plan( d , idastar( d ) , opt , std::string( "IDA* " ) + name );
  const auto dp = planning( data , name , PlanningHeuristic::pdb );
  check_plan( dp , ddd_astar( dp ) , opt ,
              std::string( "DDD A* " ) + name );
  }
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the exchanges of two adjacent objects of each block of x, as generators

static std::vector< PlanningSymmetry > transpositions( const ObjectBlocks & x )
{
 std::vector< PlanningSymmetry > g;
 std::vector< std::vector< int > > perm( x.num_blocks() );
 for( std::size_t b = 0 ; b < x.num_blocks() ; ++b ) {
  perm[ b ].resize( x.size( b ) );
  std::iota( perm[ b ].begin() , perm[ b ].end() , 0 );
  }
 for( std::size_t b = 0 ; b < x.num_blocks() ; ++b )
  for( std::size_t k = 0 ; k + 1 < x.size( b ) ; ++k ) {
   std::swap( perm[ b ][ k ] , perm[ b ][ k + 1 ] );
   g.emplace_back();
   x.permutation( perm , g.back().var , g.back().val );
   std::swap( perm[ b ][ k ] , perm[ b ][ k + 1 ] );
   }
 return( g );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// a task like childsnack: 4 sandwiches, made in the kitchen, put on one of
// 2 trays there, which move among the kitchen and 2 tables, and served to
// the 4 children, 2 at each table; the cost of a plan is 3 per sandwich
// and 1 per move of a tray, 3 * 4 + 2 at best

static SASTask childsnack( void )
{
 std::ostringstream os;
 os << "begin_version\n3\nend_version\nbegin_metric\n0\nend_metric\n10\n";
 for( int t = 0 ; t < 2 ; ++t )
  os << "begin_variable\nvar" << t << "\n-1\n3\nAtom at(t" << t
     << ", kitchen)\nAtom at(t" << t << ", table0)\nAtom at(t" << t
     << ", table1)\nend_variable\n";
 for( int s = 0 ; s < 4 ; ++s )
  os << "begin_variable\nvar" << 2 + s << "\n-1\n5\nAtom notexist(s" << s
     << ")\nAtom inkitchen(s" << s << ")\nAtom ontray(s" << s
     << ", t0)\nAtom ontray(s" << s << ", t1)\nAtom consumed(s" << s
     << ")\nend_variable\n";
 for( int c = 0 ; c < 4 ; ++c )
  os << "begin_variable\nvar" << 6 + c << "\n-1\n2\nNegatedAtom served(c"
     << c << ")\nAtom served(c" << c << ")\nend_variable\n";
 os << "0\nbegin_state\n0\n0\n0\n0\n0\n0\n0\n0\n0\n0\nend_state\n"
    << "begin_goal\n4\n6 1\n7 1\n8 1\n9 1\nend_goal\n"
    << 4 + 8 + 12 + 32 << "\n";
 const auto op = [ & ]( const std::string & name ,
                        std::vector< std::array< int , 2 > > prevail ,
                        std::vector< std::array< int , 3 > > effects ) {
  os << "begin_operator\n" << name << "\n" << prevail.size() << "\n";
  for( const auto & p : prevail )
   os << p[ 0 ] << " " << p[ 1 ] << "\n";
  os << effects.size() << "\n";
  for( const auto & e : effects )
   os << "0 " << e[ 0 ] << " " << e[ 1 ] << " " << e[ 2 ] << "\n";
  os << "1\nend_operator\n";
  };
 for( int s = 0 ; s < 4 ; ++s )
  op( "make s" + std::to_string( s ) , {} , { { 2 + s , 0 , 1 } } );
 for( int s = 0 ; s < 4 ; ++s )
  for( int t = 0 ; t < 2 ; ++t )
   op( "put s" + std::to_string( s ) + " t" + std::to_string( t ) ,
       { { t , 0 } } , { { 2 + s , 1 , 2 + t } } );
 for( int t = 0 ; t < 2 ; ++t )
  for( int a = 0 ; a < 3 ; ++a )
   for( int b = 0 ; b < 3 ; ++b )
    if( a != b )
     op( "move t" + std::to_string( t ) + " " + std::to_string( a ) + " " +
         std::to_string( b ) , {} , { { t , a , b } } );
 for( int s = 0 ; s < 4 ; ++s )
  for( int c = 0 ; c < 4 ; ++c )
   for( int t = 0 ; t < 2 ; ++t )
    op( "serve s" + std::to_string( s ) + " c" + std::to_string( c ) + " t" +
        std::to_string( t ) , { { t , 1 + c / 2 } } ,
        { { 2 + s , 2 + t , 4 } , { 6 + c , 0 , 1 } } );
 os << "0\n";
 std::istringstream is( os.str() );
 return( SASTask::read( is ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the canonical states of the blocks of interchangeable objects: exact on
// gripper-01, the orbit space search on the tasks of gripper and on a task
// like childsnack, the refusals

void test_planning_blocks( const std::string & data )
{
 const auto tasks = planning_tasks( data );
 const auto optimal = [ & ]( const std::string & name ) {
  return( std::find_if( tasks.begin() , tasks.end() , [ & ]( const auto & x ) {
                         return( x.first == name );
                         } )->second );
  };

 // the blocks of gripper-01, its 4 balls and 2 grippers, and the canonical
 // state on all the reachable states: the same for a state and its image
 // under each exchange of two adjacent objects, the image of the state
 // under the permutation returned, and as many as the orbits, counted by
 // union-find over those exchanges
 {
  const SASTask t = SASTask::read_file( data + "/planning/gripper-01.sas" );
  const auto blocks = find_object_blocks( t );
  std::multiset< std::size_t > sizes;
  for( const auto & b : blocks )
   sizes.insert( b.rows.size() );
  check( sizes == std::multiset< std::size_t >{ 2 , 4 } ,
         "the blocks of gripper-01 are its balls and its grippers" );
  const ObjectBlocks x( t.range , blocks );
  const auto gens = transpositions( x );
  std::map< std::vector< int > , int > id{ { t.init , 0 } };
  std::vector< std::vector< int > > st{ t.init };
  for( std::size_t i = 0 ; i < st.size() ; ++i )
   for( std::size_t o = 0 ; o < t.ops.size() ; ++o ) {
    const auto pre = t.preconditions( o );
    if( std::any_of( pre.begin() , pre.end() , [ & ]( const auto & p ) {
         return( st[ i ][ std::size_t( p.var ) ] != p.val );
         } ) )
     continue;
    auto y = st[ i ];
    for( const auto & e : t.ops[ o ].effects )
     y[ std::size_t( e.var ) ] = e.post;
    if( id.emplace( y , int( st.size() ) ).second )
     st.push_back( std::move( y ) );
    }
  std::vector< int > up( st.size() );
  std::iota( up.begin() , up.end() , 0 );
  const auto root = [ & ]( int i ) {
   while( up[ std::size_t( i ) ] != i )
    i = up[ std::size_t( i ) ] = up[ std::size_t( up[ std::size_t( i ) ] ) ];
   return( i );
   };
  std::set< std::vector< int > > canon;
  bool same = true , image = true , closed = true;
  std::vector< std::vector< int > > perm;
  for( std::size_t i = 0 ; i < st.size() ; ++i ) {
   auto c = st[ i ];
   x.canonical( c , & perm );
   PlanningSymmetry p;
   x.permutation( perm , p.var , p.val );
   image = image && ( PlanningBase::image( p , st[ i ] ) == c );
   canon.insert( c );
   for( const auto & g : gens ) {
    const auto y = PlanningBase::image( g , st[ i ] );
    auto cy = y;
    x.canonical( cy );
    same = same && ( cy == c );
    const auto it = id.find( y );
    if( it == id.end() ) {
     closed = false;
     continue;
     }
    const int ri = root( int( i ) ) , ry = root( it->second );
    up[ std::size_t( ri ) ] = ry;
    }
   }
  std::size_t orbits = 0;
  for( std::size_t i = 0 ; i < st.size() ; ++i )
   orbits += root( int( i ) ) == int( i );
  check( same && image && closed && ( canon.size() == orbits ) ,
         "the canonical states of the blocks are exact on gripper-01 (" +
         std::to_string( st.size() ) + " states, " +
         std::to_string( orbits ) + " orbits, " +
         std::to_string( canon.size() ) + " canonical states)" );
  }

 // the orbit space search on the tasks of gripper with LM-cut: the
 // optimal cost and a plan of the real task, alone, lazy and with the
 // stubborn sets, fewer expansions than without the symmetries (on
 // gripper-03 and gripper-04 only in a full run), and those of the
 // exchanges as generators of Pochter et al.
 for( const std::string name : { "gripper-01.sas" , "gripper-02.sas" ,
                                  "gripper-03.sas" , "gripper-04.sas" } ) {
  const SASTask t = SASTask::read_file( data + "/planning/" + name );
  const int opt = optimal( name );
  PlanningOptions bo;
  bo.blocks = find_object_blocks( t );
  const PlanningD db( t , bo );
  const auto z = astar( db );
  check_plan( db , z , opt , "the orbit space search with the blocks on " +
              name );
  PlanningOptions go;
  go.symmetries = true;
  go.generators = transpositions( *db.object_blocks() );
  const PlanningD dg( t , go );
  const auto zg = astar( dg );
  check_plan( dg , zg , opt , "the orbit space search with the exchanges "
              "as generators on " + name );
  std::string what = "the blocks expand " +
                     std::to_string( z.stats.expanded ) + " states on " +
                     name + ", the generators " +
                     std::to_string( zg.stats.expanded );
  if( ( name == "gripper-01.sas" ) || ( name == "gripper-02.sas" ) ||
      ! light_run() ) {
   const auto r = astar( planning( data , name , PlanningHeuristic::lmcut ) );
   check( z.stats.expanded < r.stats.expanded , what + ", A* " +
          std::to_string( r.stats.expanded ) );
   }
  else
   check( z.solved() , what );
  SearchOptions lazy;
  lazy.lazy_heuristic = true;
  check_plan( db , astar( db , OpenKind::automatic , lazy ) , opt ,
              "the lazy orbit space search with the blocks on " + name );
  PlanningOptions sb = bo;
  sb.stubborn_sets = true;
  sb.stubborn_switch_off = false;
  const PlanningD ds( t , sb );
  check_plan( ds , astar( ds ) , opt , "the orbit space search with the "
              "blocks and the stubborn sets on " + name );
  }

 // the generators within the group of the blocks are dropped, and the
 // generators of bliss, if PBeFS has it, together with the blocks
 {
  const SASTask t = SASTask::read_file( data + "/planning/gripper-01.sas" );
  PlanningOptions so;
  so.symmetries = true;
  so.blocks = find_object_blocks( t );
  for( const auto & [ a , b ] : { std::pair{ "ball1" , "ball2" } ,
                                  std::pair{ "ball3" , "ball4" } ,
                                  std::pair{ "left" , "right" } } )
   so.generators.push_back( rename_symmetry( t , a , b ) );
  const PlanningD ds( t , so );
  check( ds.symmetries() && ds.generators().empty() &&
         ( ds.object_blocks()->num_blocks() == 2 ) ,
         "the generators within the group of the blocks are dropped" );
  check_plan( ds , astar( ds ) , optimal( "gripper-01.sas" ) ,
              "the orbit space search with the blocks and the generators" );
  so.generators.clear();
  try {
   const PlanningD dk( t , so );
   const auto zk = astar( dk );
   check_plan( dk , zk , optimal( "gripper-01.sas" ) , "the orbit space "
               "search with the blocks and the generators of bliss (" +
               std::to_string( dk.generators().size() ) + " generators "
               "kept, " + std::to_string( zk.stats.expanded ) +
               " expansions)" );
   }
  catch( const std::invalid_argument & e ) {
   check( false , std::string( "the generators of bliss: " ) + e.what() );
   }
  catch( const std::logic_error & e ) {        // a build without bliss
   std::cout << "skipped: the generators of bliss (" << e.what() << ")"
             << std::endl;
   }
  }

 // the task like childsnack, blind: the optimal cost 3 * 4 + 2 and fewer
 // expansions with the blocks than with the exchanges as generators, and
 // with these than without symmetries; the blocks are the sandwiches, the
 // trays and the children of each table
 {
  const SASTask t = childsnack();
  PlanningOptions no , bo , go;
  no.heuristic = bo.heuristic = go.heuristic = PlanningHeuristic::blind;
  bo.blocks = find_object_blocks( t );
  std::multiset< std::size_t > sizes;
  for( const auto & b : bo.blocks )
   sizes.insert( b.rows.size() );
  check( sizes == std::multiset< std::size_t >{ 2 , 2 , 2 , 4 } ,
         "the blocks of the task like childsnack" );
  const PlanningD dn( t , no ) , db( t , bo );
  go.symmetries = true;
  go.generators = transpositions( *db.object_blocks() );
  const PlanningD dg( t , go );
  const auto rn = astar( dn ) , rb = astar( db ) , rg = astar( dg );
  check_plan( dn , rn , 14 , "the task like childsnack" );
  check_plan( db , rb , 14 , "the task like childsnack with the blocks" );
  check_plan( dg , rg , 14 , "the task like childsnack with the exchanges "
              "as generators" );
  check( ( rb.stats.expanded < rg.stats.expanded ) &&
         ( rg.stats.expanded < rn.stats.expanded ) ,
         "the task like childsnack: the blocks expand " +
         std::to_string( rb.stats.expanded ) + " states, the generators " +
         std::to_string( rg.stats.expanded ) + ", neither " +
         std::to_string( rn.stats.expanded ) );

  // the refusals: two children of different tables are not
  // interchangeable, a row holds two references, the references form a
  // cycle
  const auto refused = [ & ]( const auto & f ) {
   try {
    f();
    }
   catch( const std::invalid_argument & ) {
    return( true );
    }
   return( false );
   };
  PlanningOptions bad = no;
  bad.blocks.push_back( ObjectBlock{ { { 6 } , { 8 } } , {} } );
  check( refused( [ & ] { const PlanningD d( t , bad ); } ) ,
         "a block of objects that are not interchangeable is refused" );
  check( refused( [] {
          const ObjectBlocks x( { 2 , 2 , 2 , 2 , 3 , 3 } , {
           ObjectBlock{ { { 0 , 1 } , { 2 , 3 } } , {} } ,
           ObjectBlock{ { { 4 } , { 5 } } , { { 0 , { 0 , 1 } } ,
                                              { 1 , { 0 , 1 } } ,
                                              { 2 , { 0 , 1 } } ,
                                              { 3 , { 0 , 1 } } } } } );
          } ) , "a row with two references is refused" );
  check( refused( [] {
          const ObjectBlocks x( { 2 , 2 , 2 , 2 } , {
           ObjectBlock{ { { 0 } , { 1 } } , { { 2 , { 0 , 1 } } ,
                                              { 3 , { 0 , 1 } } } } ,
           ObjectBlock{ { { 2 } , { 3 } } , { { 0 , { 0 , 1 } } ,
                                              { 1 , { 0 , 1 } } } } } );
          } ) , "references that form a cycle are refused" );
  }
 }
/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
// the parallel searches on the planning tasks, 1 to 8 workers; SafePBNF,
// SPA* and MQA* only if All

template< class Executor , bool All >
void test_planning_parallel( const std::string & data )
{
 const auto tasks = planning_tasks( data );
 const unsigned cores = std::max( 1u , std::thread::hardware_concurrency() );
 // merge-and-shrink, whose evaluation is a few lookups, and at most 512
 // nblocks, so that the build of the coverage stays within its time
 for( const char * name : { "blocks-6-2.sas" , "logistics-4-0.sas" ,
                            "gripper-01.sas" , "driverlog-03.sas" } ) {
  const int opt = std::find_if( tasks.begin() , tasks.end() ,
                                [ & ]( const auto & x ) {
                                 return( x.first == name );
                                 } )->second;
  const auto d = planning( data , name , PlanningHeuristic::mas , 512 );
  PlanningOptions po1;
  po1.heuristic = PlanningHeuristic::mas;
  po1.max_nblocks = 512;
  const Planning< 1 > d1( SASTask::read_file( data + "/planning/" + name ) ,
                          po1 );
  for( unsigned p : { 1u , 2u , 3u , 8u } ) {
   if( p > cores )
    break;
   ParallelOptions o;
   o.threads = p;
   const std::string tag = std::string( " p " ) + std::to_string( p ) +
                           ", " + name;
   const ZobristDistribution< PlanningD > z( d );
   check_plan( d , HDAStar< PlanningD , decltype( z ) , Executor >( d , z , o )
                   .solve() , opt , "HDA*[Z]" + tag );
   const AbstractZobristDistribution< PlanningD > az( d );
   check_plan( d , HDAStar< PlanningD , decltype( az ) , Executor >( d , az ,
                    o ).solve() , opt , "HDA*[AZ]" + tag );
   const AbstractStateDistribution< PlanningD > a( d );
   check_plan( d , HDAStar< PlanningD , decltype( a ) , Executor >( d , a , o )
                   .solve() , opt , "HDA*[A]" + tag );
   const StateHashDistribution< PlanningD > h( d );
   const auto rh = HDAStar< PlanningD , decltype( h ) , Executor >( d , h ,
                                                                   o ).solve();
   check_plan( d , rh , opt , "HDA*[H]" + tag );
   // the owner of a state computes its heuristic once, when it stores it
   check( rh.stats.evaluated == rh.stats.stored ,
          "HDA*[H] evaluates only the new states" + tag );
   // the lazy HDA*: the owner computes the heuristic when it selects
   ParallelOptions lo = o;
   lo.lazy_heuristic = true;
   const auto rl = HDAStar< PlanningD , decltype( h ) , Executor >( d , h ,
                                                                  lo ).solve();
   check_plan( d , rl , opt , "lazy HDA*[H]" + tag );
   // (at most once each, and not those left in OPEN above the optimum)
   check( rl.stats.evaluated <= rl.stats.stored ,
          "lazy HDA*[H] evaluates at most the states it stores" + tag +
          " (" + std::to_string( rl.stats.evaluated ) + " of " +
          std::to_string( rl.stats.stored ) + ", HDA*[H] " +
          std::to_string( rh.stats.evaluated ) + ")" );
   check_plan( d , FarmAStar< PlanningD , Executor >( d , o ).solve() , opt ,
               "FarmAStar" + tag );
   // the stubborn sets, a function of the state whichever worker expands it
   PlanningOptions so = po1;
   so.stubborn_sets = true;
   const PlanningD ds( SASTask::read_file( data + "/planning/" + name ) ,
                       so );
   const StateHashDistribution< PlanningD > hs( ds );
   check_plan( ds , HDAStar< PlanningD , decltype( hs ) , Executor >( ds ,
                     hs , o ).solve() , opt , "HDA*[H] with stubborn sets" +
               tag );
   // the orbit space search, the canonical state a function of the state
   if( std::string( name ) == "gripper-01.sas" ) {
    const SASTask t = SASTask::read_file( data + "/planning/" + name );
    PlanningOptions sy = po1;
    sy.symmetries = true;
    for( const auto & [ a , b ] : { std::pair{ "ball1" , "ball2" } ,
                                    std::pair{ "ball2" , "ball3" } ,
                                    std::pair{ "ball3" , "ball4" } ,
                                    std::pair{ "left" , "right" } } )
     sy.generators.push_back( rename_symmetry( t , a , b ) );
    const PlanningD dy( t , sy );
    const StateHashDistribution< PlanningD > hy( dy );
    check_plan( dy , HDAStar< PlanningD , decltype( hy ) , Executor >( dy ,
                      hy , o ).solve() , opt , "HDA*[H] on the orbits" +
                tag );
    PlanningOptions sb = po1;
    sb.blocks = find_object_blocks( t );
    const PlanningD db( t , sb );
    const StateHashDistribution< PlanningD > hb( db );
    check_plan( db , HDAStar< PlanningD , decltype( hb ) , Executor >( db ,
                      hb , o ).solve() , opt , "HDA*[H] on the orbits of "
                "the blocks" + tag );
    }
   const PerfectHashDistribution< Planning< 1 > > ph( d1 );
   const auto r1 = HDAStar< Planning< 1 > , decltype( ph ) , Executor >(
                    d1 , ph , o ).solve();
   check( r1.solved() && ( r1.cost == opt ) &&
          ( simulate( d1.task() , d1.plan( r1.path ) ) == opt ) ,
          "HDA*[P] on one word" + tag );
   if constexpr( All ) {
    PBNFOptions po;
    po.threads = p;
    check_plan( d , SafePBNF< PlanningD , Executor >( d , po ).solve() , opt ,
                "SafePBNF" + tag );
    check_plan( d , SPAStar< PlanningD , Executor >( d , o ).solve() , opt ,
                "SPA*" + tag );
    check_plan( d , MQAStar< PlanningD , Executor >( d , o ).solve() , opt ,
                "MQA*" + tag );
    }
   }
  }
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- INSTANTIATIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

template void test_planning_parallel< ADS::ThreadPool >( const std::string & );
#ifdef PBEFS_HAS_OPENMP
 template void test_planning_parallel< ADS::OpenMPExecutor >
   ( const std::string & );
#endif
#ifdef PBEFS_HAS_FASTFLOW
 template void test_planning_parallel< ADS::FastFlowExecutor , false >
   ( const std::string & );
#endif

/*--------------------------------------------------------------------------*/
/*------------------------- End File planning.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
