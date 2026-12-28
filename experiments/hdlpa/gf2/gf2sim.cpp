// synchronous simulation of HDA* for the GF(2) distributions: p virtual
// workers, one expansion each per round, a message delivered at the start
// of the next round; the counts do not depend on the load of the machine.
//  gf2sim <domain> <instance> <p,p,...> <dist,dist,...> <limit> [sample]
//  domain: tiles15 (instance: Korf id), tiles24 (walk length:seed),
//          grid4/grid8 (movingai file or random WxH:prob:seed), msa (fasta),
//          planning (sas file)
#include "PBeFS/astar/AStar.h"
#include "PBeFS/astar/AutoDistribution.h"
#include "PBeFS/astar/Grid.h"
#include "PBeFS/astar/Planning.h"
#include "PBeFS/astar/SequenceAlignment.h"
#include "PBeFS/astar/SlidingTile.h"
#include <fstream>
#include <iostream>
#include <queue>
#include <random>
#include <sstream>
#include <unordered_map>
using namespace PBeFS_di_unipi_it;

struct R { std::uint64_t exp = 0 , gen = 0 , sent = 0 , rounds = 0;
           std::vector< std::uint64_t > by; double cost = -1; };

template< class D , class X >
R sim( const D & d , const X & x , unsigned p , std::size_t lim ) {
 using S = state_t< D >; using C = cost_t< D >;
 struct E { C f , g; S s; };
 struct Cmp { bool operator()( const E & a , const E & b ) const {
  return a.f != b.f ? a.f > b.f : a.g < b.g; } };
 std::vector< std::priority_queue< E , std::vector< E > , Cmp > > open( p );
 std::vector< std::vector< std::pair< S , C > > > in( p ) , nx( p );
 struct H { const D * d; std::size_t operator()( const S & s ) const {
  return std::size_t( d->hash( s ) ); } };
 std::unordered_map< S , std::pair< C , bool > , H > cl( 16 , H{ &d } );
 R r; r.by.assign( p , 0 );
 C inc = std::numeric_limits< C >::max(); bool found = false;
 auto ins = [ & ]( const S & s , C g ) {
  const C h = d.heuristic( s ); if( found && g + h >= inc ) return;
  auto [ it , fr ] = cl.try_emplace( s , g , false );
  if( ! fr ) { if( g < it->second.first ) it->second = { g , false }; else return; }
  open[ x.owner( s , p ) ].push( E{ g + h , g , s } );
  };
 const S s0 = d.initial_state(); ins( s0 , C( 0 ) );
 for( ;; ) {
  bool any = false;
  for( unsigned w = 0 ; w < p ; ++w ) { for( auto & [ s , g ] : in[ w ] ) ins( s , g ); in[ w ].clear(); }
  for( unsigned w = 0 ; w < p ; ++w ) {
   auto & o = open[ w ];
   while( ! o.empty() ) { const auto & c = cl[ o.top().s ]; if( c.second || o.top().g != c.first ) { o.pop(); continue; } break; }
   if( o.empty() || ( found && o.top().f >= inc ) ) continue;
   any = true;
   const E e = o.top(); o.pop(); cl[ e.s ].second = true; ++r.exp; ++r.by[ w ];
   if( d.is_goal( e.s ) ) { if( ! found || e.g < inc ) inc = e.g; found = true; continue; }
   d.for_each_successor( e.s , d.heuristic( e.s ) , [ & ]( const S & t , C c , C ht ) {
    ++r.gen; if( found && e.g + c + ht >= inc ) return;
    const unsigned dst = x.owner( t , p );
    if( dst == w ) ins( t , e.g + c ); else { nx[ dst ].emplace_back( t , e.g + c ); ++r.sent; }
    } );
   }
  for( unsigned w = 0 ; w < p ; ++w ) { if( ! nx[ w ].empty() ) any = true; std::swap( in[ w ] , nx[ w ] ); nx[ w ].clear(); }
  ++r.rounds;
  if( ! any || r.exp > lim ) break;
  }
 r.cost = found ? double( inc ) : -1; return r;
 }

static std::vector< std::string > split( const std::string & s ) {
 std::vector< std::string > v; std::istringstream is( s ); std::string q;
 while( std::getline( is , q , ',' ) ) v.push_back( q ); return v; }

template< class D >
void run( const std::string & inst , const D & d , const std::vector< std::string > & ps ,
          const std::vector< std::string > & dists , std::size_t lim , std::size_t sample ) {
 SearchOptions so; so.node_limit = lim;
 const auto a = astar( d , OpenKind::automatic , so );
 if( ! a.solved() ) { std::cout << inst << ",astar-limit" << std::endl; return; }
 const FeatureModel< D > m( d , sample );
 for( auto & sp : ps ) {
  const unsigned p = unsigned( std::stoul( sp ) );
  for( auto & dn : dists ) {
   R r; DistributionEstimate e; std::string extra = ",,,,,,,";
   auto go = [ & ]( const auto & x ) { e = m.estimate( x , p ); r = sim( d , x , p , 5 * lim ); };
   if( dn == "AZ" ) {
    if constexpr( AbstractFeatureDomain< D > ) go( AbstractZobristDistribution< D >( d ) );
    else continue;
    }
   else if( dn.rfind( "CZ" , 0 ) == 0 || dn.rfind( "CZB" , 0 ) == 0 ) {
    const bool bound = dn.find( ":B" ) != std::string::npos;
    const auto colon = dn.find( ':' );
    FeatureAbstraction st; const FeatureAbstraction * sp0 = nullptr;
    if( colon != std::string::npos && dn.substr( colon + 1 ) != "B" ) {
     const std::string f = dn.substr( colon + 1 );
     if( f == "AZ" ) {   // the projection of the Domain, that of AZ
      if constexpr( AbstractFeatureDomain< D > ) {
       st.abstract.resize( d.num_features() );
       for( std::size_t i = 0 ; i < st.abstract.size() ; ++i )
        st.abstract[ i ] = std::uint32_t( d.abstract_feature( i ) );
       st.num_abstract = std::uint32_t( d.num_abstract_features() );
       }
      else continue;
      }
     else st = f == "GRAZ" ? sparsest_cut_abstraction( m ) : f == "GRAZS" ?
          sparsest_cut_abstraction( m , CutObjective::sampled_sparsity ) : f == "GAZ" ?
          greedy_abstraction( m ) : f == "FAZ" ? fluency_abstraction( m ) : dynamic_state_abstraction( m );
     sp0 = &st;
     }
    const auto ck = coded_kernel( m , p , 1 , 1 , sp0 , bound ? std::sqrt( double( p ) ) : 0 );
    std::ostringstream os; os << ',' << ck.rank << ',' << ck.estimate.co << ',' << ck.estimate.sigma2 << ','
     << ck.estimate.lb_low << ',' << ck.estimate.lb_high << ',' << ck.psi_mean << ',' << ck.psi;
    extra = os.str() + ( ck.capped ? "capped" : "" );
    if( dn.rfind( "CZ0" , 0 ) == 0 )   // phase 1 only: a random draw on V
     go( TableZobristDistribution< D >( d , kernel_table( m.num_features() , ck.basis , 1 ) , dn ) );
    else
     go( TableZobristDistribution< D >( d , ck.table , dn ) );
    }
   else go( make_distribution( m , dn , 1 , 1 , p ) );
   const double mx = *std::max_element( r.by.begin() , r.by.end() );
   std::cout << inst << ',' << dn << ',' << p << ',' << r.cost << ',' << r.exp << ',' << a.stats.expanded << ','
             << double( r.exp ) / double( a.stats.expanded ) - 1 << ',' << ( r.gen ? double( r.sent ) / double( r.gen ) : 0 ) << ','
             << mx / ( double( r.exp ) / p ) << ',' << r.rounds << ',' << e.co << ',' << e.lb << ',' << e.efficiency << extra << std::endl;
   }
  }
 }

int main( int argc , char ** argv ) {
 if( argc < 6 ) { std::cerr << "usage" << std::endl; return 1; }
 const std::string dom = argv[ 1 ] , inst = argv[ 2 ];
 const auto ps = split( argv[ 3 ] ) , ds = split( argv[ 4 ] );
 const std::size_t lim = std::stoul( argv[ 5 ] ) , sample = argc > 6 ? std::stoul( argv[ 6 ] ) : 32768;
 const std::string data = DATA;
 std::cout << "instance,dist,p,cost,expanded,astar,SO,CO,LB,rounds,estCO,estLB,esteff,rank,expCO,expsigma2,lblow,lbhigh,psimean,psi" << std::endl;
 if( dom == "tiles15" ) {
  using F = FifteenPuzzle;
  std::ifstream f( data + "/15-puzzle/korf100.txt" ); std::string line; std::vector< F::board_type > b;
  while( std::getline( f , line ) ) { if( line.empty() || line[ 0 ] == '#' ) continue; std::istringstream is( line ); F::board_type x; for( auto & t : x ) { int v; is >> v; t = std::uint8_t( v ); } b.push_back( x ); }
  for( auto & id : split( inst ) ) run( id , F( b[ std::stoi( id ) - 1 ] ) , ps , ds , lim , sample );
  }
 else if( dom == "tiles24" ) {
  using F = TwentyFourPuzzle;
  for( auto & w : split( inst ) ) {
   const auto c = w.find( ':' ); const int n = std::stoi( w.substr( 0 , c ) ); const std::uint64_t seed = std::stoull( w.substr( c + 1 ) );
   auto bd = F::korf_goal(); std::mt19937_64 gen( seed ); int blank = 0 , last = -1;
   for( int i = 0 ; i < n ; ++i ) { int nx[ 4 ] , k = 0; const int r = blank / 5 , cc = blank % 5;
    if( r > 0 ) nx[ k++ ] = blank - 5; if( cc > 0 ) nx[ k++ ] = blank - 1; if( cc < 4 ) nx[ k++ ] = blank + 1; if( r < 4 ) nx[ k++ ] = blank + 5;
    int to; do to = nx[ gen() % unsigned( k ) ]; while( to == last ); std::swap( bd[ blank ] , bd[ to ] ); last = blank; blank = to; }
   run( w , F( bd ) , ps , ds , lim , sample );
   }
  }
 else if( dom == "grid4" || dom == "grid8" ) {
  GridMap gm; int w , h; double pr; unsigned long long seed;
  if( std::sscanf( inst.c_str() , "%dx%d:%lf:%llu" , &w , &h , &pr , &seed ) == 4 ) gm = GridMap::random( w , h , pr , seed );
  else { std::ifstream in( inst ); gm = GridMap::read_movingai( in ); }
  const int sx = 0 , sy = gm.height() - 1 , gx = gm.width() - 1 , gy = gm.height() - 1;
  if( dom == "grid4" ) run( inst , Grid< 4 >( gm , sx , sy , gx , gy , 100 ) , ps , ds , lim , sample );
  else run( inst , Grid< 8 >( gm , sx , sy , gx , gy , 100 ) , ps , ds , lim , sample );
  }
 else if( dom == "msa" ) {
  std::ifstream in( inst ); std::stringstream ss; ss << in.rdbuf(); std::istringstream is( ss.str() );
  run( inst , SequenceAlignment<>( SequenceAlignment<>::read_fasta( is ) , pam250 , 4 , 16 , 8 ) , ps , ds , lim , sample );
  }
 else if( dom == "planning" ) {
  SASTask t = SASTask::read_file( inst );
  if( PlanningBase::words_for( t ) <= 2 ) run( inst , Planning< 2 >( std::move( t ) ) , ps , ds , lim , sample );
  else std::cout << inst << ",too-wide" << std::endl;
  }
 return 0;
 }
