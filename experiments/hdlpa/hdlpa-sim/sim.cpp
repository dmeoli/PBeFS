// Single-threaded simulator of hash-distributed LPA* (HD-LPA*) under any
// interleaving of p workers, with the owner-side merge of the two message
// kinds (Relax by min, Invalidate acted on only when it names the parent),
// remote reads of g modelled by C++11 coherence on single-writer atomic
// locations (a read may return any write not older than the last write that
// happens-before it, nor older than the last value the same thread read),
// happens-before carried by vector clocks through the batches of the
// channels (release at the push, acquire at the drain), FIFO per ordered
// pair of workers, and an invariant checker run at every quiescent point.
//
// Variants:  1 = single-phase interleaved (the study's sketch)
//            2 = two-phase "freeze after raise" (the design of DESIGN.md)
// Negative controls (should make the checker fail somewhere):
//   --send-before-write   messages pushed before g is written
//   --nonfifo             a batch drained from a random position of the channel
//   --nowake              no wake-up broadcast when the target key rises
//   --badcoalesce         Relax records merged across an Invalidate
//
// Build: g++ -O2 -std=c++20 -o sim sim.cpp
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <queue>
#include <random>
#include <string>
#include <vector>

using ll = long long;
static const ll INF = (ll)1e15;
static ll add( ll a , ll b ) { return ( a >= INF || b >= INF ) ? INF : a + b; }

struct Key {
 ll k1 , k2;
 bool operator<( const Key & o ) const {
  return k1 < o.k1 || ( k1 == o.k1 && k2 < o.k2 );
 }
};

enum Kind : int { RELAX , INVAL , WAKE };
struct Msg { int kind; int v; ll x; int u; };
struct Batch { std::vector< Msg > m; std::vector< ll > vc; };

struct Opt {
 int variant = 2;
 bool send_before_write = false , nonfifo = false , nowake = false ,
      badcoalesce = false , coalesce = true , lazylocal = false;
 double pmin = 0.5;          // probability of expanding the least key
 ll step_cap = 2000000;
};

struct Graph {
 int n;                                  // nodes 0..n-1, target t* = n
 std::vector< int > eu , ev;             // edges
 std::vector< ll > c;                    // current costs (INF = absent)
 std::vector< std::vector< int > > out , in;   // edge indices
 std::vector< int > goals;
 int s0 = 0;
 std::vector< ll > h;
};

struct Stats {
 ll over = 0 , under = 0 , relax = 0 , inval = 0 , wake = 0 , batches = 0 ,
    rescans = 0 , reads = 0 , deferred = 0 , steps = 0;
 ll max_under_per_node_phase1 = 0;
};

struct Sim {
 Graph & G; Opt o; int p; std::mt19937_64 rng;
 std::vector< int > owner;               // owner of each node, and of t*
 // owner-written state
 std::vector< ll > g , rhs; std::vector< int > par;
 std::vector< char > raised;             // raised in this episode
 std::vector< int > under_cnt;           // under-expansions in this phase
 std::vector< ll > mirror;               // per goal, at the owner of t*
 ll Bval = INF;                          // key(t*) = [B;B]
 // memory model: locations 0..n-1 = g, n = B
 struct W { ll val; ll seq; };
 std::vector< std::vector< W > > hist;
 std::vector< std::vector< ll > > VC;    // VC[i][j]
 std::vector< std::vector< int > > lastread;   // [worker][loc] index
 // channels, inboxes, outboxes
 std::vector< std::vector< std::deque< Batch > > > chan;  // chan[from][to]
 std::vector< std::deque< Msg > > inbox;
 std::vector< std::vector< std::vector< Msg > > > outbox;   // [from][to]
 std::vector< char > passive;
 struct Rescan { int v; size_t k; ll best; int bp; bool active; };
 std::vector< Rescan > rs;
 std::vector< std::deque< int > > rsq;   // pending rescans per worker
 int phase = 1;                          // variant 2: 1 or 2
 Stats st;
 std::vector< std::string > errors;

 Sim( Graph & g_ , Opt o_ , int p_ , uint64_t seed )
  : G( g_ ) , o( o_ ) , p( p_ ) , rng( seed ) {
  int n = G.n;
  owner.resize( n + 1 );
  for( int v = 0 ; v <= n ; ++v ) owner[ v ] = int( rng() % p );
  g.assign( n , INF ); rhs.assign( n , INF ); par.assign( n , -1 );
  raised.assign( n , 0 ); under_cnt.assign( n , 0 );
  mirror.assign( G.goals.size() , INF );
  rhs[ G.s0 ] = 0;
  hist.assign( n + 1 , std::vector< W >{ W{ INF , 0 } } );
  VC.assign( p , std::vector< ll >( p , 0 ) );
  lastread.assign( p , std::vector< int >( n + 1 , 0 ) );
  chan.assign( p , std::vector< std::deque< Batch > >( p ) );
  inbox.assign( p , {} );
  outbox.assign( p , std::vector< std::vector< Msg > >( p ) );
  passive.assign( p , 0 );
  rs.assign( p , Rescan{ 0 , 0 , 0 , -1 , false } );
  rsq.assign( p , {} );
 }

 int writer( int loc ) const { return loc == G.n ? owner[ G.n ] : owner[ loc ]; }
 void write( int i , int loc , ll val ) {
  VC[ i ][ i ]++;
  hist[ loc ].push_back( W{ val , VC[ i ][ i ] } );
 }
 ll read( int r , int loc ) {
  st.reads++;
  auto & H = hist[ loc ];
  int w = writer( loc );
  // largest k with H[k].seq <= VC[r][w]
  int lo = 0;
  for( int k = int( H.size() ) - 1 ; k >= 0 ; --k )
   if( H[ k ].seq <= VC[ r ][ w ] ) { lo = k; break; }
  lo = std::max( lo , lastread[ r ][ loc ] );
  int hi = int( H.size() ) - 1;
  int idx = ( rng() % 2 ) ? hi : lo + int( rng() % ( hi - lo + 1 ) );
  lastread[ r ][ loc ] = idx;
  return H[ idx ].val;
 }
 void barrier( void ) {
  // full synchronization; histories compressed to their last write
  std::vector< ll > m( p , 0 );
  for( int i = 0 ; i < p ; ++i )
   for( int j = 0 ; j < p ; ++j ) m[ j ] = std::max( m[ j ] , VC[ i ][ j ] );
  for( int i = 0 ; i < p ; ++i ) VC[ i ] = m;
  for( auto & H : hist ) { W last = H.back(); H.assign( 1 , last ); }
  for( auto & L : lastread ) std::fill( L.begin() , L.end() , 0 );
 }

 Key key( int v ) const {
  ll m = std::min( g[ v ] , rhs[ v ] );
  if( m >= INF ) return Key{ INF , INF };
  return Key{ add( m , G.h[ v ] ) , m };
 }
 Key Bkey( ll B ) const { return Key{ B , B }; }

 // the message m of worker i, put in its outbox (or in its own inbox)
 void emit( int i , Msg m ) {
  int to = owner[ m.v ];
  if( m.kind == RELAX ) st.relax++; else if( m.kind == INVAL ) st.inval++;
  else st.wake++;
  if( to == i ) {                    // a local message is applied at once
   if( o.lazylocal ) inbox[ i ].push_back( m ); else process( i , m );
   return;
  }
  auto & ob = outbox[ i ][ to ];
  if( o.coalesce && m.kind == RELAX && m.v != G.n ) {
   for( int k = int( ob.size() ) - 1 ; k >= 0 ; --k ) {
    if( ob[ k ].v != m.v ) continue;
    if( ob[ k ].kind == INVAL && ! o.badcoalesce ) break;   // run closed
    if( ob[ k ].kind == RELAX ) {
     if( m.x < ob[ k ].x ) { ob[ k ].x = m.x; ob[ k ].u = m.u; }
     return;
    }
   }
  }
  ob.push_back( m );
 }
 void flush( int i , int to ) {
  auto & ob = outbox[ i ][ to ];
  if( ob.empty() ) return;
  st.batches++;
  chan[ i ][ to ].push_back( Batch{ ob , VC[ i ] } );
  ob.clear();
 }
 bool outboxes_empty( int i ) const {
  for( auto & ob : outbox[ i ] ) if( ! ob.empty() ) return false;
  return true;
 }

 // the target t*, kept consistent at once by its owner
 void target_update( int i ) {
  ll m = INF;
  for( ll x : mirror ) m = std::min( m , x );
  ll old = Bval;
  if( m != old ) {
   Bval = m;
   write( i , G.n , m );
   if( m > old && ! o.nowake && ! ( o.variant == 2 && phase == 2 ) )
    for( int j = 0 ; j < p ; ++j ) if( j != i ) {   // wake-up broadcast
     st.wake++;
     outbox[ i ][ j ].push_back( Msg{ WAKE , -1 , 0 , -1 } );
    }
  }
 }
 int goal_index( int v ) const {
  for( size_t k = 0 ; k < G.goals.size() ; ++k ) if( G.goals[ k ] == v ) return int( k );
  return -1;
 }

 void start_rescan( int i , int v ) { rsq[ i ].push_back( v ); }
 // one step of the rescan of worker i: false if it has none
 bool rescan_step( int i ) {
  Rescan & R = rs[ i ];
  if( ! R.active ) {
   if( rsq[ i ].empty() ) return false;
   R = Rescan{ rsq[ i ].front() , 0 , INF , -1 , true };
   rsq[ i ].pop_front();
   st.rescans++;
   if( R.v == G.s0 ) { rhs[ R.v ] = 0; par[ R.v ] = -1; R.active = false; return true; }
  }
  auto & I = G.in[ R.v ];
  if( R.k < I.size() ) {
   int e = I[ R.k++ ];
   int w = G.eu[ e ];
   ll gw = ( owner[ w ] == i ) ? g[ w ] : read( i , w );
   ll x = add( gw , G.c[ e ] );
   if( x < R.best ) { R.best = x; R.bp = w; }
   return true;
  }
  rhs[ R.v ] = R.best; par[ R.v ] = R.best < INF ? R.bp : -1;
  R.active = false;
  return true;
 }

 void process( int i , const Msg & m ) {
  if( m.kind == WAKE ) return;
  if( m.v == G.n ) {                               // the target
   int k = goal_index( m.u );
   mirror[ k ] = ( m.kind == RELAX ) ? m.x : INF;
   target_update( i );
   return;
  }
  if( m.kind == RELAX ) {
   if( m.v != G.s0 && m.x < rhs[ m.v ] ) { rhs[ m.v ] = m.x; par[ m.v ] = m.u; }
  }
  else if( par[ m.v ] == m.u )
   start_rescan( i , m.v );
 }

 bool below( int v , Key B ) const {
  Key k = key( v );
  if( k < B ) return true;
  return goal_index( v ) >= 0 && ! ( B < k );
 }
 bool eligible( int v , Key B ) const {
  if( g[ v ] == rhs[ v ] ) return false;
  // a goal is joined to t* by an edge of cost 0, so that an inconsistent
  // goal must not be left even at a key equal to B
  if( ! below( v , B ) ) return false;
  if( o.variant == 2 && phase == 1 && g[ v ] > rhs[ v ] && raised[ v ] ) return false;
  return true;
 }

 // worker i tries to expand: true if it did
 bool try_expand( int i ) {
  ll Bread = ( owner[ G.n ] == i ) ? Bval : read( i , G.n );
  Key B = Bkey( Bread );
  std::vector< int > el;
  for( int v = 0 ; v < G.n ; ++v )
   if( owner[ v ] == i && eligible( v , B ) ) el.push_back( v );
  if( el.empty() ) return false;
  int u;
  if( std::uniform_real_distribution<>( 0 , 1 )( rng ) < o.pmin ) {
   u = el[ 0 ];
   for( int v : el ) if( key( v ) < key( u ) ) u = v;
  }
  else u = el[ rng() % el.size() ];
  int gk = goal_index( u );
  if( g[ u ] > rhs[ u ] ) {                        // overconsistent
   st.over++;
   ll ng = rhs[ u ];
   auto sends = [ & ]( ll gu ) {
    for( int e : G.out[ u ] )
     if( G.c[ e ] < INF ) emit( i , Msg{ RELAX , G.ev[ e ] , add( gu , G.c[ e ] ) , u } );
    if( gk >= 0 ) emit( i , Msg{ RELAX , G.n , gu , u } );
   };
   if( o.send_before_write ) { sends( ng ); for( int j = 0 ; j < p ; ++j ) flush( i , j ); }
   g[ u ] = ng; write( i , u , ng );
   if( ! o.send_before_write ) sends( ng );
  }
  else {                                           // underconsistent
   if( o.variant == 2 && phase == 2 )
    errors.push_back( "an underconsistent state eligible in phase 2" );
   st.under++;
   under_cnt[ u ]++;
   if( o.variant == 2 && phase == 1 )
    st.max_under_per_node_phase1 = std::max< ll >( st.max_under_per_node_phase1 ,
                                                   under_cnt[ u ] );
   auto sends = [ & ]( void ) {
    for( int e : G.out[ u ] ) emit( i , Msg{ INVAL , G.ev[ e ] , 0 , u } );
    if( gk >= 0 ) emit( i , Msg{ INVAL , G.n , 0 , u } );
   };
   if( o.send_before_write ) { sends(); for( int j = 0 ; j < p ; ++j ) flush( i , j ); }
   g[ u ] = INF; write( i , u , INF );
   raised[ u ] = 1;
   if( ! o.send_before_write ) sends();
   start_rescan( i , u );
  }
  return true;
 }

 bool quiescent( void ) const {
  for( int i = 0 ; i < p ; ++i ) {
   if( ! passive[ i ] ) return false;
   if( ! inbox[ i ].empty() || rs[ i ].active || ! rsq[ i ].empty() ) return false;
   for( int j = 0 ; j < p ; ++j ) if( ! chan[ j ][ i ].empty() ) return false;
  }
  return true;
 }

 // one step of a random enabled worker; false at quiescence
 bool step( void ) {
  std::vector< int > order( p );
  for( int i = 0 ; i < p ; ++i ) order[ i ] = i;
  std::shuffle( order.begin() , order.end() , rng );
  for( int i : order ) {
   if( rs[ i ].active || ! rsq[ i ].empty() ) { rescan_step( i ); return true; }
   // possible actions: drain a channel, process the inbox, expand, flush
   std::vector< int > from;
   for( int j = 0 ; j < p ; ++j ) if( ! chan[ j ][ i ].empty() ) from.push_back( j );
   int choice = int( rng() % 4 );
   if( choice == 0 && ! from.empty() ) {
    int j = from[ rng() % from.size() ];
    auto & q = chan[ j ][ i ];
    size_t pos = o.nonfifo ? rng() % q.size() : 0;
    Batch b = q[ pos ]; q.erase( q.begin() + pos );
    for( int k = 0 ; k < p ; ++k ) VC[ i ][ k ] = std::max( VC[ i ][ k ] , b.vc[ k ] );
    for( auto & m : b.m ) inbox[ i ].push_back( m );
    passive[ i ] = 0;
    return true;
   }
   if( choice == 1 && ! inbox[ i ].empty() ) {
    Msg m = inbox[ i ].front(); inbox[ i ].pop_front();
    passive[ i ] = 0;
    process( i , m );
    return true;
   }
   if( choice == 2 && ! passive[ i ] ) {
    if( try_expand( i ) ) return true;
   }
   if( choice == 3 && ! passive[ i ] ) {
    std::vector< int > d;
    for( int j = 0 ; j < p ; ++j ) if( ! outbox[ i ][ j ].empty() ) d.push_back( j );
    if( ! d.empty() ) { flush( i , d[ rng() % d.size() ] ); return true; }
   }
   // become passive if nothing to do: inbox empty, no eligible state with
   // the B it reads, outboxes flushed
   if( ! passive[ i ] && inbox[ i ].empty() ) {
    if( try_expand( i ) ) return true;
    if( ! outboxes_empty( i ) ) {
     for( int j = 0 ; j < p ; ++j ) flush( i , j );
     return true;
    }
    passive[ i ] = 1;
    return true;
   }
  }
  // all passive: are there messages left?
  if( quiescent() ) return false;
  return true;
 }

 bool run_phase( const char * name ) {
  for( int i = 0 ; i < p ; ++i ) passive[ i ] = 0;
  ll s = 0;
  while( step() ) {
   if( ++s > o.step_cap ) {
    ll mx = 0;
    for( int v = 0 ; v < G.n ; ++v ) if( g[ v ] < INF ) mx = std::max( mx , g[ v ] );
    errors.push_back( std::string( "no termination in " ) + name +
                      " (largest finite g " + std::to_string( mx ) + ")" );
    return false;
   }
  }
  st.steps += s;
  return true;
 }

 // the events of an episode at the barrier: decreases by the O(1) rule,
 // increases on the parent edge by a rescan
 void apply_events( const std::vector< std::pair< int , ll > > & ev ) {
  for( auto [ e , to ] : ev ) {
   ll from = G.c[ e ];
   G.c[ e ] = to;
   int u = G.eu[ e ] , v = G.ev[ e ];
   if( v == G.s0 ) continue;
   if( to < from ) {
    ll x = add( g[ u ] , to );
    if( x < rhs[ v ] ) { rhs[ v ] = x; par[ v ] = u; }
   }
   else if( to > from && par[ v ] == u ) {
    ll best = INF; int bp = -1;
    for( int f : G.in[ v ] ) {
     ll x = add( g[ G.eu[ f ] ] , G.c[ f ] );
     if( x < best ) { best = x; bp = G.eu[ f ]; }
    }
    rhs[ v ] = best; par[ v ] = best < INF ? bp : -1;
   }
  }
 }

 // Dijkstra from s0 under the current costs
 std::vector< ll > dijkstra( void ) const {
  std::vector< ll > d( G.n , INF );
  using P = std::pair< ll , int >;
  std::priority_queue< P , std::vector< P > , std::greater< P > > q;
  d[ G.s0 ] = 0; q.push( { 0 , G.s0 } );
  while( ! q.empty() ) {
   auto [ du , u ] = q.top(); q.pop();
   if( du > d[ u ] ) continue;
   for( int e : G.out[ u ] ) {
    ll x = add( du , G.c[ e ] );
    if( x < d[ G.ev[ e ] ] ) { d[ G.ev[ e ] ] = x; q.push( { x , G.ev[ e ] } ); }
   }
  }
  return d;
 }

 // the checks at a quiescent point
 void check( const char * where , bool final ) {
  auto fail = [ & ]( const std::string & s ) {
   errors.push_back( std::string( where ) + ": " + s );
  };
  for( int v = 0 ; v < G.n ; ++v ) {
   ll best = ( v == G.s0 ) ? 0 : INF;
   if( v != G.s0 )
    for( int e : G.in[ v ] ) best = std::min( best , add( g[ G.eu[ e ] ] , G.c[ e ] ) );
   if( rhs[ v ] != best ) { fail( "rhs not exact at " + std::to_string( v ) ); return; }
   if( v != G.s0 && best < INF ) {
    bool ok = false;
    for( int e : G.in[ v ] )
     if( G.eu[ e ] == par[ v ] && add( g[ par[ v ] ] , G.c[ e ] ) == best ) ok = true;
    if( ! ok ) { fail( "parent not exact at " + std::to_string( v ) ); return; }
   }
  }
  ll m = INF;
  for( size_t k = 0 ; k < G.goals.size() ; ++k ) {
   if( mirror[ k ] != g[ G.goals[ k ] ] ) { fail( "mirror of a goal not exact" ); return; }
   m = std::min( m , mirror[ k ] );
  }
  if( m != Bval ) { fail( "target not consistent" ); return; }
  Key B = Bkey( Bval );
  for( int v = 0 ; v < G.n ; ++v )
   if( g[ v ] != rhs[ v ] && below( v , B ) ) {
    // in phase 1 of variant 2 the frozen overconsistent ones may stay
    if( o.variant == 2 && ! final && g[ v ] > rhs[ v ] && raised[ v ] ) continue;
    fail( "inconsistent state below the target key: " + std::to_string( v ) );
    return;
   }
  if( ! final ) return;
  auto d = dijkstra();
  ll dt = INF;
  for( int t : G.goals ) dt = std::min( dt , d[ t ] );
  if( Bval != dt ) { fail( "cost " + std::to_string( Bval ) + " not optimal " + std::to_string( dt ) ); return; }
  if( dt < INF ) {                                 // the path by the parents
   int t = -1;
   for( int x : G.goals ) if( g[ x ] == dt ) t = x;
   ll cost = 0; int v = t , len = 0;
   while( v != G.s0 ) {
    int u = par[ v ];
    if( u < 0 || ++len > G.n ) { fail( "path by the parents broken" ); return; }
    ll ce = INF;
    for( int e : G.in[ v ] ) if( G.eu[ e ] == u ) ce = std::min( ce , G.c[ e ] );
    cost = add( cost , ce ); v = u;
   }
   if( cost != dt ) fail( "path cost " + std::to_string( cost ) + " != " + std::to_string( dt ) );
  }
 }

 bool episode( const std::vector< std::pair< int , ll > > & ev ) {
  barrier();
  apply_events( ev );
  std::fill( raised.begin() , raised.end() , 0 );
  std::fill( under_cnt.begin() , under_cnt.end() , 0 );
  if( o.variant == 1 ) {
   if( ! run_phase( "episode" ) ) return false;
   check( "end" , true );
  }
  else {
   phase = 1;
   if( ! run_phase( "phase 1" ) ) return false;
   check( "end of phase 1" , false );
   barrier();
   phase = 2;
   if( ! run_phase( "phase 2" ) ) return false;
   check( "end" , true );
  }
  return errors.empty();
 }
};

// ---------------------------------------------------------------------------
static void finish( Graph & G ) {
 G.out.assign( G.n , {} ); G.in.assign( G.n , {} );
 for( size_t e = 0 ; e < G.eu.size() ; ++e ) {
  G.out[ G.eu[ e ] ].push_back( int( e ) );
  G.in[ G.ev[ e ] ].push_back( int( e ) );
 }
 // h = hop distance to the nearest goal over all edges (costs >= 1)
 G.h.assign( G.n , INF );
 std::deque< int > q;
 for( int t : G.goals ) { G.h[ t ] = 0; q.push_back( t ); }
 while( ! q.empty() ) {
  int v = q.front(); q.pop_front();
  for( int e : G.in[ v ] ) {
   int u = G.eu[ e ];
   if( G.h[ u ] == INF ) { G.h[ u ] = G.h[ v ] + 1; q.push_back( u ); }
  }
 }
}

static Graph random_graph( std::mt19937_64 & r , int n , int deg , int ngoals , bool h0 ) {
 Graph G; G.n = n;
 for( int u = 0 ; u < n ; ++u ) {
  int d = 1 + int( r() % deg );
  for( int k = 0 ; k < d ; ++k ) {
   int v = int( r() % n );
   if( v == u ) continue;
   G.eu.push_back( u ); G.ev.push_back( v ); G.c.push_back( 1 + ll( r() % 5 ) );
  }
 }
 for( int k = 0 ; k < ngoals ; ++k ) G.goals.push_back( 1 + int( r() % ( n - 1 ) ) );
 std::sort( G.goals.begin() , G.goals.end() );
 G.goals.erase( std::unique( G.goals.begin() , G.goals.end() ) , G.goals.end() );
 finish( G );
 if( h0 ) std::fill( G.h.begin() , G.h.end() , 0 );
 return G;
}

static Graph grid_graph( std::mt19937_64 & r , int w , int hgt ) {
 Graph G; G.n = w * hgt;
 auto id = [ & ]( int x , int y ) { return y * w + x; };
 for( int y = 0 ; y < hgt ; ++y ) for( int x = 0 ; x < w ; ++x ) {
  int dx[ 4 ] = { 1 , -1 , 0 , 0 } , dy[ 4 ] = { 0 , 0 , 1 , -1 };
  for( int k = 0 ; k < 4 ; ++k ) {
   int a = x + dx[ k ] , b = y + dy[ k ];
   if( a < 0 || b < 0 || a >= w || b >= hgt ) continue;
   G.eu.push_back( id( x , y ) ); G.ev.push_back( id( a , b ) );
   G.c.push_back( 1 + ll( r() % 2 ) );
  }
 }
 G.goals.push_back( G.n - 1 );
 finish( G );
 return G;
}

// the counterexample: s0 -> u (1), u <-> v (1), v -> t (1); the episode
// removes s0 -> u, after which t is unreachable
static Graph cte_graph( void ) {
 Graph G; G.n = 4;               // 0 = s0, 1 = u, 2 = v, 3 = t
 int E[][ 3 ] = { { 0 , 1 , 1 } , { 1 , 2 , 1 } , { 2 , 1 , 1 } , { 2 , 3 , 1 } };
 for( auto & e : E ) { G.eu.push_back( e[ 0 ] ); G.ev.push_back( e[ 1 ] ); G.c.push_back( e[ 2 ] ); }
 G.goals.push_back( 3 );
 finish( G );
 std::fill( G.h.begin() , G.h.end() , 0 );
 return G;
}

static std::vector< std::pair< int , ll > > random_events( std::mt19937_64 & r ,
                                                           const Graph & G , int k ) {
 std::vector< std::pair< int , ll > > ev;
 std::vector< ll > c = G.c;
 for( int j = 0 ; j < k ; ++j ) {
  int e = int( r() % G.c.size() );
  double z = std::uniform_real_distribution<>( 0 , 1 )( r );
  ll to = ( z < 0.2 ) ? INF : 1 + ll( r() % 5 );
  if( to == c[ e ] ) continue;
  // coalesced per edge: one event, the last value
  bool found = false;
  for( auto & x : ev ) if( x.first == e ) { x.second = to; found = true; }
  if( ! found ) ev.push_back( { e , to } );
  c[ e ] = to;
 }
 return ev;
}

int main( int argc , char ** argv ) {
 Opt o; int trials = 200 , episodes = 6 , pmax = 4; std::string mode = "random";
 uint64_t seed0 = 1; int pfixed = 0;
 for( int a = 1 ; a < argc ; ++a ) {
  std::string s = argv[ a ];
  if( s == "--variant" ) o.variant = atoi( argv[ ++a ] );
  else if( s == "--trials" ) trials = atoi( argv[ ++a ] );
  else if( s == "--episodes" ) episodes = atoi( argv[ ++a ] );
  else if( s == "--p" ) pmax = atoi( argv[ ++a ] );
  else if( s == "--mode" ) mode = argv[ ++a ];
  else if( s == "--pfixed" ) pfixed = atoi( argv[ ++a ] );
  else if( s == "--seed" ) seed0 = strtoull( argv[ ++a ] , 0 , 10 );
  else if( s == "--pmin" ) o.pmin = atof( argv[ ++a ] );
  else if( s == "--cap" ) o.step_cap = atoll( argv[ ++a ] );
  else if( s == "--send-before-write" ) o.send_before_write = true;
  else if( s == "--nonfifo" ) o.nonfifo = true;
  else if( s == "--nowake" ) o.nowake = true;
  else if( s == "--badcoalesce" ) o.badcoalesce = true;
  else if( s == "--lazylocal" ) o.lazylocal = true;
  else if( s == "--nocoalesce" ) o.coalesce = false;
 }
 int fails = 0 , nonterm = 0; Stats tot; ll maxu1 = 0;
 std::string first_err;
 for( int t = 0 ; t < trials ; ++t ) {
  std::mt19937_64 r( seed0 * 1000003 + t );
  Graph G;
  int p = 2 + int( r() % ( pmax - 1 ) );
  if( pfixed ) p = pfixed;
  if( mode == "random" ) G = random_graph( r , 6 + int( r() % 20 ) , 3 , 1 + int( r() % 3 ) , r() % 4 == 0 );
  else if( mode == "grid" ) G = grid_graph( r , 4 + int( r() % 5 ) , 4 + int( r() % 5 ) );
  else G = cte_graph();
  Sim S( G , o , p , r() );
  if( mode == "cte" ) { S.owner[ 1 ] = 0; S.owner[ 2 ] = 1; }
  bool ok = S.episode( {} );
  for( int k = 0 ; ok && k < episodes ; ++k ) {
   std::vector< std::pair< int , ll > > ev;
   if( mode == "cte" ) { if( k > 0 ) break; ev.push_back( { 0 , INF } ); }
   else ev = random_events( r , G , 1 + int( r() % 4 ) );
   ok = S.episode( ev );
  }
  if( ! S.errors.empty() ) {
   bool nt = S.errors[ 0 ].rfind( "no termination" , 0 ) == 0;
   if( nt ) nonterm++; else fails++;
   if( first_err.empty() && getenv( "SIM_DUMP" ) ) {
    printf( "trial %d n %d p %d s0 %d goals" , t , G.n , p , G.s0 );
    for( int x : G.goals ) printf( " %d" , x );
    printf( "\n edges (u v cost now):" );
    for( size_t e = 0 ; e < G.eu.size() ; ++e )
     printf( " %d>%d:%s" , G.eu[ e ] , G.ev[ e ] ,
             G.c[ e ] >= INF ? "inf" : std::to_string( G.c[ e ] ).c_str() );
    printf( "\n owners:" );
    for( int v = 0 ; v <= G.n ; ++v ) printf( " %d" , S.owner[ v ] );
    printf( "\n g:" );
    for( int v = 0 ; v < G.n ; ++v ) printf( " %s" , S.g[ v ] >= INF ? "inf" : std::to_string( S.g[ v ] ).c_str() );
    printf( "\n h:" );
    for( int v = 0 ; v < G.n ; ++v ) printf( " %s" , G.h[ v ] >= INF ? "inf" : std::to_string( G.h[ v ] ).c_str() );
    printf( "\n dist:" );
    auto d = S.dijkstra();
    for( int v = 0 ; v < G.n ; ++v ) printf( " %s" , d[ v ] >= INF ? "inf" : std::to_string( d[ v ] ).c_str() );
    printf( "\n" );
   }
   if( first_err.empty() ) first_err = "trial " + std::to_string( t ) + ": " + S.errors[ 0 ];
  }
  tot.over += S.st.over; tot.under += S.st.under; tot.relax += S.st.relax;
  tot.inval += S.st.inval; tot.wake += S.st.wake; tot.batches += S.st.batches;
  tot.rescans += S.st.rescans; tot.reads += S.st.reads; tot.steps += S.st.steps;
  maxu1 = std::max( maxu1 , S.st.max_under_per_node_phase1 );
 }
 printf( "mode %s variant %d trials %d: %d checker failures, %d without termination"
         " (cap %lld steps)\n" , mode.c_str() , o.variant , trials , fails , nonterm ,
         o.step_cap );
 printf( "  over %lld under %lld relax %lld inval %lld wake %lld batches %lld rescans %lld"
         " remote reads %lld steps %lld\n" , tot.over , tot.under , tot.relax , tot.inval ,
         tot.wake , tot.batches , tot.rescans , tot.reads , tot.steps );
 if( o.variant == 2 ) printf( "  most under-expansions of one state in phase 1: %lld\n" , maxu1 );
 if( ! first_err.empty() ) printf( "  first: %s\n" , first_err.c_str() );
 return 0;
}
