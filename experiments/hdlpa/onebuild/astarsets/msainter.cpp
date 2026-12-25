// HDA* on the alignment of the sequences of a FASTA file, with the workers
// interleaved on one thread by InterleavedExecutor (the same run at every
// execution), the Zobrist distribution, PAM250 and the other settings of
// AStarBench --domain msa --algo hda --dist Z.
//
//     msainter <file.tfa> <p> <slice> [batch] [flush]
//
// prints file,p,slice,batch,flush,status,cost,expanded,reexpanded,
// generated,duplicates,sent,messages,stored,expanded_by (per worker, ':')

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "PBeFS/astar/Distribution.h"
#include "PBeFS/astar/HDAStar.h"
#include "PBeFS/astar/SequenceAlignment.h"
#include "PBeFS/core/SearchUtils.h"

using namespace PBeFS_di_unipi_it;

int main( int argc , char ** argv )
{
 if( argc < 4 ) {
  std::cerr << "usage: msainter <file.tfa> <p> <slice> [batch] [flush]\n";
  return( 1 );
  }
 std::ifstream in( argv[ 1 ] );
 if( ! in ) {
  std::cerr << "cannot read " << argv[ 1 ] << "\n";
  return( 1 );
  }
 std::stringstream buf;
 buf << in.rdbuf();
 std::istringstream is( buf.str() );
 const auto seqs = SequenceAlignment<>::read_fasta( is );
 const unsigned p = unsigned( std::stoul( argv[ 2 ] ) );
 const unsigned slice = unsigned( std::stoul( argv[ 3 ] ) );
 const SequenceAlignment<> d( seqs , pam250 , 4 , 16 , 0 );
 const ZobristDistribution< SequenceAlignment<> > z( d );
 HDAOptions o;
 o.threads = p;
 if( argc > 4 )
  o.batch = std::stoul( argv[ 4 ] );
 if( argc > 5 )
  o.flush_period = unsigned( std::stoul( argv[ 5 ] ) );
 InterleavedExecutor ex( p , slice );
 HDAStar< SequenceAlignment<> , ZobristDistribution< SequenceAlignment<> > ,
          InterleavedExecutor > s( d , z , o );
 s.set_executor( ex );
 const auto r = s.solve();
 const auto & st = r.stats;
 std::cout << "file,p,slice,batch,flush,solved,cost,expanded,reexpanded,"
              "generated,duplicates,sent,messages,stored,expanded_by\n";
 std::cout << argv[ 1 ] << ',' << p << ',' << slice << ',' << o.batch << ','
           << o.flush_period << ',' << ( r.solved() ? 1 : 0 ) << ','
           << r.cost << ',' << st.expanded << ',' << st.reexpanded << ','
           << st.generated << ',' << st.duplicates << ',' << st.sent << ','
           << st.messages << ',' << st.stored << ',';
 for( std::size_t i = 0 ; i < st.expanded_by.size() ; ++i )
  std::cout << ( i ? ":" : "" ) << st.expanded_by[ i ];
 std::cout << std::endl;
 return( 0 );
 }
