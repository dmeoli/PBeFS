/*--------------------------------------------------------------------------*/
/*----------------------------- File Params.h ------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the parameters of the searches of either family, read by
 * their names: the table params< O > of the members of an options type O
 * that are parameters (a name, the member and a line of description, the
 * tables of its bases apart), set_param(), which sets one of them from its
 * text, read_params(), which reads a file of lines "name value" onto the
 * defaults of O or onto a base file, and write_params(), which writes all
 * of them with their descriptions, i.e., a file that read_params() reads
 * back. The defaults are those of O{}, never those of a table; the members
 * that are not values (callbacks, vectors of settings) are not parameters.
 *
 * A file has a line "name value" per parameter, the text after a # being
 * a comment. Its first line may be "*base +": the parameters are then read
 * onto those of the file base (relative to the directory of the file), and
 * the lines that follow change only what they name; without it, they are
 * read onto O{}. A name that is not a parameter of O is an error, unless
 * the file has the line "relaxed", i.e., it is shared by searches of
 * different options. The names are compared normalized (in lower case,
 * without spaces, hyphens and underscores), so that "node-limit",
 * "NodeLimit" and "node_limit" are the same.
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

#ifndef __PBeFS_Params
 #define __PBeFS_Params
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*-------------------------------- INCLUDES --------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <array>

#include <cctype>

#include <charconv>

#include <concepts>

#include <cstdlib>

#include <filesystem>

#include <fstream>

#include <istream>

#include <optional>

#include <ostream>

#include <sstream>

#include <stdexcept>

#include <string>

#include <string_view>

#include <system_error>

#include <tuple>

#include <type_traits>

#include <utility>

#include <vector>

/*--------------------------------------------------------------------------*/
/*------------------------------- NAMESPACE --------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Parallel Best-First Search library
namespace PBeFS_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*--------------------------------- TYPES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/// a parameter of the options type O: its name, the member of O that holds
/// it and a line that describes it

template< class O , class T >
struct Param {
 std::string_view name;                         ///< the name
 T O::* member;                                 ///< the member of O
 std::string_view doc;                          ///< what it is
 };

/// the parameter name of O, held by the member m and described by doc

template< class O , class T >
constexpr Param< O , T > param( std::string_view name , T O::* m ,
                                std::string_view doc ) {
 return( Param< O , T >{ name , m , doc } );
 }

/*--------------------------------------------------------------------------*/
/// the parameters of the options type O, by a specialization with the
/// members table, a std::tuple of Param< O , . >, and bases, a std::tuple of
/// the bases of O whose parameters are those of O too; a type with no
/// specialization has no parameter

template< class O >
struct params {
 static constexpr auto table = std::tuple<>();  ///< none
 using bases = std::tuple<>;                    ///< none
 };

/*--------------------------------------------------------------------------*/
/// the names of the values of the enumeration E, in the order of the
/// values from 0, by a specialization with the member names, a std::array
/// of std::string_view; a parameter of type E is read and written by them

template< class E >
struct enum_names;

/*--------------------------------------------------------------------------*/
/*------------------------------- FUNCTIONS --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the name n normalized: in lower case, without spaces, hyphens and
/// underscores

inline std::string normalize_name( std::string_view n )
{
 std::string r;
 r.reserve( n.size() );
 for( const char c : n )
  if( ( c != ' ' ) && ( c != '-' ) && ( c != '_' ) && ( c != '\t' ) )
   r.push_back( char( std::tolower( static_cast< unsigned char >( c ) ) ) );
 return( r );
 }

/*--------------------------------------------------------------------------*/

namespace detail {

 // true if T is a std::optional
 template< class T >
 inline constexpr bool is_optional = false;

 template< class T >
 inline constexpr bool is_optional< std::optional< T > > = true;

 // the text t with no space at its ends
 inline std::string_view trim( std::string_view t ) {
  while( ( ! t.empty() ) && std::isspace( static_cast< unsigned char >(
                                                               t.front() ) ) )
   t.remove_prefix( 1 );
  while( ( ! t.empty() ) && std::isspace( static_cast< unsigned char >(
                                                                t.back() ) ) )
   t.remove_suffix( 1 );
  return( t );
  }

 // x read from the text t; false if t is not a value of its type
 template< class T >
 bool parse_value( std::string_view t , T & x ) {
  if constexpr( std::is_same_v< T , bool > ) {
   const std::string n = normalize_name( t );
   if( ( n == "1" ) || ( n == "true" ) || ( n == "yes" ) || ( n == "on" ) )
    x = true;
   else
    if( ( n == "0" ) || ( n == "false" ) || ( n == "no" ) || ( n == "off" ) )
     x = false;
    else
     return( false );
   return( true );
   }
  else
   if constexpr( std::is_enum_v< T > ) {
    const std::string n = normalize_name( t );
    const auto & names = enum_names< T >::names;
    for( std::size_t i = 0 ; i < names.size() ; ++i )
     if( normalize_name( names[ i ] ) == n ) {
      x = T( i );
      return( true );
      }
    return( false );
    }
   else
    if constexpr( is_optional< T > ) {
     if( normalize_name( t ) == "none" ) {      // an optional: none
      x.reset();
      return( true );
      }
     typename T::value_type v{};
     if( ! parse_value( t , v ) )
      return( false );
     x = v;
     return( true );
     }
    else
     if constexpr( std::is_floating_point_v< T > ) {  // inf too
      const std::string c( t );
      char * end = nullptr;
      const long double v = std::strtold( c.c_str() , & end );
      if( c.empty() || std::isspace( static_cast< unsigned char >( c[ 0 ] ) )
          || ( end != c.c_str() + c.size() ) )
       return( false );
      x = T( v );
      return( true );
      }
     else
      if constexpr( std::is_integral_v< T > ) {
       T v{};
       const auto r = std::from_chars( t.data() , t.data() + t.size() , v );
       if( ( r.ec != std::errc() ) || ( r.ptr != t.data() + t.size() ) )
        return( false );
       x = v;
       return( true );
       }
      else {                                    // a type read by >>
       std::istringstream in{ std::string( t ) };
       T v{};
       if( ! ( in >> v ) )
        return( false );
       x = v;
       return( true );
       }
  }

 // the text of x, as parse_value() reads it
 template< class T >
 std::string value_text( const T & x ) {
  if constexpr( std::is_same_v< T , bool > )
   return( x ? "true" : "false" );
  else
   if constexpr( std::is_enum_v< T > )
    return( std::string( enum_names< T >::names.at(
                                                 std::size_t( x ) ) ) );
   else
    if constexpr( is_optional< T > )
     return( x ? value_text( *x ) : std::string( "none" ) );
    else {
     std::ostringstream out;
     out.precision( 17 );
     out << x;
     return( out.str() );
     }
  }

 // f( p , o ) on each parameter p of O and of its bases, o being the part
 // of x that holds it (x itself or its base), the bases first
 template< class O , class X , class F >
 void for_each_member( X & x , F && f );

 // for_each_member() on the bases B of the type of x
 template< class X , class F , class ... B >
 void for_each_base( X & x , F & f , std::tuple< B ... > * ) {
  ( for_each_member< B >( static_cast< std::conditional_t<
                          std::is_const_v< X > , const B , B > & >( x ) ,
                         f ) , ... );
  }

 template< class O , class X , class F >
 void for_each_member( X & x , F && f ) {
  for_each_base( x , f , static_cast< typename params< O >::bases * >(
                                                              nullptr ) );
  std::apply( [ & ]( const auto & ... p ) { ( f( p , x ) , ... ); } ,
              params< O >::table );
  }

 }  // end( namespace detail )

/*--------------------------------------------------------------------------*/
/// f( name , value , doc ) on each parameter of o, those of the bases
/// first, the value being its text [see write_params()]

template< class O , class F >
void for_each_param( const O & o , F && f )
{
 detail::for_each_member< O >( o , [ & ]( const auto & p , const auto & x ) {
  f( p.name , detail::value_text( x.*( p.member ) ) , p.doc );
  } );
 }

/*--------------------------------------------------------------------------*/
/// sets the parameter of o named name (normalized [see normalize_name()])
/// from the text value; false if o has no parameter of that name; throws
/// std::invalid_argument if value is not a value of its type

template< class O >
bool set_param( O & o , std::string_view name , std::string_view value )
{
 const std::string n = normalize_name( name );
 bool found = false;
 detail::for_each_member< O >( o , [ & ]( const auto & p , auto & x ) {
  if( found || ( normalize_name( p.name ) != n ) )
   return;
  found = true;
  if( ! detail::parse_value( detail::trim( value ) , x.*( p.member ) ) )
   throw( std::invalid_argument( "set_param: " + std::string( value ) +
                                 " is not a value of " +
                                 std::string( p.name ) ) );
  } );
 return( found );
 }

/*--------------------------------------------------------------------------*/
/// reads the parameters of o from in [see the file comment], dir being the
/// directory of the base files that in names; throws std::invalid_argument
/// on a line that is not "name value", on an unknown name (unless the file
/// is relaxed), on a value that is not one of its type, and on a base file
/// that cannot be read

template< class O >
void read_params( O & o , std::istream & in ,
                  const std::filesystem::path & dir = {} )
{
 std::string line;
 bool first = true , relaxed = false;
 O x{};
 std::vector< std::pair< std::string , std::string > > set;
 while( std::getline( in , line ) ) {
  std::string_view t( line );
  if( const auto h = t.find( '#' ) ; h != std::string_view::npos )
   t = t.substr( 0 , h );
  t = detail::trim( t );
  if( t.empty() )
   continue;
  if( first && ( t.front() == '*' ) ) {        // *base +
   t.remove_prefix( 1 );
   if( t.empty() || ( t.back() != '+' ) )
    throw( std::invalid_argument( "read_params: the first line *" +
                                  std::string( t ) + " is not *base +" ) );
   t.remove_suffix( 1 );
   const std::filesystem::path b = dir / std::string( detail::trim( t ) );
   std::ifstream bf( b );
   if( ! bf )
    throw( std::invalid_argument( "read_params: cannot read " +
                                  b.string() ) );
   read_params( x , bf , b.parent_path() );
   first = false;
   continue;
   }
  first = false;
  if( normalize_name( t ) == "relaxed" ) {
   relaxed = true;
   continue;
   }
  std::size_t s = 0;
  while( ( s < t.size() ) &&
         ! std::isspace( static_cast< unsigned char >( t[ s ] ) ) )
   ++s;
  if( s == t.size() )
   throw( std::invalid_argument( "read_params: the line " + std::string( t )
                                 + " is not \"name value\"" ) );
  set.emplace_back( std::string( t.substr( 0 , s ) ) ,
                    std::string( detail::trim( t.substr( s ) ) ) );
  }
 for( const auto & [ n , v ] : set )
  if( ( ! set_param( x , n , v ) ) && ! relaxed )
   throw( std::invalid_argument( "read_params: " + n +
                                 " is not a parameter" ) );
 o = std::move( x );
 }

/*--------------------------------------------------------------------------*/
/// reads the parameters of o from the file f [see read_params()]

template< class O >
void read_params( O & o , const std::filesystem::path & f )
{
 std::ifstream in( f );
 if( ! in )
  throw( std::invalid_argument( "read_params: cannot read " + f.string() ) );
 read_params( o , in , f.parent_path() );
 }

/*--------------------------------------------------------------------------*/
/// where the parameters of a search come from: the file, if not empty,
/// read onto the defaults [see read_params()], then the pairs (name,
/// value) of values set in their order, e.g., the flags of a tool under
/// the names of their parameters; a name of values that is not a parameter
/// is an error unless relaxed

struct ParamSource {
 /// the pairs (name, value)
 using pairs = std::vector< std::pair< std::string , std::string > >;

 std::filesystem::path file;                    ///< the file, if any
 pairs values;                                  ///< the pairs
 bool relaxed = false;                          ///< unknown names skipped

 ParamSource( void ) = default;

 /// the parameters of the file f
 ParamSource( std::filesystem::path f ) : file( std::move( f ) ) {}

 /// the pairs v, relaxed if r
 ParamSource( pairs v , bool r = false ) : values( std::move( v ) ) ,
                                           relaxed( r ) {}
 };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// sets the parameters of o from the source p [see ParamSource]: o is
/// set to the defaults of O, or to the file of p, and then the values of p
/// are set; throws std::invalid_argument as read_params() does

template< class O >
void read_params( O & o , const ParamSource & p )
{
 O x{};
 if( ! p.file.empty() )
  read_params( x , p.file );
 for( const auto & [ n , v ] : p.values )
  if( ( ! set_param( x , n , v ) ) && ! p.relaxed )
   throw( std::invalid_argument( "read_params: " + n +
                                 " is not a parameter" ) );
 o = std::move( x );
 }

/*--------------------------------------------------------------------------*/
/// writes the parameters of o to out, a line "name value # doc" each, the
/// names in a column of width 20 and the values in one of width 12: a file
/// that read_params() reads back to o

template< class O >
void write_params( const O & o , std::ostream & out )
{
 for_each_param( o , [ & ]( std::string_view n , const std::string & v ,
                            std::string_view d ) {
  std::string l( n );
  l.resize( std::max< std::size_t >( l.size() + 1 , 20 ) , ' ' );
  l += v;
  l.resize( std::max< std::size_t >( l.size() + 1 , 33 ) , ' ' );
  out << l << "# " << d << "\n";
  } );
 }

/*--------------------------------------------------------------------------*/

}  // end( namespace PBeFS_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* __PBeFS_Params */

/*--------------------------------------------------------------------------*/
/*--------------------------- End File Params.h ----------------------------*/
/*--------------------------------------------------------------------------*/
