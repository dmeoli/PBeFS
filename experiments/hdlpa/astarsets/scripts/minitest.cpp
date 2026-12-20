#include <iostream>
#include <string>
int failures = 0; bool quiet = true;
void check( bool ok , const std::string & what ) {
 if( ! ok ) { ++failures; std::cout << "FAILED: " << what << std::endl; } }
void test_bidirectional( const std::string & );
int main() { test_bidirectional( DATA ); std::cout << "failures " << failures << std::endl; return failures != 0; }
