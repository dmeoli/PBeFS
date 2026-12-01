# --------------------------------------------------------------------------- #
#    CMake file for PBeFS/tools/bench/sota/drivers                            #
#                                                                             #
#    korf24pdb, which writes the pattern databases of the 24-puzzle for the   #
#    solver of Hash-Distributed-Astar, against an installed PBeFS; the other  #
#    drivers of this directory are compiled by fetch.sh with the code they    #
#    drive.                                                                   #
#                                                                             #
#        $ cmake -S . -B <build> -DCMAKE_PREFIX_PATH=<prefix of PBeFS>        #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
# --------------------------------------------------------------------------- #
cmake_minimum_required(VERSION 3.21)
project(PBeFSSotaDrivers LANGUAGES CXX)

find_package(PBeFS 0.1 REQUIRED)
add_executable(korf24pdb korf24pdb.cpp)
target_link_libraries(korf24pdb PRIVATE PBeFS::PBeFS)

# --------------------------------------------------------------------------- #
