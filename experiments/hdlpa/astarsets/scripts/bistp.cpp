// out-of-tree driver over hog2 (MIT): the unidirectional and bidirectional
// searches of hog2 on the 15-puzzle instances of Korf (Manhattan distance)
// usage: bistp <alg> <id> <korf100.txt>; prints "alg id cost expanded"
#include "MNPuzzle.h"
#include "TemplateAStar.h"
#include "MM.h"
#include "NBS.h"
#include "DVCBS.h"
#include "BAE.h"
#include "BSStar.h"
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>
typedef MNPuzzleState<4,4> S; typedef MNPuzzle<4,4> E;
template <class A> void run(A &a, E &env, S &s, S &g, const char *alg, int id) {
  std::vector<S> path; a.GetPath(&env, s, g, &env, &env, path);
  printf("%s %d %d %llu\n", alg, id, (int)env.GetPathLength(path), (unsigned long long)a.GetNodesExpanded()); }
int main(int argc, char **argv) {
  const char *alg = argv[1]; int which = atoi(argv[2]);
  std::ifstream in(argv[3]); std::string line; int id = 0;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue; ++id; if (id != which) continue;
    std::istringstream is(line);
    S start, goal; for (int i = 0; i < 16; i++) { int x; is >> x; start.puzzle[i] = x; if (x == 0) start.blank = i; }
    E env; std::vector<S> path;
    if (!strcmp(alg, "astar") || !strcmp(alg, "ra")) {
      TemplateAStar<S, slideDir, E> a;
      if (alg[0] == 'r') a.GetPath(&env, goal, start, path); else a.GetPath(&env, start, goal, path);
      printf("%s %d %d %llu\n", alg, which, (int)env.GetPathLength(path), (unsigned long long)a.GetNodesExpanded()); }
    else if (!strcmp(alg, "mme")) { MM<S, slideDir, E> a; run(a, env, start, goal, alg, which); }
    else if (!strcmp(alg, "mm0")) { MM<S, slideDir, E, AStarOpenClosed<S, MMCompare<S, 0>>> a(0.0); run(a, env, start, goal, alg, which); }
    else if (!strcmp(alg, "nbs")) { NBS<S, slideDir, E> a; run(a, env, start, goal, alg, which); }
    else if (!strcmp(alg, "nbse")) { NBS<S, slideDir, E, NBSQueue<S, 1>> a; run(a, env, start, goal, alg, which); }
    else if (!strcmp(alg, "dvcbs")) { DVCBS<S, slideDir, E> a; run(a, env, start, goal, alg, which); }
    else if (!strcmp(alg, "bae")) { BAE<S, slideDir, E> a; run(a, env, start, goal, alg, which); }
    else if (!strcmp(alg, "bs")) { BSStar<S, slideDir, E> a; run(a, env, start, goal, alg, which); }
    else { fprintf(stderr, "unknown %s\n", alg); return 1; }
    return 0;
  }
  return 1;
}
