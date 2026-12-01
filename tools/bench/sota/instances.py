#!/usr/bin/env python3
###############################################################################
#                                                                             #
#   instances.py: the instances of the campaign, in the format of each code   #
#                                                                             #
#   Usage:  instances.py <work> [--small]                                     #
#                                                                             #
#   Writes into <work>/inst the instances of the benchmarks of campaign.py,   #
#   from data/ of PBeFS, from the sources fetched by fetch.sh (<work>/src)    #
#   and from generators with fixed seeds, so that every machine writes the    #
#   same files:                                                               #
#   - tiles15/korf100.txt, the 100 instances of Korf, a board per line, and   #
#     tiles15/burns/<i>, the same in the format of Burns et al. (the cell of  #
#     each tile), read by PBNF and by the solver of Burns et al. (SoCS 2012); #
#   - tiles24/jinnai100.txt and tiles24/jinnai50.txt, the boards of the       #
#     24-puzzle of Jinnai and Fukunaga (JAIR 2017, section 4.1.2, and the     #
#     code of HDA*);                                                          #
#   - grid/<set>/<i>, random grids in the format of Burns et al. (row 0 the   #
#     last line): burns-unit and burns-life, 5000 x 5000 cells blocked with   #
#     probability 0.35, 4 moves, start and goal in the bottom-left and the    #
#     bottom-right corners (JAIR 2010, section 4.3); jinnai, 5000 x 5000      #
#     cells blocked with probability 0.4, 4 moves of unit cost, start in the  #
#     first third and goal in the last third of each side, as the generator   #
#     grid_gen.cc of Jinnai drew the grid of 5000 x 5000 cells of its         #
#     repository (JAIR 2017, section 3.2, writes 0.45, with which the free    #
#     cells, 0.55, are below the threshold of percolation of 4 moves, about   #
#     0.593, and start and goal are almost never connected); the seed of the  #
#     i-th grid is i, and a grid whose start or goal is blocked, or, if       #
#     <work>/pbefs/tools/AStarBench is there, whose goal A* does not reach,   #
#     is drawn again with the next free seed;                                 #
#   - msa/jinnai/<name>.tfa, the 10 instances of BAliBASE 3.0 of JAIR 2017    #
#     (section 4.1.3) and the 50 random ones made by its rule (n sequences, n #
#     drawn in 4..9, each of l acids, 0.9 * 5000 / n < l < 1.1 * 5000 / n,    #
#     drawn among 20), the i-th seeded by i, and msa/PAM250, the matrix of    #
#     the code of HDA*;                                                       #
#   - movingai/<map>.map and movingai/<map>.map.scen, the maps and the        #
#     scenarios of the Dragon Age: Origins benchmark. With --small the grids  #
#     have 300 x 300 cells, the random alignments 3 or 4 sequences of 120     #
#     acids in all, and tiles24/small.txt holds two random walks of 40 moves  #
#     of the blank, for the dry run of the CI.                                #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

import os
import random
import shutil
import subprocess
import sys
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, '..', '..', '..', 'data')
MAPS = ('den520d', 'brc203d', 'hrt201n', 'lak503d', 'ost003d')
BALIBASE = ('BB12021', 'BB12022', 'BB12036', 'BBS11010', 'BBS11026',
            'BBS11035', 'BBS11037', 'BBS12016', 'BBS12023', 'BBS12032')
ACIDS = 'ARNDCQEGHILKMFPSTWYV'


def boards(path, n):
    """the boards of n cells of a file of data/, without the comments and
    the optimal cost that may follow each board"""
    with open(path) as f:
        return [l.split()[:n] for l in f
                if l.strip() and not l.startswith('#')]


def write_boards(path, bs):
    with open(path, 'w') as f:
        for b in bs:
            f.write(' '.join(b) + '\n')


def burns_tiles(b):
    """a board in the format of Burns et al.: the cell of each tile"""
    n = len(b)
    w = int(round(n ** 0.5))
    cell = {int(t): c for c, t in enumerate(b)}
    return ('%d %d\nstarting positions for each tile:\n' % (w, w) +
            ''.join('%d\n' % cell[t] for t in range(n)) +
            'goal positions:\n' + ''.join('%d\n' % t for t in range(n)))


def walk(n, w, moves, seed):
    """the board after a random walk of the blank from the goal, never
    undoing the last move"""
    r = random.Random(seed)
    b = list(range(n))
    blank, last = 0, -1
    for _ in range(moves):
        nb = [c for c in (blank - w, blank + w, blank - 1, blank + 1)
              if 0 <= c < n and (c // w == blank // w or c % w == blank % w)
              and c != last]
        c = r.choice(nb)
        b[blank], b[c] = b[c], b[blank]
        last, blank = blank, c
    return [str(x) for x in b]


def grid(path, w, h, p, seed, cost, corners):
    """a random grid in the format of Burns et al.; False if the start or
    the goal is blocked"""
    r = random.Random(seed)
    blocked = [[r.random() < p for _ in range(w)] for _ in range(h)]
    if corners:
        s, g = (0, 0), (w - 1, 0)
    else:
        s = (r.randrange(w) // 3, r.randrange(h) // 3)
        g = (r.randrange(w) // 3 + w * 2 // 3,
             r.randrange(h) // 3 + h * 2 // 3)
    # y counts from the bottom line, which is the row h - 1 of blocked
    if blocked[h - 1 - s[1]][s[0]] or blocked[h - 1 - g[1]][g[0]]:
        return False
    with open(path, 'w') as f:
        f.write('%d %d\nBoard:\n' % (h, w))
        for row in blocked:
            f.write(''.join('#' if x else ' ' for x in row) + '\n')
        f.write('%s\nFour-way\n%d %d %d %d\n' % (cost, s[0], s[1], g[0], g[1]))
    return True


def solvable(check, path):
    """whether A* of AStarBench finds a path in the grid of path"""
    r = subprocess.run([check, '--domain', 'board', '--file', path,
                        '--origin', 'bottom', '--algo', 'astar'],
                       capture_output=True, text=True)
    return ',solved,' in r.stdout


def grids(out, name, count, w, p, cost, corners, check):
    d = os.path.join(out, 'grid', name)
    os.makedirs(d, exist_ok=True)
    seed = 0
    for i in range(1, count + 1):
        seed = max(seed + 1, i)
        f = os.path.join(d, str(i))
        while not grid(f, w, w, p, seed, cost, corners) or \
                (check and not solvable(check, f)):
            seed += 1


def msa_random(path, seed, total, nmin=4, nmax=9):
    r = random.Random(seed)
    n = r.randint(nmin, nmax)
    lo, hi = total / n * 0.9, total / n * 1.1
    with open(path, 'w') as f:
        for k in range(n):
            ln = r.randint(int(lo) + 1, int(hi - 1e-9))
            f.write('>seq%d\n%s\n' % (k, ''.join(r.choice(ACIDS)
                                                 for _ in range(ln))))


def main(work, small):
    out = os.path.join(work, 'inst')
    src = os.path.join(work, 'src')
    os.makedirs(os.path.join(out, 'tiles15', 'burns'), exist_ok=True)
    os.makedirs(os.path.join(out, 'tiles24'), exist_ok=True)
    os.makedirs(os.path.join(out, 'msa', 'jinnai'), exist_ok=True)
    os.makedirs(os.path.join(out, 'movingai'), exist_ok=True)

    k = boards(os.path.join(DATA, '15-puzzle', 'korf100.txt'), 16)
    write_boards(os.path.join(out, 'tiles15', 'korf100.txt'), k)
    for i, b in enumerate(k, 1):
        with open(os.path.join(out, 'tiles15', 'burns', str(i)), 'w') as f:
            f.write(burns_tiles(b))
    write_boards(os.path.join(out, 'tiles24', 'small.txt'),
                 [walk(25, 5, 40, s) for s in (1, 2)])
    for name, f in (('jinnai100', 'instances100.txt'),
                    ('jinnai50', 'instances50.txt')):
        write_boards(os.path.join(out, 'tiles24', name + '.txt'),
                     boards(os.path.join(DATA, '24-puzzle', f), 25))

    w = 300 if small else 5000
    chk = os.path.join(work, 'pbefs', 'tools', 'AStarBench')
    chk = chk if os.path.exists(chk) else None
    grids(out, 'burns-unit', 20, w, 0.35, 'Unit', True, chk)
    grids(out, 'burns-life', 20, w, 0.35, 'Life', True, chk)
    grids(out, 'jinnai', 60, w, 0.4, 'Unit', False, chk)

    for b in BALIBASE:
        shutil.copy(os.path.join(DATA, 'msa', 'papers', b + '.tfa'),
                    os.path.join(out, 'msa', 'jinnai', b + '.tfa'))
    for i in range(1, 51):
        if small:
            msa_random(os.path.join(out, 'msa', 'jinnai',
                                    'random%d.tfa' % i), i, 120, 3, 4)
        else:
            msa_random(os.path.join(out, 'msa', 'jinnai',
                                    'random%d.tfa' % i), i, 5000)
    shutil.copy(os.path.join(src, 'hda', 'src', 'PAM250'),
                os.path.join(out, 'msa', 'PAM250'))

    for z, ext in (('dao-map.zip', '.map'), ('dao-scen.zip', '.map.scen')):
        with zipfile.ZipFile(os.path.join(src, z)) as a:
            names = {os.path.basename(n): n for n in a.namelist()}
            for m in MAPS:
                dst = os.path.join(out, 'movingai', m + ext)
                with a.open(names[m + ext]) as f, open(dst, 'wb') as g:
                    g.write(f.read())


if __name__ == '__main__':
    main(sys.argv[1], '--small' in sys.argv[2:])

###############################################################################
############################ End of instances.py ##############################
###############################################################################
