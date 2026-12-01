#!/usr/bin/env python3
###############################################################################
#                                                                             #
#   dynamic_tables.py: the tables of counts of dynamic.sh                     #
#                                                                             #
#   Usage:  dynamic_tables.py <out.csv> [--markdown]                          #
#                                                                             #
#   Reads the episodes written by dynamic.sh and prints, for each world,      #
#   protocol and changes, one row per search and number of workers with the   #
#   means per episode (the first, from scratch, left out) of the expansions,  #
#   of the critical path (the most expansions of one worker), of the          #
#   underconsistent expansions and of the re-expansions, the messages sent    #
#   to another worker and those merged in the outboxes, the restarts, the     #
#   episodes and how many of them returned the cost of A* from scratch; and   #
#   the ratio of the expansions and of the critical path to those of A*.      #
#   Only counts: the column seconds is never read.                            #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
#                                                                             #
###############################################################################

import csv
import sys
from collections import defaultdict


def main():
    rows = list(csv.DictReader(open(sys.argv[1])))
    md = '--markdown' in sys.argv
    acc = defaultdict(lambda: defaultdict(float))
    for r in rows:
        if r['episode'] == '0' or r.get('ok') is None:
            continue                      # the first, or a line being written
        key = (r['world'], r['protocol'], r['changes'])
        who = (r['algo'], int(r['threads']))
        a = acc[key, who]
        a['n'] += 1
        a['ok'] += int(r['ok'])
        for c in ('expanded', 'critical', 'under', 'reexpanded', 'sent',
                  'merged', 'restarts'):
            a[c] += float(r[c])
    cols = ['search', 'p', 'expanded', 'critical', 'under', 'reexp',
            'sent', 'merged', 'restarts', 'episodes', 'ok', 'E/A*',
            'crit/A*']
    for key in sorted({k for k, _ in acc}):
        whos = sorted(w for k, w in acc if k == key)
        ref = acc.get((key, ('astar', 1)))
        print('\n%s, %s, changes %s' % key)
        print(('| ' + ' | '.join(cols) + ' |') if md else
              '  '.join('%10s' % c for c in cols))
        if md:
            print('|' + '---|' * len(cols))
        for w in whos:
            a = acc[key, w]
            n = a['n']
            v = [w[0], w[1]] + ['%.1f' % (a[c] / n) for c in
                                ('expanded', 'critical', 'under',
                                 'reexpanded', 'sent', 'merged')]
            v += ['%d' % a['restarts'], '%d' % n, '%d' % a['ok']]
            if ref and ref['expanded'] > 0:
                v += ['%.3f' % (a['expanded'] / ref['expanded']),
                      '%.3f' % (a['critical'] / ref['expanded'])]
            else:
                v += ['-', '-']
            print(('| ' + ' | '.join(str(x) for x in v) + ' |') if md else
                  '  '.join('%10s' % x for x in v))


if __name__ == '__main__':
    main()
