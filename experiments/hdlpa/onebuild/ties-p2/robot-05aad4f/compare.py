#!/usr/bin/env python3
"""compare.py <per-config of 5b25732> <per-config of 05aad4f> <out csv>: the
ratio deep / lpa of each configuration and number of workers on the two
builds side by side (geometric mean, range and verdict)."""
import csv, sys
a = {(r['config'], r['threads']): r for r in csv.DictReader(open(sys.argv[1]))}
b = list(csv.DictReader(open(sys.argv[2])))
with open(sys.argv[3], 'w', newline='') as fo:
    w = csv.writer(fo)
    w.writerow(['config', 'protocol', 'threads', 'lpa_expanded',
                'gm_05aad4f', 'min_05aad4f', 'max_05aad4f', 'verdict_05aad4f',
                'gm_5b25732', 'min_5b25732', 'max_5b25732', 'verdict_5b25732'])
    for r in sorted(b, key=lambda r: (r['protocol'], r['threads'], r['config'])):
        o = a[(r['config'], r['threads'])]
        w.writerow([r['config'], r['protocol'], r['threads'], r['lpa_expanded'],
                    r['deep_over_lpa_gm'], r['min'], r['max'], r['verdict'],
                    o['deep_over_lpa_gm'], o['min'], o['max'], o['verdict']])
