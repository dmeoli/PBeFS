#!/usr/bin/env python3
# --------------------------------------------------------------------------- #
#    spelling.py                                                              #
#                                                                             #
#    Checks that the files tracked by git are written in American             #
#    spelling: every word that holds a British form (colour, neighbour,       #
#    behaviour, labelled, modelling, centre, grey, optimise, analyse, ...) is #
#    printed as file:line:word, and the exit status is 1 if there is any. A   #
#    word in a URL is skipped, and so is every file under data/ and every     #
#    file that is not UTF-8 text. The exceptions (the names of the public     #
#    interface, which are not renamed, the names of other codes and the       #
#    titles quoted in the bibliography) are in tools/spelling-allow.txt, one  #
#    per line as a glob of the paths and a regular expression: a word is      #
#    allowed in a file that the glob matches if a match of the expression on  #
#    its line covers it.                                                      #
#                                                                             #
#        python3 tools/spelling.py                                            #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
# --------------------------------------------------------------------------- #

import fnmatch
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ALLOW = os.path.join(ROOT, 'tools', 'spelling-allow.txt')

# the British forms, searched inside each word without regard to case
BRITISH = re.compile(
    r'(colour|neighbour|behaviour|favour|honour|labour|flavour|humour|rumour'
    r'|harbour|armour|endeavour|vapour|rigour|vigour|odour'
    r'|(optimi|minimi|maximi|normali|initiali|seriali|organi|reali|utili'
    r'|generali|speciali|visuali|summari|recogni|categori|prioriti'
    r'|paralleli|synchroni|characteri|emphasi|randomi|memori|tokeni'
    r'|vectori|discreti|penali|regulari|stabili|finali|customi|authori'
    r'|lineari|parametri|materiali|centrali|standardi)s(e|ed|es|ing|ation'
    r'|ations|able|er|ers)(?![a-z])'
    r'|(analy|paraly|cataly)s(e|ed|es|ing)(?![a-z])'
    r'|(?<![a-z])(centre|metre|litre|fibre)'
    r'|(label|model|travel|cancel|level|signal|channel|fuel|total|tunnel)'
    r'l(ed|ing)'
    r'|catalogue|analogue|(?<![a-z])grey|licence|defence|programme'
    r'|artefact)',
    re.IGNORECASE)
WORD = re.compile(r'[A-Za-z0-9_]+')
URL = re.compile(r'https?://\S+')


def allowlist():
    """the pairs (glob, expression) of tools/spelling-allow.txt"""
    pairs = []
    with open(ALLOW, encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            glob, rx = line.split(None, 1)
            pairs.append((glob, re.compile(rx)))
    return pairs


def main():
    pairs = allowlist()
    files = subprocess.run(['git', 'ls-files', '-z'], cwd=ROOT, check=True,
                           capture_output=True).stdout.decode().split('\0')
    bad = 0
    for path in files:
        if not path or path.startswith('data/'):
            continue
        try:
            with open(os.path.join(ROOT, path), encoding='utf-8') as f:
                lines = f.read().split('\n')
        except (UnicodeDecodeError, IsADirectoryError, FileNotFoundError):
            continue
        mine = [rx for glob, rx in pairs if fnmatch.fnmatch(path, glob)]
        for n, line in enumerate(lines, 1):
            urls = [m.span() for m in URL.finditer(line)]
            for w in WORD.finditer(line):
                if not BRITISH.search(w.group()):
                    continue
                a, b = w.span()
                if any(s <= a and b <= e for s, e in urls):
                    continue
                if any(m.start() <= a and b <= m.end()
                       for rx in mine for m in rx.finditer(line)):
                    continue
                print(f'{path}:{n}:{w.group()}')
                bad += 1
    if bad:
        print(f'{bad} British spellings: write them in American, or add '
              'the exception to tools/spelling-allow.txt', file=sys.stderr)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
