#!/usr/bin/env python3
# --------------------------------------------------------------------------- #
#    taxonomy.py                                                              #
#                                                                             #
#    Draws the class taxonomy of the library from its headers, which it       #
#    reads as text (nothing is compiled): the concepts of the models with     #
#    their refinements, the searches by family with the concepts they         #
#    accept and the engine they instantiate, and the events of the models     #
#    with their effects and the searches that observe them. It writes the     #
#    three graphs as SVG into docs/generated/taxonomy with the page that      #
#    shows them, and the overview of the README into docs/images, in the      #
#    palette of python/pbefs/palette.py, with the colours of the dark mode    #
#    in a media query. pages.py calls it, and the workflow                    #
#    .github/workflows/docs.yml fails if the overview of the README differs   #
#    from the one it draws again. It needs the dot of Graphviz and the font   #
#    DejaVu Sans.                                                             #
#                                                                             #
#        python3 docs/taxonomy.py [--counts]                                  #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
# --------------------------------------------------------------------------- #

import collections
import glob
import importlib.util
import os
import re
import subprocess
import sys

import apiref

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
INCLUDE = os.path.join(ROOT, 'include', 'PBeFS')
OUT = os.path.join(ROOT, 'docs', 'generated')
FIGURES = os.path.join(OUT, 'taxonomy')
OVERVIEW = os.path.join(ROOT, 'docs', 'images', 'taxonomy.svg')
FONT = 'DejaVu Sans'

_spec = importlib.util.spec_from_file_location(
    'palette', os.path.join(ROOT, 'python', 'pbefs', 'palette.py'))
pal = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(pal)
LIGHT, DARK = pal.palette(mode='light'), pal.palette(mode='dark')
# the ochre of the palette and its tints towards the canvas, in both modes,
# for the searches, the family set against the models
for _p in (LIGHT, DARK):
    for _k in range(1, 9):
        _p['ochre-t%d' % _k] = pal.rgb2hex(pal.mix(
            pal.hex2rgb(_p['ochre']), pal.pct(_k), pal.hex2rgb(_p['canvas'])))


# --------------------------------------------------------------------------- #
#    Reading the headers                                                      #
# --------------------------------------------------------------------------- #

def blank(text):
    """the text with its comments and literals turned into spaces, the ends
    of the lines kept"""
    return re.sub(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\\n])*"'
                  r"|'(?:\\.|[^'\\\n]){1,4}'",
                  lambda m: re.sub(r'[^\n]', ' ', m.group(0)), text,
                  flags=re.S)


def close(code, i):
    """the index past the bracket that closes the one at code[i]; the
    angles inside parentheses, and those of ->, are not brackets"""
    op = code[i]
    cl = {'<': '>', '(': ')', '{': '}', '[': ']'}[op]
    depth = paren = 0
    for j in range(i, len(code)):
        c = code[j]
        if op == '<':
            if c == '(':
                paren += 1
            elif c == ')':
                paren -= 1
            elif paren == 0 and c == '<':
                depth += 1
            elif paren == 0 and c == '>' and code[j - 1] != '-':
                depth -= 1
                if depth == 0:
                    return j + 1
        elif c == op:
            depth += 1
        elif c == cl:
            depth -= 1
            if depth == 0:
                return j + 1
    return len(code)


def split(text, sep=','):
    """text split at sep where it is outside every bracket"""
    parts, depth, paren, start, i = [], 0, 0, 0, 0
    while i < len(text):
        c = text[i]
        if c in '([{':
            paren += 1
        elif c in ')]}':
            paren -= 1
        elif paren == 0 and c == '<':
            depth += 1
        elif paren == 0 and c == '>' and text[i - 1] != '-':
            depth -= 1
        elif paren == depth == 0 and text.startswith(sep, i):
            parts.append(text[start:i])
            start = i + len(sep)
            i += len(sep)
            continue
        i += 1
    parts.append(text[start:])
    return [p.strip() for p in parts if p.strip()]


def statement(code, i):
    """the index of the ; that ends the statement from i, outside every
    bracket"""
    depth = 0
    for j in range(i, len(code)):
        if code[j] in '([{':
            depth += 1
        elif code[j] in ')]}':
            depth -= 1
        elif code[j] == ';' and depth == 0:
            return j
    return len(code)


Decl = collections.namedtuple('Decl', 'kind name params requires bases body '
                                      'path line')
DECL = re.compile(r'^[ \t]*(?:template\s*<|(?:class|struct)\s+\w)', re.M)
HEAD = re.compile(r'\s*(?:(requires\b[^\n]*(?:\n[ \t]+[^\n]*)??)\s*)?'
                  r'(?:(concept|using)\s+(\w+)\s*='
                  r'|(class|struct)\s+(\w+)\s*(?:final\s*)?([:{;<]))')


def declarations(path):
    """the concepts, the classes and the alias templates of a header at the
    scope of its namespace, those inside a class or a function skipped, and
    so those of a namespace detail, which are not part of the interface"""
    code = blank(open(path, encoding='utf-8').read())
    rel = os.path.relpath(path, INCLUDE).replace(os.sep, '/')
    hidden = [(m.start(), close(code, m.end() - 1)) for m in
              re.finditer(r'\bnamespace\s+detail\s*\{', code)]
    out, pos = [], 0
    while True:
        m = DECL.search(code, pos)
        if not m:
            return [d for d, at in out
                    if not any(a <= at < b for a, b in hidden)]
        params, i = '', m.start()
        line = code.count('\n', 0, m.start()) + 1
        if m.group(0).lstrip().startswith('template'):
            j = close(code, m.end() - 1)
            params, i = code[m.end():j - 1], j
        h = HEAD.match(code, i)
        if not h:                       # a function: its body skipped
            paren, j = 0, i
            while j < len(code) and not (paren == 0 and code[j] in '{;'):
                paren += (code[j] in '([') - (code[j] in ')]')
                j += 1
            pos = close(code, j) if code[j:j + 1] == '{' else j + 1
            continue
        requires = h.group(1) or ''
        if h.group(2):                  # a concept or an alias
            end = statement(code, h.end())
            out.append((Decl(h.group(2), h.group(3), params, requires, '',
                             code[h.end():end], rel, line), m.start()))
            pos = end + 1
            continue
        kind, name, mark = h.group(4), h.group(5), h.group(6)
        if mark == ';':                 # a declaration
            pos = h.end()
            continue
        brace = code.find('{', h.end() - 1)
        end = close(code, brace)
        if mark != '<':                 # a specialization is not drawn
            bases = code[h.end():brace] if mark == ':' else ''
            out.append((Decl(kind, name, params, requires, bases,
                             code[brace:end], rel, line), m.start()))
        pos = end


def parameters(params):
    """the parameters of a template as (kind, name, default) triples"""
    out = []
    for p in split(params):
        head = split(p, '=')
        names = re.findall(r'[A-Za-z_][\w:]*', head[0])
        if names:
            out.append((names[0], names[-1], head[1] if len(head) > 1
                        else ''))
    return out


def mentions(text, names):
    """the names mentioned in text, in the order of names"""
    words = set(re.findall(r'\b\w+\b', text))
    return [n for n in names if n in words]


class Library:
    """the concepts, searches and events of the headers"""

    def __init__(self, include=INCLUDE):
        self.decls = []
        for path in sorted(glob.glob(os.path.join(include, '**', '*.h'),
                                     recursive=True)):
            self.decls += declarations(path)
        self.concepts = {}
        for d in self.decls:
            if d.kind == 'concept':
                self.concepts.setdefault(d.name, d)
        self.classes = [d for d in self.decls if d.kind in ('class',
                                                            'struct')]
        self.structs = {d.name: d for d in self.classes}
        self.read_concepts()
        self.read_engine()
        self.read_searches()
        self.read_events()

    # the concepts and their refinements: a concept refines another when it
    # requires it of its own parameter as a term of its definition, and uses
    # it when it names it elsewhere
    def read_concepts(self):
        self.refines, self.uses = [], []
        names = sorted(self.concepts)
        for c in names:
            d = self.concepts[c]
            own = {n for _, n, _ in parameters(d.params)}
            refined = []
            for term in split(d.body, '&&'):
                m = re.match(r'(\w+)\s*<(.*)>$', term, re.S)
                if m and m.group(1) in self.concepts and m.group(1) != c:
                    first = (split(m.group(2)) or [''])[0]
                    if own & set(re.findall(r'\w+', first)):
                        refined.append(m.group(1))
            for r in refined:
                self.refines.append((r, c))
            for u in mentions(d.body, names):
                if u != c and u not in refined:
                    self.uses.append((u, c))
        parents = collections.defaultdict(list)
        for a, b in self.refines:
            parents[b].append(a)
        self.depth = {}

        def depth(c, seen=()):
            if c not in self.depth:
                self.depth[c] = 1 + max((depth(p, seen + (c,))
                                         for p in parents[c]
                                         if p not in seen), default=-1)
            return self.depth[c]
        for c in names:
            depth(c)
        self.parents = parents

    def root(self, c):
        """the first root of the refinements above c"""
        while self.parents[c]:
            c = sorted(self.parents[c])[0]
        return c

    def descendants(self, c):
        kids = collections.defaultdict(set)
        for a, b in self.refines:
            kids[a].add(b)
        seen, todo = set(), [c]
        while todo:
            for k in kids[todo.pop()] - seen:
                seen.add(k)
                todo.append(k)
        return seen

    def accepted(self, d):
        """the concepts that d requires of its parameters, that of the model
        (its first constrained parameter) first"""
        out = [k for k, _, _ in parameters(d.params) if k in self.concepts]
        out += mentions(d.requires, sorted(self.concepts))
        return list(dict.fromkeys(out))

    def models(self, d):
        """what d searches: the concepts it accepts or, for a search of one
        type of model, which requires no concept, that type, the first
        parameter of its constructor, unless it is a type of std"""
        acc = self.accepted(d)
        if acc:
            return acc
        m = re.search(r'^[ \t]*(?:explicit\s+)?%s\s*\(\s*(?:const\s+)?'
                      r'([\w:]+)' % d.name, d.body, re.M)
        if m and m.group(1) != 'void' and not m.group(1).startswith('std::'):
            return [m.group(1)]
        # a search of steps, such as PortfolioSearch: the concepts that
        # constrain the templates of its header, which build the steps
        code = blank(open(os.path.join(INCLUDE, d.path),
                          encoding='utf-8').read())
        return list(dict.fromkeys(
            k for k in re.findall(r'\btemplate\s*<\s*(\w+)\s+\w', code)
            if k in self.concepts))

    # the engine: a class template with a parameter Policies, which the
    # searches instantiate on a view of their model and a set of policies
    def read_engine(self):
        self.engines = sorted({d.name for d in self.classes
                               if any(n == 'Policies' for _, n, _ in
                                      parameters(d.params))})

    def instantiations(self, d):
        """the (engine, view, policies) that the body of d instantiates"""
        local = dict(re.findall(r'\busing\s+(\w+)\s*=\s*(\w+)\s*<', d.body))
        out = set()
        for e in self.engines:
            for m in re.finditer(r'\b%s\s*<' % e, d.body):
                args = split(d.body[m.end():close(d.body, m.end() - 1) - 1])
                if len(args) < 2:
                    continue
                view = re.match(r'\w+', args[0])
                pol = re.match(r'\w+', args[1])
                if view and pol:
                    out.add((e, view.group(0),
                             local.get(pol.group(0), pol.group(0))))
        return sorted(out)

    # the searches: the classes with a member solve(), each in the family
    # (the group of headers of docs/apiref.py) of its header
    SOLVE = re.compile(r'^[ \t]+(?:\[\[nodiscard\]\]\s*)?(?:(?:static|'
                       r'virtual|inline|constexpr)\s+)*[\w:]+'
                       r'(?:\s*<[^;{}()]*>)?[\s*&]+solve\s*\(', re.M)

    def read_searches(self):
        groups = {}
        for layer, gs in apiref.GROUPS.items():
            for title, files in gs:
                for f in files:
                    groups[layer + '/' + f] = title
        self.searches = []
        for d in self.classes:
            if d.path.split('/')[0] in apiref.LAYER_NAMES and \
               self.SOLVE.search(d.body):
                self.searches.append(d)
        self.family = {}
        self.parallel = {}
        for d in self.searches:
            layer = d.path.split('/')[0]
            self.family[d] = (layer, groups.get(layer + '/' +
                                                os.path.basename(d.path),
                                                apiref.HELPERS))
            self.parallel[d] = 'MPI' in d.name or any(
                'Executor' in k or n == 'Executor'
                for k, n, _ in parameters(d.params))
        # the alias templates of a search are named with it
        names = {d.name for d in self.searches}
        self.aliases = collections.defaultdict(list)
        for a in self.decls:
            m = a.kind == 'using' and a.params and \
                re.match(r'\s*(\w+)\s*<', a.body)
            if m and m.group(1) in names and a.name not in names:
                self.aliases[m.group(1)].append(a.name)

    # the events: the structs with static effects or role, those listed by
    # a list of modifications (an alias of ADS::mod::list, or of a
    # std::variant named after the modifications), and their bases
    def read_events(self):
        self.lists = {}
        synonyms = {}
        for a in self.decls:
            if a.kind != 'using':
                continue
            m = re.match(r'\s*([\w:]+)\s*<', a.body)
            if not m:
                continue
            args = split(a.body[m.end():close(a.body, m.end() - 1) - 1])
            heads = [re.match(r'[\w:]+', x).group(0) for x in args
                     if re.match(r'[\w:]+', x)]
            if m.group(1) == 'ADS::mod::list' or (
                    m.group(1) == 'std::variant' and
                    'Modification' in a.name):
                # the events of ADS, such as ADS::mod::Rebuilt, by name
                if all(h in self.structs or '::' in h for h in heads):
                    self.lists[a.name] = heads
                    continue
            if 'Modification' in a.name:
                synonyms[a.name] = heads
        for s, heads in synonyms.items():
            for h in heads:
                if h in self.lists:
                    self.lists[h + '|' + s] = self.lists.pop(h)
        fx = re.compile(r'\bstatic\s+constexpr\b[^;]*\b(effects|role)\s*=')
        listed = {e for es in self.lists.values() for e in es}
        self.events = sorted({d.name for d in self.classes
                              if fx.search(d.body)} | listed)
        self.bases = {}
        for e in self.events:
            heads = [re.match(r'(?:public\s+)?(\w+)', b.strip())
                     for b in split(self.structs[e].bases
                                    if e in self.structs else '')]
            self.bases[e] = [h.group(1) for h in heads
                             if h and h.group(1) in self.structs]
        self.base_events = sorted({b for bs in self.bases.values()
                                   for b in bs} - set(self.events))
        self.observers = collections.defaultdict(set)
        for d in self.searches:
            text = d.body + d.bases
            for e in self.events:
                if mentions(text, [e.split('::')[-1]]):
                    self.observers[e].add(d)
            for name in self.lists:
                if mentions(text, name.split('|')):
                    self.observers[name].add(d)

    def effects(self, e):
        """the effects, the role and the class for a search of the event e,
        as declared by its static members"""
        body = self.structs[e].body if e in self.structs else ''
        out = []
        for member, pattern in (('effects', r'effect::(\w+)'),
                                ('role', r'Role::(\w+)'),
                                ('search_effects', r'SearchEffect::(\w+)')):
            m = re.search(r'\b%s\s*=([^;]*);' % member, body)
            if m:
                out.append(re.findall(pattern, m.group(1)) or
                           (['none'] if re.search(r'\b0u?\b', m.group(1))
                            else []))
            else:
                out.append([])
        return out


# --------------------------------------------------------------------------- #
#    Drawing                                                                  #
# --------------------------------------------------------------------------- #

def quote(s):
    return '"%s"' % s.replace('\\', '\\\\').replace('"', '\\"')


class Graph:
    """a graph of dot in the colours of the palette, light mode, whose
    colours are mapped to those of the dark mode in the SVG"""

    def __init__(self, rankdir='LR', size=11, **attrs):
        self.used = set()
        self.lines = []
        ink = self.c('ink')
        # on the canvas of the palette, so that the text reads on a page of
        # the other mode too
        a = dict(rankdir=rankdir, bgcolor=self.c('canvas'), pad='0.15',
                 fontname=FONT,
                 fontsize=size + 1, fontcolor=ink, nodesep='0.12',
                 ranksep='0.5', newrank='true', compound='true')
        a.update(attrs)
        self.lines.append('graph [%s];' % self.attrs(a))
        self.lines.append('node [%s];' % self.attrs(dict(
            shape='box', style='rounded,filled', fontname=FONT,
            fontsize=size, fontcolor=ink, color=self.c('primary'),
            penwidth='0.8', margin='0.08,0.03', height='0.2')))
        self.lines.append('edge [%s];' % self.attrs(dict(
            color=self.c('muted'), arrowsize='0.6', penwidth='0.7')))

    def c(self, key):
        self.used.add(key)
        return LIGHT[key]

    @staticmethod
    def attrs(a):
        """the attributes, an HTML label <...> as it is"""
        return ', '.join('%s=%s' % (k, v if str(v).startswith('<<') else
                                    quote(str(v)))
                         for k, v in a.items() if v is not None)

    def node(self, name, **a):
        self.lines.append('%s [%s];' % (quote(name), self.attrs(a)))

    def edge(self, a, b, **attrs):
        """an edge from a to b, each a node or a pair (node, port)"""
        def end(x):
            return ':'.join(map(quote, x)) if isinstance(x, tuple) else \
                quote(x)
        self.lines.append('%s -> %s [%s];' % (end(a), end(b),
                                              self.attrs(attrs)))

    def cluster(self, name, label, **a):
        a = dict(dict(label=label, style='rounded', color=self.c('ink-t6'),
                      labeljust='l'), **a)
        self.lines.append('subgraph %s {' % quote('cluster_' + name))
        self.lines.append('graph [%s];' % self.attrs(a))

    def end(self):
        self.lines.append('}')

    def svg(self):
        dot = 'digraph G {\n%s\n}\n' % '\n'.join(self.lines)
        svg = subprocess.run(['dot', '-Tsvg'], input=dot, text=True,
                             capture_output=True, check=True).stdout
        svg = re.sub(r'<!-- Generated by graphviz[^>]*-->\n', '', svg)
        rules = []
        for key in sorted(self.used):
            if LIGHT[key] != DARK[key]:
                rules.append('[fill="%s"]{fill:%s}[stroke="%s"]{stroke:%s}'
                             % (LIGHT[key], DARK[key], LIGHT[key],
                                DARK[key]))
        style = ('<style>@media (prefers-color-scheme: dark) {\n%s\n}'
                 '</style>\n' % '\n'.join(rules))
        return re.sub(r'(<svg[^>]*>\n)', lambda m: m.group(1) + style, svg,
                      count=1), dot


def concept_style(g, lib, c):
    """the tint of the primary of a concept by its level of refinement, the
    canvas and a gray border for a concept with no refinement"""
    if not lib.parents[c] and not any(a == c for a, _ in lib.refines):
        return dict(fillcolor=g.c('canvas'), color=g.c('muted'))
    return dict(fillcolor=g.c('primary-t%d' % min(7, 3 + 2 * lib.depth[c])))


# the name of a layer in the names of the families of its searches
LAYER_TITLES = {'astar': 'A*', 'bnb': 'branch-and-bound'}


def family_label(fam):
    layer, title = fam
    name = LAYER_TITLES.get(layer, layer)
    if title == 'Searches':
        return name + ' searches'
    return '%s: %s' % (name, title[0].lower() + title[1:])


def search_name(lib, d):
    names = [d.name] + sorted(lib.aliases.get(d.name, []))
    return names[0] + ('\n(' + ', '.join(names[1:]) + ')'
                       if len(names) > 1 else '')


def search_node(g, lib, d, key):
    g.node(key, label=search_name(lib, d), fillcolor=g.c('ochre-t5'),
           color=g.c('ochre'), peripheries=2 if lib.parallel[d] else 1,
           tooltip='%s (%s)' % (d.name, d.path))


def draw_concepts(lib):
    """the concepts, a cluster per layer, an edge from a concept to each
    one that refines it (solid) or names it (dashed)"""
    g = Graph(rankdir='LR', ranksep='0.35')
    layers = collections.defaultdict(list)
    for c, d in lib.concepts.items():
        layers[d.path.split('/')[0]].append(c)
    # dot stacks the clusters from the last one declared
    for layer in sorted(layers, key=layer_order, reverse=True):
        g.cluster(layer, LAYER_TITLES.get(layer, layer))
        for c in sorted(layers[layer]):
            d = lib.concepts[c]
            g.node(c, tooltip='%s (%s:%d)' % (c, d.path, d.line),
                   **concept_style(g, lib, c))
        g.end()
    for a, b in sorted(lib.refines):
        g.edge(a, b, color=g.c('primary'))
    for a, b in sorted(lib.uses):
        g.edge(a, b, style='dashed', constraint='false')
    return g


def layer_order(layer):
    return (apiref.LAYER_NAMES.index(layer) if layer in apiref.LAYER_NAMES
            else len(apiref.LAYER_NAMES), layer)


# the searches of a family that accept the same concepts go in rows of
# COLUMNS
COLUMNS = 4


def search_table(g, lib, box, ds):
    """the searches ds as one node, a table of rows of COLUMNS cells, the
    parallel ones on the darker ochre, each cell a port p<k>"""
    rows = []
    for k in range(0, len(ds), COLUMNS):
        cells = []
        for n, d in enumerate(ds[k:k + COLUMNS]):
            names = [d.name] + sorted(lib.aliases.get(d.name, []))
            text = names[0] + ('<BR/>(%s)' % ', '.join(names[1:])
                               if len(names) > 1 else '')
            cells.append('<TD PORT="p%d" BGCOLOR="%s" TITLE="%s (%s)">%s'
                         '</TD>' % (k + n, g.c('ochre-t3' if lib.parallel[d]
                                               else 'ochre-t6'),
                                    d.name, d.path, text))
        rows.append('<TR>%s</TR>' % ''.join(cells))
    g.node(box, shape='plain', style='', label='<<TABLE BORDER="0" '
           'CELLBORDER="1" CELLSPACING="3" CELLPADDING="3" COLOR="%s">%s'
           '</TABLE>>' % (g.c('ochre'), ''.join(rows)))


def model_node(g, lib, key, name, **a):
    """a concept, or a type of model on the canvas with square corners"""
    if name in lib.concepts:
        a = dict(concept_style(g, lib, name), **a)
    else:
        a = dict(dict(style='filled', fillcolor=g.c('canvas'),
                      color=g.c('muted')), **a)
    g.node(key, label=name, **a)


def draw_searches(lib):
    """the searches, a cluster per family and in it a table per set of
    models accepted (concepts, or the type of a search of one type of
    model), drawn next to it, so that every edge stays in its family, and
    an edge from each search to the policies and the engine it
    instantiates"""
    g = Graph(rankdir='LR', ranksep='0.35', nodesep='0.1')
    fams = collections.defaultdict(list)
    for d in lib.searches:
        fams[lib.family[d]].append(d)
    keys = {}
    for i, fam in enumerate(sorted(fams, key=family_order, reverse=True)):
        g.cluster('f%d' % i, family_label(fam))
        sets = collections.defaultdict(list)
        for d in fams[fam]:
            sets[tuple(lib.models(d))].append(d)
        drawn = set()
        for j, acc in enumerate(sorted(sets)):
            for c in acc:
                if c not in drawn:
                    drawn.add(c)
                    model_node(g, lib, 'f%d:%s' % (i, c), c)
            box = 'f%d_%d' % (i, j)
            ds = sorted(sets[acc], key=lambda d: d.name)
            search_table(g, lib, box, ds)
            for k, d in enumerate(ds):
                keys[d] = (box, 'p%d' % k)
            for c in acc:
                g.edge('f%d:%s' % (i, c), box, color=g.c('primary-t2'))
        g.end()
    for d in lib.searches:
        for e, view, pol in lib.instantiations(d):
            g.node(pol, shape='component', fillcolor=g.c('ochre-t7'),
                   color=g.c('ochre'))
            g.node(e, fillcolor=g.c('canvas'), color=g.c('gold'),
                   penwidth='1.6')
            g.edge(keys[d], pol, color=g.c('ochre'))
            g.edge(pol, e, label=view, fontsize='9', fontname=FONT,
                   fontcolor=g.c('muted'), color=g.c('gold'))
    return g


def family_order(fam):
    layer, title = fam
    order = [t for t, _ in apiref.GROUPS.get(layer, [])]
    return (apiref.LAYER_NAMES.index(layer) if layer in apiref.LAYER_NAMES
            else len(apiref.LAYER_NAMES),
            order.index(title) if title in order else len(order), title)


def event_label(lib, e):
    effects, role, search = lib.effects(e)
    lines = [e]
    if effects or role:
        lines.append(' · '.join(x for x in (', '.join(effects),
                                                 ', '.join(role)) if x))
    if search:
        lines.append(', '.join(s.replace('_', ' ') for s in search))
    return '\n'.join(lines)


def event_node(g, lib, e):
    """an event of the library, or one of ADS on the canvas"""
    if e in lib.structs:
        d = lib.structs[e]
        g.node(e, label=event_label(lib, e), fillcolor=g.c('primary-t6'),
               tooltip='%s (%s:%d)' % (e, d.path, d.line))
    else:
        g.node(e, fillcolor=g.c('canvas'), color=g.c('muted'))


def draw_events(lib):
    """the events, a cluster per list of modifications with the bases of
    its events, and an edge to each search that observes an event, or the
    whole list when it names none of them"""
    g = Graph(rankdir='LR', ranksep='0.8')
    names = sorted(lib.lists)
    home = {}
    for name in names:
        for e in lib.lists[name]:
            for b in lib.bases[e]:
                home.setdefault(b, name)
    done = set()

    def base(b):
        g.node(b, fillcolor=g.c('primary-t7'), style='rounded,filled,dashed')

    for i, name in enumerate(names):
        g.cluster('l%d' % i, ' = '.join(name.split('|')[::-1]))
        for b in lib.base_events:
            if home.get(b) == name:
                base(b)
        for e in lib.lists[name]:
            event_node(g, lib, e)
            done.add(e)
        g.end()
    for e in lib.events:
        if e not in done:
            event_node(g, lib, e)
    for b in lib.base_events:
        if b not in home:
            base(b)
    for e in lib.events:
        for b in lib.bases[e]:
            g.edge(b, e, arrowtail='onormal', dir='back',
                   color=g.c('primary'))
    keys = {}
    for target in sorted(lib.observers):
        for d in sorted(lib.observers[target], key=lambda d: d.name):
            if target in lib.lists and any(
                    d in lib.observers.get(e, ()) for e in lib.lists[target]):
                continue
            if d not in keys:
                keys[d] = '%s/%s' % (d.path, d.name)
                search_node(g, lib, d, keys[d])
            if target in lib.lists:
                g.edge(lib.lists[target][0], keys[d],
                       ltail='cluster_l%d' % names.index(target),
                       color=g.c('ochre'))
            else:
                g.edge(target, keys[d], color=g.c('ochre'))
    return g


def plural(n, one, many=None):
    return '%d %s' % (n, one if n == 1 else many or one + 's')


def draw_overview(lib):
    """the overview of the README: the roots of the concepts accepted by the
    searches, the families of the searches and the lists of the events"""
    g = Graph(rankdir='LR', size=12, ranksep='0.7', nodesep='0.18')
    fams = collections.defaultdict(list)
    for d in lib.searches:
        fams[lib.family[d]].append(d)
    roots = collections.defaultdict(set)
    for d in lib.searches:
        acc = lib.models(d)
        if acc:
            roots[lib.root(acc[0])].add(lib.family[d])
    g.cluster('models', 'the models')
    for r in sorted(roots, key=lambda r: (r not in lib.concepts, r)):
        if r in lib.concepts:
            n = len(lib.descendants(r))
            g.node('c:' + r, label='%s\n%s' % (r, plural(n, 'refinement')),
                   fillcolor=g.c('primary-t3'))
        else:
            model_node(g, lib, 'c:' + r, r + '\na type of model')
    g.end()
    g.cluster('searches', 'the searches by family')
    for i, fam in enumerate(sorted(fams, key=family_order)):
        n = len(fams[fam])
        par = sum(lib.parallel[d] for d in fams[fam])
        g.node('f:%d' % i, label='%s\n%s, %d parallel'
               % (family_label(fam), plural(n, 'class', 'classes'), par),
               fillcolor=g.c('ochre-t5'), color=g.c('ochre'))
    g.end()
    index = {fam: i for i, fam in enumerate(sorted(fams, key=family_order))}
    for r in sorted(roots):
        for fam in sorted(roots[r], key=family_order):
            g.edge('c:' + r, 'f:%d' % index[fam], color=g.c('primary-t2'))
    observed = collections.defaultdict(set)
    for target, ds in lib.observers.items():
        # an event in several lists, such as one of ADS, tells nothing
        names = [target] if target in lib.lists else [
            x for x in sorted(lib.lists) if target in lib.lists[x]]
        if len(names) == 1:
            name = names[0]
            for d in ds:
                observed[name].add(lib.family[d])
    g.cluster('events', 'the events of the models')
    for name in sorted(lib.lists):
        n = len(lib.lists[name])
        g.node('e:' + name, label='%s\n%s' % (name.split('|')[-1],
                                              plural(n, 'event')),
               fillcolor=g.c('primary-t6'))
    g.end()
    for name in sorted(observed):
        for fam in sorted(observed[name], key=family_order):
            g.edge('f:%d' % index[fam], 'e:' + name, dir='back',
                   color=g.c('gold'), penwidth='1.2')
    for e in lib.engines:
        g.node('engine', label=e, fillcolor=g.c('canvas'), color=g.c('gold'),
               penwidth='1.6')
        for d in lib.searches:
            if any(x[0] == e for x in lib.instantiations(d)):
                g.edge('f:%d' % index[lib.family[d]], 'engine',
                       color=g.c('gold'))
    return g


# --------------------------------------------------------------------------- #
#    The page                                                                 #
# --------------------------------------------------------------------------- #

PAGE = """# Class taxonomy

The searches of PBeFS are class templates over a model, i.e., over a type
that satisfies a C++20 concept, and hence the library has few classes
derived from others: its structure is that of the concepts, of the searches
that require them and of the events by which a model tells its changes to
the searches attached to it. The three graphs below draw it from the headers
of `include/PBeFS`, which `docs/taxonomy.py` reads at each build of this
site (the README shows their summary); a concept, a search or an event added
to a header appears in them with no further change. A graph opened alone (by
clicking it) gives, on the pointer over a node, the header that declares
it.

## The concepts of the models

:::{{figure}} taxonomy/taxonomy-concepts.svg
:target: ../_images/taxonomy-concepts.svg
:alt: The concepts of the library and their refinements

The {concepts} concepts of the headers (those of a namespace `detail`, which
are not part of the interface, left out), a box per layer. A solid arrow goes
from a concept to one that refines it, i.e., that requires it of its own
parameter as a term of its definition ({refines} arrows), and a dashed one
from a concept to one that names it otherwise, e.g., as the type of a member
({uses} arrows); the darker the violet, the higher the concept, and with a
gray border the concepts that neither refine another nor are refined.
:::

## The searches by family

:::{{figure}} taxonomy/taxonomy-searches.svg
:target: ../_images/taxonomy-searches.svg
:alt: The searches by family and the concepts they accept

The {searches} searches of the library (the classes with a member `solve()`),
a box per family, i.e., per group of headers of the API reference, and in it
a table per set of concepts that its searches require of their parameters,
with an arrow from each of them, drawn again in each family that requires it
({accepts} requirements in all); a search of one type of model, which
requires no concept, has an arrow from that type (the first parameter of its
constructor), drawn with square corners, and a search of steps built from
the models (e.g., PortfolioSearch) from the concepts of the templates of its
header that build them. The
{parallel} parallel searches, those over an executor of ADS or over MPI, are
on the darker ochre, and the alias templates of a search are named under
it.{engine}
:::

## The events of the models

:::{{figure}} taxonomy/taxonomy-events.svg
:target: ../_images/taxonomy-events.svg
:alt: The events of the models and the searches that observe them

The {events} events by which a model tells its changes, a box per list of
modifications, each with its effects and its role in the sense of ADS and,
where it declares it, what it does to the bounds and to the incumbent of a
search (the events of ADS itself, which several lists share, have a gray
border); a hollow arrow goes from a base to the events derived from it, and
an arrow in ochre from an event (or from a whole list, when the search names
none of its events) to each of the {observers} incremental searches that
observe it.
:::
"""

ENGINE = (' An arrow goes from a search to the policies with which it '
          'instantiates the engine (in gold), and from these to the engine, '
          'labelled by the view of the model.')


def main(counts=False):
    lib = Library()
    os.makedirs(FIGURES, exist_ok=True)
    os.makedirs(os.path.dirname(OVERVIEW), exist_ok=True)
    for name, draw in (('concepts', draw_concepts),
                       ('searches', draw_searches),
                       ('events', draw_events)):
        svg, dot = draw(lib).svg()
        with open(os.path.join(FIGURES, 'taxonomy-%s.svg' % name), 'w',
                  encoding='utf-8') as f:
            f.write(svg)
        if counts:
            print('%-9s %4d nodes %4d edges' % (
                name, len(re.findall(r'^"[^"]*" \[', dot, re.M)),
                len(re.findall(r'^"[^"]*"(?::"[^"]*")? -> ', dot, re.M))))
    svg, dot = draw_overview(lib).svg()
    with open(OVERVIEW, 'w', encoding='utf-8') as f:
        f.write(svg)
    accepts = sum(len(lib.accepted(d)) for d in lib.searches)
    with open(os.path.join(OUT, 'taxonomy.md'), 'w', encoding='utf-8') as f:
        f.write(PAGE.format(
            concepts=len(lib.concepts), refines=len(lib.refines),
            uses=len(lib.uses), searches=len(lib.searches), accepts=accepts,
            parallel=sum(lib.parallel.values()), events=len(lib.events),
            observers=len({d for ds in lib.observers.values() for d in ds}),
            engine=ENGINE if lib.engines else ''))
    if counts:
        print('overview  %4d nodes %4d edges' % (
            len(re.findall(r'^"[^"]*" \[', dot, re.M)),
            len(re.findall(r'^"[^"]*"(?::"[^"]*")? -> ', dot, re.M))))
        print('concepts %d, refinements %d, other uses %d'
              % (len(lib.concepts), len(lib.refines), len(lib.uses)))
        print('searches %d (%d parallel), families %d, engines %s'
              % (len(lib.searches), sum(lib.parallel.values()),
                 len(set(lib.family.values())), lib.engines or '-'))
        for d in sorted(lib.searches, key=lambda d: (lib.family[d], d.name)):
            print('  %-28s %-40s %s %s' % (d.name, ': '.join(lib.family[d]),
                                           lib.accepted(d),
                                           lib.instantiations(d) or ''))
        print('events %d, bases %s, lists %s'
              % (len(lib.events), lib.base_events, sorted(lib.lists)))
        for e in lib.events:
            print('  %-24s %s <- %s' % (e, lib.effects(e), sorted(
                d.name for d in lib.observers.get(e, ()))))
        for name in sorted(lib.lists):
            print('  list %s observed by %s' % (name, sorted(
                d.name for d in lib.observers.get(name, ()))))
        missing = [c for c in lib.concepts if c not in
                   draw_concepts(lib).svg()[1]]
        print('concepts missing from the graph:', missing or 'none')


if __name__ == '__main__':
    main('--counts' in sys.argv[1:])

# --------------------------------------------------------------------------- #
#                             End of taxonomy.py                              #
# --------------------------------------------------------------------------- #
