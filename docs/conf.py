# --------------------------------------------------------------------------- #
#    conf.py                                                                  #
#                                                                             #
#    The configuration of Sphinx for the documentation of PBeFS: the          #
#    pages that docs/pages.py writes from the README, the design note and     #
#    the CHANGELOG (Markdown, by MyST), and the API reference, whose pages    #
#    docs/apiref.py writes from the XML that docs/doxygen/Doxyfile has        #
#    Doxygen extract from the headers and Breathe renders; the theme is that  #
#    of Read the Docs, set as the manual and its PDF. Next to it, in the      #
#    directory doxygen, is the site of Doxygen. The workflow                  #
#    .github/workflows/docs.yml builds it with                                #
#                                                                             #
#        python3 docs/pages.py                                                #
#        sphinx-build -W -b html docs build-docs/html                         #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Università di Pisa                              #
# --------------------------------------------------------------------------- #

import glob
import os
import re
import subprocess

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

project = 'PBeFS'
author = 'Donato Meoli'
copyright = '2026, Donato Meoli'
# the version is the last git tag, as for CMake [see cmake/DeriveVersion.cmake]
try:
    release = subprocess.run(['git', 'describe', '--tags', '--abbrev=0'],
                             cwd=ROOT, capture_output=True, text=True,
                             check=True).stdout.strip().lstrip('v')
except (OSError, subprocess.CalledProcessError):
    release = 'unreleased'
version = release

extensions = [
    'breathe',              # the Doxygen XML in Sphinx
    'myst_parser',          # the pages in Markdown
    'sphinx.ext.mathjax',   # the formulae of the comments
    'sphinx_copybutton',    # a button that copies a block of code
]


# a signature longer than this goes one parameter per line, instead of
# being cut at the margin or wrapped at random
maximum_signature_line_length = 110

# the prompts of the shells are not copied with the commands
copybutton_prompt_text = r'\$ |>>> '
copybutton_prompt_is_regexp = True

source_suffix = {'.rst': 'restructuredtext', '.md': 'markdown'}
myst_enable_extensions = ['dollarmath', 'colon_fence']
myst_heading_anchors = 3
# the design note and the theory are read through their copies in
# generated/
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store', 'branch-and-bound.md',
                    'design.md', 'theory']

# the XML that docs/apiref.py has Doxygen write, and from which it writes
# the pages of docs/api
breathe_projects = {'PBeFS': os.path.join(ROOT, 'build-docs', 'xml')}
breathe_default_project = 'PBeFS'

# the portable attributes of ADS, which Doxygen leaves unexpanded in the
# declarations
cpp_id_attributes = ['ADS_NO_UNIQUE_ADDRESS', 'ADS_ALWAYS_INLINE',
                     'ADS_NOINLINE', 'ADS_COLD_PATH']


def mend_xml():
    """the XML of Doxygen made fit for Breathe, in place (it is a product of
    the build, which is read and never published): the attribute
    thread_local of a variable, which Doxygen writes and the schema of
    Breathe does not know, is dropped, and the return type decltype(auto),
    which the C++ domain of Sphinx does not parse (Breathe then finds no
    function of the arguments given, and a reference from such a member
    breaks the writing of the page), is written auto"""
    attribute = re.compile(r' thread_local="(yes|no)"')
    deduced = re.compile(r'(<type>|<definition>)decltype\(auto\)')
    for path in glob.glob(os.path.join(breathe_projects['PBeFS'], '*.xml')):
        with open(path) as f:
            text = f.read()
        new = deduced.sub(r'\1auto', attribute.sub('', text))
        if new != text:
            with open(path, 'w') as f:
                f.write(new)


def find_files_by_path():
    """the directive doxygenfile of Breathe 5 made to tell apart two headers
    with the same name in different directories, such as astar/OpenList.h
    and astar/structures/ads/OpenList.h: it finds the files by the name of
    their compound, which is the bare name, so that a path given to it
    matches nothing and a bare name matches both; here a file matches when
    its location ends with the path given, as in Breathe 4"""
    from breathe import parser, renderer
    from breathe.directives import file as directive

    def finder(filename, d_parser, project_info, index, matches):
        name = os.path.basename(filename)
        for c in index.file_compounds:
            if c.name != name:
                continue
            for cd in d_parser.parse_compound(c.refid,
                                              project_info).root.compounddef:
                if cd.kind == parser.DoxCompoundKind.file and \
                   directive.location_matches(cd.location, filename):
                    matches.append([renderer.TaggedNode(None, cd)])

    directive.file_finder_filter = finder


mend_xml()
find_files_by_path()
primary_domain = 'cpp'
highlight_language = 'cpp'

html_theme = 'sphinx_rtd_theme'
html_title = 'Parallel Best-First Search'
# the content as wide as the signatures of the templates need, the formulae
# wider still scrolling in their box, and the look of the manual and of its
# PDF, with its fonts (see _static/pbefs.css); the site of
# Doxygen, which docs/doxygen/Doxyfile writes into build-docs/html/doxygen,
# is served in the directory doxygen of this one
html_static_path = ['_static', '../manual/build/fonts']
html_css_files = ['pbefs.css']
# the sidebar stays in place while the page scrolls and scrolls on its own;
# it holds the layers and their groups, and the branch of the page down to
# its classes
html_theme_options = {'navigation_depth': 5, 'collapse_navigation': True,
                      'sticky_navigation': True}
html_context = {
    'display_github': True,
    'github_user': 'dmeoli',
    'github_repo': 'PBeFS',
    'github_version': 'main',
    'conf_py_path': '/docs/',
}

# --------------------------------------------------------------------------- #
#                              End of conf.py                                 #
# --------------------------------------------------------------------------- #
