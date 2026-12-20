Parallel Best-First Search
==========================

PBeFS is a C++20 library for the sequential and parallel best-first search
of an implicit state-space graph (A*) and of a tree with an incumbent
(branch-and-bound), on C++ threads, OpenMP, FastFlow and MPI.

The algorithms of the library, with their proofs, their pseudocode and their
code, are the subject of the `manual <manual/index.html>`_ (also in
`PDF <manual/PBeFS-manual.pdf>`_); the pages of the theory below summarize its
chapters.

.. toctree::
   :maxdepth: 1
   :caption: Getting started

   generated/index
   generated/getting-started/installation

.. toctree::
   :maxdepth: 1
   :caption: User guide

   generated/user-guide/search-problem
   generated/user-guide/algorithms
   generated/user-guide/symbolic-search
   generated/user-guide/branch-and-bound
   generated/user-guide/branch-and-bound-design
   generated/user-guide/data-structures
   generated/user-guide/examples
   generated/user-guide/testing
   generated/user-guide/references

.. toctree::
   :maxdepth: 1
   :caption: Theory

   generated/theory/best-first-search
   generated/theory/parallel-astar
   generated/theory/bounded-suboptimal-search
   generated/theory/bidirectional-search
   generated/theory/greedy-search
   generated/theory/multi-objective-search
   generated/theory/pattern-databases
   generated/theory/symbolic-search
   generated/theory/branch-and-bound-search
   generated/theory/parallel-branch-and-bound

.. toctree::
   :maxdepth: 2
   :caption: API reference

   generated/taxonomy
   api/index

.. toctree::
   :maxdepth: 1
   :caption: Project

   generated/release_notes
