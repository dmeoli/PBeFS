# pbefs

The Python interface of PBeFS, by nanobind: A*, IDA* and HDA* of the library
on the sliding-tile puzzles and on grid maps (HDA* with the distributions of
the library, those built on a sample of the search, as the GF(2) code CZ,
included), each returning its result with
the trace of its events (the TraceRecorder of PBeFS) as NumPy arrays, the
incremental searches (LPA*, D* Lite, HD-LPA*, HD-D* Lite) kept by a
`GraphReplanner` between the changes of a graph or of a grid, the
branch-and-bound of a 0-1 knapsack by its schemes and selections
(`branch_and_bound`) and its incremental branch-and-bound
(`KnapsackReplanner`), the Towers of Hanoi with four pegs (`Hanoi`, with
the additive pattern databases of ranges of disks) searched by A* with the
compact or the wide layout and by the sorted DDD-A* (`sorted_ddd`), IDA*
and PIDA* on Rubik's cube with the pattern databases of Korf in each
encoding (`Cube`, `solve_cube`, `cube_tables`), and the widgets of the
notebooks in `notebooks/`.

```bash
pip install .            # from the root of the repository
python -m pytest python/tests
```

HDA* runs its workers on threads or, with `executor="interleaved"`, in turns
on one thread, the same at every run; the latter is the only executor of the
WebAssembly wheel built by `pyodide build` for JupyterLite (see `lite/`),
where the branch-and-bound runs only by the scheme `sequential` and the
tables of the cube are not built (`HAS_RUBIK` is false).
