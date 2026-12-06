# The notebooks in the browser

This directory builds the site of [JupyterLite](https://jupyterlite.readthedocs.io)
of the notebooks of `notebooks/`, which run in the browser through
[Pyodide](https://pyodide.org) with no server. The searches run in the C++ of
PBeFS compiled to WebAssembly: `build.sh` builds the wheel of `pbefs` for the
Pyodide of the kernel (314.0.6, Python 3.14, Emscripten 5.0.3) with
`pyodide build`, bundles it with the wheels of ipywidgets and of anywidget
(for the cube in three.js of search-rubik), so that
`piplite.install("pbefs[notebooks]")` works offline, and runs
`jupyter lite build`. Pyodide starts no thread, so that the wheel has only
the executor `interleaved` of HDA*; numpy and matplotlib come from the
distribution of Pyodide.

```bash
pip install -r requirements-lite.txt pyodide-build      # with Python 3.14
pyodide xbuildenv install 314.0.6 && pyodide xbuildenv install-emscripten
./build.sh                                              # into lite/_output
python -m http.server -d _output 8000
```

`verify_browser.py` runs every notebook in a headless Chromium, first in
Pyodide alone and then, with `--lab`, in the JupyterLite application, where it
presses Step and Play on each player; with `--gif` it records each player as
an animated GIF in `_screenshots`, from which the images of the README come.

```bash
pip install playwright nbformat pillow && python -m playwright install chromium
python verify_browser.py --lab search-8puzzle --gif
```

The workflow of the documentation builds the site into the directory `lite`
of the pages of the repository.
