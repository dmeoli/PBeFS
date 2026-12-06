#!/usr/bin/env bash
# Builds the JupyterLite site of the notebooks (see README.md).
#
# Usage: ./build.sh [OUTPUT_DIR]
#   OUTPUT_DIR defaults to lite/_output. PBEFS_WHEEL, if set, is the
#   WebAssembly wheel to bundle; otherwise it is built by `pyodide build`,
#   which needs pyodide-build and its Emscripten (see README.md).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
OUTPUT_DIR="${1:-$HERE/_output}"
mkdir -p "$OUTPUT_DIR"
OUTPUT_DIR="$(cd "$OUTPUT_DIR" && pwd)"

# 1. The WebAssembly wheel of pbefs, next to the configuration, so that
#    piplite installs it offline.
rm -f "$HERE"/pbefs-*.whl
if [ -n "${PBEFS_WHEEL:-}" ]; then
    cp "$PBEFS_WHEEL" "$HERE/"
else
    pyodide build "$ROOT" -o "$HERE"
fi
wheel="$(basename "$(ls "$HERE"/pbefs-*.whl | head -1)")"

# 2. The wheels of ipywidgets and anywidget, of the versions of the
#    frontend built into the site by requirements-lite.txt, pure Python
#    ones for Pyodide (psygnal has also wheels compiled for the host).
rm -rf "$HERE/pypi"
widgets='^(ipywidgets|jupyterlab[-_]widgets|comm|widgetsnbextension'
widgets+='|anywidget|psygnal)=='
python -m pip download --quiet --no-deps --only-binary=:all: \
    --platform any --implementation py --python-version 3.14 \
    --dest "$HERE/pypi" \
    $(python -m pip list --format=freeze | grep -iE "$widgets")

# 3. The notebooks, and the site.
rm -rf "$HERE/content"
mkdir -p "$HERE/content"
cp "$ROOT"/notebooks/*.ipynb "$HERE/content/"
if [ -d "$ROOT/notebooks/traces" ]; then
    cp -r "$ROOT/notebooks/traces" "$HERE/content/"
fi
cd "$HERE"
python - "$wheel" <<'PY'
import json, sys
cfg = {"LiteBuildConfig": {"contents": ["content"]},
       "PipliteAddon": {"piplite_urls": [sys.argv[1]]}}
json.dump(cfg, open("jupyter_lite_config.json", "w"), indent=2)
PY
jupyter lite build --output-dir "$OUTPUT_DIR"

echo
echo "Built the JupyterLite site in $OUTPUT_DIR"
echo "    python -m http.server -d \"$OUTPUT_DIR\" 8000"
