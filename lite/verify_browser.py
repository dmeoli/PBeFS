#!/usr/bin/env python3
"""Runs the notebooks of the JupyterLite site in a headless Chromium.

It serves the site built by build.sh (lite/_output, or the directory given
by --site), loads Pyodide in the browser, installs the WebAssembly wheel of
pbefs bundled in the site and executes the code cells of each notebook,
the installation cell included (piplite is replaced by micropip).

With --lab NAME [NAME ...] it also opens those notebooks in the JupyterLite
application, runs all their cells in its kernel, checks that no cell fails
and that the players respond to Step and Play, and saves a screenshot of
each player in lite/_screenshots; with --gif it also steps the players
frame by frame and writes an animated GIF of each one (Pillow needed).

Setup:
    pip install playwright nbformat pillow
    python -m playwright install chromium

Usage:
    cd lite && ./build.sh && python verify_browser.py --lab search-8puzzle --gif
"""

import argparse
import asyncio
import functools
import glob
import http.server
import io
import os
import pathlib
import threading

import nbformat
from playwright.async_api import async_playwright

HERE = pathlib.Path(__file__).resolve().parent
CONTENT = HERE.parent / "notebooks"
SHOTS = HERE / "_screenshots"
PORT = 8766
PYODIDE = "https://cdn.jsdelivr.net/pyodide/v314.0.6/full/pyodide.js"

HTML = """<!doctype html><html><head><meta charset="utf-8">
<script src="{pyodide}"></script></head><body><script>
window.pyReady = false; window.bootErr = ""; window.OUT = [];
async function boot() {{
  try {{
    window.pyodide = await loadPyodide();
    pyodide.setStdout({{batched: (s) => window.OUT.push(s + "\\n")}});
    pyodide.setStderr({{batched: (s) => window.OUT.push(s + "\\n")}});
    await pyodide.loadPackage(["micropip", "numpy", "matplotlib", "ipython"]);
    for (const w of {wheels}) {{
      const r = await fetch("pypi/" + w);
      if (!r.ok) throw new Error(w + ": HTTP " + r.status);
      pyodide.FS.writeFile("/tmp/" + w, new Uint8Array(await r.arrayBuffer()));
    }}
    await pyodide.runPythonAsync(`
import micropip, sys, types
for w in {wheels}:
    await micropip.install("emfs:/tmp/" + w, deps=False)
_pip = types.ModuleType("piplite")
async def _install(pkgs, **kw):
    pass
_pip.install = _install
sys.modules["piplite"] = _pip
import IPython
`);
    window.pyReady = true;
  }} catch (e) {{ window.bootErr = e.toString(); }}
}}
boot();
</script></body></html>"""


def serve(directory):
    handler = functools.partial(
        http.server.SimpleHTTPRequestHandler, directory=str(directory)
    )
    handler.log_message = lambda *a: None
    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", PORT), handler)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    return httpd


async def run_cell(page, code):
    return await page.evaluate(
        """async (code) => {
            window.OUT = [];
            try {
                const c = pyodide.pyimport("IPython.core.inputtransformer2")
                    .TransformerManager().transform_cell(code);
                await pyodide.runPythonAsync(c, {globals: window.__ns});
                return {ok: true, out: window.OUT.join('')};
            } catch (e) {
                return {ok: false, out: window.OUT.join('') + '\\n' + e.toString()};
            }
        }""",
        code,
    )


async def record_gif(page, player, path, frames, delay):
    """Steps the player frame by frame from the start and writes a GIF."""
    from PIL import Image

    await player.get_by_role("button", name="Reset").click()
    await page.wait_for_timeout(800)
    images = []
    for _ in range(frames):
        png = await player.locator(".widget-html").last.screenshot()
        images.append(Image.open(io.BytesIO(png)).convert("RGB"))
        await player.get_by_role("button", name="Step").click()
        await page.wait_for_timeout(350)
    quant = [
        im.quantize(colors=64, method=Image.Quantize.MEDIANCUT)
        for im in images
    ]
    quant[0].save(
        path,
        save_all=True,
        append_images=quant[1:],
        duration=delay,
        loop=0,
        optimize=True,
    )


async def check_lab(browser, name, gif):
    problems = []
    page = await browser.new_page(viewport={"width": 1280, "height": 1000})
    page.on("pageerror", lambda e: print("PAGEERROR:", e))
    await page.goto(
        f"http://127.0.0.1:{PORT}/lab/index.html?path={name}.ipynb"
    )
    await page.wait_for_selector(".jp-Notebook .jp-CodeCell", timeout=180000)
    await page.wait_for_timeout(4000)
    await page.locator(".lm-MenuBar-itemLabel", has_text="Run").first.click()
    await page.locator(
        ".lm-Menu-itemLabel", has_text="Run All Cells"
    ).first.click()
    await page.wait_for_function(
        """() => { const p = [...document.querySelectorAll('.jp-CodeCell .jp-InputArea-prompt')];
                   return p.length > 0 && p.every(e => /\\[\\d+\\]/.test(e.textContent)); }""",
        timeout=900000,
        polling=1000,
    )
    await page.wait_for_timeout(3000)
    errors = await page.evaluate(
        """() => [...document.querySelectorAll('.jp-OutputArea-output')].map(e => e.innerText)
                 .filter(t => /Traceback|Error displaying widget|\\w+Error:/.test(t))"""
    )
    problems += [f"cell output: {e.strip()[-300:]}" for e in errors]

    SHOTS.mkdir(exist_ok=True)
    players = page.locator(".pbefs-player")
    if await players.count() == 0:
        problems.append("no player rendered")
    for i in range(await players.count()):
        player = players.nth(i)
        await player.scroll_into_view_if_needed()
        await player.get_by_role("button", name="Step").click()
        await page.wait_for_timeout(1500)
        stepped = int(
            await player.locator(".widget-readout").first.inner_text()
        )
        await player.get_by_role("button", name="Play").click()
        await page.wait_for_timeout(3000)
        await player.get_by_role("button", name="Pause").click()
        played = int(
            await player.locator(".widget-readout").first.inner_text()
        )
        if stepped != 1 or played < 3:
            problems.append(
                f"player {i}: Step went to {stepped}, Play reached {played}"
            )
        await player.screenshot(path=str(SHOTS / f"{name}-player-{i}.png"))
        if gif:
            await record_gif(
                page,
                player,
                SHOTS / f"{name}-player-{i}.gif",
                frames=28 if i == 0 else 60,
                delay=350 if i == 0 else 160,
            )
    figures = page.locator(".jp-OutputArea-output img")
    for i in range(await figures.count()):
        await figures.nth(i).screenshot(
            path=str(SHOTS / f"{name}-figure-{i}.png")
        )
    await page.screenshot(path=str(SHOTS / f"{name}-page.png"), full_page=True)
    await page.close()
    return problems


async def main(site, lab, gif):
    site = pathlib.Path(site).resolve()
    wheels = [
        os.path.basename(w) for w in glob.glob(str(site / "pypi" / "*.whl"))
    ]
    if not any(w.startswith("pbefs-") for w in wheels):
        raise SystemExit(
            f"no pbefs wheel in {site}/pypi: run ./build.sh first"
        )
    (site / "verify.html").write_text(
        HTML.format(pyodide=PYODIDE, wheels=wheels)
    )
    serve(site)
    results = {}
    async with async_playwright() as p:
        browser = await p.chromium.launch()
        page = await browser.new_page()
        page.on("pageerror", lambda e: print("PAGEERROR:", e))
        await page.goto(f"http://127.0.0.1:{PORT}/verify.html")
        try:
            await page.wait_for_function(
                "window.pyReady === true", timeout=300000
            )
        except Exception:
            raise SystemExit(
                "boot failed: " + await page.evaluate("() => window.bootErr")
            )
        print("Pyodide booted, wheels installed:", ", ".join(sorted(wheels)))
        for nbfile in sorted(CONTENT.glob("*.ipynb")):
            await page.evaluate(
                "() => { if (window.__ns) window.__ns.destroy();"
                " window.__ns = pyodide.globals.get('dict')(); }"
            )
            nb = nbformat.read(str(nbfile), as_version=4)
            ok, out = True, ""
            for cell in nb.cells:
                if cell.cell_type != "code":
                    continue
                r = await run_cell(page, cell.source)
                out += r["out"]
                if not r["ok"]:
                    ok = False
                    break
            results[nbfile.stem] = ok
            print(f"  {'PASS' if ok else 'FAIL'}  {nbfile.stem} in Pyodide")
            if not ok:
                print(
                    "\n".join(
                        "        " + l for l in out.strip().splitlines()[-12:]
                    )
                )
        for name in lab:
            problems = await check_lab(browser, name, gif)
            results[f"{name} (JupyterLite)"] = not problems
            print(
                f"  {'PASS' if not problems else 'FAIL'}  {name} in the JupyterLite app"
            )
            for problem in problems:
                print("        " + problem)
        await browser.close()
    passed = sum(results.values())
    print(f"\n{passed}/{len(results)} notebook runs succeeded in the browser")
    raise SystemExit(0 if passed == len(results) else 1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--site", default=str(HERE / "_output"))
    parser.add_argument("--lab", nargs="+", default=[], metavar="NAME")
    parser.add_argument("--gif", action="store_true")
    a = parser.parse_args()
    asyncio.run(main(a.site, a.lab, a.gif))
