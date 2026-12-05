#!/usr/bin/env python3
"""Runs the notebooks of the JupyterLite site in a headless Chromium.

It serves the site built by build.sh (lite/_output, or the directory given
by --site), loads Pyodide in the browser, installs the WebAssembly wheel of
pbefs bundled in the site and executes the code cells of each notebook,
the installation cell included (piplite is replaced by micropip).

With --lab NAME [NAME ...] it also opens those notebooks in the JupyterLite
application, runs all their cells in its kernel, checks that no cell fails
and that the players respond to Step and Play, that the widgets of
three.js are drawn, and saves a screenshot of each player in
lite/_screenshots; with --gif it also steps the players frame by frame
and writes an animated GIF of each one that plays once and holds its last
frame (Pillow needed), checking in Chromium that it stops
there. It also checks that Play stops on the last frame of each player.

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
# the durations in ms of the first frame, of the others and of the last of
# the GIFs of a notebook with a pace of its own (a plan or a change per
# frame, a tree drawn a few nodes per frame, or a long summary to read)
TIMING = {
    "hda-distributions": (3000, 110, 8000),
    "search-fog": (2500, 600, 6000),
    "search-traffic": (2500, 1100, 7000),
    "search-knapsack": (2500, 220, 7000),
    "search-hanoi": (2500, 700, 9000),
    "search-rubik": (3000, 300, 9000),
}
# the notebooks with a widget drawn by three.js through anywidget
THREE = {"search-rubik"}
# the SVG of a frame at the width of its viewBox, which the notebook would
# fit to its column, so that all the GIFs have the scale of their views
NATIVE = """(svg) => { svg.style.maxWidth = "none";
    svg.style.width = svg.viewBox.baseVal.width + "px"; }"""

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


async def readout(player):
    return int(await player.locator(".widget-readout").first.inner_text())


async def record_gif(page, player, path, timing, settle):
    """Steps the player from the first frame to the last and writes a GIF
    that plays once (no loop extension), timing( n ) being the durations
    in milliseconds of the first frame, of the others and of the last for
    n frames."""
    from PIL import Image

    await player.get_by_role("button", name="Reset").click()
    await page.wait_for_timeout(800)
    view = player.locator(".widget-html svg").last
    images, shown = [], -1
    while True:
        await page.wait_for_timeout(settle)
        await view.evaluate(NATIVE)
        png = await view.screenshot()
        images.append(Image.open(io.BytesIO(png)).convert("RGB"))
        now = await readout(player)
        if now == shown:
            images.pop()
            break
        shown = now
        await player.get_by_role("button", name="Step").click()
    # one palette for all the frames, from 8 of them spread over the run,
    # so that the frames differ only where the picture changes
    picks = [images[k * (len(images) - 1) // 7] for k in range(8)]
    h = images[0].height
    strip = Image.new("RGB", (images[0].width, len(picks) * h))
    for k, im in enumerate(picks):
        strip.paste(im, (0, k * h))
    ref = strip.quantize(colors=128, method=Image.Quantize.MEDIANCUT)
    quant = [
        im.quantize(palette=ref, dither=Image.Dither.NONE) for im in images
    ]
    first, mid, last = timing(len(images))
    durations = [first] + [mid] * (len(quant) - 2) + [last]
    quant[0].save(
        path,
        save_all=True,
        append_images=quant[1:],
        duration=durations[: len(quant)],
        optimize=True,
    )
    return images[-1], sum(durations[: len(quant)]), len(images)


async def check_gif_once(browser, path, last, total):
    """Problems if the GIF has a loop extension, if its last frame is not
    as large as its first (the canvas), or if in Chromium it does not
    stop on its last frame."""
    import base64

    from PIL import Image, ImageChops

    problems = []
    with Image.open(path) as im:
        if "loop" in im.info:
            problems.append(f"{path.name}: loop extension {im.info['loop']}")
        if im.size != last.size:
            problems.append(f"{path.name}: last frame {last.size} on a "
                            f"canvas {im.size}")
    page = await browser.new_page(
        viewport={"width": last.width + 40, "height": last.height + 40}
    )
    data = base64.b64encode(path.read_bytes()).decode()
    await page.set_content(
        f'<body style="margin:0"><img id="g" src="data:image/gif;base64,'
        f'{data}"></body>'
    )
    await page.wait_for_timeout(total + 1500)
    a = await page.locator("#g").screenshot()
    await page.wait_for_timeout(2500)
    b = await page.locator("#g").screenshot()
    await page.close()
    a = Image.open(io.BytesIO(a)).convert("RGB")
    b = Image.open(io.BytesIO(b)).convert("RGB")
    if ImageChops.difference(a, b).getbbox():
        problems.append(f"{path.name}: still changing after {total} ms")
    diff = ImageChops.difference(a.resize(last.size), last)
    if max(diff.convert("L").getextrema()) > 96:
        problems.append(f"{path.name}: does not stop on its last frame")
    return problems


async def check_play_stops(page, player, seconds):
    """Problems if Play from the first frame does not stop on the last."""
    await player.get_by_role("button", name="Reset").click()
    await page.wait_for_timeout(500)
    await player.get_by_role("button", name="Play").click()
    await page.wait_for_timeout(int(1000 * seconds) + 2000)
    end = await readout(player)
    await player.get_by_role("button", name="Step").click()
    await page.wait_for_timeout(500)
    after = await readout(player)
    label = await player.locator(".widget-toggle-button").first.inner_text()
    if end != after or "Play" not in label:
        return [f"Play did not stop on the last frame ({end}, {after}, "
                f"{label.strip()!r})"]
    return []


async def check_lab(browser, name, gif, timeout):
    """Problems of the notebook name in the JupyterLite application; one
    that fails or times out is a problem, with the console, the failed
    requests and a screenshot of its page in lite/_screenshots."""
    SHOTS.mkdir(exist_ok=True)
    # wide enough that the column of the notebook holds a frame of 960 px
    page = await browser.new_page(viewport={"width": 1600, "height": 1000})
    log = []
    page.on("pageerror", lambda e: log.append(f"pageerror: {e}"))
    page.on("console", lambda m: log.append(f"{m.type}: {m.text}"))
    page.on("requestfailed", lambda r: log.append(
        f"request failed: {r.url} {r.failure}"))
    try:
        return await run_lab(page, name, gif, timeout)
    except Exception as e:
        try:
            await page.screenshot(path=str(SHOTS / f"{name}-failed.png"))
        except Exception:
            pass
        try:
            log += await page.evaluate(
                """() => [...document.querySelectorAll('.jp-CodeCell')].map((c, i) =>
                    `cell ${i} ${c.querySelector('.jp-InputArea-prompt').textContent}: `
                    + (c.querySelector('.jp-OutputArea') || {innerText: ''})
                        .innerText.slice(-300))"""
            )
        except Exception:
            pass
        (SHOTS / f"{name}-console.log").write_text("\n".join(log) + "\n")
        errors = [l for l in log if not l.startswith(("log:", "debug:"))]
        return [f"{type(e).__name__}: {str(e).splitlines()[0]}"] + [
            l[:300] for l in errors[-8:]
        ]
    finally:
        await page.close()


async def run_lab(page, name, gif, timeout):
    problems = []
    await page.goto(
        f"http://127.0.0.1:{PORT}/lab/index.html?path={name}.ipynb"
    )
    await page.wait_for_selector(".jp-Notebook .jp-CodeCell", timeout=180000)
    await page.wait_for_timeout(4000)
    await page.locator(".lm-MenuBar-itemLabel", has_text="Run").first.click()
    await page.locator(
        ".lm-Menu-itemLabel", has_text="Run All Cells"
    ).first.click()
    # all the cells run, or one failed (Run All stops there)
    await page.wait_for_function(
        """() => { const p = [...document.querySelectorAll('.jp-CodeCell .jp-InputArea-prompt')];
                   const o = [...document.querySelectorAll('.jp-OutputArea-output')];
                   return (p.length > 0 && p.every(e => /\\[\\d+\\]/.test(e.textContent)))
                          || o.some(e => /Traceback|\\w+Error:/.test(e.innerText)); }""",
        timeout=1000 * timeout,
        polling=1000,
    )
    await page.wait_for_timeout(3000)
    errors = await page.evaluate(
        """() => [...document.querySelectorAll('.jp-OutputArea-output')].map(e => e.innerText)
                 .filter(t => /Traceback|Error displaying widget|\\w+Error:/.test(t))"""
    )
    problems += [f"cell output: {e.strip()[-300:]}" for e in errors]

    canvases = page.locator(".jp-OutputArea-output canvas")
    if name in THREE:
        if not await canvases.count():
            problems.append("no canvas of three.js in the outputs")
        else:
            await canvases.first.scroll_into_view_if_needed()
            await page.wait_for_timeout(3000)
            await canvases.first.screenshot(
                path=str(SHOTS / f"{name}-three.png")
            )
    players = page.locator(".pbefs-player")
    for i in range(await players.count()):
        player = players.nth(i)
        await player.scroll_into_view_if_needed()
        await player.get_by_role("button", name="Step").click()
        await page.wait_for_timeout(1500)
        stepped = int(
            await player.locator(".widget-readout").first.inner_text()
        )
        await player.get_by_role("button", name="Play").click()
        await page.wait_for_timeout(4000)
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
            # a short player (a path): 1 s per frame; a long one (a race):
            # 3 s on the start, then 110 ms per frame; both hold their last
            gif_file = SHOTS / f"{name}-player-{i}.gif"
            last, total, frames = await record_gif(
                page,
                player,
                gif_file,
                lambda n: TIMING.get(name) or (
                    (2000, 1000, 4000) if n <= 40 else (3000, 110, 6000)
                ),
                400,
            )
            problems += await check_gif_once(page.context.browser, gif_file,
                                             last, total)
            print(f"  {gif_file.name}: {gif_file.stat().st_size} bytes, "
                  f"{frames} frames, {total / 1000:.1f} s")
            speed = float(
                await player.locator(".widget-readout").nth(1).inner_text()
            )
            problems += await check_play_stops(page, player,
                                               frames / speed + 1)
    figures = page.locator(".jp-OutputArea-output img")
    for i in range(await figures.count()):
        await figures.nth(i).screenshot(
            path=str(SHOTS / f"{name}-figure-{i}.png")
        )
    await page.screenshot(path=str(SHOTS / f"{name}-page.png"), full_page=True)
    return problems


async def main(site, lab, gif, timeout):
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
        # the recorded runs of the notebooks, beside them as in the site
        traces = {
            t.name: t.read_text() for t in (CONTENT / "traces").glob("*")
        }
        await page.evaluate(
            """(traces) => {
                const dir = pyodide.FS.cwd() + "/traces";
                pyodide.FS.mkdirTree(dir);
                for (const [name, text] of Object.entries(traces))
                    pyodide.FS.writeFile(dir + "/" + name, text);
            }""",
            traces,
        )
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
            problems = await check_lab(browser, name, gif, timeout)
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
    parser.add_argument("--timeout", type=int, default=900, metavar="S",
                        help="seconds for all the cells of a notebook")
    a = parser.parse_args()
    asyncio.run(main(a.site, a.lab, a.gif, a.timeout))
