/* Zoom menu of the figures opened in the lightbox (glightbox).

   A figure opens as large as the screen allows, and a bar at the bottom of
   the screen gives: zoom out, the current scale (100% being the size of the
   figure in the page source), zoom in, actual size and fit to the screen.
   The wheel zooms around the pointer, a drag moves a figure larger than the
   screen, a double click switches between fit and twice the fit, and the
   keys +, - and 0 do as the buttons.  The figure is zoomed by a CSS
   transform, so the SVG stays sharp. */

(function () {
  "use strict";

  var STEP = 1.25, MIN = 0.25, MAX = 16;

  var css = document.createElement("style");
  css.textContent =
    ".figure-zoom-bar{position:fixed;left:50%;bottom:1.2rem;" +
    "transform:translateX(-50%);z-index:1000000;display:flex;gap:.25rem;" +
    "align-items:center;padding:.3rem .5rem;border-radius:.4rem;" +
    "background:rgba(30,33,41,.85);color:#e8e8e8;font:600 .8rem/1 " +
    "var(--md-text-font-family,sans-serif);user-select:none}" +
    ".figure-zoom-bar button{min-width:2rem;height:2rem;border:0;" +
    "border-radius:.3rem;background:transparent;color:inherit;" +
    "font:inherit;font-size:1rem;cursor:pointer}" +
    ".figure-zoom-bar button:hover{background:rgba(255,255,255,.15)}" +
    ".figure-zoom-bar span{min-width:3.2rem;text-align:center}";
  document.head.appendChild(css);

  var bar = null, label = null;
  /* scale: of the transform; base: the one that fits the screen; (tx, ty):
     the shift of the transform, (ax, ay) the one on the screen now */
  var img = null, scale = 1, base = 1, tx = 0, ty = 0, ax = 0, ay = 0;

  function current() {
    return document.querySelector(
      ".glightbox-container .gslide.current .gslide-image img");
  }

  /* the scale of the actual size, one pixel of the figure on one of the
     screen */
  function natural() {
    return img.naturalWidth && img.offsetWidth ?
      img.naturalWidth / img.offsetWidth : base;
  }

  /* a figure larger than the screen covers it, edge to edge, and one
     smaller stays in the centre */
  function clamp() {
    var r = img.getBoundingClientRect();
    var ox = r.left + r.width / 2 - ax, oy = r.top + r.height / 2 - ay;
    var w = img.offsetWidth * scale, h = img.offsetHeight * scale;
    var vw = window.innerWidth, vh = window.innerHeight;
    if (w <= vw) tx = vw / 2 - ox;
    else tx = Math.min(w / 2 - ox, Math.max(vw - w / 2 - ox, tx));
    if (h <= vh) ty = vh / 2 - oy;
    else ty = Math.min(h / 2 - oy, Math.max(vh - h / 2 - oy, ty));
  }

  function apply() {
    if (!img) return;
    clamp();
    ax = tx;
    ay = ty;
    img.style.transform =
      "translate(" + tx + "px," + ty + "px) scale(" + scale + ")";
    img.style.cursor = scale > base * 1.001 ? "grab" : "";
    if (label && img.naturalWidth)
      label.textContent = Math.round(
        scale / natural() * 100) + "%";
  }

  /* zoom to s, keeping the point (cx, cy) of the screen where it is */
  function zoomTo(s, cx, cy) {
    if (!img) return;
    var a = natural();
    s = Math.min(Math.max(base, a) * MAX,
                 Math.max(Math.min(base, a) * MIN, s));
    var r = img.getBoundingClientRect();
    if (cx === undefined) {
      cx = r.left + r.width / 2;
      cy = r.top + r.height / 2;
    }
    /* centre of the untransformed image */
    var ox = r.left + r.width / 2 - ax, oy = r.top + r.height / 2 - ay;
    var k = s / scale;
    tx = cx - ox - (cx - ox - tx) * k;
    ty = cy - oy - (cy - oy - ty) * k;
    scale = s;
    apply();
  }

  function fit() {
    if (!img || !img.offsetWidth) return;
    base = Math.min(0.94 * window.innerWidth / img.offsetWidth,
                    0.82 * window.innerHeight / img.offsetHeight);
    scale = base;
    apply();
  }

  function actual() {
    if (!img || !img.offsetWidth) return;
    zoomTo(natural());
  }

  function button(text, title, act) {
    var b = document.createElement("button");
    b.type = "button";
    b.textContent = text;
    b.title = title;
    b.setAttribute("aria-label", title);
    b.addEventListener("click", function (e) {
      e.stopPropagation();
      act();
    });
    return b;
  }

  function makeBar(box) {
    bar = document.createElement("div");
    bar.className = "figure-zoom-bar";
    label = document.createElement("span");
    bar.appendChild(button("−", "Zoom out",
                           function () { zoomTo(scale / STEP); }));
    bar.appendChild(label);
    bar.appendChild(button("+", "Zoom in",
                           function () { zoomTo(scale * STEP); }));
    bar.appendChild(button("1:1", "Actual size", actual));
    bar.appendChild(button("⤢", "Fit to the screen", fit));
    bar.addEventListener("click", function (e) { e.stopPropagation(); });
    box.appendChild(bar);
  }

  function attach() {
    var box = document.querySelector(".glightbox-container");
    if (!box) { bar = null; img = null; return; }
    if (!bar || !box.contains(bar)) makeBar(box);
    var now = current();
    if (now !== img) {
      if (img) img.style.transform = "";
      img = now;
      ax = 0;
      ay = 0;
      if (img && !img.complete) img.addEventListener("load", fit);
      fit();
    }
  }

  new MutationObserver(attach).observe(document.body, {
    childList: true, subtree: true, attributes: true,
    attributeFilter: ["class"]
  });

  document.addEventListener("wheel", function (e) {
    if (!img || !e.target.closest(".glightbox-container .gslide-image"))
      return;
    e.preventDefault();
    zoomTo(scale * (e.deltaY < 0 ? STEP : 1 / STEP), e.clientX, e.clientY);
  }, { passive: false });

  document.addEventListener("dblclick", function (e) {
    if (!img || e.target !== img) return;
    e.preventDefault();
    if (scale <= base * 1.001) zoomTo(2 * base, e.clientX, e.clientY);
    else fit();
  });

  var drag = null;
  document.addEventListener("pointerdown", function (e) {
    if (!img || e.target !== img || scale <= base * 1.001) return;
    e.preventDefault();
    e.stopPropagation();
    drag = { x: e.clientX - tx, y: e.clientY - ty };
    img.style.cursor = "grabbing";
  }, true);
  document.addEventListener("pointermove", function (e) {
    if (!drag) return;
    tx = e.clientX - drag.x;
    ty = e.clientY - drag.y;
    apply();
  });
  document.addEventListener("pointerup", function () {
    if (!drag) return;
    drag = null;
    apply();
  });
  /* a drag must not close the lightbox, nor move to the next slide */
  document.addEventListener("click", function (e) {
    if (img && e.target === img && scale > base * 1.001)
      e.stopPropagation();
  }, true);

  window.addEventListener("resize", function () { if (img) fit(); });

  document.addEventListener("keydown", function (e) {
    if (!img || !document.querySelector(".glightbox-container")) return;
    if (e.key === "+" || e.key === "=") zoomTo(scale * STEP);
    else if (e.key === "-") zoomTo(scale / STEP);
    else if (e.key === "0") fit();
  });
})();
