// Show the caption of each figure of the manual under it: a figure is an
// image with an id fig-N-M whose alt text is its caption ("Figure N.M.
// ..."), which Pandoc prints under the image in the PDF; here the image
// is wrapped in a <figure> with that text as its <figcaption>, whose
// mathematics KaTeX renders. The image is that of the light scheme,
// followed by the one of the dark scheme [see hooks.py], each in the link
// of the lightbox: both go in the figure, which takes the id, so that a
// link #fig-N-M reaches it on both schemes.
document$.subscribe(() => {
  document.querySelectorAll('img[id^="fig-"]').forEach((img) => {
    if (img.closest('figure')) return;
    const figure = document.createElement('figure');
    figure.id = img.id;
    img.removeAttribute('id');
    const caption = document.createElement('figcaption');
    caption.textContent = img.getAttribute('alt') || '';
    const box = img.closest('a.glightbox') || img;
    const dark = box.nextElementSibling;
    box.replaceWith(figure);
    figure.appendChild(box);
    if (dark && (dark.matches('img[src$="#only-dark"]') ||
                 dark.querySelector('img[src$="#only-dark"]'))) {
      figure.appendChild(dark);
    }
    figure.appendChild(caption);
    // the caption is added after katex-init.js has rendered the page
    renderMathInElement(caption, {
      delimiters: [
        { left: "$", right: "$", display: false },
        { left: "\\(", right: "\\)", display: false }
      ],
      throwOnError: false
    });
  });
  // the page was opened at a figure, whose id was on a hidden image
  const target = location.hash && document.getElementById(
    decodeURIComponent(location.hash.slice(1)));
  if (target && target.tagName === 'FIGURE') target.scrollIntoView();
});
