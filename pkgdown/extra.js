// Only change neutral paper and ink. Work at the PNG's original resolution,
// before the browser blends antialiased labels and densely spaced points.
function darkFigure(image) {
  const canvas = document.createElement("canvas");
  const w = image.naturalWidth;
  const h = image.naturalHeight;
  canvas.width = w;
  canvas.height = h;
  const ctx = canvas.getContext("2d", {willReadFrequently: true});
  ctx.drawImage(image, 0, 0);
  const frame = ctx.getImageData(0, 0, w, h);
  const pixels = frame.data;
  // Visit neutral pixels connected to the outside edge. Colored marks and
  // enclosed regions (including white heatmap cells) are never traversed.
  const queue = new Uint32Array(w * h);
  let tail = 0;
  function visit(pos) {
    const i = pos * 4;
    const v = pixels[i];
    if (pixels[i + 1] !== v || pixels[i + 2] !== v) return;
    // Tinting also marks this pixel as visited, even when alpha is zero.
    pixels[i] = 232 - 0.78 * v;
    pixels[i + 1] = 237 - 0.78 * v;
    pixels[i + 2] = 242 - 0.78 * v;
    queue[tail++] = pos;
  }
  for (let x = 0; x < w; x++) {
    visit(x);
    visit((h - 1) * w + x);
  }
  for (let y = 0; y < h; y++) {
    visit(y * w);
    visit(y * w + w - 1);
  }
  for (let head = 0; head < tail; head++) {
    const pos = queue[head];
    if (pos % w) visit(pos - 1);
    if (pos % w < w - 1) visit(pos + 1);
    if (pos >= w) visit(pos - w);
    if (pos < w * (h - 1)) visit(pos + w);
  }
  ctx.putImageData(frame, 0, 0);
  return canvas;
}

function setupArticleFigures(main) {
  if (!("IntersectionObserver" in window)) return;
  const figures = main.querySelectorAll("img.r-plt, img[src*='tutorial-figures/']");
  const root = document.documentElement;
  const observer = new IntersectionObserver(entries => {
    for (const {target, isIntersecting} of entries) {
      if (!isIntersecting || root.dataset.bsTheme !== "dark") continue;
      observer.unobserve(target);
      if (!target.complete) {
        target.addEventListener("load", () => observer.observe(target), {once: true});
        continue;
      }
      if (!target.naturalWidth || target.dataset.rendering) continue;
      target.dataset.rendering = "true";
      try {
        darkFigure(target).toBlob(blob => {
          if (!blob) return;
          target.style.setProperty("--dark-figure", 'url("' + URL.createObjectURL(blob) + '")');
          target.classList.add("dark-ready");
        });
      } catch (error) {
        // A cross-origin or restricted local image must stay legible as-is.
        if (error.name !== "SecurityError") console.warn(error);
      }
    }
  }, {rootMargin: "500px"});
  function update() {
    observer.disconnect();
    if (root.dataset.bsTheme !== "dark") return;
    for (const img of figures) {
      if (!img.dataset.rendering) observer.observe(img);
    }
  }
  new MutationObserver(update).observe(root, {attributeFilter: ["data-bs-theme"]});
  update();
}


// Keep the original tutorial readable without JavaScript and in search results.
document.addEventListener("DOMContentLoaded", () => {
  const main = document.querySelector(".template-article main");
  if (!main?.querySelector("img.r-plt, img[src*='tutorial-figures/']")) return;
  setupArticleFigures(main);
  if (new URLSearchParams(location.search).has("q")) return;

  function fold(nodes, title) {
    const details = document.createElement("details");
    const summary = document.createElement("summary");
    details.className = "article-fold";
    nodes[0].before(details);
    summary.append(title);
    details.append(summary, ...nodes.filter(node => node !== title));
  }

  // knitr can interleave commands and printed results in the same code block.
  // Keep all commands together so pkgdown's copy button only copies the source.
  for (const block of main.querySelectorAll("div.sourceCode")) {
    const code = block.querySelector("pre > code");
    if (!code) continue;
    const output = [];
    for (const line of code.querySelectorAll(":scope > span")) {
      if (!/^#>( |$)/.test(line.textContent)) continue;
      output.push(line.textContent.slice(2).replace(/^ /, ""));
      if (line.nextSibling?.nodeType === Node.TEXT_NODE && line.nextSibling.data.startsWith("\n")) {
        line.nextSibling.deleteData(0, 1);
      }
      line.remove();
    }
    if (output.length) {
      const result = document.createElement("pre");
      result.textContent = output.join("\n");
      block.after(result);
    }
  }

  // Retain analysis calls even when the plot appears in a later section.
  // A function passed to do.call() is followed by a comma, not a parenthesis.
  const analysis = /\b(?:Run[A-Z]\w*|Read[A-Z]\w*|\w*(?:Plot|Heatmap)\w*|NormalizeData|CellScoring|ggplot|srt_to_spe|spe_to_srt)\s*[(,]/;
  for (const section of main.querySelectorAll(".section")) {
    const heading = section.firstElementChild;
    if (!heading?.matches("h2,h3,h4") || section.closest("details") || heading.id === "official-example-datasets") continue;
    const source = [...section.querySelectorAll("div.sourceCode")];
    if (!section.querySelector("img, .section") && !source.some(block => analysis.test(block.textContent))) {
      fold([...section.children], heading);
    }
  }

  for (const node of main.querySelectorAll("div.sourceCode, pre:not(.sourceCode)")) {
    if (node.closest("details")) continue;
    const text = node.textContent.trim();
    if (node.matches("pre")) {
      if (text.length > 160 || text.split("\n").length > 3 || /Warning:/.test(text)) {
        fold([node], /Warning:/.test(text) ? "Output and warnings" : "Output");
      }
    } else if (!analysis.test(text) && text.split("\n").length > 14) {
      fold([node], "Supporting code");
    }
  }

  // Fold longer notes independently of the code and its output.
  for (const parent of [main, ...main.querySelectorAll(".section")]) {
    if (parent.closest("details") || parent.querySelector(":scope > #official-example-datasets")) continue;
    let group = [];
    function flush() {
      if (!group.length) return;
      const lines = group.map(node => node.textContent).join("\n").trim();
      if (lines.length > 175 || lines.split("\n").length > 5) {
        fold(group, "Notes");
      }
      group = [];
    }
    for (const node of [...parent.children]) {
      const caption = node.matches("p") && node.textContent.trim().length <= 145 &&
        node.previousElementSibling?.querySelector("img");
      const notice = node.matches("p") && /code.only|local preview|optional example|require the Python|install packages|may download|does not build/i.test(node.textContent);
      if (!caption && !notice && node.matches("p, ul, ol, table, blockquote") && !node.querySelector("img")) {
        group.push(node);
      } else {
        flush();
      }
    }
    flush();
  }

  const folds = main.querySelectorAll("details.article-fold");
  if (!folds.length) return;
  const expand = document.createElement("button");
  expand.type = "button";
  expand.className = "btn btn-link btn-sm p-0 ms-3";
  expand.textContent = "Expand all";
  expand.addEventListener("click", () => {
    const open = [...folds].some(item => !item.open);
    for (const item of folds) item.open = open;
  });
  main.addEventListener("toggle", () => {
    expand.textContent = [...folds].every(item => item.open) ? "Collapse all" : "Expand all";
  }, true);
  main.querySelector(".page-header").append(expand);

  function revealTarget() {
    const target = document.getElementById(decodeURIComponent(location.hash.slice(1)));
    const details = target?.closest("details");
    if (details) {
      details.open = true;
      target.scrollIntoView();
    }
  }
  revealTarget();
  window.addEventListener("hashchange", revealTarget);
});
