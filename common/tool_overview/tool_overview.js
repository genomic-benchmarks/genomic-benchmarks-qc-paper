/* Layout helpers and self-audit for the tool-overview figure.
 *
 * Connectors are drawn after layout, from the measured boxes of the elements
 * they join, so moving a box moves its arrows with it, and the canvas and the
 * printed page are sized to the content's own depth rather than to a guess.
 *
 * audit() measures the laid-out page the way audit_style.save_figure measures a
 * matplotlib figure: the printed size of every piece of text, text printed over
 * text, and text or a drawn box outside the canvas. It only measures;
 * draw_tool_overview.py reads the result back and holds it to audit_style's
 * limits.
 */

const PX_PER_MM = 96 / 25.4;
// audit_style.INK_INSET_ACROSS and COLLISION_TOLERANCE_MM: a font box is taller
// than its glyphs, so boxes are inset across the baseline before they are compared
const INK_INSET_ACROSS = 0.13;
const COLLISION_TOLERANCE_MM = 0.1;

function box(el, frame) {
  const r = el.getBoundingClientRect();
  const f = frame.getBoundingClientRect();
  return { l: r.left - f.left, r: r.right - f.left, t: r.top - f.top, b: r.bottom - f.top,
           cx: (r.left + r.right) / 2 - f.left, cy: (r.top + r.bottom) / 2 - f.top };
}

function svgLayer(frame) {
  let svg = frame.querySelector("svg.wires");
  if (!svg) {
    svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
    svg.setAttribute("class", "wires");
    frame.appendChild(svg);
  }
  svg.setAttribute("width", frame.clientWidth);
  svg.setAttribute("height", frame.clientHeight);
  if (!svg.querySelector("marker")) {
    svg.innerHTML = `<defs><marker id="head" viewBox="0 0 10 10" refX="9" refY="5"
      markerWidth="7" markerHeight="7" markerUnits="userSpaceOnUse" orient="auto">
      <path d="M0,1 L10,5 L0,9 z" fill="#52514e"/></marker></defs>`;
  }
  return svg;
}

/* An arrow through `points`, [[x, y], ...] in px relative to the frame. */
function path(frame, points) {
  const svg = svgLayer(frame);
  const p = document.createElementNS("http://www.w3.org/2000/svg", "path");
  p.setAttribute("d", points.map((q, i) => (i ? "L" : "M") + q[0] + "," + q[1]).join(" "));
  p.setAttribute("fill", "none");
  p.setAttribute("stroke", "#52514e");
  p.setAttribute("stroke-width", 0.3 * PX_PER_MM);
  p.setAttribute("marker-end", "url(#head)");
  svg.appendChild(p);
  return p;
}

/* Size the canvas and the printed page to the content's own depth. */
function fitPage(frame, bottomPx, padMm = 0.6) {
  const h = bottomPx / PX_PER_MM + padMm;
  frame.style.height = h + "mm";
  const style = document.createElement("style");
  style.textContent = `@page { size: 183mm ${h.toFixed(2)}mm; margin: 0; }`;
  document.head.appendChild(style);
  const svg = frame.querySelector("svg.wires");
  if (svg) svg.setAttribute("height", frame.clientHeight);
  return h;
}

/* Lowest drawn edge of everything inside the frame, in px. */
function contentBottom(frame) {
  let bottom = 0;
  for (const el of frame.querySelectorAll("*")) {
    if (el.closest("svg.wires")) continue;
    const r = box(el, frame);
    if (r.b > bottom && r.b - r.t > 0) bottom = r.b;
  }
  return bottom;
}

function audit(frame) {
  const report = { sizes: [], overlaps: [], outside: [], boxes: [] };
  const f = frame.getBoundingClientRect();
  const items = [];
  const walker = document.createTreeWalker(frame, NodeFilter.SHOW_TEXT);
  let node;
  while ((node = walker.nextNode())) {
    const label = node.textContent.trim().slice(0, 30);
    if (!label) continue;
    const el = node.parentElement;
    const style = getComputedStyle(el);
    if (style.visibility === "hidden" || style.display === "none") continue;
    // SVG text is set in user units and scaled by the viewBox, so its computed
    // size is not its printed size: carry it through the element's own transform
    let pt = parseFloat(style.fontSize) * 0.75;
    let rects;
    if (el instanceof SVGGraphicsElement) {
      const m = el.getScreenCTM();
      pt *= Math.sqrt(Math.abs(m.a * m.d - m.b * m.c));
      rects = [el.getBoundingClientRect()];
    } else {
      const range = document.createRange();
      range.selectNodeContents(node);
      rects = Array.from(range.getClientRects());
    }
    report.sizes.push([label, +pt.toFixed(2)]);
    const inset = INK_INSET_ACROSS * pt / 0.75;
    for (const r of rects) {
      if (r.width < 0.5 || r.height < 0.5) continue;
      items.push({ label, node, l: r.left, r: r.right, t: r.top + inset, b: r.bottom - inset });
      const tol = 0.3 * PX_PER_MM;
      if (r.left < f.left - tol || r.right > f.right + tol ||
          r.top < f.top - tol || r.bottom > f.bottom + tol) {
        report.outside.push(label);
      }
    }
  }
  // Every drawn box too - a border or a fill - since the frame clips what runs
  // past it, and a tile cut at the page edge has no text there to report it.
  for (const el of frame.querySelectorAll("*")) {
    if (el.closest("svg")) continue;
    const style = getComputedStyle(el);
    if (!(parseFloat(style.borderRightWidth) > 0 || style.backgroundColor !== "rgba(0, 0, 0, 0)")) continue;
    const r = el.getBoundingClientRect(), tol = 0.05 * PX_PER_MM;
    if (r.left < f.left - tol || r.right > f.right + tol || r.bottom > f.bottom + tol) {
      report.boxes.push((el.id || el.className || el.tagName) + " " +
                        ((r.right - f.right) / PX_PER_MM).toFixed(2) + " mm");
    }
  }
  const tol = COLLISION_TOLERANCE_MM * PX_PER_MM;
  for (let i = 0; i < items.length; i++) {
    for (let j = i + 1; j < items.length; j++) {
      const a = items[i], b = items[j];
      if (a.node === b.node) continue;
      const dx = Math.min(a.r, b.r) - Math.max(a.l, b.l);
      const dy = Math.min(a.b, b.b) - Math.max(a.t, b.t);
      if (dx > tol && dy > tol) {
        report.overlaps.push([a.label, b.label, +(Math.min(dx, dy) / PX_PER_MM).toFixed(2)]);
      }
    }
  }
  report.widthMm = +(f.width / PX_PER_MM).toFixed(2);
  report.heightMm = +(f.height / PX_PER_MM).toFixed(2);
  report.scrollMm = +(frame.scrollHeight / PX_PER_MM).toFixed(2);
  let out = document.getElementById("audit");
  if (!out) { out = document.createElement("pre"); out.id = "audit"; document.body.appendChild(out); }
  out.textContent = JSON.stringify(report);
}
