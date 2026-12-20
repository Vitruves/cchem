/* cchem site: the dot field (a letter C that scrolling rearranges into one dot
   per descriptor) and the benchmark figures. No dependencies.
   data/families.json and data/descriptor_field.json come from
   scripts/site_field_data.py, data/benchmark_data.json from
   benchmarks/qsar/plot_readme_benchmarks.py. */

const $ = (sel, root = document) => root.querySelector(sel);
const $$ = (sel, root = document) => [...root.querySelectorAll(sel)];
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const fmtInt = (n) => Math.round(n).toLocaleString("en-US");
const clamp01 = (v) => Math.min(1, Math.max(0, v));
const calm = window.matchMedia("(prefers-reduced-motion: reduce)").matches;

/* ---------------------------------------------------------------- copy --- */
$$("[data-copy]").forEach((btn) => {
  btn.addEventListener("click", async () => {
    try {
      await navigator.clipboard.writeText(btn.dataset.copy);
      const done = $(".cmd-done", btn);
      if (done) { done.textContent = "Copied"; setTimeout(() => (done.textContent = ""), 1400); }
    } catch (_) { /* clipboard unavailable: nothing to confirm */ }
  });
});

/* ----------------------------------------------------------- dot field --- */
/* One dot per descriptor. Each dot has a place in the letter C and a place in
   the grid; the scroll position of the stage moves it from one to the other.
   In the grid a lens decides how large and how bright each dot is. */

const C_SHAPE = { inner: 0.51, opening: (40 * Math.PI) / 180 };  // same proportions as the logo
const DOT = 0.34;                 // dot radius, as a share of the distance between dots
const SHADES = Array.from({ length: 33 }, (_, k) => {   // cyan to emerald
  const t = k / 32;
  return `rgb(${Math.round(34 + 18 * t)},211,${Math.round(238 - 85 * t)})`;
});

const field = {
  stage: $("#stage"), pin: $("#stage-pin"), canvas: $("#field-canvas"),
  hero: $("#hero-copy"), copy: $("#field-copy"), cSpace: $("#c-space"), space: $("#field-space"),
  live: !calm,              // scroll-driven; otherwise the grid is simply shown under the hero
  total: 0, families: [], familyOf: null, audit: null, auditSet: null, data: null,
  ux: null, uy: null, delay: null, step: 0,          // the C, in unit-circle coordinates
  scale: null, alpha: null, scaleTo: null, alphaTo: null,
  lens: "family", hoverFamily: -1, pinnedFamily: -1, molecule: 2, hover: -1,
  grid: null, intro: calm ? 1 : 0, raf: 0, tip: null,
};

/* n points on concentric arcs filling the stroke of a C, ordered from its top
   end round to its bottom end. */
function letterC(n) {
  const sweep = 2 * Math.PI - 2 * C_SHAPE.opening;
  let rings = 2, step, counts;
  for (;; rings++) {
    step = (1 - C_SHAPE.inner) / (rings - 1);
    counts = Array.from({ length: rings }, (_, k) => Math.floor((sweep * (C_SHAPE.inner + k * step)) / step) + 1);
    if (counts.reduce((a, b) => a + b, 0) >= n) break;
  }
  let extra = counts.reduce((a, b) => a + b, 0) - n;
  for (let k = rings - 1; extra > 0; k = (k + rings - 1) % rings) { counts[k]--; extra--; }
  const dots = [];
  counts.forEach((count, k) => {
    const r = C_SHAPE.inner + k * step;
    for (let j = 0; j < count; j++) {
      const a = C_SHAPE.opening + (sweep * j) / (count - 1);
      dots.push({ a, x: r * Math.cos(a), y: -r * Math.sin(a) });
    }
  });
  dots.sort((p, q) => p.a - q.a);
  return { dots, step };
}

function invalidate() {
  if (!field.raf) field.raf = requestAnimationFrame(drawField);
}

/* Where the grid sits: as many columns as make its cells square in the space. */
function gridIn(x, y, w, h) {
  const n = field.total;
  const cols = Math.max(12, Math.min(n, Math.round(Math.sqrt((n * w) / Math.max(h, 1)))));
  const rows = Math.ceil(n / cols);
  const pitch = Math.min(w / cols, h / rows);
  return { cols, rows, pitch, x: x + (w - cols * pitch) / 2, y: y + (h - rows * pitch) / 2 };
}

function drawField(now) {
  field.raf = 0;
  const { canvas, total } = field;
  if (!total) return;
  if (!field.live) {   // the canvas covers the grid's block only
    canvas.style.top = `${field.copy.offsetTop}px`;
    canvas.style.height = `${field.copy.offsetHeight}px`;
  }
  const box = canvas.getBoundingClientRect();
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const w = Math.round(box.width * dpr), h = Math.round(box.height * dpr);
  if (canvas.width !== w || canvas.height !== h) { canvas.width = w; canvas.height = h; }

  // Scroll position of the stage, from 0 (the C) to 1 (the grid).
  let progress = 1;
  if (field.live) {
    const stage = field.stage.getBoundingClientRect();
    progress = clamp01(-stage.top / Math.max(1, stage.height - window.innerHeight));
    const heroShown = 1 - clamp01(progress / 0.2), gridShown = clamp01((progress - 0.6) / 0.2);
    field.hero.style.opacity = heroShown;
    field.hero.style.visibility = heroShown > 0.01 ? "visible" : "hidden";
    field.copy.style.opacity = gridShown;
    field.copy.style.visibility = gridShown > 0.01 ? "visible" : "hidden";
  }
  const morph = clamp01((progress - 0.06) / 0.58);

  const cBox = field.cSpace.getBoundingClientRect(), sBox = field.space.getBoundingClientRect();
  const radius = 0.47 * Math.min(cBox.width, cBox.height);
  const cx = cBox.left - box.left + cBox.width / 2, cy = cBox.top - box.top + cBox.height / 2;
  const grid = field.grid = gridIn(sBox.left - box.left, sBox.top - box.top, sBox.width, sBox.height);
  const rC = Math.max(0.7, radius * field.step * DOT), rG = grid.pitch * DOT;

  // Lens changes ease in over a few frames.
  let settling = false;
  if (field.intro < 1) {
    field.introStart ??= now;
    field.intro = clamp01((now - field.introStart) / 1100);
    settling = true;
  }

  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, box.width, box.height);
  const spread = 0.6, tau = 2 * Math.PI;
  for (let i = 0; i < total; i++) {
    const ds = field.scaleTo[i] - field.scale[i], da = field.alphaTo[i] - field.alpha[i];
    if (calm || (Math.abs(ds) < 0.004 && Math.abs(da) < 0.004)) { field.scale[i] = field.scaleTo[i]; field.alpha[i] = field.alphaTo[i]; }
    else { field.scale[i] += ds * 0.2; field.alpha[i] += da * 0.2; settling = true; }

    let t = clamp01(morph * (1 + spread) - field.delay[i] * spread);
    t = t * t * (3 - 2 * t);
    const col = i % grid.cols, row = (i - col) / grid.cols;
    const x0 = cx + radius * field.ux[i], y0 = cy + radius * field.uy[i];
    const x1 = grid.x + (col + 0.5) * grid.pitch, y1 = grid.y + (row + 0.5) * grid.pitch;
    const shade = (0.5 + 0.5 * field.uy[i]) * (1 - t) + (col / (grid.cols - 1)) * t;
    let alpha = 1 + (field.alpha[i] - 1) * t;
    if (field.intro < 1) alpha *= clamp01((field.intro * 1.2 - i / total) / 0.2);
    if (alpha < 0.01) continue;
    ctx.globalAlpha = alpha;
    ctx.fillStyle = SHADES[Math.round(32 * clamp01(shade))];
    ctx.beginPath();
    ctx.arc(x0 + (x1 - x0) * t, y0 + (y1 - y0) * t, (rC + (rG - rC) * t) * (1 + (field.scale[i] - 1) * t), 0, tau);
    ctx.fill();
  }
  if (field.hover >= 0 && morph === 1) {   // ring around the dot under the pointer
    const col = field.hover % grid.cols, row = (field.hover - col) / grid.cols;
    ctx.globalAlpha = 1;
    ctx.strokeStyle = "#ffffff";
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    ctx.arc(grid.x + (col + 0.5) * grid.pitch, grid.y + (row + 0.5) * grid.pitch, grid.pitch * 0.62, 0, tau);
    ctx.stroke();
  }
  if (settling) invalidate();
}

/* Size and brightness of every dot under the current lens. */
function applyLens() {
  const { total, scaleTo, alphaTo } = field;
  const set = (i, s, a) => { scaleTo[i] = s; alphaTo[i] = a; };
  const molecule = field.data && field.data.molecules[field.molecule];
  const family = field.hoverFamily >= 0 ? field.hoverFamily : field.pinnedFamily;
  for (let i = 0; i < total; i++) {
    if (field.lens === "molecule" && molecule) {
      const p = molecule.percentile[i];
      if (p === null) set(i, 0.3, 0.22); else set(i, 0.4 + 0.009 * p, 0.3 + 0.007 * p);
    } else if (field.lens === "audit") {
      if (field.auditSet.has(i)) set(i, 1.3, 1); else set(i, 0.8, 0.16);
    } else if (field.lens === "family" && family >= 0) {
      if (field.familyOf[i] === family) set(i, 1, 1); else set(i, 0.85, 0.2);
    } else set(i, 1, 1);
  }
  renderNote();
  invalidate();
}

function renderNote() {
  const note = $("#field-note");
  const family = field.hoverFamily >= 0 ? field.hoverFamily : field.pinnedFamily;
  $$("#family-chips button").forEach((b, i) => b.classList.toggle("is-on", i === family));
  if (field.lens === "molecule") {
    const m = field.data && field.data.molecules[field.molecule];
    note.innerHTML = m
      ? `<b>${esc(m.name)}</b> as cchem sees it: ${fmtInt(field.total)} numbers. The larger and brighter the dot, the higher the value compared with ${fmtInt(field.data.reference.n_molecules)} drug-like molecules. Point at a dot for its name and value.`
      : "Loading the values.";
  } else if (field.lens === "audit") {
    const a = field.audit;
    const agree = a.matching === a.values ? `all ${fmtInt(a.values)} values agree` : `${fmtInt(a.matching)} of ${fmtInt(a.values)} values agree`;
    note.innerHTML = `<b>${fmtInt(a.indices.length)} core descriptors</b> were checked against reference calculations built on RDKit, on ${fmtInt(a.structures)} structures: ${agree}.`;
  } else if (family >= 0) {
    const f = field.families[family];
    note.innerHTML = `<b>${esc(f.name)}</b>, ${fmtInt(f.n)} descriptors. ${esc(f.text)}`;
  } else {
    note.textContent = "Seven families, from atom counts to graph curvature. Point at one.";
  }
}

function setLens(lens) {
  field.lens = lens;
  $$("[data-lens]").forEach((b) => { b.classList.toggle("is-on", b.dataset.lens === lens); b.setAttribute("aria-pressed", String(b.dataset.lens === lens)); });
  $("#family-chips").hidden = lens !== "family";
  $("#molecule-picker").hidden = lens !== "molecule";
  $("#audit-key").hidden = lens !== "audit";
  applyLens();
}

/* The dot under the pointer: its name, and what the lens knows about it. */
function pointAt(event) {
  const { grid, tip } = field;
  const box = field.canvas.getBoundingClientRect();
  let index = -1;
  if (grid && event) {
    const col = Math.floor((event.clientX - box.left - grid.x) / grid.pitch), row = Math.floor((event.clientY - box.top - grid.y) / grid.pitch);
    if (col >= 0 && col < grid.cols && row >= 0 && row * grid.cols + col < field.total) index = row * grid.cols + col;
  }
  if (index === field.hover) return;
  field.hover = index;
  if (field.lens === "family") { field.hoverFamily = index < 0 ? -1 : field.familyOf[index]; applyLens(); } else invalidate();
  if (index < 0) { tip.classList.remove("is-on"); return; }

  const family = field.families[field.familyOf[index]];
  let html = `<span class="name">${field.data ? esc(field.data.names[index]) : `Descriptor ${fmtInt(index + 1)}`}</span>${esc(family.name)}`;
  const molecule = field.lens === "molecule" && field.data && field.data.molecules[field.molecule];
  if (molecule) {
    const value = molecule.values[index];
    html += value === null ? `<br />No value for ${esc(molecule.name)}`
      : `<br /><b>${esc(String(value))}</b> for ${esc(molecule.name)}<br />Percentile ${molecule.percentile[index]} among the reference molecules`;
  } else if (field.lens === "audit" && field.auditSet.has(index)) {
    html += "<br />Checked against RDKit";
  }
  tip.innerHTML = html;
  const host = field.copy.getBoundingClientRect();
  const x = event.clientX - host.left, y = event.clientY - host.top;
  tip.style.left = `${Math.max(8, Math.min(x + 16, host.width - tip.offsetWidth - 8))}px`;
  tip.style.top = `${y + 18 + tip.offsetHeight > host.height ? y - tip.offsetHeight - 12 : y + 18}px`;
  tip.classList.add("is-on");
}

function buildField(meta) {
  const n = field.total = meta.total;
  field.families = meta.families;
  field.familyOf = new Uint8Array(n);
  let at = 0;
  meta.families.forEach((f, k) => { field.familyOf.fill(k, at, at + f.n); at += f.n; });

  const c = letterC(n);
  field.step = c.step;
  field.ux = Float32Array.from(c.dots, (d) => d.x);
  field.uy = Float32Array.from(c.dots, (d) => d.y);
  // Dots leave the C from its top end first, with a little disorder.
  field.delay = Float32Array.from({ length: n }, (_, i) => 0.82 * (i / n) + 0.18 * (((i * 2654435761) >>> 0) / 4294967296));
  field.scale = new Float32Array(n).fill(1);
  field.alpha = new Float32Array(n).fill(1);
  field.scaleTo = new Float32Array(n).fill(1);
  field.alphaTo = new Float32Array(n).fill(1);

  $$("[data-total]").forEach((el) => (el.textContent = fmtInt(n)));
  const chips = $("#family-chips");
  chips.innerHTML = meta.families.map((f) => `<button type="button" aria-pressed="false">${esc(f.name)}<b>${fmtInt(f.n)}</b></button>`).join("");
  $$("button", chips).forEach((b, i) => {
    const show = (k) => { field.hoverFamily = k; applyLens(); };
    b.addEventListener("pointerenter", () => show(i));
    b.addEventListener("pointerleave", () => show(-1));
    b.addEventListener("focus", () => show(i));
    b.addEventListener("blur", () => show(-1));
    b.addEventListener("click", () => {
      field.pinnedFamily = field.pinnedFamily === i ? -1 : i;
      $$("button", chips).forEach((x, k) => x.setAttribute("aria-pressed", String(k === field.pinnedFamily)));
      applyLens();
    });
  });

  const auditButton = $('[data-lens="audit"]'), moleculeButton = $('[data-lens="molecule"]');
  if (meta.rdkit_audit) {
    field.audit = meta.rdkit_audit;
    field.auditSet = new Set(meta.rdkit_audit.indices);
    $("#audit-key").innerHTML = `<span><i class="is-on"></i>${fmtInt(field.auditSet.size)} checked</span><span><i></i>${fmtInt(n - field.auditSet.size)} not part of this check</span>`;
  } else auditButton.remove();
  moleculeButton.disabled = true;   // until the values are loaded
  $$("[data-lens]").forEach((b) => b.addEventListener("click", () => setLens(b.dataset.lens)));

  field.tip = document.createElement("div");
  field.tip.className = "tip";
  field.copy.appendChild(field.tip);
  field.space.addEventListener("pointermove", pointAt);
  field.space.addEventListener("pointerdown", pointAt);
  field.space.addEventListener("pointerleave", () => pointAt(null));

  field.stage.classList.toggle("is-live", field.live);
  field.stage.classList.add("is-ready");
  window.addEventListener("scroll", invalidate, { passive: true });
  window.addEventListener("resize", invalidate);
  if ("ResizeObserver" in window) new ResizeObserver(invalidate).observe(field.pin);
  if (document.fonts && document.fonts.ready) document.fonts.ready.then(invalidate);
  applyLens();
}

/* The values behind the "One molecule" lens arrive after the first paint. */
function addFieldData(data) {
  const button = $('[data-lens="molecule"]');
  if (!data || data.names.length !== field.total) { button.remove(); return; }
  field.data = data;
  field.molecule = Math.min(field.molecule, data.molecules.length - 1);
  const picker = $("#molecule-picker");
  picker.innerHTML = data.molecules.map((m) => `<button type="button" aria-pressed="false"><img src="assets/molecules/${esc(m.id)}_dark.svg" alt="" />${esc(m.name)}</button>`).join("");
  const mark = () => $$("button", picker).forEach((b, k) => { b.classList.toggle("is-on", k === field.molecule); b.setAttribute("aria-pressed", String(k === field.molecule)); });
  $$("button", picker).forEach((b, k) => b.addEventListener("click", () => {
    field.molecule = k;
    mark();
    applyLens();
    b.scrollIntoView({ block: "nearest", inline: "center" });
  }));
  mark();
  button.disabled = false;
}

/* -------------------------------------------------------- benchmarks --- */
const TOOLKITS = [
  { id: "cchem", name: "cchem", color: "var(--s-cchem)", dash: "" },
  { id: "pycchem", name: "pycchem", color: "var(--s-pycchem)", dash: "" },
  { id: "rdkit", name: "RDKit", color: "var(--s-rdkit)", dash: "7 4" },
  { id: "openbabel", name: "Open Babel", color: "var(--s-openbabel)", dash: "4 3" },
  { id: "mordred", name: "Mordred", color: "var(--s-mordred)", dash: "2 4" },
  { id: "padel", name: "PaDEL", color: "var(--s-padel)", dash: "10 4 2 4" },
];
const MODEL_NAMES = { lgbm: "LightGBM", xgb: "XGBoost", rf: "Random Forest", linear: "Ridge / Logistic" };
const bench = { data: null, regime: "desc", metric: "rmse", timing: "fresh", speedUnit: "mol", model: "lgbm" };
const present = (group) => TOOLKITS.filter((t) => group && group[t.id]);
const panelGroup = (p, regime = bench.regime, model = bench.model) => (p && p.models && p.models[model] && p.models[model][regime]) || (p && p[regime]) || {};

const setNote = (p) => p.development_panel === true ? "cchem: published descriptors only"
  : p.development_panel === false ? "cchem: full set, panel never used in development" : "";

function placeholder(host) {
  host.innerHTML = `<div class="chart-empty"><div><strong>Benchmark in progress</strong>${esc(host.dataset.placeholder || "")}. The figure draws itself when the run finishes.</div></div>`;
}

function legendHTML(tks, lines = false) {
  return `<div class="legend">${tks.map((t) => lines
    ? `<span><svg viewBox="0 0 26 10" aria-hidden="true"><line x1="0" y1="5" x2="26" y2="5" stroke="${t.color}" stroke-width="${t.id === "cchem" ? 3 : 2}" stroke-dasharray="${t.dash}"/></svg>${esc(t.name)}</span>`
    : `<span><i style="background:${t.color}"></i>${esc(t.name)}</span>`).join("")}</div>`;
}

function attachTip(host) {
  let tip = $(".tip", host);
  if (!tip) { tip = document.createElement("div"); tip.className = "tip"; host.appendChild(tip); }
  const show = (html, evt) => {
    tip.innerHTML = html;
    tip.classList.add("is-on");
    const box = host.getBoundingClientRect();
    let x = evt.clientX - box.left + 14;
    const y = evt.clientY - box.top + 14;
    if (x + tip.offsetWidth > box.width) x = evt.clientX - box.left - tip.offsetWidth - 14;
    tip.style.left = `${Math.max(0, x)}px`;
    tip.style.top = `${y}px`;
  };
  const hide = () => tip.classList.remove("is-on");
  return { show, hide };
}

/* bar with a rounded data end, square on the baseline */
function barPath(x, y, w, h, dir) {
  const r = Math.min(4, Math.abs(dir === "h" ? w : h) / 2, (dir === "h" ? h : w) / 2);
  if (dir === "h") return `M${x},${y} h${w - r} a${r},${r} 0 0 1 ${r},${r} v${h - 2 * r} a${r},${r} 0 0 1 ${-r},${r} h${-(w - r)} z`;
  return `M${x},${y + h} v${-(h - r)} a${r},${r} 0 0 1 ${r},${-r} h${w - 2 * r} a${r},${r} 0 0 1 ${r},${r} v${h - r} z`;
}

/* Each entry has a "fresh" timing (a new process, start-up included) and, except
   for PaDEL, a "warm" one (workers already running). PaDEL starts a new JVM for
   every job, so its only timing is shown in both views. */
const timingOf = (e) => e[bench.timing] || e.fresh;
const rateText = (v) => (v >= 100 ? fmtInt(v) : Number(v).toFixed(1));
const descRateText = (v) => (v >= 1e6 ? `${(v / 1e6).toFixed(2)}M` : v >= 1e3 ? `${(v / 1e3).toFixed(1)}k` : fmtInt(v));
const metricVal = (e, timing) => (bench.speedUnit === "desc" ? (timing.desc_per_sec || timing.mol_per_sec * e.n_features) : timing.mol_per_sec);
const SPEED_CAPTIONS = {
  fresh: "From a new process: interpreter or JVM start, imports and worker start-up all count. Longer is better.",
  warm: "With workers already running, median of several passes. Longer is better.",
};

function drawSpeed() {
  const host = $("#chart-speed");
  const speed = bench.data && bench.data.speed_bace_1513;
  const group = speed && speed[bench.regime];
  const tks = present(group);
  if (!tks.length) return placeholder(host);
  const perDesc = bench.speedUnit === "desc";
  $("#cap-speed").textContent = (perDesc ? "Descriptor evaluations per second (mol/s × feature count, log scale). " : "Molecules per second (absolute). ") + SPEED_CAPTIONS[bench.timing];
  const W = 1080, rowH = 46, left = 112, right = 390, top = 8;
  const H = top + rowH * tks.length + 30;
  const vals = tks.map((t) => metricVal(group[t.id], timingOf(group[t.id])));
  const max = Math.max(...vals);
  const min = Math.min(...vals);
  const base = group.cchem ? metricVal(group.cchem, timingOf(group.cchem)) : max;
  const plotW = W - left - right;
  const sx = (v) => {
    if (!perDesc) return (plotW * v) / max;
    const lo = Math.log10(Math.max(10, min * 0.4));
    const hi = Math.log10(Math.max(100, max));
    return plotW * Math.max(0.02, (Math.log10(Math.max(10, v)) - lo) / Math.max(0.5, hi - lo));
  };
  let g = "";
  tks.forEach((t, i) => {
    const e = group[t.id], timing = timingOf(e);
    const val = metricVal(e, timing);
    const y = top + i * rowH + 9;
    const w = Math.max(4, sx(val));
    const ratio = base / val;
    let tail = "";
    if (t.id !== "cchem" && group.cchem) {
      tail = ratio >= 1 ? ` <tspan class="t-dim">${ratio >= 10 ? fmtInt(ratio) : ratio.toFixed(1)}× slower</tspan>`
                        : ` <tspan class="t-dim">${(1 / ratio) >= 10 ? fmtInt(1 / ratio) : (1 / ratio).toFixed(1)}× faster</tspan>`;
    }
    if (bench.timing === "warm" && !e.warm) tail += ` <tspan class="t-dim">(new JVM every job)</tspan>`;
    const unitText = perDesc ? `${descRateText(val)} desc/s` : `${rateText(val)} mol/s`;
    g += `<g data-tk="${t.id}">
      <text x="${left - 12}" y="${y + 18}" text-anchor="end" class="t-strong">${esc(t.name)}</text>
      <path d="${barPath(left, y, w, 28, "h")}" fill="${t.color}"/>
      <text x="${left + w + 10}" y="${y + 18}"><tspan class="t-strong">${unitText}</tspan>${tail}</text>
      <rect x="0" y="${y - 9}" width="${W}" height="${rowH}" fill="transparent"/>
    </g>`;
  });
  g += `<line class="axis" x1="${left}" y1="${top}" x2="${left}" y2="${top + rowH * tks.length}"/>`;
  host.innerHTML = `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Featurization throughput by toolkit">${g}</svg>`;
  const tip = attachTip(host);
  $$("g[data-tk]", host).forEach((node) => {
    const t = TOOLKITS.find((x) => x.id === node.dataset.tk);
    const e = group[t.id];
    const fmtT = (timing) => (timing ? `${Number(timing.seconds).toFixed(2)} s, ${rateText(timing.mol_per_sec)} mol/s, ${descRateText(timing.desc_per_sec || timing.mol_per_sec * e.n_features)} desc/s` : "none");
    node.addEventListener("mousemove", (evt) => tip.show(
      `<b>${esc(t.name)}</b><div class="row"><span>New process</span><span>${fmtT(e.fresh)}</span></div><div class="row"><span>Already running</span><span>${fmtT(e.warm)}</span></div><div class="row"><span>Features</span><span>${fmtInt(e.n_features)}</span></div>`, evt));
    node.addEventListener("mouseleave", tip.hide);
  });
}

function drawRegression() {
  const host = $("#chart-regression");
  const panels = bench.data && bench.data.regression;
  const keys = panels ? Object.keys(panels) : [];
  if (!keys.length) return placeholder(host);
  const metric = bench.metric;
  const W = 250, H = 280, top = 76, bottom = 34, padX = 14;
  let html = legendHTML(present(panelGroup(panels[keys[0]]))) + `<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(200px,1fr));gap:22px 22px">`;
  const lookups = [];
  keys.forEach((k) => {
    const p = panels[k];
    const group = panelGroup(p);
    const tks = present(group);
    const vals = tks.map((t) => group[t.id][metric]);
    const hi = Math.max(...vals, 0), lo = Math.min(...vals, 0);
    const span = hi - lo || 1;
    const plotH = H - top - bottom;
    const sy = (v) => top + ((hi - v) / span) * plotH;
    const best = metric === "rmse" ? Math.min(...vals) : Math.max(...vals);
    const slot = (W - 2 * padX) / tks.length, bw = Math.min(40, slot - 12);
    let g = `<text x="0" y="14" class="t-title">${esc(p.label)}</text><text x="0" y="31" class="t-dim">${fmtInt(p.n_samples)} molecules</text><text x="0" y="46" class="t-dim">${esc(setNote(p).replace(", panel never used in development", ""))}</text>`;
    tks.forEach((t, i) => {
      const v = group[t.id][metric];
      const x = padX + i * slot + (slot - bw) / 2;
      const y0 = sy(0), y1 = sy(v);
      const d = v >= 0 ? barPath(x, y1, bw, Math.max(1, y0 - y1), "v") : `M${x},${y0} h${bw} v${y1 - y0} h${-bw} z`;
      g += `<g data-panel="${esc(k)}" data-tk="${t.id}">
        <path d="${d}" fill="${t.color}"/>
        <text x="${x + bw / 2}" y="${(v >= 0 ? y1 : y1 + 14) - 6}" text-anchor="middle" class="${v === best ? "t-strong" : ""}">${v.toFixed(3)}</text>
        <text x="${x + bw / 2}" y="${H - 12}" text-anchor="middle">${esc(t.name)}</text>
        <rect x="${padX + i * slot}" y="${top - 14}" width="${slot}" height="${H - top + 14}" fill="transparent"/>
      </g>`;
    });
    g += `<line class="axis" x1="0" y1="${sy(0)}" x2="${W}" y2="${sy(0)}"/>`;
    html += `<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(p.label)}: ${metric === "rmse" ? "RMSE" : "R squared"} by toolkit">${g}</svg>`;
    lookups.push([k, group]);
  });
  host.innerHTML = html + `</div>`;
  const tip = attachTip(host);
  $$("g[data-tk]", host).forEach((node) => {
    const t = TOOLKITS.find((x) => x.id === node.dataset.tk);
    const e = panelGroup(panels[node.dataset.panel])[t.id];
    node.addEventListener("mousemove", (evt) => tip.show(
      `<b>${esc(t.name)}</b>, ${esc(panels[node.dataset.panel].label)} (${esc(MODEL_NAMES[bench.model] || bench.model)})<div class="row"><span>RMSE</span><span>${e.rmse.toFixed(4)}</span></div><div class="row"><span>R²</span><span>${e.r2.toFixed(4)}</span></div>${e.n_features_active ? `<div class="row"><span>Features used</span><span>${fmtInt(e.n_features_active)}</span></div>` : ""}`, evt));
    node.addEventListener("mouseleave", tip.hide);
  });
  $("#cap-regression").textContent = `Regression (${MODEL_NAMES[bench.model] || bench.model}) on ${keys.length} panels, ${metric === "rmse" ? "RMSE in the unit of each endpoint, lower is better" : "R², higher is better"}. Pooled out-of-fold predictions from 5-fold scaffold cross-validation.`;
}

function drawROC() {
  const host = $("#chart-roc");
  const panels = bench.data && bench.data.classification;
  const keys = panels ? Object.keys(panels) : [];
  if (!keys.length) return placeholder(host);
  const S = 300, left = 38, top = 90, size = 236, H = top + size + 34;
  const sx = (v) => left + v * size, sy = (v) => top + (1 - v) * size;
  const cols = keys.length >= 5 ? 3 : 2;
  let html = `<div style="max-width:${cols === 3 ? 1040 : 760}px;margin:0 auto">` + legendHTML(present(panelGroup(panels[keys[0]])), true) + `<div style="display:grid;grid-template-columns:repeat(${cols},minmax(0,1fr));gap:24px 28px">`;
  keys.forEach((k) => {
    const p = panels[k];
    const group = panelGroup(p);
    const tks = present(group);
    const bestAuc = Math.max(...tks.map((t) => group[t.id].roc_auc));
    let g = `<text x="0" y="14" class="t-title">${esc(p.label)}</text><text x="0" y="31" class="t-dim">${fmtInt(p.n_samples)} molecules${p.positive_rate !== undefined ? `, ${(100 * p.positive_rate).toFixed(0)}% positive` : ""}</text><text x="0" y="46" class="t-dim">${esc(setNote(p))}</text>`;
    tks.forEach((t, i) => {
      const auc = group[t.id].roc_auc;
      g += `<text x="${(i % 2) * 150}" y="${64 + Math.floor(i / 2) * 15}" class="${auc === bestAuc ? "t-strong" : ""}">${esc(t.name)} ${auc.toFixed(3)}</text>`;
    });
    [0, 0.5, 1].forEach((v) => {
      g += `<line class="grid" x1="${sx(v)}" y1="${top}" x2="${sx(v)}" y2="${top + size}"/><line class="grid" x1="${left}" y1="${sy(v)}" x2="${left + size}" y2="${sy(v)}"/>`;
      g += `<text x="${sx(v)}" y="${top + size + 16}" text-anchor="middle" class="t-dim">${v}</text><text x="${left - 7}" y="${sy(v) + 4}" text-anchor="end" class="t-dim">${v}</text>`;
    });
    g += `<line class="axis" x1="${sx(0)}" y1="${sy(0)}" x2="${sx(1)}" y2="${sy(1)}" stroke-dasharray="3 4"/>`;
    [...tks].reverse().forEach((t) => {
      const e = group[t.id];
      const pts = e.roc_fpr.map((f, i) => `${sx(f).toFixed(1)},${sy(e.roc_tpr[i]).toFixed(1)}`).join(" ");
      g += `<polyline points="${pts}" fill="none" stroke="${t.color}" stroke-width="${t.id === "cchem" ? 2.8 : 2}" stroke-dasharray="${t.dash}" stroke-linejoin="round"/>`;
    });
    g += `<text x="${left + size / 2}" y="${H - 2}" text-anchor="middle" class="t-dim">False positive rate</text>`;
    g += `<line class="cross" x1="0" y1="${top}" x2="0" y2="${top + size}" stroke="var(--ink-3)" stroke-width="1" visibility="hidden"/>`;
    g += `<rect class="hover" data-panel="${esc(k)}" x="${left}" y="${top}" width="${size}" height="${size}" fill="transparent"/>`;
    html += `<svg viewBox="0 0 ${S} ${H}" role="img" aria-label="${esc(p.label)}: ROC curves by toolkit">${g}</svg>`;
  });
  host.innerHTML = html + `</div></div>`;
  const tip = attachTip(host);
  $$("rect.hover", host).forEach((rect) => {
    const svg = rect.ownerSVGElement;
    const cross = $(".cross", svg);
    const group = panelGroup(panels[rect.dataset.panel]);
    rect.addEventListener("mousemove", (evt) => {
      const box = rect.getBoundingClientRect();
      const fpr = Math.min(1, Math.max(0, (evt.clientX - box.left) / box.width));
      cross.setAttribute("x1", sx(fpr)); cross.setAttribute("x2", sx(fpr)); cross.setAttribute("visibility", "visible");
      const rows = present(group).map((t) => {
        const e = group[t.id];
        let j = e.roc_fpr.findIndex((f) => f >= fpr);
        if (j < 0) j = e.roc_fpr.length - 1;
        return `<div class="row"><i style="background:${t.color}"></i><span>${esc(t.name)}</span><span>${e.roc_tpr[j].toFixed(3)}</span></div>`;
      }).join("");
      tip.show(`<b>True positive rate</b> at false positive rate ${fpr.toFixed(2)}${rows}`, evt);
    });
    rect.addEventListener("mouseleave", () => { cross.setAttribute("visibility", "hidden"); tip.hide(); });
  });
}

function drawRawTables() {
  const d = bench.data;
  const host = $("#raw-tables");
  if (!d) return;
  const regimes = [["desc", "Descriptors"], ["desc_fp", "Descriptors and fingerprints"]];
  const withAll = ["regression", "classification"].some((g) => Object.values(d[g] || {}).some((p) => p.desc && p.desc.cchem_all));
  const head = (tks) => `<tr><th scope="col">Panel</th><th scope="col">Features</th>${tks.map((t) => `<th scope="col">${esc(t.name)}</th>`).join("")}${withAll ? `<th scope="col">cchem, all families*</th>` : ""}</tr>`;
  const allCell = (p, m, metric) => !withAll ? "" : `<td>${p[m].cchem_all ? p[m].cchem_all[metric].toFixed(4) : "same"}</td>`;
  let html = "";
  const reg = d.regression || {};
  const mLabel = MODEL_NAMES[bench.model] || bench.model;
  if (Object.keys(reg).length) {
    const tks = present(panelGroup(Object.values(reg)[0], "desc"));
    for (const [metric, title, better] of [["rmse", "RMSE", Math.min], ["r2", "R²", Math.max]]) {
      html += `<h4>Regression (${esc(mLabel)}), ${title}</h4><div class="table-scroll"><table class="raw-table"><thead>${head(tks)}</thead><tbody>`;
      for (const p of Object.values(reg)) for (const [m, ml] of regimes) {
        const g = panelGroup(p, m);
        if (!Object.keys(g).length) continue;
        const vals = tks.map((t) => g[t.id]?.[metric]);
        const best = better(...vals.filter((v) => v !== undefined));
        html += `<tr><th scope="row">${esc(p.label)} (${fmtInt(p.n_samples)})</th><td style="text-align:left">${ml}</td>${vals.map((v) => `<td class="${v === best ? "best" : ""}">${v === undefined ? "" : v.toFixed(4)}</td>`).join("")}${allCell(p, m, metric)}</tr>`;
      }
      html += `</tbody></table></div>`;
    }
  }
  const cls = d.classification || {};
  if (Object.keys(cls).length) {
    const tks = present(panelGroup(Object.values(cls)[0], "desc"));
    html += `<h4>Classification (${esc(mLabel)}), ROC AUC</h4><div class="table-scroll"><table class="raw-table"><thead>${head(tks)}</thead><tbody>`;
    for (const p of Object.values(cls)) for (const [m, ml] of regimes) {
      const g = panelGroup(p, m);
      if (!Object.keys(g).length) continue;
      const vals = tks.map((t) => g[t.id]?.roc_auc);
      const best = Math.max(...vals.filter((v) => v !== undefined));
      html += `<tr><th scope="row">${esc(p.label)} (${fmtInt(p.n_samples)})</th><td style="text-align:left">${ml}</td>${vals.map((v) => `<td class="${v === best ? "best" : ""}">${v === undefined ? "" : v.toFixed(4)}</td>`).join("")}${allCell(p, m, "roc_auc")}</tr>`;
    }
    html += `</tbody></table></div>`;
  }
  if (withAll) html += `<p class="note">* cchem with the descriptor families developed on that panel left in. Shown for transparency; it is not a leakage-free number and no figure uses it.</p>`;
  const speed = d.speed_bace_1513;
  if (speed && speed.desc) {
    html += `<h4>Throughput</h4><div class="table-scroll"><table class="raw-table"><thead><tr><th scope="col">Features</th><th scope="col">Toolkit</th><th scope="col">Columns</th><th scope="col">New process, s</th><th scope="col">mol/s</th><th scope="col">Already running, s</th><th scope="col">mol/s</th></tr></thead><tbody>`;
    for (const [mode, modeName] of [["desc", "Descriptors"], ["desc_fp", "Descriptors and fingerprints"]]) {
      for (const t of present(speed[mode])) {
        const e = speed[mode][t.id];
        html += `<tr><th scope="row">${modeName}</th><td>${esc(t.name)}</td><td>${fmtInt(e.n_features)}</td><td>${Number(e.fresh.seconds).toFixed(3)}</td><td>${rateText(e.fresh.mol_per_sec)}</td><td>${e.warm ? Number(e.warm.seconds).toFixed(3) : "none"}</td><td>${e.warm ? rateText(e.warm.mol_per_sec) : "none"}</td></tr>`;
      }
    }
    html += `</tbody></table></div>`;
    if (d.metadata && d.metadata.speed_protocol) html += `<p class="note">${esc(d.metadata.speed_protocol)}</p>`;
  }
  const meta = d.metadata || {};
  if (meta.lgbm_params) {
    const shown = Object.entries(meta.lgbm_params).filter(([k]) => !["n_jobs", "verbosity"].includes(k)).map(([k, v]) => `${k}=${v}`).join(", ");
    html += `<h4>Model</h4><p class="note">LightGBM ${esc(meta.lightgbm_version || "")}, identical for every toolkit and panel: <code>${esc(shown)}</code>.</p>`;
  }
  const versions = [["cchem", meta.cchem_version], ["RDKit", meta.rdkit_version], ["Mordred", meta.mordred_version], ["PaDEL", meta.padel_version]].filter(([, v]) => v);
  if (versions.length) html += `<p class="note">${versions.map(([n, v]) => `${n} ${esc(v)}`).join(", ")}. ${esc(meta.cpu || "")}${meta.n_threads ? `, ${meta.n_threads} threads` : ""}.</p>`;
  if (html) host.innerHTML = html;
}

function drawProtocol() {
  const meta = bench.data && bench.data.metadata;
  if (!meta) return;
  const host = $("#protocol");
  const notes = Array.isArray(meta.protocol) ? meta.protocol : [];
  if (!notes.length) return;
  $("#protocol-text").textContent = "Descriptors that were fitted to a panel, or designed while looking at it, are removed from cchem before that panel is scored:";
  host.insertAdjacentHTML("beforeend", `<ul>${notes.map((n) => `<li>${esc(n)}</li>`).join("")}</ul>`);
}

function drawBench() { drawSpeed(); drawRegression(); drawROC(); }

function buildBench() {
  $$("[data-regime]").forEach((b) => b.addEventListener("click", () => {
    bench.regime = b.dataset.regime;
    $$("[data-regime]").forEach((x) => { x.classList.toggle("is-on", x === b); x.setAttribute("aria-pressed", String(x === b)); });
    drawBench();
  }));
  $$("[data-timing]").forEach((b) => b.addEventListener("click", () => {
    bench.timing = b.dataset.timing;
    $$("[data-timing]").forEach((x) => { x.classList.toggle("is-on", x === b); x.setAttribute("aria-pressed", String(x === b)); });
    drawSpeed();
  }));
  $$("[data-speed-unit]").forEach((b) => b.addEventListener("click", () => {
    bench.speedUnit = b.dataset.speedUnit;
    $$("[data-speed-unit]").forEach((x) => { x.classList.toggle("is-on", x === b); x.setAttribute("aria-pressed", String(x === b)); });
    drawSpeed();
  }));
  $$("[data-metric]").forEach((b) => b.addEventListener("click", () => {
    bench.metric = b.dataset.metric;
    $$("[data-metric]").forEach((x) => { x.classList.toggle("is-on", x === b); x.setAttribute("aria-pressed", String(x === b)); });
    drawRegression();
  }));
  $$("[data-model]").forEach((b) => b.addEventListener("click", () => {
    bench.model = b.dataset.model;
    $$("[data-model]").forEach((x) => { x.classList.toggle("is-on", x === b); x.setAttribute("aria-pressed", String(x === b)); });
    drawRegression();
    drawROC();
    drawRawTables();
  }));
  drawBench();
}

function hydrateSpeed() {
  const speed = bench.data && bench.data.speed_bace_1513;
  const e = speed && speed.desc && speed.desc.cchem;
  if (!e) return;
  const meta = bench.data.metadata || {};
  $("#speed-sub").textContent = `${fmtInt(e.n_features)} descriptors for ${fmtInt(e.n_molecules)} drug-like molecules in ${Number(e.fresh.seconds).toFixed(2)} seconds from a new process, ${Number(e.warm.seconds).toFixed(2)} once running${meta.cpu ? `, on an ${meta.cpu}` : ""}${meta.n_threads ? ` with ${meta.n_threads} threads` : ""}.`;
}

/* --------------------------------------------------------------- boot --- */
async function loadJSON(url) {
  try {
    const res = await fetch(url, { cache: "no-cache" });
    return res.ok ? await res.json() : null;
  } catch (_) { return null; }
}

(async function boot() {
  buildBench();
  loadJSON("data/benchmark_data.json").then((data) => {
    if (data) { bench.data = data; drawBench(); drawRawTables(); drawProtocol(); hydrateSpeed(); }
  });
  const meta = await loadJSON("data/families.json");
  if (!meta) return;   // the logo stays in place of the dots
  buildField(meta);
  addFieldData(await loadJSON("data/descriptor_field.json"));
})();
