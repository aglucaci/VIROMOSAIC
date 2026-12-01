/* VIROMOSAIC interactive renderer (dependency-free, Canvas 2D).
 * One shared selection bus coordinates every view on a page: selecting samples or
 * features in any view highlights them everywhere. */
(function (global) {
  "use strict";

  // ------------------------------------------------------------------ utils
  function decode(o) {
    if (ArrayBuffer.isView(o)) return o;            // already-typed arrays (JS SDK callers) pass through
    if (Array.isArray(o)) return o.map(decode);
    if (o && typeof o === "object") {
      if (o.__nd__) {
        const bin = atob(o.b64), n = bin.length, u8 = new Uint8Array(n);
        for (let i = 0; i < n; i++) u8[i] = bin.charCodeAt(i);
        const arr = o.__nd__ === "f32" ? new Float32Array(u8.buffer) : o.__nd__ === "i32" ? new Int32Array(u8.buffer) : u8;
        arr.shape = o.shape;
        return arr;
      }
      const out = {};
      for (const k in o) out[k] = decode(o[k]);
      return out;
    }
    return o;
  }
  function el(tag, attrs, kids) {
    const e = document.createElement(tag);
    if (attrs) for (const k in attrs) {
      if (k === "text") e.textContent = attrs[k];
      else if (k === "html") e.innerHTML = attrs[k];
      else if (k.startsWith("on")) e.addEventListener(k.slice(2), attrs[k]);
      else if (attrs[k] !== undefined && attrs[k] !== null) e.setAttribute(k, attrs[k]);
    }
    (kids || []).forEach(c => c && e.appendChild(typeof c === "string" ? document.createTextNode(c) : c));
    return e;
  }
  const esc = s => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
  const css = name => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
  function fmt(v) {
    if (v === null || v === undefined || (typeof v === "number" && !isFinite(v))) return "—";
    if (typeof v !== "number") return String(v);
    const a = Math.abs(v);
    if (a !== 0 && (a < 1e-3 || a >= 1e5)) return v.toExponential(2);
    return a >= 100 ? v.toFixed(0) : a >= 1 ? v.toFixed(2) : v.toPrecision(3);
  }
  function download(name, text, type) {
    const a = el("a", { href: URL.createObjectURL(new Blob([text], { type: type || "text/plain" })), download: name });
    document.body.appendChild(a); a.click(); a.remove();
  }
  function pyList(arr) { return "[" + arr.map(s => JSON.stringify(s)).join(", ") + "]"; }

  // -------------------------------------------------------------- colormaps
  // 64-stop tables sampled from matplotlib so interactive and static exports match
  const CMAPS = {
    viridis: ["#440154", "#46075a", "#470d60", "#471365", "#48186a", "#481d6f", "#482374", "#482878", "#472d7b", "#46327e", "#453781", "#443b84", "#424086", "#404588", "#3e4989", "#3d4e8a", "#3a538b", "#38588c", "#365c8d", "#34608d", "#32648e", "#31688e", "#2f6c8e", "#2d708e", "#2c738e", "#2a778e", "#297b8e", "#277f8e", "#26828e", "#24868e", "#238a8d", "#218e8d", "#20928c", "#1f968b", "#1f9a8a", "#1f9e89", "#1fa187", "#21a585", "#23a983", "#26ad81", "#2ab07f", "#2fb47c", "#35b779", "#3bbb75", "#42be71", "#4ac16d", "#52c569", "#5ac864", "#65cb5e", "#6ece58", "#77d153", "#81d34d", "#8bd646", "#95d840", "#a0da39", "#aadc32", "#b5de2b", "#c0df25", "#cae11f", "#d5e21a", "#dfe318", "#eae51a", "#f4e61e", "#fde725"],
    cividis: ["#00224e", "#002554", "#00285b", "#002b62", "#002e6a", "#003070", "#053371", "#123570", "#1a386f", "#213b6e", "#273e6e", "#2d416d", "#32436d", "#36466c", "#3b496c", "#3f4c6c", "#444f6c", "#48526c", "#4c556c", "#50576c", "#545a6d", "#575d6d", "#5b606e", "#5e636f", "#62656f", "#656870", "#696b71", "#6c6e72", "#707173", "#737475", "#777776", "#7a7a78", "#7e7d78", "#828079", "#868379", "#8a8678", "#8e8978", "#928c78", "#958f77", "#999277", "#9d9576", "#a19975", "#a59c74", "#a99f73", "#ada272", "#b1a570", "#b6a96f", "#baac6d", "#bfb06b", "#c3b369", "#c7b767", "#ccba64", "#d0be62", "#d4c15f", "#d9c55c", "#ddc858", "#e1cc55", "#e6d051", "#ead34c", "#efd748", "#f3db42", "#f8df3c", "#fde334", "#fee838"],
    magma: ["#000004", "#020109", "#030312", "#06051a", "#0a0822", "#0e0b2b", "#130d34", "#180f3d", "#1d1147", "#221150", "#29115a", "#2f1163", "#36106b", "#3d0f71", "#440f76", "#4a1079", "#52137c", "#59157e", "#5f187f", "#651a80", "#6b1d81", "#721f81", "#782281", "#7e2482", "#842681", "#8b2981", "#912b81", "#982d80", "#9e2f7f", "#a5317e", "#ab337c", "#b2357b", "#ba3878", "#c03a76", "#c73d73", "#cd4071", "#d3436e", "#d9466b", "#df4a68", "#e44f64", "#e95462", "#ed5a5f", "#f1605d", "#f4675c", "#f66e5c", "#f8765c", "#fa7d5e", "#fb8560", "#fc8e64", "#fd9668", "#fe9d6c", "#fea571", "#feac76", "#feb47b", "#febb81", "#fec287", "#feca8d", "#fed194", "#fed89a", "#fde0a1", "#fde7a9", "#fceeb0", "#fcf6b8", "#fcfdbf"],
    rdbu: ["#053061", "#09386d", "#0e4179", "#124984", "#175290", "#1b5a9c", "#1f63a8", "#246aae", "#2a71b2", "#2f79b5", "#3480b9", "#3a87bd", "#3f8ec0", "#4695c4", "#529dc8", "#5fa5cd", "#6eaed2", "#7bb6d6", "#87beda", "#93c6de", "#9dcbe1", "#a7d0e4", "#b1d5e7", "#bbdaea", "#c5dfec", "#cfe4ef", "#d5e7f1", "#dbeaf2", "#e1edf3", "#e7f0f4", "#edf2f5", "#f3f5f6", "#f8f4f2", "#f9f0eb", "#f9ebe3", "#fae7dc", "#fbe3d4", "#fcdecd", "#fdd9c4", "#fbd0b9", "#fac8af", "#f8bfa4", "#f7b799", "#f6af8e", "#f4a683", "#f09c7b", "#eb9172", "#e6866a", "#e17860", "#dc6e57", "#d7634f", "#d25849", "#cc4c44", "#c6413e", "#c13639", "#bb2a34", "#b61f2e", "#ae172a", "#a21328", "#960f27", "#8a0b25", "#7f0823", "#730421", "#67001f"],
  };
  const hexRGB = h => [parseInt(h.slice(1, 3), 16), parseInt(h.slice(3, 5), 16), parseInt(h.slice(5, 7), 16)];
  const LUT = {};
  function lut(name) {
    if (LUT[name]) return LUT[name];
    const stops = (CMAPS[name] || CMAPS.viridis).map(hexRGB), out = new Uint8Array(256 * 3);
    for (let i = 0; i < 256; i++) {
      const t = i / 255 * (stops.length - 1), k = Math.min(Math.floor(t), stops.length - 2), f = t - k;
      for (let c = 0; c < 3; c++) out[i * 3 + c] = Math.round(stops[k][c] * (1 - f) + stops[k + 1][c] * f);
    }
    return (LUT[name] = out);
  }
  function cmapCss(name, t) {
    const L = lut(name), i = Math.max(0, Math.min(255, Math.round(t * 255))) * 3;
    return `rgb(${L[i]},${L[i + 1]},${L[i + 2]})`;
  }
  function rampCss(name) {
    const s = CMAPS[name] || CMAPS.viridis;
    return `linear-gradient(90deg,${s.join(",")})`;
  }
  const STATE_RGB = { 1: [224, 224, 224], 2: [246, 232, 195], 3: [255, 255, 255], 4: [199, 199, 199] };

  function colorOf(col, i) {
    if (!col) return css("--vm-accent") || "#0b6bcb";
    if (col.type === "categorical") { const c = col.codes[i]; return c >= 0 ? col.colors[c] : col.missing_color; }
    const v = col.values[i];
    if (!isFinite(v)) return col.missing_color;
    return cmapCss(col.cmap, (v - col.min) / ((col.max - col.min) || 1));
  }

  // ---------------------------------------------------------- selection bus
  class Bus {
    constructor() { this.samples = new Set(); this.features = new Set(); this.ls = []; this.past = []; this.future = [];
      this.filter = null; this.filterQuery = ""; this.filterState = []; }
    on(fn) { this.ls.push(fn); }
    /* Filter = samples allowed in the active dataset (null = all). Unlike a selection it
       removes samples from views; feature-level views computed in Python are marked unfiltered. */
    allowed(id) { return !this.filter || this.filter.has(id); }
    setFilter(set, query, state) {
      const S = set ? new Set(set) : null;
      this.filter = S; this.filterQuery = query || ""; this.filterState = state || [];
      if (S) this.samples = new Set([...this.samples].filter(x => S.has(x)));
      this.emit();
    }
    snapshot() { return [new Set(this.samples), new Set(this.features)]; }
    set(samples, features, mode) {
      this.past.push(this.snapshot()); this.future = [];
      if (this.past.length > 100) this.past.shift();
      const apply = (cur, ids) => {
        if (!ids) return mode === "replace" ? new Set() : cur;
        if (mode === "add") { ids.forEach(x => cur.add(x)); return cur; }
        if (mode === "toggle") { ids.forEach(x => cur.has(x) ? cur.delete(x) : cur.add(x)); return cur; }
        return new Set(ids);
      };
      this.samples = apply(this.samples, samples ? samples.filter(x => this.allowed(x)) : samples);
      this.features = apply(this.features, features);
      this.emit();
    }
    clear() { this.set(null, null, "replace"); }
    undo() { if (!this.past.length) return; this.future.push(this.snapshot()); [this.samples, this.features] = this.past.pop(); this.emit(); }
    redo() { if (!this.future.length) return; this.past.push(this.snapshot()); [this.samples, this.features] = this.future.pop(); this.emit(); }
    emit() { this.ls.forEach(fn => { try { fn(this); } catch (e) { console.error(e); } }); }
  }

  // ---------------------------------------------------------------- tooltip
  let TIP = null;
  function tip(ev, html) {
    if (!TIP) { TIP = el("div", { class: "vm-tip" }); document.body.appendChild(TIP); }
    if (!html) { TIP.style.display = "none"; return; }
    TIP.innerHTML = html; TIP.style.display = "block";
    const w = TIP.offsetWidth, h = TIP.offsetHeight;
    let x = ev.clientX + 14, y = ev.clientY + 14;
    if (x + w > innerWidth - 8) x = ev.clientX - w - 14;
    if (y + h > innerHeight - 8) y = ev.clientY - h - 14;
    TIP.style.left = Math.max(4, x) + "px"; TIP.style.top = Math.max(4, y) + "px";
  }
  function tipTable(title, rows) {
    return `<b>${esc(title)}</b><table>` + rows.filter(r => r).map(([k, v]) => `<tr><td>${esc(k)}</td><td>${esc(fmt(v))}</td></tr>`).join("") + "</table>";
  }

  // ------------------------------------------------------------------ axes
  function niceTicks(lo, hi, n) {
    if (!(hi > lo)) return [lo];
    const span = hi - lo, step0 = span / Math.max(n, 1), mag = Math.pow(10, Math.floor(Math.log10(step0)));
    const err = step0 / mag, step = (err >= 7.5 ? 10 : err >= 3.5 ? 5 : err >= 1.5 ? 2 : 1) * mag;
    const out = []; for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-6 ? 0 : +v.toPrecision(12));
    return out;
  }
  function tickLabel(v, log) {
    if (log) { const p = Math.round(v); return Math.abs(v - p) < 1e-9 ? (p >= -2 && p <= 3 ? String(+Math.pow(10, p).toPrecision(3)) : "1e" + p) : ""; }
    return fmt(v);
  }
  function drawAxes(ctx, box, view, opt) {
    const { x, y, w, h } = box;
    ctx.save();
    ctx.font = "11px " + css("--vm-font"); ctx.fillStyle = css("--vm-muted"); ctx.strokeStyle = css("--vm-grid"); ctx.lineWidth = 1;
    const xt = opt.xlog ? niceTicks(Math.floor(view.x0), Math.ceil(view.x1), 6).filter(v => Number.isInteger(v)) : niceTicks(view.x0, view.x1, Math.max(3, w / 90));
    const yt = opt.ylog ? niceTicks(Math.floor(view.y0), Math.ceil(view.y1), 6).filter(v => Number.isInteger(v)) : niceTicks(view.y0, view.y1, Math.max(3, h / 60));
    ctx.textAlign = "center"; ctx.textBaseline = "top";
    xt.forEach(v => { const px = x + (v - view.x0) / (view.x1 - view.x0) * w; if (px < x - 1 || px > x + w + 1) return;
      ctx.beginPath(); ctx.moveTo(px + .5, y); ctx.lineTo(px + .5, y + h); ctx.stroke(); ctx.fillText(tickLabel(v, opt.xlog), px, y + h + 4); });
    ctx.textAlign = "right"; ctx.textBaseline = "middle";
    yt.forEach(v => { const py = y + h - (v - view.y0) / (view.y1 - view.y0) * h; if (py < y - 1 || py > y + h + 1) return;
      ctx.beginPath(); ctx.moveTo(x, py + .5); ctx.lineTo(x + w, py + .5); ctx.stroke(); ctx.fillText(tickLabel(v, opt.ylog), x - 5, py); });
    ctx.strokeStyle = css("--vm-axis"); ctx.strokeRect(x + .5, y + .5, w, h);
    ctx.fillStyle = css("--vm-fg"); ctx.textAlign = "center"; ctx.textBaseline = "bottom";
    if (opt.xlabel) ctx.fillText(opt.xlabel, x + w / 2, y + h + 34);
    if (opt.ylabel) { ctx.translate(x - 44, y + h / 2); ctx.rotate(-Math.PI / 2); ctx.textBaseline = "top"; ctx.fillText(opt.ylabel, 0, 0); }
    ctx.restore();
  }

  // ------------------------------------------------------------- canvas base
  function makeCanvas(wrap, height) {
    const c = el("canvas"); wrap.appendChild(c);
    const st = { c, ctx: c.getContext("2d"), w: 0, h: height, dpr: 1 };
    st.resize = () => {
      const w = wrap.clientWidth || 600; st.dpr = window.devicePixelRatio || 1; st.w = w;
      c.width = Math.round(w * st.dpr); c.height = Math.round(st.h * st.dpr); c.style.height = st.h + "px";
      st.ctx.setTransform(st.dpr, 0, 0, st.dpr, 0, 0);
    };
    st.resize();
    return st;
  }
  function pos(ev, c) { const r = c.getBoundingClientRect(); return [ev.clientX - r.left, ev.clientY - r.top]; }
  function modeButtons(head, modes, state, onChange) {
    const btns = modes.map(([m, label, title]) => {
      const b = el("button", { class: "vm-btn", title, "aria-pressed": String(state.mode === m), text: label,
        onclick: () => { state.mode = m; btns.forEach((x, i) => x.setAttribute("aria-pressed", String(modes[i][0] === m))); onChange && onChange(); } });
      return b;
    });
    btns.forEach(b => head.insertBefore(b, head.querySelector(".vm-tools")));
  }
  function pointInPoly(x, y, poly) {
    let inside = false;
    for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
      const [xi, yi] = poly[i], [xj, yj] = poly[j];
      if ((yi > y) !== (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi) inside = !inside;
    }
    return inside;
  }

  // ============================================================== SCATTER
  function floorLines(c, b, view, p) {
    const fx = p.xlog && p.x_floor ? Math.log10(p.x_floor) : null, fy = p.ylog && p.y_floor ? Math.log10(p.y_floor) : null;
    if (fx === null && fy === null) return;
    c.save(); c.setLineDash([2, 3]); c.strokeStyle = css("--vm-axis"); c.fillStyle = css("--vm-muted");
    c.font = "10px " + css("--vm-font");
    if (fx !== null) { const xx = b.x + (fx - view.x0) / (view.x1 - view.x0) * b.w;
      if (xx >= b.x && xx <= b.x + b.w) { c.beginPath(); c.moveTo(xx, b.y); c.lineTo(xx, b.y + b.h); c.stroke();
        c.save(); c.translate(xx + 3, b.y + 4); c.rotate(Math.PI / 2); c.textBaseline = "bottom"; c.fillText("not detected", 0, 0); c.restore(); } }
    if (fy !== null) { const yy = b.y + b.h - (fy - view.y0) / (view.y1 - view.y0) * b.h;
      if (yy >= b.y && yy <= b.y + b.h) { c.beginPath(); c.moveTo(b.x, yy); c.lineTo(b.x + b.w, yy); c.stroke();
        c.textAlign = "right"; c.textBaseline = "bottom"; c.fillText("not detected", b.x + b.w - 4, yy - 2); } }
    c.restore();
  }

  function scatterView(ctx0) {
    const { fig, wrap, head, legend, bus } = ctx0, p = fig.payload, n = p.x.length;
    const H = fig.spec.height || 460, M = { l: 62, r: 14, t: 8, b: 44 };
    const cv = makeCanvas(wrap, H);
    const sid = i => p.entity === "sample" ? p.ids[i] : p.entity === "pair" ? p.sample_ids[i] : null;
    const fid = i => p.entity === "feature" ? p.ids[i] : p.entity === "pair" ? p.feature_ids[i] : null;
    const ok = i => p.entity === "feature" || bus.allowed(sid(i));
    // on a log axis a zero has no position: draw it on a 'not detected' line at x_floor / y_floor when given
    const lg = (v, fl) => v > 0 ? Math.log10(v) : (fl && v === 0 ? Math.log10(fl) : NaN);
    const tx = v => p.xlog ? lg(v, p.x_floor) : v, ty = v => p.ylog ? lg(v, p.y_floor) : v;
    const X = new Float32Array(n), Y = new Float32Array(n);
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let i = 0; i < n; i++) { X[i] = tx(p.x[i]); Y[i] = ty(p.y[i]);
      if (isFinite(X[i]) && isFinite(Y[i])) { x0 = Math.min(x0, X[i]); x1 = Math.max(x1, X[i]); y0 = Math.min(y0, Y[i]); y1 = Math.max(y1, Y[i]); } }
    if (!isFinite(x0)) { x0 = 0; x1 = 1; y0 = 0; y1 = 1; }
    const px_ = (x1 - x0 || 1) * 0.05, py_ = (y1 - y0 || 1) * 0.05;
    const home = { x0: x0 - px_, x1: x1 + px_, y0: y0 - py_, y1: y1 + py_ };
    let view = Object.assign({}, home);
    const st = { mode: "box" };
    const box = () => ({ x: M.l, y: M.t, w: cv.w - M.l - M.r, h: H - M.t - M.b });
    if (p.equal_aspect) {
      const fit = () => { const b = box(), sx = (home.x1 - home.x0) / b.w, sy = (home.y1 - home.y0) / b.h, s = Math.max(sx, sy);
        const cx = (home.x0 + home.x1) / 2, cy = (home.y0 + home.y1) / 2;
        view = { x0: cx - s * b.w / 2, x1: cx + s * b.w / 2, y0: cy - s * b.h / 2, y1: cy + s * b.h / 2 }; };
      fit(); home._fit = fit;
    }
    const toPx = (i, b) => [b.x + (X[i] - view.x0) / (view.x1 - view.x0) * b.w, b.y + b.h - (Y[i] - view.y0) / (view.y1 - view.y0) * b.h];
    const colors = new Array(n); for (let i = 0; i < n; i++) colors[i] = colorOf(p.color, i);
    const rad = p.size ? p.size / 2 : n < 2000 ? 3.6 : n < 20000 ? 2.2 : 1.3;
    let grid = null, drag = null, hover = -1;
    function relevant() { return p.entity === "sample" ? bus.samples.size > 0 : p.entity === "feature" ? bus.features.size > 0 : (bus.samples.size + bus.features.size) > 0; }
    function isSel(i) {
      if (p.entity === "sample") return bus.samples.has(sid(i));
      if (p.entity === "feature") return bus.features.has(fid(i));
      return (!bus.samples.size || bus.samples.has(sid(i))) && (!bus.features.size || bus.features.has(fid(i)));
    }
    function draw() {
      const c = cv.ctx, b = box(); c.clearRect(0, 0, cv.w, H);
      drawAxes(c, b, view, { xlog: p.xlog, ylog: p.ylog, xlabel: p.xlabel, ylabel: p.ylabel });
      if (p.hline !== undefined && p.hline !== null) { const yy = b.y + b.h - (p.hline - view.y0) / (view.y1 - view.y0) * b.h;
        c.save(); c.setLineDash([4, 4]); c.strokeStyle = css("--vm-axis"); c.beginPath(); c.moveTo(b.x, yy); c.lineTo(b.x + b.w, yy); c.stroke(); c.restore(); }
      floorLines(c, b, view, p);
      c.save(); c.beginPath(); c.rect(b.x, b.y, b.w, b.h); c.clip();
      const rel = relevant(), sel = [];
      grid = new Map(); const G = 8;
      c.globalAlpha = rel ? 0.18 : 0.85;
      for (let i = 0; i < n; i++) {
        if (!isFinite(X[i]) || !isFinite(Y[i]) || !ok(i)) continue;
        const [qx, qy] = toPx(i, b); if (qx < b.x - 4 || qx > b.x + b.w + 4 || qy < b.y - 4 || qy > b.y + b.h + 4) continue;
        const key = ((qx / G) | 0) + "," + ((qy / G) | 0); let a = grid.get(key); if (!a) grid.set(key, a = []); a.push(i);
        if (rel && isSel(i)) { sel.push(i); continue; }
        c.fillStyle = colors[i]; c.beginPath(); c.arc(qx, qy, rad, 0, 6.2832); c.fill();
      }
      c.globalAlpha = 1;
      for (const i of sel) { const [qx, qy] = toPx(i, b); c.fillStyle = colors[i]; c.beginPath(); c.arc(qx, qy, rad + 1, 0, 6.2832); c.fill();
        c.strokeStyle = css("--vm-sel"); c.lineWidth = 1.2; c.stroke(); }
      if (hover >= 0) { const [qx, qy] = toPx(hover, b); c.strokeStyle = css("--vm-fg"); c.lineWidth = 1.5; c.beginPath(); c.arc(qx, qy, rad + 3, 0, 6.2832); c.stroke(); }
      if (drag && drag.kind === "box") { c.strokeStyle = css("--vm-sel"); c.setLineDash([4, 3]); c.strokeRect(drag.x0, drag.y0, drag.x - drag.x0, drag.y - drag.y0); }
      if (drag && drag.kind === "lasso" && drag.poly.length > 1) { c.strokeStyle = css("--vm-sel"); c.setLineDash([4, 3]); c.beginPath();
        drag.poly.forEach(([a, bb], k) => k ? c.lineTo(a, bb) : c.moveTo(a, bb)); c.closePath(); c.stroke(); }
      c.restore();
    }
    function nearest(mx, my) {
      if (!grid) return -1; const G = 8, gx = (mx / G) | 0, gy = (my / G) | 0, b = box(); let best = -1, bd = (rad + 4) ** 2;
      for (let dx = -1; dx <= 1; dx++) for (let dy = -1; dy <= 1; dy++) {
        const a = grid.get((gx + dx) + "," + (gy + dy)); if (!a) continue;
        for (const i of a) { const [qx, qy] = toPx(i, b), d = (qx - mx) ** 2 + (qy - my) ** 2; if (d < bd) { bd = d; best = i; } } }
      return best;
    }
    function hoverHtml(i) {
      const rows = [[p.xlabel, p.x[i]], [p.ylabel, p.y[i]]];
      if (p.color) rows.push([p.color.name, p.color.type === "categorical" ? (p.color.codes[i] >= 0 ? p.color.categories[p.color.codes[i]] : "NA") : p.color.values[i]]);
      for (const k in (p.hover || {})) rows.push([k, p.hover[k][i]]);
      return tipTable(p.entity === "pair" ? `${p.sample_ids[i]} · ${p.feature_ids[i]}` : p.ids[i], rows);
    }
    function selectIdx(idx, mode) {
      const S = [], F = [];
      idx.forEach(i => { const s = sid(i), f = fid(i); if (s !== null) S.push(s); if (f !== null) F.push(f); });
      bus.set(p.entity === "feature" ? undefined : S, p.entity === "sample" ? undefined : F, mode);
    }
    const c = cv.c;
    c.addEventListener("mousedown", ev => {
      const [mx, my] = pos(ev, c);
      if (st.mode === "pan") drag = { kind: "pan", mx, my, v: Object.assign({}, view) };
      else if (st.mode === "lasso") drag = { kind: "lasso", poly: [[mx, my]], shift: ev.shiftKey };
      else drag = { kind: "box", x0: mx, y0: my, x: mx, y: my, shift: ev.shiftKey };
    });
    window.addEventListener("mousemove", ev => {
      if (!drag) return; const [mx, my] = pos(ev, c), b = box();
      if (drag.kind === "pan") { const dx = (mx - drag.mx) / b.w * (view.x1 - view.x0), dy = (my - drag.my) / b.h * (view.y1 - view.y0);
        view = { x0: drag.v.x0 - dx, x1: drag.v.x1 - dx, y0: drag.v.y0 + dy, y1: drag.v.y1 + dy }; }
      else if (drag.kind === "box") { drag.x = mx; drag.y = my; } else drag.poly.push([mx, my]);
      draw();
    });
    window.addEventListener("mouseup", ev => {
      if (!drag) return; const d = drag; drag = null; const b = box();
      const mode = d.shift || ev.shiftKey ? "add" : "replace";
      if (d.kind === "box") {
        if (Math.abs(d.x - d.x0) < 3 && Math.abs(d.y - d.y0) < 3) {
          const i = nearest(d.x0, d.y0);
          if (i >= 0) selectIdx([i], ev.shiftKey ? "toggle" : "replace"); else if (!ev.shiftKey) bus.clear(); return;
        }
        const xa = Math.min(d.x0, d.x), xb = Math.max(d.x0, d.x), ya = Math.min(d.y0, d.y), yb = Math.max(d.y0, d.y), idx = [];
        for (let i = 0; i < n; i++) { if (!isFinite(X[i]) || !isFinite(Y[i]) || !ok(i)) continue; const [qx, qy] = toPx(i, b); if (qx >= xa && qx <= xb && qy >= ya && qy <= yb) idx.push(i); }
        selectIdx(idx, mode);
      } else if (d.kind === "lasso" && d.poly.length > 2) {
        const idx = []; for (let i = 0; i < n; i++) { if (!isFinite(X[i]) || !isFinite(Y[i]) || !ok(i)) continue; const [qx, qy] = toPx(i, b); if (pointInPoly(qx, qy, d.poly)) idx.push(i); }
        selectIdx(idx, mode);
      } else draw();
    });
    c.addEventListener("mousemove", ev => { if (drag) return; const [mx, my] = pos(ev, c), i = nearest(mx, my);
      if (i !== hover) { hover = i; draw(); } tip(ev, i >= 0 ? hoverHtml(i) : null); });
    c.addEventListener("mouseleave", () => { hover = -1; tip(null, null); draw(); });
    c.addEventListener("wheel", ev => {
      ev.preventDefault(); const [mx, my] = pos(ev, c), b = box(), f = Math.exp(ev.deltaY * 0.0015);
      const ax = view.x0 + (mx - b.x) / b.w * (view.x1 - view.x0), ay = view.y0 + (b.y + b.h - my) / b.h * (view.y1 - view.y0);
      view = { x0: ax + (view.x0 - ax) * f, x1: ax + (view.x1 - ax) * f, y0: ay + (view.y0 - ay) * f, y1: ay + (view.y1 - ay) * f }; draw();
    }, { passive: false });
    c.addEventListener("dblclick", () => { view = Object.assign({}, home); if (home._fit) home._fit(); draw(); });
    modeButtons(head, [["box", "▭", "Box select (shift = add)"], ["lasso", "◌", "Lasso select (shift = add)"], ["pan", "✥", "Pan (wheel zooms, double-click resets)"]], st);
    legendFor(legend, p.color, bus, cat => {
      const idx = []; for (let i = 0; i < n; i++) if (p.color.codes[i] === cat && ok(i)) idx.push(i); selectIdx(idx, "replace");
    });
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); if (home._fit) home._fit(); draw(); }, canvas: () => c, filterable: p.entity !== "feature" };
  }

  function legendFor(legend, col, bus, onCat) {
    if (!col) return;
    if (col.type === "categorical") {
      legend.appendChild(el("span", { text: col.name + ":" }));
      col.categories.forEach((cat, k) => legend.appendChild(el("span", { class: onCat ? "vm-click" : null, title: onCat ? "Click to select" : null,
        onclick: onCat ? () => onCat(k) : null }, [el("i", { style: `background:${col.colors[k]}` }), String(cat)])));
    } else {
      legend.appendChild(el("span", {}, [col.name + ": " + fmt(col.min), el("i", { class: "vm-ramp", style: `background:${rampCss(col.cmap)}` }), fmt(col.max)]));
    }
  }

  // ============================================================== HEATMAP
  function heatmapView(ctx0) {
    const { fig, wrap, head, legend, bus } = ctx0, p = fig.payload;
    const R = p.rows.length, C = p.cols.length, H = fig.spec.height || 520;
    const nT = p.col_tracks.length, nRT = p.row_tracks.length, TH = 10;
    const showRowLabels = R <= 400;
    const M = { l: (showRowLabels ? 150 : 14) + nRT * (TH + 2), r: 10, t: nT * (TH + 2) + (p.groups.length ? 16 : 4), b: 26 };
    const cv = makeCanvas(wrap, H);
    let stat = "mean";
    const st = { mode: "box" };
    const off = document.createElement("canvas"); off.width = C; off.height = R;
    function paint() {
      const octx = off.getContext("2d"), img = octx.createImageData(C, R), d = img.data, L = lut(p.cmap);
      let vals = p.values, lo = p.vmin, hi = p.vmax;
      if (p.agg && stat !== "mean") { vals = p.agg[stat]; lo = Infinity; hi = -Infinity;
        for (let i = 0; i < vals.length; i++) if (isFinite(vals[i])) { lo = Math.min(lo, vals[i]); hi = Math.max(hi, vals[i]); } }
      st.lo = lo; st.hi = hi;
      const CAT = p.categorical ? p.categorical.colors.map(h => [parseInt(h.slice(1, 3), 16), parseInt(h.slice(3, 5), 16), parseInt(h.slice(5, 7), 16)]) : null;
      for (let i = 0; i < R * C; i++) {
        const s = p.states[i], o = i * 4; let rgb;
        if (CAT) rgb = CAT[vals[i]] || [220, 220, 220];
        else if (s !== 0) rgb = STATE_RGB[s] || [220, 220, 220];
        else { const v = vals[i]; if (!isFinite(v)) rgb = STATE_RGB[1];
          else { const k = Math.max(0, Math.min(255, Math.round((v - lo) / ((hi - lo) || 1) * 255))) * 3; rgb = [L[k], L[k + 1], L[k + 2]]; } }
        d[o] = rgb[0]; d[o + 1] = rgb[1]; d[o + 2] = rgb[2]; d[o + 3] = 255;
      }
      octx.putImageData(img, 0, 0);
    }
    paint();
    let view = { c0: 0, c1: C, r0: 0, r1: R }, drag = null;
    const box = () => ({ x: M.l, y: M.t, w: cv.w - M.l - M.r, h: H - M.t - M.b });
    const colAt = (mx, b) => Math.floor(view.c0 + (mx - b.x) / b.w * (view.c1 - view.c0));
    const rowAt = (my, b) => Math.floor(view.r0 + (my - b.y) / b.h * (view.r1 - view.r0));
    const colX = (j, b) => b.x + (j - view.c0) / (view.c1 - view.c0) * b.w;
    const rowY = (i, b) => b.y + (i - view.r0) / (view.r1 - view.r0) * b.h;
    const colSamples = j => p.agg && p.agg.col_members ? p.agg.col_members[j] : [p.col_ids[j]];
    const rowFeatures = i => p.row_members ? p.row_members[i] : [p.rows[i]];
    const rowIsSample = p.row_entity === "sample";
    const rowSelSet = () => rowIsSample ? bus.samples : bus.features;
    const selectRows = (ids, mode) => rowIsSample ? bus.set(ids, undefined, mode) : bus.set(undefined, ids, mode);
    function draw() {
      const c = cv.ctx, b = box(); c.clearRect(0, 0, cv.w, H);
      c.imageSmoothingEnabled = false;
      c.drawImage(off, view.c0, view.r0, view.c1 - view.c0, view.r1 - view.r0, b.x, b.y, b.w, b.h);
      const ja = Math.max(0, Math.floor(view.c0)), jb = Math.min(C, Math.ceil(view.c1));
      const ia = Math.max(0, Math.floor(view.r0)), ib = Math.min(R, Math.ceil(view.r1));
      // selection dimming
      if (bus.samples.size && p.col_selectable !== false) { c.fillStyle = css("--vm-dim");
        for (let j = ja; j < jb; j++) if (!colSamples(j).some(s => bus.samples.has(s))) { const xa = colX(j, b); c.fillRect(xa, b.y, colX(j + 1, b) - xa, b.h); } }
      if (rowSelSet().size) { c.fillStyle = css("--vm-dim"); const RS = rowSelSet();
        for (let i = ia; i < ib; i++) if (!rowFeatures(i).some(f => RS.has(f))) { const ya = rowY(i, b); c.fillRect(b.x, ya, b.w, rowY(i + 1, b) - ya); } }
      if (bus.filter) { c.fillStyle = css("--vm-panel"); c.globalAlpha = 0.9;
        for (let j = ja; j < jb; j++) if (!colSamples(j).some(s => bus.allowed(s))) { const xa = colX(j, b); c.fillRect(xa, b.y, colX(j + 1, b) - xa, b.h); }
        if (rowIsSample) for (let i = ia; i < ib; i++) if (!bus.allowed(p.rows[i])) { const ya = rowY(i, b); c.fillRect(b.x, ya, b.w, rowY(i + 1, b) - ya); }
        c.globalAlpha = 1; }
      // column tracks
      p.col_tracks.forEach((t, k) => { const yy = M.t - (nT - k) * (TH + 2) - (p.groups.length ? 0 : 0);
        for (let j = ja; j < jb; j++) { c.fillStyle = colorOf(t, j); const xa = colX(j, b); c.fillRect(xa, yy, Math.max(1, colX(j + 1, b) - xa), TH); }
        c.fillStyle = css("--vm-muted"); c.font = "10px " + css("--vm-font"); c.textAlign = "right"; c.textBaseline = "middle"; c.fillText(t.name, b.x - 4 - nRT * (TH + 2), yy + TH / 2); });
      // group separators and labels
      if (p.groups.length) { c.font = "11px " + css("--vm-font"); c.textBaseline = "bottom"; c.textAlign = "center";
        p.groups.forEach(g => { const xa = colX(g.start, b), xb = colX(g.end, b);
          if (xb < b.x || xa > b.x + b.w) return;
          c.strokeStyle = css("--vm-panel"); c.lineWidth = 2; c.beginPath(); c.moveTo(xa, b.y); c.lineTo(xa, b.y + b.h); c.stroke();
          c.fillStyle = css("--vm-fg"); const cx = (Math.max(xa, b.x) + Math.min(xb, b.x + b.w)) / 2; if (xb - xa > 30) c.fillText(g.name, cx, b.y - nT * (TH + 2) - 2); }); }
      // row tracks
      p.row_tracks.forEach((t, k) => { const xx = b.x - (nRT - k) * (TH + 2);
        for (let i = ia; i < ib; i++) { c.fillStyle = colorOf(t, i); const ya = rowY(i, b); c.fillRect(xx, ya, TH, Math.max(1, rowY(i + 1, b) - ya)); } });
      // row labels
      const rowPx = b.h / (view.r1 - view.r0);
      if (showRowLabels && rowPx >= 7) { c.font = Math.min(11, rowPx - 1) + "px " + css("--vm-font"); c.textAlign = "right"; c.textBaseline = "middle";
        for (let i = ia; i < ib; i++) { const sel = rowFeatures(i).some(f => rowSelSet().has(f));
          c.fillStyle = sel ? css("--vm-sel") : css("--vm-fg"); let lab = p.rows[i]; if (lab.length > 26) lab = lab.slice(0, 25) + "…";
          c.fillText(lab, b.x - 4 - nRT * (TH + 2), (rowY(i, b) + rowY(i + 1, b)) / 2); } }
      c.strokeStyle = css("--vm-axis"); c.lineWidth = 1; c.strokeRect(b.x + .5, b.y + .5, b.w, b.h);
      c.fillStyle = css("--vm-muted"); c.font = "11px " + css("--vm-font"); c.textAlign = "center"; c.textBaseline = "top";
      const nS = p.agg ? p.agg.cols_full : C;
      c.fillText(`${nS.toLocaleString()} samples` + (view.c1 - view.c0 < C ? ` · showing ${Math.round(view.c1 - view.c0)} columns` : ""), b.x + b.w / 2, b.y + b.h + 6);
      if (drag && drag.kind === "box") { c.strokeStyle = css("--vm-sel"); c.setLineDash([4, 3]); c.strokeRect(drag.x0, drag.y0, drag.x - drag.x0, drag.y - drag.y0); c.setLineDash([]); }
    }
    const STATE_LABEL = {}; (p.state_legend || []).forEach(s => STATE_LABEL[s.code] = s.label);
    function hoverHtml(i, j) {
      const k = i * C + j, s = p.states[k];
      if (p.agg) {
        return tipTable(p.rows[i], [["sample(s)", p.cols[j]], ["observed cells", p.agg.n[k]], ["block mean", p.agg.mean[k]],
          ["block max", p.agg.max[k]], ["prevalence", p.agg.prevalence[k]], ["non-observed cells", p.agg.missing[k]]]);
      }
      const cellSample = p.cell_samples ? p.cell_samples[i][j] : null;
      const rows = p.categorical ? [[p.encoding_x || "visit", p.cols[j]], ["state", p.categorical.categories[p.values[k]]], ["sample", cellSample]]
        : [["sample", p.cols[j]], [p.value_label, s === 0 ? p.values[k] : null], ["state", STATE_LABEL[s] || s]];
      p.col_tracks.forEach(t => rows.push([t.name, t.type === "categorical" ? (t.codes[j] >= 0 ? t.categories[t.codes[j]] : "NA") : t.values[j]]));
      p.row_tracks.forEach(t => rows.push([t.name, t.type === "categorical" ? (t.codes[i] >= 0 ? t.categories[t.codes[i]] : "NA") : t.values[i]]));
      if (p.row_members) rows.push(["features in row", p.row_members[i].length]);
      return tipTable(p.rows[i], rows);
    }
    const c = cv.c;
    c.addEventListener("mousedown", ev => { const [mx, my] = pos(ev, c);
      drag = st.mode === "pan" ? { kind: "pan", mx, my, v: Object.assign({}, view) } : { kind: "box", x0: mx, y0: my, x: mx, y: my, shift: ev.shiftKey, alt: ev.altKey }; });
    window.addEventListener("mousemove", ev => { if (!drag) return; const [mx, my] = pos(ev, c), b = box();
      if (drag.kind === "pan") { const dc = (mx - drag.mx) / b.w * (drag.v.c1 - drag.v.c0), dr = (my - drag.my) / b.h * (drag.v.r1 - drag.v.r0);
        let c0 = drag.v.c0 - dc, r0 = drag.v.r0 - dr; const cw = drag.v.c1 - drag.v.c0, rh = drag.v.r1 - drag.v.r0;
        c0 = Math.max(0, Math.min(C - cw, c0)); r0 = Math.max(0, Math.min(R - rh, r0)); view = { c0, c1: c0 + cw, r0, r1: r0 + rh }; }
      else { drag.x = mx; drag.y = my; } draw(); });
    window.addEventListener("mouseup", ev => { if (!drag) return; const d = drag; drag = null; if (d.kind !== "box") return; const b = box();
      const mode = d.shift || ev.shiftKey ? "add" : "replace";
      const inMatrix = d.x0 >= b.x && d.x0 <= b.x + b.w && d.y0 >= b.y - nT * (TH + 2) && d.y0 <= b.y + b.h;
      const onLabels = d.x0 < b.x && d.y0 >= b.y && d.y0 <= b.y + b.h;
      if (Math.abs(d.x - d.x0) < 3 && Math.abs(d.y - d.y0) < 3) {
        if (onLabels) { const i = rowAt(d.y0, b); if (i >= 0 && i < R) selectRows(rowFeatures(i), ev.shiftKey ? "toggle" : "replace"); return; }
        if (inMatrix && p.col_selectable === false) { const i = rowAt(d.y0, b), j = colAt(d.x0, b);
          const sm = p.cell_samples && i >= 0 && i < R && j >= 0 && j < C ? p.cell_samples[i][j] : null;
          if (sm) bus.set([sm], undefined, ev.shiftKey ? "toggle" : "replace"); else if (i >= 0 && i < R) selectRows(rowFeatures(i), ev.shiftKey ? "toggle" : "replace"); return; }
        if (inMatrix) { const j = colAt(d.x0, b); if (j >= 0 && j < C) bus.set(colSamples(j), undefined, ev.shiftKey ? "toggle" : "replace"); return; }
        draw(); return;
      }
      if (onLabels || d.alt || p.col_selectable === false) { let ia = rowAt(Math.min(d.y0, d.y), b), ib = rowAt(Math.max(d.y0, d.y), b); ia = Math.max(0, ia); ib = Math.min(R - 1, ib);
        const F = []; for (let i = ia; i <= ib; i++) F.push(...rowFeatures(i)); selectRows(F, mode); return; }
      let ja = colAt(Math.min(d.x0, d.x), b), jb = colAt(Math.max(d.x0, d.x), b); ja = Math.max(0, ja); jb = Math.min(C - 1, jb);
      const S = []; for (let j = ja; j <= jb; j++) S.push(...colSamples(j)); bus.set(S, undefined, mode); });
    c.addEventListener("mousemove", ev => { if (drag) return; const [mx, my] = pos(ev, c), b = box();
      if (mx < b.x || mx > b.x + b.w || my < b.y || my > b.y + b.h) { tip(ev, null); return; }
      const i = rowAt(my, b), j = colAt(mx, b); if (i < 0 || i >= R || j < 0 || j >= C) { tip(ev, null); return; } tip(ev, hoverHtml(i, j)); });
    c.addEventListener("mouseleave", () => tip(null, null));
    c.addEventListener("wheel", ev => { ev.preventDefault(); const [mx, my] = pos(ev, c), b = box(), f = Math.exp(ev.deltaY * 0.0015);
      const ac = view.c0 + (mx - b.x) / b.w * (view.c1 - view.c0), ar = view.r0 + (my - b.y) / b.h * (view.r1 - view.r0);
      const zx = !ev.altKey, zy = !ev.shiftKey;
      let cw = zx ? Math.min(C, Math.max(4, (view.c1 - view.c0) * f)) : view.c1 - view.c0, rh = zy ? Math.min(R, Math.max(4, (view.r1 - view.r0) * f)) : view.r1 - view.r0;
      let c0 = ac - (ac - view.c0) * cw / (view.c1 - view.c0), r0 = ar - (ar - view.r0) * rh / (view.r1 - view.r0);
      c0 = Math.max(0, Math.min(C - cw, c0)); r0 = Math.max(0, Math.min(R - rh, r0)); view = { c0, c1: c0 + cw, r0, r1: r0 + rh }; draw(); }, { passive: false });
    c.addEventListener("dblclick", () => { view = { c0: 0, c1: C, r0: 0, r1: R }; draw(); });
    modeButtons(head, [["box", "▭", "Select samples by dragging columns (alt-drag or drag labels selects rows; shift adds)"], ["pan", "✥", "Pan (wheel zooms; shift-wheel rows only, alt-wheel columns only)"]], st);
    if (p.agg) {
      const sel = el("select", { class: "vm-select", title: "Block statistic (multiscale aggregation)",
        onchange: e => { stat = e.target.value; paint(); draw(); renderLegend(); } },
        ["mean", "max", "prevalence"].map(s => el("option", { value: s, text: "block " + s })));
      head.insertBefore(sel, head.querySelector(".vm-tools"));
    }
    function renderLegend() {
      legend.innerHTML = "";
      if (p.categorical) { p.categorical.categories.forEach((c, k) => legend.appendChild(el("span", {}, [el("i", { style: `background:${p.categorical.colors[k]}` }), c])));
        p.row_tracks.forEach(t => { if (t && t.type === "categorical") legendFor(legend, t, bus, null); }); return; }
      legend.appendChild(el("span", {}, [(stat === "mean" ? p.value_label : "block " + stat) + ": " + fmt(st.lo),
        el("i", { class: "vm-ramp", style: `background:${rampCss(p.cmap)}` }), fmt(st.hi)]));
      [[1, "Missing (NA)"], [2, "Below detection"], [3, "Not assayed"]].forEach(([s, l]) => {
        if (rowIsSample) return; const rgb = STATE_RGB[s]; legend.appendChild(el("span", {}, [el("i", { style: `background:rgb(${rgb})` }), l])); });
      p.col_tracks.concat(p.row_tracks).forEach(t => { if (t.type === "categorical" && t.categories.length <= 14) legendFor(legend, t, bus, null); });
    }
    renderLegend();
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: true };
  }

  // ========================================================== COMPOSITION
  function compositionView(ctx0) {
    const { fig, wrap, head, legend, bus } = ctx0, p = fig.payload;
    const N = p.samples.length, T = p.taxa.length, H = fig.spec.height || 420, M = { l: 52, r: 10, t: 8, b: 64 };
    const cv = makeCanvas(wrap, H);
    const st = { mode: p.mode };
    const row = i => { const a = new Float32Array(T); for (let t = 0; t < T; t++) a[t] = p.matrix[i * T + t]; return a; };
    function mean(idx) { const a = new Float32Array(T); let k = 0;
      idx.forEach(i => { if (!p.assayed[i] || !bus.allowed(p.samples[i])) return; k++; for (let t = 0; t < T; t++) { const v = p.matrix[i * T + t]; if (isFinite(v)) a[t] += v; } });
      if (k) for (let t = 0; t < T; t++) a[t] /= k; return { v: a, n: k }; }
    let bars = [];
    function build() {
      bars = [];
      if (st.mode === "group" && p.groups) {
        const cats = [...new Set(p.groups)].sort();
        cats.forEach(g => { const idx = []; p.groups.forEach((x, i) => x === g && idx.push(i)); const m = mean(idx);
          bars.push({ label: g, sub: `n=${m.n}`, v: m.v, samples: idx.map(i => p.samples[i]).filter(s => bus.allowed(s)), ok: m.n > 0 }); });
        if (bus.samples.size) { const idx = []; p.samples.forEach((s, i) => bus.samples.has(s) && idx.push(i)); const m = mean(idx);
          if (m.n) bars.push({ label: "Selection", sub: `n=${m.n}`, v: m.v, samples: [], ok: true, isSel: true }); }
      } else p.samples.forEach((s, i) => bus.allowed(s) && bars.push({ label: s, v: row(i), samples: [s], ok: !!p.assayed[i] }));
    }
    const box = () => ({ x: M.l, y: M.t, w: cv.w - M.l - M.r, h: H - M.t - M.b });
    let hoverBar = -1, drag = null;
    function ymax() { if (p.relative) return 1; let m = 0; bars.forEach(b => { let s = 0; b.v.forEach(x => s += isFinite(x) ? x : 0); m = Math.max(m, s); }); return m || 1; }
    function draw() {
      build(); const c = cv.ctx, b = box(); c.clearRect(0, 0, cv.w, H);
      const ym = ymax(); drawAxes(c, b, { x0: 0, x1: 1, y0: 0, y1: ym }, { ylabel: p.relative ? "Relative abundance" : "Abundance" });
      c.clearRect(b.x + 1, b.y + b.h + 1, b.w, M.b - 1);
      const nb = bars.length, bw = b.w / nb, gap = nb < 60 ? Math.min(6, bw * 0.15) : 0;
      const relSel = bus.samples.size > 0 && st.mode !== "group";
      bars.forEach((bar, k) => { const x = b.x + k * bw + gap / 2, w = Math.max(0.5, bw - gap); let y = b.y + b.h;
        const dim = relSel && !bar.samples.some(s => bus.samples.has(s));
        c.globalAlpha = dim ? 0.22 : 1;
        if (!bar.ok) { c.fillStyle = css("--vm-grid"); c.fillRect(x, b.y, w, b.h); c.globalAlpha = 1; return; }
        for (let t = 0; t < T; t++) { const v = bar.v[t]; if (!(v > 0)) continue; const h = v / ym * b.h; c.fillStyle = p.colors[t]; c.fillRect(x, y - h, w, h + 0.3); y -= h; }
        c.globalAlpha = 1;
        if (bar.isSel || (relSel && !dim && st.mode !== "group" && nb < 400)) { c.strokeStyle = css("--vm-sel"); c.lineWidth = 1.5; c.strokeRect(x, b.y + b.h - (b.y + b.h - y), w, b.y + b.h - y); }
        if (k === hoverBar) { c.strokeStyle = css("--vm-fg"); c.lineWidth = 1; c.strokeRect(x + .5, b.y + .5, w - 1, b.h - 1); }
      });
      c.fillStyle = css("--vm-fg"); c.font = "11px " + css("--vm-font");
      if (nb <= 40) bars.forEach((bar, k) => { const x = b.x + (k + 0.5) * bw; c.save(); c.translate(x, b.y + b.h + 6);
        if (nb > 8) { c.rotate(-Math.PI / 4); c.textAlign = "right"; } else c.textAlign = "center"; c.textBaseline = "top";
        c.fillStyle = bar.isSel ? css("--vm-sel") : css("--vm-fg"); c.fillText(bar.label + (bar.sub && nb <= 8 ? ` (${bar.sub})` : ""), 0, 0); c.restore(); });
      else { c.textAlign = "center"; c.textBaseline = "top"; c.fillStyle = css("--vm-muted"); c.fillText(`${nb.toLocaleString()} samples`, b.x + b.w / 2, b.y + b.h + 8); }
      if (drag) { c.fillStyle = "rgba(213,94,0,0.12)"; c.fillRect(Math.min(drag.x0, drag.x), b.y, Math.abs(drag.x - drag.x0), b.h); }
    }
    const barAt = (mx, b) => { const k = Math.floor((mx - b.x) / (b.w / bars.length)); return k >= 0 && k < bars.length ? k : -1; };
    const c = cv.c;
    c.addEventListener("mousemove", ev => { const [mx, my] = pos(ev, c), b = box();
      if (drag) { drag.x = mx; draw(); return; }
      const k = my >= b.y && my <= b.y + b.h ? barAt(mx, b) : -1; if (k !== hoverBar) { hoverBar = k; draw(); }
      if (k < 0) { tip(ev, null); return; } const bar = bars[k];
      if (!bar.ok) { tip(ev, tipTable(bar.label, [["state", "Not assayed / no observed cells"]])); return; }
      const ym = ymax(); let acc = 0, which = -1; const yv = (b.y + b.h - my) / b.h * ym;
      for (let t = 0; t < T; t++) { const v = bar.v[t] > 0 ? bar.v[t] : 0; if (yv >= acc && yv < acc + v) { which = t; break; } acc += v; }
      const rows = []; if (bar.sub) rows.push(["samples", bar.sub]);
      if (which >= 0) rows.push([p.taxa[which], p.relative ? (bar.v[which] * 100).toFixed(1) + "%" : bar.v[which]]);
      const top = [...bar.v].map((v, t) => [v, t]).filter(a => a[0] > 0).sort((a, b2) => b2[0] - a[0]).slice(0, 5);
      top.forEach(([v, t]) => t !== which && rows.push([p.taxa[t], p.relative ? (v * 100).toFixed(1) + "%" : v]));
      tip(ev, tipTable(bar.label, rows)); });
    c.addEventListener("mouseleave", () => { hoverBar = -1; tip(null, null); draw(); });
    c.addEventListener("mousedown", ev => { const [mx] = pos(ev, c); drag = { x0: mx, x: mx, shift: ev.shiftKey }; });
    window.addEventListener("mouseup", ev => { if (!drag) return; const d = drag; drag = null; const b = box();
      const ka = barAt(Math.min(d.x0, d.x), b), kb = barAt(Math.max(d.x0, d.x), b);
      if (ka < 0 && kb < 0) { draw(); return; }
      const S = []; for (let k = Math.max(0, ka); k <= (kb < 0 ? bars.length - 1 : kb); k++) S.push(...bars[k].samples);
      if (!S.length) { draw(); return; }
      bus.set(S, undefined, Math.abs(d.x - d.x0) < 3 ? (ev.shiftKey ? "toggle" : "replace") : (d.shift ? "add" : "replace")); });
    if (p.groups) modeButtons(head, [["group", "Groups", "Mean per group (+ current selection)"], ["sample", "Samples", "One bar per sample"]], st, draw);
    p.taxa.forEach((t, k) => legend.appendChild(el("span", {}, [el("i", { style: `background:${p.colors[k]}` }), t])));
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: true };
  }

  // ============================================================ DIVERSITY
  function diversityView(ctx0) {
    const { fig, wrap, legend, bus } = ctx0, p = fig.payload;
    const n = p.values.length, cats = p.categories, H = fig.spec.height || 400, M = { l: 62, r: 12, t: 10, b: 34 };
    const cv = makeCanvas(wrap, H);
    const gi = p.groups.map(g => cats.indexOf(g));
    let lo = Infinity, hi = -Infinity; for (let i = 0; i < n; i++) if (isFinite(p.values[i])) { lo = Math.min(lo, p.values[i]); hi = Math.max(hi, p.values[i]); }
    const pad = (hi - lo || 1) * 0.06, view = { x0: 0, x1: 1, y0: lo - pad, y1: hi + pad };
    const jit = new Float32Array(n); for (let i = 0; i < n; i++) { const h = Math.sin(i * 12.9898) * 43758.5453; jit[i] = (h - Math.floor(h) - 0.5) * 0.36; }
    const q = (a, f) => { const k = (a.length - 1) * f, b0 = Math.floor(k); return a[b0] + (a[Math.min(b0 + 1, a.length - 1)] - a[b0]) * (k - b0); };
    const okD = i => isFinite(p.values[i]) && bus.allowed(p.ids[i]);
    const computeStats = () => cats.map((_, g) => { const a = []; for (let i = 0; i < n; i++) if (gi[i] === g && okD(i)) a.push(p.values[i]); a.sort((x, y) => x - y);
      if (!a.length) return null; const q1 = q(a, .25), q3 = q(a, .75), iqr = q3 - q1;
      return { q1, med: q(a, .5), q3, lo: a.find(v => v >= q1 - 1.5 * iqr), hi: [...a].reverse().find(v => v <= q3 + 1.5 * iqr), n: a.length }; });
    const box = () => ({ x: M.l, y: M.t, w: cv.w - M.l - M.r, h: H - M.t - M.b });
    const X = (i, b) => b.x + (gi[i] + 0.5 + jit[i]) / cats.length * b.w, Y = (v, b) => b.y + b.h - (v - view.y0) / (view.y1 - view.y0) * b.h;
    let drag = null, hover = -1;
    function draw() {
      const c = cv.ctx, b = box(); c.clearRect(0, 0, cv.w, H);
      drawAxes(c, b, view, { ylabel: p.ylabel }); c.clearRect(b.x + 1, b.y + b.h + 1, b.w, M.b - 1);
      const cw = b.w / cats.length, stats = computeStats();
      stats.forEach((s, g) => { if (!s) return; const cx = b.x + (g + .5) * cw, bw = Math.min(70, cw * .5);
        c.strokeStyle = css("--vm-fg"); c.lineWidth = 1;
        c.beginPath(); c.moveTo(cx, Y(s.lo, b)); c.lineTo(cx, Y(s.q1, b)); c.moveTo(cx, Y(s.q3, b)); c.lineTo(cx, Y(s.hi, b)); c.stroke();
        c.fillStyle = p.colors[g] + "33"; c.fillRect(cx - bw / 2, Y(s.q3, b), bw, Y(s.q1, b) - Y(s.q3, b)); c.strokeRect(cx - bw / 2, Y(s.q3, b), bw, Y(s.q1, b) - Y(s.q3, b));
        c.lineWidth = 2; c.beginPath(); c.moveTo(cx - bw / 2, Y(s.med, b)); c.lineTo(cx + bw / 2, Y(s.med, b)); c.stroke();
        c.fillStyle = css("--vm-fg"); c.font = "11px " + css("--vm-font"); c.textAlign = "center"; c.textBaseline = "top"; c.fillText(`${cats[g]} (n=${s.n})`, cx, b.y + b.h + 8); });
      const rel = bus.samples.size > 0;
      for (const pass of [0, 1]) for (let i = 0; i < n; i++) { if (!okD(i)) continue; const sel = rel && bus.samples.has(p.ids[i]);
        if ((pass === 1) !== sel) continue; c.globalAlpha = rel && !sel ? 0.2 : 0.9; c.fillStyle = p.colors[gi[i]];
        c.beginPath(); c.arc(X(i, b), Y(p.values[i], b), sel ? 3.6 : 2.8, 0, 6.2832); c.fill();
        if (sel) { c.strokeStyle = css("--vm-sel"); c.lineWidth = 1.2; c.stroke(); } }
      c.globalAlpha = 1;
      if (hover >= 0) { c.strokeStyle = css("--vm-fg"); c.beginPath(); c.arc(X(hover, b), Y(p.values[hover], b), 6, 0, 6.2832); c.stroke(); }
      if (p.test && !bus.filter) { c.fillStyle = css("--vm-muted"); c.textAlign = "right"; c.textBaseline = "top"; c.fillText(`${p.test.test}: p = ${fmt(p.test.pvalue)}`, b.x + b.w - 6, b.y + 4); }
      if (drag) { c.strokeStyle = css("--vm-sel"); c.setLineDash([4, 3]); c.strokeRect(drag.x0, drag.y0, drag.x - drag.x0, drag.y - drag.y0); c.setLineDash([]); }
    }
    function near(mx, my) { const b = box(); let best = -1, bd = 49; for (let i = 0; i < n; i++) { if (!okD(i)) continue; const d = (X(i, b) - mx) ** 2 + (Y(p.values[i], b) - my) ** 2; if (d < bd) { bd = d; best = i; } } return best; }
    const c = cv.c;
    c.addEventListener("mousedown", ev => { const [mx, my] = pos(ev, c); drag = { x0: mx, y0: my, x: mx, y: my, shift: ev.shiftKey }; });
    window.addEventListener("mousemove", ev => { if (!drag) return; const [mx, my] = pos(ev, c); drag.x = mx; drag.y = my; draw(); });
    window.addEventListener("mouseup", ev => { if (!drag) return; const d = drag; drag = null; const b = box();
      if (Math.abs(d.x - d.x0) < 3 && Math.abs(d.y - d.y0) < 3) { const i = near(d.x0, d.y0); if (i >= 0) bus.set([p.ids[i]], undefined, ev.shiftKey ? "toggle" : "replace"); else if (!ev.shiftKey) bus.clear(); return; }
      const xa = Math.min(d.x0, d.x), xb = Math.max(d.x0, d.x), ya = Math.min(d.y0, d.y), yb = Math.max(d.y0, d.y), S = [];
      for (let i = 0; i < n; i++) { if (!okD(i)) continue; const qx = X(i, b), qy = Y(p.values[i], b); if (qx >= xa && qx <= xb && qy >= ya && qy <= yb) S.push(p.ids[i]); }
      bus.set(S, undefined, d.shift ? "add" : "replace"); });
    c.addEventListener("mousemove", ev => { if (drag) return; const [mx, my] = pos(ev, c), i = near(mx, my); if (i !== hover) { hover = i; draw(); }
      if (i < 0) { tip(ev, null); return; } const rows = [[p.ylabel, p.values[i]], ["group", p.groups[i]]]; for (const k in (p.hover || {})) rows.push([k, p.hover[k][i]]); tip(ev, tipTable(p.ids[i], rows)); });
    c.addEventListener("mouseleave", () => { hover = -1; tip(null, null); draw(); });
    legendFor(legend, { type: "categorical", name: fig.spec.encoding.groupby || "group", categories: cats, colors: p.colors }, bus,
      k => bus.set(p.ids.filter((_, i) => gi[i] === k), undefined, "replace"));
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: true };
  }

  // ======================================================= RANK ABUNDANCE
  function rankView(ctx0) {
    const { fig, wrap, legend, bus } = ctx0, p = fig.payload, H = fig.spec.height || 400, M = { l: 62, r: 12, t: 8, b: 44 };
    const cv = makeCanvas(wrap, H);
    let xmax = 1, ylo = Infinity, yhi = -Infinity;
    p.series.forEach(s => { xmax = Math.max(xmax, s.y.length); s.y.forEach(v => { if (v > 0) { ylo = Math.min(ylo, v); yhi = Math.max(yhi, v); } }); });
    const view = { x0: 0, x1: Math.log10(xmax) + 0.05, y0: Math.log10(ylo) - 0.2, y1: Math.log10(yhi) + 0.2 };
    const box = () => ({ x: M.l, y: M.t, w: cv.w - M.l - M.r, h: H - M.t - M.b });
    const PX = (k, b) => b.x + (Math.log10(k + 1) - view.x0) / (view.x1 - view.x0) * b.w, PY = (v, b) => b.y + b.h - (Math.log10(v) - view.y0) / (view.y1 - view.y0) * b.h;
    let hov = null;
    function draw() { const c = cv.ctx, b = box(); c.clearRect(0, 0, cv.w, H); drawAxes(c, b, view, { xlog: true, ylog: true, xlabel: p.xlabel, ylabel: p.ylabel });
      c.save(); c.beginPath(); c.rect(b.x, b.y, b.w, b.h); c.clip();
      p.series.forEach((s, si) => { c.strokeStyle = p.colors[si]; c.lineWidth = 1.6; c.beginPath(); s.y.forEach((v, k) => { const x = PX(k, b), y = PY(v, b); k ? c.lineTo(x, y) : c.moveTo(x, y); }); c.stroke();
        if (bus.features.size) { c.fillStyle = css("--vm-sel"); s.ids.forEach((f, k) => { if (bus.features.has(f)) { c.beginPath(); c.arc(PX(k, b), PY(s.y[k], b), 3, 0, 6.2832); c.fill(); } }); } });
      if (hov) { c.fillStyle = css("--vm-fg"); c.beginPath(); c.arc(PX(hov.k, b), PY(p.series[hov.s].y[hov.k], b), 4, 0, 6.2832); c.fill(); }
      c.restore(); }
    function near(mx, my) { const b = box(); let best = null, bd = 64; p.series.forEach((s, si) => s.y.forEach((v, k) => { const d = (PX(k, b) - mx) ** 2 + (PY(v, b) - my) ** 2; if (d < bd) { bd = d; best = { s: si, k }; } })); return best; }
    const c = cv.c;
    c.addEventListener("mousemove", ev => { const [mx, my] = pos(ev, c); hov = near(mx, my); draw();
      if (!hov) { tip(ev, null); return; } const s = p.series[hov.s]; tip(ev, tipTable(s.ids[hov.k], [["group", s.name], ["rank", hov.k + 1], [p.ylabel, s.y[hov.k]]])); });
    c.addEventListener("mouseleave", () => { hov = null; tip(null, null); draw(); });
    c.addEventListener("click", ev => { if (!hov) return; bus.set(undefined, [p.series[hov.s].ids[hov.k]], ev.shiftKey ? "toggle" : "replace"); });
    if (p.series.length > 1) legendFor(legend, { type: "categorical", name: "group", categories: p.series.map(s => s.name), colors: p.colors }, bus, null);
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c };
  }

  // ================================================================ LINES
  // Generic curves (rarefaction: one per sample; accumulation: one per group with a band).
  function linesView(ctx0) {
    const { fig, wrap, legend, bus } = ctx0, p = fig.payload, H = fig.spec.height || 420, M = { l: 62, r: 12, t: 8, b: 44 };
    const cv = makeCanvas(wrap, H), S = p.series;
    const tx = v => p.xlog ? (v > 0 ? Math.log10(v) : NaN) : v, ty = v => p.ylog ? (v > 0 ? Math.log10(v) : NaN) : v;
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    S.forEach(s => { for (let k = 0; k < s.x.length; k++) { const a = tx(s.x[k]), b0 = ty(s.y[k]), hi = s.hi ? ty(s.hi[k]) : b0, lo = s.lo ? ty(s.lo[k]) : b0;
      if (isFinite(a)) { x0 = Math.min(x0, a); x1 = Math.max(x1, a); } if (isFinite(lo)) y0 = Math.min(y0, lo); if (isFinite(hi)) y1 = Math.max(y1, hi); } });
    if (!isFinite(x0)) { x0 = 0; x1 = 1; y0 = 0; y1 = 1; }
    if (!p.ylog) y0 = Math.min(0, y0);
    const view = { x0, x1: x1 + (x1 - x0) * 0.02, y0, y1: y1 + (y1 - y0) * 0.04 };
    const box = () => ({ x: M.l, y: M.t, w: cv.w - M.l - M.r, h: H - M.t - M.b });
    const PX = (v, b) => b.x + (tx(v) - view.x0) / (view.x1 - view.x0) * b.w, PY = (v, b) => b.y + b.h - (ty(v) - view.y0) / (view.y1 - view.y0) * b.h;
    const visible = s => !p.filterable || s.samples.some(x => bus.allowed(x));
    const isSel = s => s.samples.some(x => bus.samples.has(x));
    let hov = null;
    function draw() {
      const c = cv.ctx, b = box(); c.clearRect(0, 0, cv.w, H);
      drawAxes(c, b, view, { xlog: p.xlog, ylog: p.ylog, xlabel: p.xlabel, ylabel: p.ylabel });
      c.save(); c.beginPath(); c.rect(b.x, b.y, b.w, b.h); c.clip();
      const rel = bus.samples.size > 0, thin = S.length > 30;
      const order = S.map((s, i) => i).sort((a, b2) => (rel ? (isSel(S[a]) - isSel(S[b2])) : 0));
      for (const i of order) { const s = S[i]; if (!visible(s)) continue; const sel = rel && isSel(s);
        if (s.lo && s.hi) { c.globalAlpha = 0.15; c.fillStyle = p.colors[i]; c.beginPath();
          for (let k = 0; k < s.x.length; k++) { const X = PX(s.x[k], b), Y = PY(s.hi[k], b); k ? c.lineTo(X, Y) : c.moveTo(X, Y); }
          for (let k = s.x.length - 1; k >= 0; k--) c.lineTo(PX(s.x[k], b), PY(s.lo[k], b)); c.closePath(); c.fill(); }
        c.globalAlpha = rel ? (sel ? 1 : 0.12) : (thin ? 0.55 : 1);
        c.strokeStyle = sel && thin ? css("--vm-sel") : p.colors[i]; c.lineWidth = sel ? 2.2 : thin ? 1 : 1.8; c.beginPath();
        for (let k = 0; k < s.x.length; k++) { const X = PX(s.x[k], b), Y = PY(s.y[k], b); if (!isFinite(X) || !isFinite(Y)) continue; k ? c.lineTo(X, Y) : c.moveTo(X, Y); }
        c.stroke(); }
      c.globalAlpha = 1;
      if (hov) { c.fillStyle = css("--vm-fg"); c.beginPath(); c.arc(PX(S[hov.s].x[hov.k], b), PY(S[hov.s].y[hov.k], b), 4, 0, 6.2832); c.fill(); }
      c.restore();
    }
    function near(mx, my) { const b = box(); let best = null, bd = 100;
      S.forEach((s, si) => { if (!visible(s)) return; for (let k = 0; k < s.x.length; k++) { const d = (PX(s.x[k], b) - mx) ** 2 + (PY(s.y[k], b) - my) ** 2; if (d < bd) { bd = d; best = { s: si, k }; } } });
      return best; }
    const c = cv.c;
    c.addEventListener("mousemove", ev => { const [mx, my] = pos(ev, c); const h = near(mx, my); hov = h; draw();
      if (!h) { tip(ev, null); return; } const s = S[h.s];
      tip(ev, tipTable(s.name, [[p.xlabel, s.x[h.k]], [p.ylabel, s.y[h.k]], s.lo ? ["95% band", `${fmt(s.lo[h.k])} – ${fmt(s.hi[h.k])}`] : null,
        s.samples.length > 1 ? ["samples", s.samples.length] : null])); });
    c.addEventListener("mouseleave", () => { hov = null; tip(null, null); draw(); });
    c.addEventListener("click", ev => { if (!hov) { if (!ev.shiftKey) bus.clear(); return; } bus.set(S[hov.s].samples, undefined, ev.shiftKey ? "toggle" : "replace"); });
    if (p.legend) legendFor(legend, { type: "categorical", name: p.legend.name, categories: p.legend.categories, colors: p.legend.colors }, bus,
      k => bus.set([].concat(...S.filter(s => s.category === k).map(s => s.samples)), undefined, "replace"));
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: !!p.filterable };
  }

  // ================================================================ UPSET
  function upsetView(ctx0) {
    const { fig, wrap, bus } = ctx0, p = fig.payload, I = p.intersections, K = p.sets.length;
    const H = fig.spec.height || 440, cv = makeCanvas(wrap, H);
    const RH = 22, matH = K * RH, M = { l: 150, r: 10, t: 14, b: 10 };
    const sets = I.map(it => new Set(it.sets));
    let hov = -1;
    const geo = () => { const w = cv.w - M.l - M.r, barH = H - M.t - M.b - matH - 8; return { x: M.l, w, colW: w / Math.max(I.length, 1), barTop: M.t, barH, matTop: M.t + barH + 8 }; };
    function draw() {
      const c = cv.ctx, g = geo(); c.clearRect(0, 0, cv.w, H);
      const maxS = Math.max(1, ...I.map(i => i.size)), maxSet = Math.max(1, ...p.set_sizes);
      c.font = "11px " + css("--vm-font");
      c.strokeStyle = css("--vm-grid"); niceTicks(0, maxS, 4).forEach(v => { const y = g.barTop + g.barH - v / maxS * g.barH;
        c.beginPath(); c.moveTo(g.x, y + .5); c.lineTo(g.x + g.w, y + .5); c.stroke(); c.fillStyle = css("--vm-muted"); c.textAlign = "right"; c.textBaseline = "middle"; c.fillText(fmt(v), g.x - 4, y); });
      I.forEach((it, k) => { const cx = g.x + (k + .5) * g.colW, bw = Math.min(28, g.colW * .7), h = it.size / maxS * g.barH;
        c.fillStyle = k === hov ? css("--vm-accent") : css("--vm-fg"); c.globalAlpha = bus.features.size ? 0.35 : 1;
        c.fillRect(cx - bw / 2, g.barTop + g.barH - h, bw, h); c.globalAlpha = 1;
        if (bus.features.size) { const ns = it.features.reduce((a, f) => a + bus.features.has(f), 0);
          if (ns) { const hs = ns / maxS * g.barH; c.fillStyle = css("--vm-sel"); c.fillRect(cx - bw / 2, g.barTop + g.barH - hs, bw, hs); } }
        c.fillStyle = css("--vm-muted"); c.textAlign = "center"; c.textBaseline = "bottom"; if (g.colW > 16) c.fillText(it.size, cx, g.barTop + g.barH - h - 2);
        for (let s = 0; s < K; s++) { const y = g.matTop + (s + .5) * RH; c.fillStyle = sets[k].has(s) ? css("--vm-fg") : css("--vm-grid");
          c.beginPath(); c.arc(cx, y, Math.min(6, g.colW * .3), 0, 6.2832); c.fill(); }
        const ys = it.sets.slice().sort((a, b) => a - b); if (ys.length > 1) { c.strokeStyle = css("--vm-fg"); c.lineWidth = 2; c.beginPath();
          c.moveTo(cx, g.matTop + (ys[0] + .5) * RH); c.lineTo(cx, g.matTop + (ys[ys.length - 1] + .5) * RH); c.stroke(); } });
      p.sets.forEach((name, s) => { const y = g.matTop + (s + .5) * RH, w = p.set_sizes[s] / maxSet * (M.l - 70);
        c.fillStyle = p.colors[s]; c.fillRect(M.l - 8 - w, y - 6, w, 12);
        c.fillStyle = css("--vm-fg"); c.textAlign = "left"; c.textBaseline = "middle"; c.fillText(`${name} (${p.set_sizes[s]})`, 4, y); });
      if (p.hidden) { c.fillStyle = css("--vm-muted"); c.textAlign = "right"; c.textBaseline = "top"; c.fillText(`+${p.hidden} features in smaller intersections`, g.x + g.w, 0); }
    }
    const at = mx => { const g = geo(), k = Math.floor((mx - g.x) / g.colW); return k >= 0 && k < I.length ? k : -1; };
    const c = cv.c;
    c.addEventListener("mousemove", ev => { const [mx] = pos(ev, c), k = at(mx); if (k !== hov) { hov = k; draw(); }
      if (k < 0) { tip(ev, null); return; } const it = I[k];
      tip(ev, tipTable(it.sets.map(s => p.sets[s]).join(" ∩ ") + (it.sets.length < K ? " only" : ""),
        [["features", it.size], ["selected", it.features.filter(f => bus.features.has(f)).length], ["e.g.", it.features.slice(0, 3).join(", ")]])); });
    c.addEventListener("mouseleave", () => { hov = -1; tip(null, null); draw(); });
    c.addEventListener("click", ev => { const [mx] = pos(ev, c), k = at(mx); if (k < 0) { if (!ev.shiftKey) bus.clear(); return; }
      bus.set(undefined, I[k].features, ev.shiftKey ? "add" : "replace"); });
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: false };
  }

  // ================================================================ TREE
  // Phylogeny with rectangular / circular / unrooted layouts, annotation columns or rings,
  // clade selection (→ features), collapse on double-click and a live clade summary.
  function treeView(ctx0) {
    const { fig, wrap, head, legend, bus } = ctx0, p = fig.payload, N = p.parent.length, H = fig.spec.height || 640;
    const cv = makeCanvas(wrap, H), info = el("div", { class: "vm-note", style: "min-height:2.4em;margin-top:4px" });
    wrap.parentNode.insertBefore(info, legend);
    const kids = Array.from({ length: N }, () => []);
    for (let i = 0; i < N; i++) if (p.parent[i] >= 0) kids[p.parent[i]].push(i);
    const root = p.parent.indexOf(-1), isTip = i => p.is_tip[i] === 1;
    const post = []; { const st = [root]; while (st.length) { const v = st.pop(); post.push(v); for (const c of kids[v]) st.push(c); } post.reverse(); }
    const tipsUnder = new Array(N); for (const v of post) tipsUnder[v] = isTip(v) ? [p.names[v]] : [].concat(...kids[v].map(c => tipsUnder[c]));
    const collapsed = new Set();
    const st = { layout: p.layout || "rectangular", mode: "select" };
    let view = null, hover = -1, selClade = -1;
    const nT = p.tracks.length, TW = 12;
    const M = { l: 10, r: 10, t: 10, b: 26 };
    function geom() {
      const L = p.layouts[st.layout], b = { x: M.l, y: M.t, w: cv.w - M.l - M.r, h: H - M.t - M.b };
      let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
      for (let i = 0; i < N; i++) { x0 = Math.min(x0, L.x[i]); x1 = Math.max(x1, L.x[i]); y0 = Math.min(y0, L.y[i]); y1 = Math.max(y1, L.y[i]); }
      if (st.layout === "rectangular") { b.w -= nT * (TW + 2) + (p.n_tips <= 150 ? 120 : 8); }
      const ring = st.layout === "circular" ? nT * (TW + 2) + 6 : 0;
      const sx = (b.w - 2 * ring) / ((x1 - x0) || 1), sy = (b.h - 2 * ring) / ((y1 - y0) || 1);
      const s = st.layout === "rectangular" ? null : Math.min(sx, sy);
      return { L, b, x0, x1, y0, y1, sx: s || sx, sy: s || sy, ring };
    }
    function P(g, i) {
      const v = view || { dx: 0, dy: 0, k: 1 };
      const cx = g.b.x + g.b.w / 2, cy = g.b.y + g.b.h / 2;
      let x, y;
      if (st.layout === "rectangular") { x = g.b.x + (g.L.x[i] - g.x0) * g.sx; y = g.b.y + (g.L.y[i] - g.y0) * g.sy; }
      else { x = cx + (g.L.x[i] - (g.x0 + g.x1) / 2) * g.sx; y = cy + (g.L.y[i] - (g.y0 + g.y1) / 2) * g.sy; }
      return [cx + (x - cx) * v.k + v.dx, cy + (y - cy) * v.k + v.dy];
    }
    const hidden = new Uint8Array(N);
    function recomputeHidden() { hidden.fill(0); for (const c of collapsed) { const stck = [...kids[c]]; while (stck.length) { const v = stck.pop(); hidden[v] = 1; stck.push(...kids[v]); } } }
    function selectedMask() {
      const m = new Uint8Array(N); if (!bus.features.size) return m;
      for (const v of post) m[v] = isTip(v) ? (bus.features.has(p.names[v]) ? 1 : 0) : (kids[v].length && kids[v].every(c => m[c]) ? 1 : 0);
      return m;
    }
    function draw() {
      const c = cv.ctx, g = geom(); c.clearRect(0, 0, cv.w, H);
      const sel = selectedMask(), anySel = bus.features.size > 0, fg = css("--vm-fg"), muted = css("--vm-axis"), sc = css("--vm-sel");
      c.lineWidth = N > 20000 ? 0.6 : 1;
      const edge = (v) => {
        const u = p.parent[v]; if (u < 0 || hidden[v]) return;
        c.strokeStyle = anySel ? (sel[v] ? sc : muted) : fg; c.globalAlpha = anySel && !sel[v] ? 0.45 : 1;
        const [x1, y1] = P(g, v), [x0, y0] = P(g, u);
        c.beginPath();
        if (st.layout === "rectangular") { c.moveTo(x0, y1); c.lineTo(x1, y1); }
        else if (st.layout === "circular") { const k = view ? view.k : 1, cx = g.b.x + g.b.w / 2 + (view ? view.dx : 0), cy = g.b.y + g.b.h / 2 + (view ? view.dy : 0);
          const r0 = p.depth[u] * g.sx * k, th = p.theta[v]; c.moveTo(cx + r0 * Math.cos(th), cy + r0 * Math.sin(th)); c.lineTo(x1, y1); }
        else { c.moveTo(x0, y0); c.lineTo(x1, y1); }
        c.stroke();
      };
      for (let v = 0; v < N; v++) edge(v);
      // connectors
      c.globalAlpha = anySel ? 0.45 : 1; c.strokeStyle = anySel ? muted : fg;
      for (let u = 0; u < N; u++) { if (!kids[u].length || hidden[u] || collapsed.has(u)) continue;
        if (st.layout === "rectangular") { const ys = kids[u].map(k2 => P(g, k2)[1]), [xu] = P(g, u); c.beginPath(); c.moveTo(xu, Math.min(...ys)); c.lineTo(xu, Math.max(...ys)); c.stroke(); }
        else if (st.layout === "circular") { const k = view ? view.k : 1, cx = g.b.x + g.b.w / 2 + (view ? view.dx : 0), cy = g.b.y + g.b.h / 2 + (view ? view.dy : 0);
          const r = p.depth[u] * g.sx * k, ths = kids[u].map(k2 => p.theta[k2]); if (r > 0) { c.beginPath(); c.arc(cx, cy, r, Math.min(...ths), Math.max(...ths)); c.stroke(); } } }
      c.globalAlpha = 1;
      // collapsed clades as triangles
      for (const u of collapsed) { if (hidden[u]) continue; const [x, y] = P(g, u); const n = tipsUnder[u].length, h = Math.min(30, 4 + Math.sqrt(n) * 2);
        c.fillStyle = css("--vm-accent"); c.globalAlpha = 0.35; c.beginPath(); c.moveTo(x, y); c.lineTo(x + 28, y - h / 2); c.lineTo(x + 28, y + h / 2); c.closePath(); c.fill(); c.globalAlpha = 1;
        c.fillStyle = fg; c.font = "10px " + css("--vm-font"); c.textAlign = "left"; c.textBaseline = "middle"; c.fillText(`${n} tips`, x + 31, y); }
      // annotation tracks: columns (rectangular) or rings (circular)
      const tipPx = st.layout === "rectangular" ? g.sy * (view ? view.k : 1) : 0;
      for (let v = 0; v < N; v++) { if (!isTip(v) || hidden[v]) continue;
        const [x, y] = P(g, v);
        p.tracks.forEach((t, k) => { c.fillStyle = colorOf(t, v);
          if (st.layout === "rectangular") { const xx = g.b.x + g.b.w + 6 + k * (TW + 2); c.fillRect(xx, y - Math.max(tipPx, 1) / 2, TW, Math.max(tipPx, 1)); }
          else if (st.layout === "circular") { const kk = view ? view.k : 1, cx = g.b.x + g.b.w / 2 + (view ? view.dx : 0), cy = g.b.y + g.b.h / 2 + (view ? view.dy : 0);
            const r = (g.x1 - g.x0) / 2 * g.sx * kk + 4 + k * (TW + 2), th = p.theta[v], dth = Math.PI * 2 / p.n_tips;
            c.beginPath(); c.arc(cx, cy, r + TW, th - dth / 2, th + dth / 2); c.arc(cx, cy, r, th + dth / 2, th - dth / 2, true); c.fill(); } });
        if (sel[v] || (hover === v)) { c.fillStyle = sel[v] ? sc : fg; c.beginPath(); c.arc(x, y, 2.6, 0, 6.2832); c.fill(); }
        else if (!p.in_data[v] && N < 3000) { c.strokeStyle = muted; c.beginPath(); c.arc(x, y, 1.8, 0, 6.2832); c.stroke(); }
        if (st.layout === "rectangular" && tipPx >= 9) { c.fillStyle = sel[v] ? sc : fg; c.font = Math.min(11, tipPx - 1) + "px " + css("--vm-font");
          c.textAlign = "left"; c.textBaseline = "middle"; c.fillText(p.names[v], g.b.x + g.b.w + 10 + nT * (TW + 2), y); } }
      if (hover >= 0 && !isTip(hover)) { const [x, y] = P(g, hover); c.strokeStyle = sc; c.lineWidth = 2; c.beginPath(); c.arc(x, y, 5, 0, 6.2832); c.stroke(); }
      // scale bar
      if (st.layout !== "unrooted" || true) { const k = view ? view.k : 1, unit = niceTicks(0, (g.x1 - g.x0) / 5, 1)[1] || (g.x1 - g.x0) / 5, px = unit * g.sx * k;
        c.strokeStyle = fg; c.lineWidth = 1.5; c.beginPath(); c.moveTo(M.l, H - 12); c.lineTo(M.l + px, H - 12); c.stroke();
        c.fillStyle = fg; c.font = "10px " + css("--vm-font"); c.textAlign = "left"; c.textBaseline = "middle"; c.fillText(fmt(unit) + " subst./site", M.l + px + 6, H - 12); }
      summary();
    }
    function summary() {
      const S = selClade >= 0 ? tipsUnder[selClade] : (bus.features.size ? p.ids.filter(t => bus.features.has(t)) : null);
      if (!S || !S.length) { info.textContent = "Click a branch to select its clade (shift adds), double-click to collapse/expand. Tips outside the dataset are hollow."; return; }
      const idx = S.map(n => p.names.indexOf(n)).filter(i => i >= 0);
      const inData = idx.filter(i => p.in_data[i]).length;
      const parts = [`<b>${S.length.toLocaleString()} tips</b> (${inData} in dataset)`];
      if (selClade >= 0 && isFinite(p.support[selClade])) parts.push(`support ${fmt(p.support[selClade])}`);
      if (p.group_prev && p.groups.length) {
        const gp = p.groups.map((gname, k) => { const vals = idx.map(i => p.group_prev[i * p.groups.length + k]).filter(isFinite);
          return `${esc(gname)} ${vals.length ? (vals.reduce((a, b) => a + b, 0) / vals.length * 100).toFixed(1) + "%" : "—"}`; });
        parts.push("mean prevalence: " + gp.join(" · "));
      }
      if (p.host) { const cnt = {}; idx.forEach(i => { const h = p.host[i]; if (h) cnt[h] = (cnt[h] || 0) + 1; });
        const top = Object.entries(cnt).sort((a, b) => b[1] - a[1]).slice(0, 3); if (top.length) parts.push("hosts: " + top.map(([h, n]) => `${esc(h)} (${n})`).join(", ")); }
      const fam = p.tracks.find(t => t.name === "family");
      if (fam) { const cnt = {}; idx.forEach(i => { const k = fam.codes[i]; if (k >= 0) cnt[fam.categories[k]] = (cnt[fam.categories[k]] || 0) + 1; });
        const top = Object.entries(cnt).sort((a, b) => b[1] - a[1]).slice(0, 3); if (top.length) parts.push("families: " + top.map(([h, n]) => `${esc(h)} (${n})`).join(", ")); }
      info.innerHTML = parts.join(" · ");
    }
    let grid = null;
    function nearest(mx, my) { const g = geom(); let best = -1, bd = 64;
      for (let v = 0; v < N; v++) { if (hidden[v]) continue; const [x, y] = P(g, v), d = (x - mx) ** 2 + (y - my) ** 2; if (d < bd) { bd = d; best = v; } }
      if (best < 0 && st.layout === "rectangular") { // branch hit: horizontal segment of v
        for (let v = 0; v < N; v++) { const u = p.parent[v]; if (u < 0 || hidden[v]) continue; const [x1, y1] = P(g, v), [x0] = P(g, u);
          if (Math.abs(my - y1) < 4 && mx >= x0 - 2 && mx <= x1 + 2) return v; } }
      return best; }
    void grid;
    const c = cv.c; let drag = null;
    c.addEventListener("mousemove", ev => { const [mx, my] = pos(ev, c);
      if (drag) { view = { ...view, dx: drag.v.dx + mx - drag.x, dy: drag.v.dy + my - drag.y }; draw(); return; }
      const v = nearest(mx, my); if (v !== hover) { hover = v; draw(); }
      if (v < 0) { tip(ev, null); return; }
      tip(ev, tipTable(isTip(v) ? p.names[v] : `clade (${tipsUnder[v].length} tips)`, [["branch length", p.length[v]], ["root distance", p.depth[v]],
        !isTip(v) ? ["support", p.support[v]] : null, isTip(v) ? ["in dataset", p.in_data[v] ? "yes" : "no"] : null,
        ...p.tracks.map(t => isTip(v) ? [t.name, t.type === "categorical" ? (t.codes[v] >= 0 ? t.categories[t.codes[v]] : "NA") : t.values[v]] : null)])); });
    c.addEventListener("mouseleave", () => { hover = -1; tip(null, null); draw(); });
    c.addEventListener("mousedown", ev => { if (st.mode !== "pan") return; const [x, y] = pos(ev, c); view = view || { dx: 0, dy: 0, k: 1 }; drag = { x, y, v: { ...view } }; });
    window.addEventListener("mouseup", () => { drag = null; });
    c.addEventListener("click", ev => { if (st.mode === "pan") return; const v = hover;
      if (v < 0) { if (!ev.shiftKey) { selClade = -1; bus.clear(); } return; }
      selClade = isTip(v) ? -1 : v; bus.set(undefined, tipsUnder[v], ev.shiftKey ? "add" : "replace"); });
    c.addEventListener("dblclick", ev => { if (hover >= 0 && !isTip(hover)) { collapsed.has(hover) ? collapsed.delete(hover) : collapsed.add(hover); recomputeHidden(); draw(); }
      else { view = null; draw(); } ev.preventDefault(); });
    c.addEventListener("wheel", ev => { ev.preventDefault(); const [mx, my] = pos(ev, c), g = geom(); view = view || { dx: 0, dy: 0, k: 1 };
      const f = Math.exp(-ev.deltaY * 0.0015), cx = g.b.x + g.b.w / 2, cy = g.b.y + g.b.h / 2;
      const k = Math.max(0.5, Math.min(400, view.k * f)), r = k / view.k;
      view = { k, dx: (mx - cx) - ((mx - cx) - view.dx) * r, dy: (my - cy) - ((my - cy) - view.dy) * r }; draw(); }, { passive: false });
    const lay = el("select", { class: "vm-select", title: "Tree layout", onchange: e => { st.layout = e.target.value; view = null; draw(); } },
      ["rectangular", "circular", "unrooted"].map(l => { const o = el("option", { value: l, text: l }); if (l === st.layout) o.selected = true; return o; }));
    head.insertBefore(lay, head.querySelector(".vm-tools"));
    modeButtons(head, [["select", "↖", "Click a branch to select its clade; double-click to collapse"], ["pan", "✥", "Pan (wheel zooms; double-click background resets)"]], st);
    p.tracks.forEach(t => { if (t.type === "categorical") legendFor(legend, t, bus, k => bus.set(undefined, p.ids.filter(n => { const i = p.names.indexOf(n); return t.codes[i] === k; }), "replace"));
      else legendFor(legend, t, bus, null); });
    bus.on(() => { if (!bus.features.size) selClade = -1; draw(); });
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: false };
  }

  // ======================================================= TRAJECTORIES
  // Per-subject time series with explicit missing visits and non-observed states.
  function trajView(ctx0) {
    const { fig, wrap, legend, bus } = ctx0, p = fig.payload, H = fig.spec.height || 420, M = { l: 62, r: 14, t: 10, b: 44 };
    const cv = makeCanvas(wrap, H), V = p.visits.length, S = p.series;
    let lo = Infinity, hi = -Infinity;
    S.forEach(s => s.y.forEach(v => { if (isFinite(v)) { lo = Math.min(lo, v); hi = Math.max(hi, v); } }));
    (p.summary || []).forEach(s => s.q3.forEach(v => { if (isFinite(v)) hi = Math.max(hi, v); }));
    if (!isFinite(lo)) { lo = 0; hi = 1; }
    lo = Math.min(0, lo);
    const view = { x0: -0.4, x1: V - 0.6, y0: lo - (hi - lo) * 0.06, y1: hi + (hi - lo) * 0.06 };
    const box = () => ({ x: M.l, y: M.t, w: cv.w - M.l - M.r, h: H - M.t - M.b });
    const X = (k, b) => b.x + (k - view.x0) / (view.x1 - view.x0) * b.w, Y = (v, b) => b.y + b.h - (v - view.y0) / (view.y1 - view.y0) * b.h;
    const visible = s => s.samples.some(x => x && bus.allowed(x)) || !bus.filter;
    const isSel = s => s.samples.some(x => x && bus.samples.has(x));
    let hov = null;
    function draw() {
      const c = cv.ctx, b = box(); c.clearRect(0, 0, cv.w, H);
      drawAxes(c, b, view, { ylabel: p.ylabel }); c.clearRect(b.x + 1, b.y + b.h + 1, b.w, M.b - 1);
      c.fillStyle = css("--vm-fg"); c.font = "11px " + css("--vm-font"); c.textAlign = "center"; c.textBaseline = "top";
      p.visits.forEach((v, k) => c.fillText(v, X(k, b), b.y + b.h + 6)); c.fillText(p.xlabel, b.x + b.w / 2, b.y + b.h + 24);
      c.save(); c.beginPath(); c.rect(b.x, b.y - 6, b.w, b.h + 12); c.clip();
      (p.summary || []).forEach(s => { c.fillStyle = s.color; c.globalAlpha = 0.15; c.beginPath();
        for (let k = 0; k < V; k++) c[k ? "lineTo" : "moveTo"](X(k, b), Y(isFinite(s.q3[k]) ? s.q3[k] : 0, b));
        for (let k = V - 1; k >= 0; k--) c.lineTo(X(k, b), Y(isFinite(s.q1[k]) ? s.q1[k] : 0, b)); c.closePath(); c.fill(); });
      const rel = bus.samples.size > 0;
      const order = S.map((_, i) => i).sort((a, b2) => rel ? isSel(S[a]) - isSel(S[b2]) : 0);
      for (const i of order) { const s = S[i]; if (!visible(s)) continue; const sel = rel && isSel(s), col = s.category >= 0 ? p.colors[s.category] : css("--vm-accent");
        c.globalAlpha = rel ? (sel ? 1 : 0.12) : (S.length > 60 ? 0.35 : 0.7); c.strokeStyle = sel ? css("--vm-sel") : col; c.lineWidth = sel ? 2 : 1;
        c.beginPath(); let pen = false;
        for (let k = 0; k < V; k++) { const v = s.y[k]; if (!isFinite(v)) { pen = false; continue; } const x = X(k, b), y = Y(v, b); pen ? c.lineTo(x, y) : c.moveTo(x, y); pen = true; }
        c.stroke();
        for (let k = 0; k < V; k++) { const x = X(k, b), stt = s.state[k];
          if (stt === 0) { c.fillStyle = col; c.beginPath(); c.arc(x, Y(s.y[k], b), sel ? 3.2 : 2.2, 0, 6.2832); c.fill(); }
          else if (stt === 255) { c.strokeStyle = css("--vm-axis"); c.beginPath(); c.arc(x, b.y + b.h, 3, 0, 6.2832); c.stroke(); }
          else if (stt === 3) { c.strokeStyle = "#b0b0b0"; c.strokeRect(x - 2.5, b.y + b.h - 8, 5, 5); }
          else { c.strokeStyle = stt === 2 ? "#c9a227" : "#9e9e9e"; c.beginPath(); c.moveTo(x - 3, b.y + b.h - 4); c.lineTo(x + 3, b.y + b.h - 10); c.stroke(); } } }
      c.globalAlpha = 1;
      (p.summary || []).forEach(s => { c.strokeStyle = s.color; c.lineWidth = 2.6; c.beginPath(); let pen = false;
        for (let k = 0; k < V; k++) { const v = s.median[k]; if (!isFinite(v)) { pen = false; continue; } const x = X(k, b), y = Y(v, b); pen ? c.lineTo(x, y) : c.moveTo(x, y); pen = true; } c.stroke(); });
      if (hov) { c.strokeStyle = css("--vm-fg"); c.lineWidth = 1.5; c.beginPath(); c.arc(X(hov.k, b), isFinite(S[hov.s].y[hov.k]) ? Y(S[hov.s].y[hov.k], b) : b.y + b.h, 5, 0, 6.2832); c.stroke(); }
      c.restore();
    }
    const STL = { 0: "observed", 1: "missing (NA)", 2: "below detection", 3: "not assayed", 4: "filtered", 255: "visit not sampled" };
    function near(mx, my) { const b = box(); let best = null, bd = 64;
      S.forEach((s, si) => { if (!visible(s)) return; for (let k = 0; k < V; k++) { const y = isFinite(s.y[k]) ? Y(s.y[k], b) : b.y + b.h - 4, d = (X(k, b) - mx) ** 2 + (y - my) ** 2; if (d < bd) { bd = d; best = { s: si, k }; } } }); return best; }
    const c = cv.c;
    c.addEventListener("mousemove", ev => { const [mx, my] = pos(ev, c); hov = near(mx, my); draw();
      if (!hov) { tip(ev, null); return; } const s = S[hov.s];
      tip(ev, tipTable(s.name, [[p.xlabel, p.visits[hov.k]], ["state", STL[s.state[hov.k]]], [p.ylabel, s.state[hov.k] === 0 ? s.y[hov.k] : null], ["sample", s.samples[hov.k]],
        s.category >= 0 ? ["group", p.categories[s.category]] : null])); });
    c.addEventListener("mouseleave", () => { hov = null; tip(null, null); draw(); });
    c.addEventListener("click", ev => { if (!hov) { if (!ev.shiftKey) bus.clear(); return; } bus.set(S[hov.s].samples.filter(Boolean), undefined, ev.shiftKey ? "add" : "replace"); });
    if (p.categories.length > 1) legendFor(legend, { type: "categorical", name: fig.spec.encoding.groupby || "group", categories: p.categories, colors: p.colors }, bus,
      k => bus.set([].concat(...S.filter(s => s.category === k).map(s => s.samples.filter(Boolean))), undefined, "replace"));
    legend.appendChild(el("span", { text: "○ on axis: visit not sampled · □: not assayed · ╱: missing / below detection" }));
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: true };
  }

  // ================================================================ GEO MAP
  function geoView(ctx0) {
    const { fig, wrap, legend, bus } = ctx0, p = fig.payload, H = fig.spec.height || 460, n = p.lat.length;
    const cv = makeCanvas(wrap, H);
    let lo0 = Infinity, lo1 = -Infinity, la0 = Infinity, la1 = -Infinity;
    for (let i = 0; i < n; i++) { lo0 = Math.min(lo0, p.lon[i]); lo1 = Math.max(lo1, p.lon[i]); la0 = Math.min(la0, p.lat[i]); la1 = Math.max(la1, p.lat[i]); }
    (p.paths || []).forEach(a => { for (let k = 0; k < a.length; k += 2) { lo0 = Math.min(lo0, a[k]); lo1 = Math.max(lo1, a[k]); la0 = Math.min(la0, a[k + 1]); la1 = Math.max(la1, a[k + 1]); } });
    const padx = Math.max(10, (lo1 - lo0) * 0.08), pady = Math.max(6, (la1 - la0) * 0.12);
    let view = { x0: Math.max(-180, lo0 - padx), x1: Math.min(180, lo1 + padx), y0: Math.max(-90, la0 - pady), y1: Math.min(90, la1 + pady) };
    const home = { ...view };
    const b = () => ({ x: 8, y: 8, w: cv.w - 16, h: H - 16 });
    function fit() { const bb = b(), s = Math.min(bb.w / (view.x1 - view.x0), bb.h / (view.y1 - view.y0)); return s; }
    const PX = (lon, lat) => { const bb = b(), s = fit(), cx = (view.x0 + view.x1) / 2, cy = (view.y0 + view.y1) / 2;
      return [bb.x + bb.w / 2 + (lon - cx) * s, bb.y + bb.h / 2 - (lat - cy) * s]; };
    const maxN = Math.max(...p.n, 1);
    const rad = i => 4 + 18 * Math.sqrt(p.n[i] / maxN);
    let hov = -1, drag = null;
    function draw() {
      const c = cv.ctx; c.clearRect(0, 0, cv.w, H);
      c.strokeStyle = css("--vm-grid"); c.lineWidth = 1;
      for (let lon = -180; lon <= 180; lon += 30) { const [x0, y0] = PX(lon, -90), [, y1] = PX(lon, 90); c.beginPath(); c.moveTo(x0, y0); c.lineTo(x0, y1); c.stroke(); }
      for (let lat = -60; lat <= 60; lat += 30) { const [x0, y] = PX(-180, lat), [x1] = PX(180, lat); c.beginPath(); c.moveTo(x0, y); c.lineTo(x1, y); c.stroke(); }
      c.strokeStyle = css("--vm-axis");
      (p.paths || []).forEach(a => { c.beginPath(); for (let k = 0; k < a.length; k += 2) { const [x, y] = PX(a[k], a[k + 1]); k ? c.lineTo(x, y) : c.moveTo(x, y); } c.stroke(); });
      const rel = bus.samples.size > 0;
      for (let i = 0; i < n; i++) { const smp = p.samples[i].filter(s => bus.allowed(s)); if (!smp.length) continue;
        const sel = smp.filter(s => bus.samples.has(s)).length, [x, y] = PX(p.lon[i], p.lat[i]);
        c.globalAlpha = rel && !sel ? 0.25 : 0.85; c.fillStyle = p.color ? colorOf(p.color, i) : css("--vm-accent");
        c.beginPath(); c.arc(x, y, rad(i), 0, 6.2832); c.fill(); c.globalAlpha = 1;
        c.strokeStyle = sel ? css("--vm-sel") : css("--vm-panel"); c.lineWidth = sel ? 2.4 : 1; c.stroke();
        if (i === hov) { c.strokeStyle = css("--vm-fg"); c.lineWidth = 1.5; c.beginPath(); c.arc(x, y, rad(i) + 3, 0, 6.2832); c.stroke(); } }
    }
    function near(mx, my) { let best = -1, bd = Infinity; for (let i = 0; i < n; i++) { const [x, y] = PX(p.lon[i], p.lat[i]), d = Math.hypot(x - mx, y - my); if (d < rad(i) + 3 && d < bd) { bd = d; best = i; } } return best; }
    const c = cv.c;
    c.addEventListener("mousemove", ev => { const [mx, my] = pos(ev, c);
      if (drag) { const s = fit(), dx = (mx - drag.x) / s, dy = (my - drag.y) / s; view = { x0: drag.v.x0 - dx, x1: drag.v.x1 - dx, y0: drag.v.y0 + dy, y1: drag.v.y1 + dy }; draw(); return; }
      const i = near(mx, my); if (i !== hov) { hov = i; draw(); }
      if (i < 0) { tip(ev, null); return; }
      tip(ev, tipTable(p.locations[i], [["samples", p.n[i]], ["latitude", p.lat[i]], ["longitude", p.lon[i]],
        p.color ? [p.value_label, p.color.values[i]] : null, p.n_value[i] !== null && p.n_value[i] !== undefined ? ["samples with value", p.n_value[i]] : null])); });
    c.addEventListener("mouseleave", () => { hov = -1; tip(null, null); draw(); });
    c.addEventListener("mousedown", ev => { if (hov >= 0) return; const [x, y] = pos(ev, c); drag = { x, y, v: { ...view } }; });
    window.addEventListener("mouseup", () => { drag = null; });
    c.addEventListener("click", ev => { if (hov < 0) return; bus.set(p.samples[hov], undefined, ev.shiftKey ? "add" : "replace"); });
    c.addEventListener("dblclick", () => { view = { ...home }; draw(); });
    c.addEventListener("wheel", ev => { ev.preventDefault(); const f = Math.exp(ev.deltaY * 0.0015), cx = (view.x0 + view.x1) / 2, cy = (view.y0 + view.y1) / 2, w = (view.x1 - view.x0) * f / 2, h = (view.y1 - view.y0) * f / 2;
      view = { x0: cx - w, x1: cx + w, y0: cy - h, y1: cy + h }; draw(); }, { passive: false });
    if (p.color) legendFor(legend, p.color, bus, null);
    legend.appendChild(el("span", { text: "bubble area ∝ samples · drag to pan · wheel to zoom" }));
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: true };
  }

  // ============================================================ ANATOMY
  function anatomyView(ctx0) {
    const { fig, wrap, legend, bus } = ctx0, p = fig.payload, H = fig.spec.height || 460;
    const holder = el("div", { style: `height:${H}px;display:flex;justify-content:center;align-items:center` });
    holder.innerHTML = p.svg; wrap.appendChild(holder);
    const svg = holder.querySelector("svg"); if (svg) { svg.setAttribute("height", String(H - 10)); svg.removeAttribute("width"); svg.style.maxWidth = "100%"; }
    const regions = p.regions.map((r, i) => ({ ...r, i, node: r.found && svg ? svg.querySelector(`#${CSS.escape(r.element)}`) : null }));
    function draw() {
      regions.forEach(r => { if (!r.node) return; const smp = r.samples.filter(s => bus.allowed(s)), sel = smp.some(s => bus.samples.has(s));
        r.node.style.fill = smp.length ? (p.color ? colorOf(p.color, r.i) : css("--vm-accent")) : css("--vm-grid");
        r.node.style.opacity = bus.samples.size && !sel ? "0.35" : "1";
        r.node.style.stroke = sel ? css("--vm-sel") : css("--vm-axis"); r.node.style.strokeWidth = sel ? "2.5" : "1"; r.node.style.cursor = "pointer"; });
    }
    regions.forEach(r => { if (!r.node) return;
      r.node.addEventListener("mousemove", ev => tip(ev, tipTable(r.region, [["samples", r.samples.filter(s => bus.allowed(s)).length],
        p.color ? [p.color.name, r.value] : null, r.n_value !== undefined ? ["samples with value", r.n_value] : null])));
      r.node.addEventListener("mouseleave", () => tip(null, null));
      r.node.addEventListener("click", ev => bus.set(r.samples, undefined, ev.shiftKey ? "add" : "replace")); });
    if (p.color) legendFor(legend, p.color, bus, null);
    const missing = regions.filter(r => !r.node).map(r => r.region);
    if (missing.length) legend.appendChild(el("span", { text: "not in SVG: " + missing.join(", ") }));
    bus.on(draw);
    return { draw, resize: () => draw(), canvas: () => { const cnv = document.createElement("canvas"); cnv.width = 10; cnv.height = 10; return cnv; }, filterable: true };
  }

  // ============================================================== GENOME
  // Linear (zoomable) or circular genome map with gene, GC, coverage, variant and selection tracks.
  function genomeView(ctx0) {
    const { fig, wrap, head, legend, bus } = ctx0, p = fig.payload, H = fig.spec.height || 460, L = p.length;
    const cv = makeCanvas(wrap, H), M = { l: 92, r: 14, t: 8, b: 24 };
    const st = { layout: p.circular ? "circular" : "linear" };
    let view = { a: 0, b: L }, hov = null, drag = null;
    const tracks = [["genes", 46]];
    if (p.gc) tracks.push(["gc", 46]);
    if (p.coverage) tracks.push(["coverage", 70]);
    if (p.variants) tracks.push(["variants", 50]);
    if (p.selection) tracks.push(["selection", 56]);
    const total = tracks.reduce((s, t) => s + t[1] + 10, 0);
    const scale = (H - M.t - M.b - 18) / total;
    const lay = []; { let y = M.t + 18; for (const [k, h] of tracks) { lay.push({ k, y, h: h * scale }); y += (h + 10) * scale; } }
    const box = () => ({ x: M.l, w: cv.w - M.l - M.r });
    const X = (pos, b) => b.x + (pos - view.a) / (view.b - view.a) * b.w;
    const covMax = p.coverage ? Math.max(1, ...Array.from(p.coverage.values).filter(isFinite)) : 1;
    const selMax = p.selection ? Math.max(1, ...Array.from(p.selection.score).filter(isFinite)) : 1;
    function drawLinear() {
      const c = cv.ctx, b = box(); c.clearRect(0, 0, cv.w, H);
      c.font = "11px " + css("--vm-font"); c.textBaseline = "middle";
      const ticks = niceTicks(view.a, view.b, Math.max(3, b.w / 110));
      c.fillStyle = css("--vm-muted"); c.textAlign = "center"; c.strokeStyle = css("--vm-grid");
      ticks.forEach(t => { const x = X(t, b); if (x < b.x || x > b.x + b.w) return; c.fillText(t >= 1000 ? (t / 1000).toLocaleString() + " kb" : t + " bp", x, M.t + 6);
        c.beginPath(); c.moveTo(x + .5, M.t + 14); c.lineTo(x + .5, H - M.b); c.stroke(); });
      for (const t of lay) {
        c.fillStyle = css("--vm-fg"); c.textAlign = "right"; c.fillText({ genes: "Genes", gc: "GC", coverage: "Coverage", variants: "Variants (AF)", selection: p.selection ? p.selection.method || "Selection" : "" }[t.k], b.x - 8, t.y + t.h / 2);
        c.save(); c.beginPath(); c.rect(b.x, t.y - 2, b.w, t.h + 4); c.clip();
        if (t.k === "genes") {
          c.strokeStyle = css("--vm-axis"); c.beginPath(); c.moveTo(b.x, t.y + t.h / 2); c.lineTo(b.x + b.w, t.y + t.h / 2); c.stroke();
          p.genes.forEach((g, i) => { const x0 = X(g.start - 1, b), x1 = X(g.end, b), yy = g.strand === "-" ? t.y + t.h / 2 + 2 : t.y + 2, hh = t.h / 2 - 4;
            if (x1 < b.x || x0 > b.x + b.w) return; const head = Math.min(8, (x1 - x0) * 0.4);
            c.fillStyle = g.color; c.globalAlpha = hov && hov.k === "genes" && hov.i === i ? 1 : 0.9; c.beginPath();
            if (g.strand === "-") { c.moveTo(x1, yy); c.lineTo(x0 + head, yy); c.lineTo(x0, yy + hh / 2); c.lineTo(x0 + head, yy + hh); c.lineTo(x1, yy + hh); }
            else { c.moveTo(x0, yy); c.lineTo(x1 - head, yy); c.lineTo(x1, yy + hh / 2); c.lineTo(x1 - head, yy + hh); c.lineTo(x0, yy + hh); }
            c.closePath(); c.fill(); c.globalAlpha = 1;
            if (x1 - x0 > 60 && g.product) { c.fillStyle = "#fff"; c.font = "10px " + css("--vm-font"); c.textAlign = "center"; c.fillText(g.product.slice(0, Math.floor((x1 - x0) / 6)), (x0 + x1) / 2, yy + hh / 2); } });
        } else if (t.k === "gc") {
          const s = p.gc.starts, w = fig.spec.provenance ? 0 : 0; void w;
          c.strokeStyle = css("--vm-axis"); c.setLineDash([3, 3]); const ym = t.y + t.h - p.gc.mean * t.h; c.beginPath(); c.moveTo(b.x, ym); c.lineTo(b.x + b.w, ym); c.stroke(); c.setLineDash([]);
          c.strokeStyle = "#009E73"; c.lineWidth = 1.2; c.beginPath();
          for (let k = 0; k < s.length; k++) { const x = X(s[k], b), y = t.y + t.h - p.gc.gc[k] * t.h; k ? c.lineTo(x, y) : c.moveTo(x, y); } c.stroke(); c.lineWidth = 1;
        } else if (t.k === "coverage") {
          const cv2 = p.coverage, nS = cv2.samples.length, nb = cv2.values.length / nS, W = cv2.window, rel = bus.samples.size > 0;
          for (const pass of [0, 1]) for (let s = 0; s < nS; s++) { const sid = cv2.samples[s], sel = rel && bus.samples.has(sid);
            if ((pass === 1) !== sel || !bus.allowed(sid)) continue;
            c.strokeStyle = sel ? css("--vm-sel") : css("--vm-accent"); c.globalAlpha = rel ? (sel ? 0.95 : 0.1) : Math.max(0.15, 1 / Math.sqrt(nS)); c.lineWidth = sel ? 1.6 : 1;
            c.beginPath(); let pen = false;
            for (let k = 0; k < nb; k++) { const v = cv2.values[s * nb + k]; if (!isFinite(v)) { pen = false; continue; }
              const x = X(k * W + W / 2, b), y = t.y + t.h - Math.log1p(v) / Math.log1p(covMax) * t.h; pen ? c.lineTo(x, y) : c.moveTo(x, y); pen = true; } c.stroke(); }
          c.globalAlpha = 1; c.lineWidth = 1;
        } else if (t.k === "variants") {
          const v = p.variants, rel = bus.samples.size > 0;
          for (let k = 0; k < v.pos.length; k++) { const x = X(v.pos[k], b); if (x < b.x || x > b.x + b.w) continue;
            const smp = v.sample ? v.sample[k] : null; if (smp && !bus.allowed(smp)) continue;
            const sel = rel && smp && bus.samples.has(smp), af = isFinite(v.af[k]) ? v.af[k] : 0.5, y = t.y + t.h - af * t.h;
            c.globalAlpha = rel && !sel ? 0.15 : 0.85; c.strokeStyle = css("--vm-axis"); c.beginPath(); c.moveTo(x, t.y + t.h); c.lineTo(x, y); c.stroke();
            c.fillStyle = sel ? css("--vm-sel") : v.type[k] === "snv" ? "#0072B2" : "#D55E00"; c.beginPath(); c.arc(x, y, 2.6, 0, 6.2832); c.fill(); }
          c.globalAlpha = 1;
        } else if (t.k === "selection") {
          const s = p.selection, bw = Math.max(1, (X(3, b) - X(0, b)));
          for (let k = 0; k < s.pos.length; k++) { const x = X(s.pos[k] - 1, b); if (x < b.x - bw || x > b.x + b.w) continue;
            const cls = s.cls ? s.cls[k] : null, v = isFinite(s.score[k]) ? s.score[k] : 0;
            c.fillStyle = cls === "positive" ? "#D55E00" : cls === "negative" ? "#0072B2" : "#BDBDBD";
            const h = v / selMax * t.h; c.fillRect(x, t.y + t.h - h, bw, h); }
        }
        c.restore();
      }
      c.fillStyle = css("--vm-muted"); c.textAlign = "center"; c.textBaseline = "top"; c.font = "11px " + css("--vm-font");
      c.fillText(`${Math.round(view.a).toLocaleString()}–${Math.round(view.b).toLocaleString()} of ${L.toLocaleString()} bp · wheel to zoom, drag to pan, double-click to reset`, b.x + b.w / 2, H - M.b + 6);
    }
    function drawCircular() {
      const c = cv.ctx; c.clearRect(0, 0, cv.w, H);
      const cx = cv.w / 2, cy = H / 2, R = Math.min(cv.w, H) / 2 - 20, ang = pos => -Math.PI / 2 + pos / L * 2 * Math.PI;
      c.strokeStyle = css("--vm-axis"); c.beginPath(); c.arc(cx, cy, R * 0.8, 0, 6.2832); c.stroke();
      p.genes.forEach(g => { const r = g.strand === "-" ? R * 0.72 : R * 0.8; c.strokeStyle = g.color; c.lineWidth = R * 0.07;
        c.beginPath(); c.arc(cx, cy, r, ang(g.start), ang(g.end)); c.stroke(); });
      c.lineWidth = 1;
      if (p.gc) { c.strokeStyle = "#009E73"; c.beginPath(); p.gc.starts.forEach((s, k) => { const r = R * 0.5 + (p.gc.gc[k] - p.gc.mean) * R * 0.8, a = ang(s);
        k ? c.lineTo(cx + r * Math.cos(a), cy + r * Math.sin(a)) : c.moveTo(cx + r * Math.cos(a), cy + r * Math.sin(a)); }); c.closePath(); c.stroke(); }
      if (p.selection) p.selection.pos.forEach((pp, k) => { if (!p.selection.cls || p.selection.cls[k] !== "positive") return; const a = ang(pp);
        c.strokeStyle = "#D55E00"; c.lineWidth = 2; c.beginPath(); c.moveTo(cx + R * 0.88 * Math.cos(a), cy + R * 0.88 * Math.sin(a)); c.lineTo(cx + R * 0.98 * Math.cos(a), cy + R * 0.98 * Math.sin(a)); c.stroke(); });
      c.lineWidth = 1; c.fillStyle = css("--vm-fg"); c.font = "12px " + css("--vm-font"); c.textAlign = "center"; c.textBaseline = "middle";
      c.fillText(`${p.ids[0]}`, cx, cy - 8); c.fillStyle = css("--vm-muted"); c.fillText(`${L.toLocaleString()} bp`, cx, cy + 10);
    }
    const draw = () => (st.layout === "circular" ? drawCircular() : drawLinear());
    function hit(mx, my) {
      if (st.layout !== "linear") return null; const b = box(), t = lay.find(t => my >= t.y - 2 && my <= t.y + t.h + 2); if (!t) return null;
      const pos = view.a + (mx - b.x) / b.w * (view.b - view.a);
      if (t.k === "genes") { const i = p.genes.findIndex(g => pos >= g.start - 1 && pos <= g.end); return i >= 0 ? { k: "genes", i, pos } : null; }
      if (t.k === "variants") { let best = -1, bd = 6; p.variants.pos.forEach((v, k) => { const d = Math.abs(X(v, b) - mx); if (d < bd) { bd = d; best = k; } }); return best >= 0 ? { k: "variants", i: best, pos } : null; }
      if (t.k === "selection") { let best = -1, bd = 4; p.selection.pos.forEach((v, k) => { const d = Math.abs(X(v, b) - mx); if (d < bd) { bd = d; best = k; } }); return best >= 0 ? { k: "selection", i: best, pos } : null; }
      if (t.k === "coverage" || t.k === "gc") return { k: t.k, i: -1, pos };
      return null;
    }
    const c = cv.c;
    c.addEventListener("mousemove", ev => { const [mx, my] = pos(ev, c);
      if (drag) { const b = box(), d = (mx - drag.x) / b.w * (drag.v.b - drag.v.a); let a = drag.v.a - d, e = drag.v.b - d; if (a < 0) { e -= a; a = 0; } if (e > L) { a -= e - L; e = L; } view = { a: Math.max(0, a), b: Math.min(L, e) }; draw(); return; }
      hov = hit(mx, my); draw(); if (!hov) { tip(ev, null); return; }
      if (hov.k === "genes") { const g = p.genes[hov.i]; tip(ev, tipTable(g.name || "gene", [["product", g.product || "hypothetical"], ["class", g.category], ["location", `${g.start}–${g.end} (${g.strand})`], ["length", `${g.end - g.start + 1} bp`]])); }
      else if (hov.k === "variants") { const v = p.variants; tip(ev, tipTable(`${v.label[hov.i]} at ${v.pos[hov.i]}`, [["allele frequency", v.af[hov.i]], ["type", v.type[hov.i]], v.sample ? ["sample", v.sample[hov.i]] : null])); }
      else if (hov.k === "selection") { const s = p.selection; tip(ev, tipTable(`codon site ${s.site[hov.i]}`, [["genome position", s.pos[hov.i]], [s.score_label, s.score[hov.i]], s.omega ? ["ω (β/α)", s.omega[hov.i]] : null, s.cls ? ["call", s.cls[hov.i]] : null])); }
      else if (hov.k === "coverage") { const cv2 = p.coverage, k = Math.floor(hov.pos / cv2.window), nb = cv2.values.length / cv2.samples.length;
        const vals = cv2.samples.map((sid, s) => [sid, cv2.values[s * nb + k]]).filter(x => isFinite(x[1])).sort((a, b2) => b2[1] - a[1]);
        tip(ev, tipTable(`window ${k * cv2.window}–${(k + 1) * cv2.window}`, [["samples with data", vals.length], ...vals.slice(0, 5).map(([sid, v]) => [sid, v])])); }
      else if (hov.k === "gc") { const k = Math.floor(hov.pos / (p.gc.starts[1] - p.gc.starts[0] || 1)); tip(ev, tipTable(`position ${Math.round(hov.pos)}`, [["GC", p.gc.gc[k]], ["GC skew", p.gc.skew[k]]])); } });
    c.addEventListener("mouseleave", () => { hov = null; tip(null, null); draw(); });
    c.addEventListener("mousedown", ev => { const [x] = pos(ev, c); drag = { x, v: { ...view } }; });
    window.addEventListener("mouseup", () => { drag = null; });
    c.addEventListener("click", ev => { if (hov && hov.k === "variants" && p.variants.sample) bus.set([p.variants.sample[hov.i]], undefined, ev.shiftKey ? "add" : "replace"); });
    c.addEventListener("wheel", ev => { ev.preventDefault(); if (st.layout !== "linear") return; const [mx] = pos(ev, c), b = box(), at = view.a + (mx - b.x) / b.w * (view.b - view.a), f = Math.exp(ev.deltaY * 0.0015);
      let a = at - (at - view.a) * f, e = at + (view.b - at) * f; if (e - a < 30) return; view = { a: Math.max(0, a), b: Math.min(L, e) }; draw(); }, { passive: false });
    c.addEventListener("dblclick", () => { view = { a: 0, b: L }; draw(); });
    const sel = el("select", { class: "vm-select", title: "Genome layout", onchange: e => { st.layout = e.target.value; draw(); } },
      ["linear", "circular"].map(l => { const o = el("option", { value: l, text: l }); if (l === st.layout) o.selected = true; return o; }));
    head.insertBefore(sel, head.querySelector(".vm-tools"));
    p.classes.forEach(k => legend.appendChild(el("span", {}, [el("i", { style: `background:${k.color}` }), k.name])));
    if (p.selection) legend.appendChild(el("span", {}, [el("i", { style: "background:#D55E00" }), "positive selection ", el("i", { style: "background:#0072B2" }), "negative"]));
    if (p.coverage) legend.appendChild(el("span", { text: "coverage: log scale; select samples elsewhere to highlight their profiles" }));
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: true };
  }

  // ================================================================= MSA
  const NT_COLORS = { A: "#64BB5D", C: "#4B8BBE", G: "#F0A830", T: "#E0525B", U: "#E0525B" };
  const AA_GROUPS = [["AVLIMFWC", "#80A0F0"], ["KR", "#F01505"], ["DE", "#C048C0"], ["NQST", "#15C015"], ["G", "#F09048"], ["P", "#C0C000"], ["HY", "#15A4A4"]];
  function residueColor(ch, alphabet) {
    if (ch === "-" || ch === ".") return null;
    if (alphabet === "dna") return NT_COLORS[ch] || "#C8C8C8";
    for (const [g, col] of AA_GROUPS) if (g.includes(ch)) return col;
    return "#C8C8C8";
  }
  function msaView(ctx0) {
    const { fig, wrap, legend, bus } = ctx0, p = fig.payload, H = fig.spec.height || 480;
    const cv = makeCanvas(wrap, H), R = p.names.length, C = p.seqs.length / R, M = { l: 150, r: 10, t: 4, b: 20 };
    const TR = [["Conservation", 30], ["Information", 30]]; if (p.selection) TR.push([p.selection.method || "Selection", 30]);
    const topH = TR.reduce((s, t) => s + t[1] + 6, 0);
    let col0 = 0, row0 = 0, cw = 12, rh = 14, hov = null, drag = null;
    const fitW = () => cv.w - M.l - M.r, fitH = () => H - M.t - M.b - topH;
    const selCol = new Float32Array(C).fill(NaN), selCls = new Array(C).fill(null);
    if (p.selection) p.selection.site.forEach((s, k) => { for (let f = 0; f < p.selection.frame; f++) { const j = (s - 1) * p.selection.frame + f; if (j < C) { selCol[j] = p.selection.score[k]; selCls[j] = p.selection.cls ? p.selection.cls[k] : null; } } });
    const selMax = Math.max(1, ...Array.from(selCol).filter(isFinite));
    function draw() {
      const c = cv.ctx; c.clearRect(0, 0, cv.w, H);
      const nC = Math.min(C - col0, Math.ceil(fitW() / cw)), nR = Math.min(R - row0, Math.ceil(fitH() / rh)), x0 = M.l, y0 = M.t + topH;
      // tracks
      let ty = M.t;
      TR.forEach(([name, h]) => { c.fillStyle = css("--vm-muted"); c.font = "10px " + css("--vm-font"); c.textAlign = "right"; c.textBaseline = "middle"; c.fillText(name, x0 - 6, ty + h / 2);
        for (let j = 0; j < nC; j++) { const col = col0 + j; let v, colr;
          if (name === "Conservation") { v = p.cons_freq[col] * (1 - p.gap[col]); colr = cmapCss("viridis", v); }
          else if (name === "Information") { v = p.info[col] / p.maxbits; colr = "#4B6A88"; }
          else { v = isFinite(selCol[col]) ? selCol[col] / selMax : 0; colr = selCls[col] === "positive" ? "#D55E00" : selCls[col] === "negative" ? "#0072B2" : "#BDBDBD"; }
          c.fillStyle = colr; const hh = Math.max(0, v) * h; c.fillRect(x0 + j * cw, ty + h - hh, Math.max(1, cw - (cw > 4 ? 1 : 0)), hh); }
        if (name === "Information" && cw >= 9) { c.font = `bold ${Math.min(12, cw)}px ${css("--vm-mono")}`; c.textAlign = "center"; c.textBaseline = "bottom";
          for (let j = 0; j < nC; j++) { const col = col0 + j; c.fillStyle = residueColor(p.consensus[col], p.alphabet) || css("--vm-muted"); c.fillText(p.consensus[col], x0 + j * cw + cw / 2, ty + h); } }
        ty += h + 6; });
      // residues
      const rel = bus.features.size > 0;
      for (let i = 0; i < nR; i++) { const r = row0 + i, y = y0 + i * rh, sel = rel && bus.features.has(p.names[r]);
        c.fillStyle = sel ? css("--vm-sel") : p.linked[r] ? css("--vm-fg") : css("--vm-muted"); c.font = Math.min(11, rh - 2) + "px " + css("--vm-font"); c.textAlign = "right"; c.textBaseline = "middle";
        if (rh >= 7) c.fillText(p.names[r].length > 22 ? p.names[r].slice(0, 21) + "…" : p.names[r], x0 - 6, y + rh / 2);
        c.globalAlpha = rel && !sel ? 0.35 : 1;
        for (let j = 0; j < nC; j++) { const col = col0 + j, ch = String.fromCharCode(p.seqs[r * C + col]), fill = residueColor(ch, p.alphabet);
          const mismatch = ch !== p.consensus[col];
          if (fill) { c.fillStyle = fill; c.globalAlpha = (rel && !sel ? 0.35 : 1) * (mismatch ? 1 : 0.55); c.fillRect(x0 + j * cw, y, cw - (cw > 4 ? 1 : 0), rh - (rh > 4 ? 1 : 0)); }
          if (cw >= 9 && rh >= 10 && ch !== "-") { c.globalAlpha = rel && !sel ? 0.4 : 1; c.fillStyle = "#1f2328"; c.font = `${Math.min(11, rh - 2)}px ${css("--vm-mono")}`; c.textAlign = "center"; c.fillText(ch, x0 + j * cw + cw / 2, y + rh / 2 + 0.5); } }
        c.globalAlpha = 1; }
      c.fillStyle = css("--vm-muted"); c.font = "11px " + css("--vm-font"); c.textAlign = "center"; c.textBaseline = "top";
      c.fillText(`columns ${col0 + 1}–${col0 + nC} of ${C.toLocaleString()} · rows ${row0 + 1}–${row0 + nR} of ${R} · wheel scrolls (shift: rows, ctrl/⌘: zoom), double-click resets`, x0 + fitW() / 2, H - M.b + 4);
    }
    const c = cv.c;
    function at(mx, my) { const j = Math.floor((mx - M.l) / cw), i = Math.floor((my - M.t - topH) / rh); return { col: col0 + j, row: row0 + i, inCols: mx >= M.l && j >= 0 && col0 + j < C, inRows: my >= M.t + topH && i >= 0 && row0 + i < R }; }
    c.addEventListener("wheel", ev => { ev.preventDefault();
      if (ev.ctrlKey || ev.metaKey) { const f = ev.deltaY > 0 ? 0.85 : 1.18; cw = Math.max(1, Math.min(24, cw * f)); rh = Math.max(2, Math.min(18, rh * f)); }
      else if (ev.shiftKey) row0 = Math.max(0, Math.min(R - 1, row0 + Math.sign(ev.deltaY || ev.deltaX) * 3));
      else col0 = Math.max(0, Math.min(C - 1, col0 + Math.round((ev.deltaY + ev.deltaX) / cw)));
      draw(); }, { passive: false });
    c.addEventListener("mousedown", ev => { const [x, y] = pos(ev, c); drag = { x, y, c0: col0, r0: row0 }; });
    window.addEventListener("mouseup", () => { drag = null; });
    c.addEventListener("mousemove", ev => { const [mx, my] = pos(ev, c);
      if (drag) { col0 = Math.max(0, Math.min(C - 1, drag.c0 - Math.round((mx - drag.x) / cw))); row0 = Math.max(0, Math.min(R - 1, drag.r0 - Math.round((my - drag.y) / rh))); draw(); return; }
      const h = at(mx, my); hov = h; if (!h.inCols) { tip(ev, null); return; }
      const rows = [["column", h.col + 1], ["consensus", `${p.consensus[h.col]} (${(p.cons_freq[h.col] * 100).toFixed(0)}%)`], ["gaps", `${(p.gap[h.col] * 100).toFixed(0)}%`], ["information", `${p.info[h.col].toFixed(2)} bits`]];
      if (p.selection && isFinite(selCol[h.col])) rows.push([p.selection.score_label, selCol[h.col]], ["call", selCls[h.col]]);
      tip(ev, tipTable(h.inRows ? `${p.names[h.row]}: ${String.fromCharCode(p.seqs[h.row * C + h.col])}` : `column ${h.col + 1}`, rows)); });
    c.addEventListener("mouseleave", () => tip(null, null));
    c.addEventListener("click", ev => { const [mx, my] = pos(ev, c), h = at(mx, my); if (!h.inRows || mx > M.l) return; bus.set(undefined, [p.names[h.row]], ev.shiftKey ? "toggle" : "replace"); });
    c.addEventListener("dblclick", () => { col0 = 0; row0 = 0; cw = 12; rh = 14; draw(); });
    if (p.alphabet === "dna") Object.entries(NT_COLORS).slice(0, 4).forEach(([k, v]) => legend.appendChild(el("span", {}, [el("i", { style: `background:${v}` }), k])));
    else AA_GROUPS.forEach(([g, v]) => legend.appendChild(el("span", {}, [el("i", { style: `background:${v}` }), g])));
    legend.appendChild(el("span", { text: "faded = matches consensus · click a name to select it" }));
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: false };
  }

  // ============================================================== 3D SCENE
  // One renderer for rotatable points, bars and lines. Orthographic in the XY/XZ/YZ presets
  // (exact 2D projections), mild perspective while rotating. Painter's algorithm on Canvas 2D.
  function sceneView(ctx0) {
    const { fig, wrap, head, legend, bus } = ctx0, p = fig.payload, H = fig.spec.height || 520;
    if (p.mark === "layers") { wrap.appendChild(el("div", { class: "vm-note", text: "This 3D view needs the WebGL renderer (viromosaic-gl.js), which is not loaded on this page." }));
      return { draw() {}, resize() {}, canvas: () => el("canvas"), filterable: false }; }
    const cv = makeCanvas(wrap, H), c = cv.c, AX = p.axes, mark = p.mark;
    const pct = a => a.unit === "%";
    // ---- world -> normalised [-1, 1] per axis
    function prep(a, vals, zeroBase) {
      const cats = a.categories, lgF = a.floor ? Math.log10(a.floor) : null;
      const w = v => cats ? v : a.log ? (v > 0 ? Math.log10(v) : (lgF !== null && v === 0 ? lgF : NaN)) : v;
      let lo = Infinity, hi = -Infinity;
      if (cats) { lo = -0.5; hi = cats.length - 0.5; }
      else { for (const v of vals) { const t = w(v); if (isFinite(t)) { lo = Math.min(lo, t); hi = Math.max(hi, t); } }
        if (!isFinite(lo)) { lo = 0; hi = 1; }
        if (pct(a)) { lo = 0; hi = Math.max(1, hi); }
        else if (zeroBase) lo = Math.min(0, lo);
        if (hi === lo) { lo -= 0.5; hi += 0.5; }
        if (!a.log && !pct(a)) { const pad = (hi - lo) * 0.04; if (!zeroBase) lo -= pad; hi += pad; } }
      const norm = t => (t - lo) / (hi - lo) * 2 - 1;
      const ints = !cats && !a.log && vals.length > 0 && Array.from(vals).every(v => v === null || !isFinite(v) || Number.isInteger(+v));
      return { a, w, lo, hi, norm, n: v => norm(w(v)), ints };
    }
    let all = { x: [], y: [], z: [] };
    if (mark === "lines") p.series.forEach(s => { all.x.push(...s.x); all.y.push(...s.y); all.z.push(...s.z.filter(v => v !== null)); });
    else all = { x: p.x, y: p.y, z: p.z };
    const S = { x: prep(AX.x, all.x), y: prep(AX.y, all.y), z: prep(AX.z, all.z, mark !== "points") };
    // ---- camera
    const HOME = { yaw: -0.65, pitch: 0.42, zoom: 1, persp: true };
    let cam = Object.assign({}, HOME);
    function rot(x, y, z) {
      const cy = Math.cos(cam.yaw), sy = Math.sin(cam.yaw), cp = Math.cos(cam.pitch), sp = Math.sin(cam.pitch);
      const x1 = x * cy - y * sy, y1 = x * sy + y * cy;
      return [x1, y1 * cp - z * sp, y1 * sp + z * cp];          // [screen x, depth (far +), screen up]
    }
    const M = { l: 30, r: 30, t: 22, b: 30 };
    function proj(x, y, z) {
      const [a, d, u] = rot(x, y, z), W = cv.w - M.l - M.r, Hh = H - M.t - M.b;
      const s = Math.min(W, Hh) * 0.3 * cam.zoom, f = cam.persp ? 5 / (5 + d) : 1;
      return [M.l + W / 2 + a * s * f, M.t + Hh / 2 - u * s * f, d, f];
    }
    // ---- data in normalised coordinates
    let N = 0, X, Y, Z;
    if (mark !== "lines") { N = p.x.length; X = new Float32Array(N); Y = new Float32Array(N); Z = new Float32Array(N);
      for (let i = 0; i < N; i++) { X[i] = S.x.n(p.x[i]); Y[i] = S.y.n(p.y[i]); Z[i] = S.z.n(p.z[i]); } }
    const colors = mark === "lines" ? [] : Array.from({ length: N }, (_, i) => colorOf(p.color, i));
    const sid = i => p.entity === "sample" ? p.ids[i] : p.entity === "pair" ? p.sample_ids[i] : null;
    const fid = i => p.entity === "feature" ? p.ids[i] : p.entity === "pair" ? p.feature_ids[i] : null;
    const ok = i => mark !== "points" || p.entity === "feature" || bus.allowed(sid(i));
    const st = { mode: "rotate" };
    let picks = [], hover = null, drag = null;
    function shade(col, k) {
      const m = /rgb\((\d+),(\d+),(\d+)\)/.exec(col) || /^#([0-9a-f]{2})([0-9a-f]{2})([0-9a-f]{2})/i.exec(col);
      if (!m) return col; const v = m.slice(1, 4).map(t => col[0] === "#" ? parseInt(t, 16) : +t);
      return `rgb(${v.map(t => Math.round(t * k)).join(",")})`;
    }
    const valText = (a, v) => v === null || v === undefined || !isFinite(v) ? "—" : pct(a) ? (v * 100).toFixed(0) + "%" : fmt(v);
    function relevant() { return bus.samples.size + bus.features.size > 0; }
    function isSel(i) {
      if (p.entity === "sample") return bus.samples.has(sid(i));
      if (p.entity === "feature") return bus.features.has(fid(i));
      return (!bus.samples.size || bus.samples.has(sid(i))) && (!bus.features.size || bus.features.has(fid(i)));
    }
    // ---- frame: back planes, grid, ticks
    function ticks(sc) {
      const a = sc.a;
      if (a.categories) { const k = a.categories.length, step = Math.max(1, Math.ceil(k / 40)); const out = [];
        for (let i = 0; i < k; i += step) out.push([i, a.categories[i]]); return out; }
      let t = a.log ? niceTicks(Math.ceil(sc.lo), Math.floor(sc.hi), 5).filter(Number.isInteger) : niceTicks(sc.lo, sc.hi, 4);
      if (sc.ints) t = t.filter(Number.isInteger);
      return t.filter(v => v >= sc.lo - 1e-9 && v <= sc.hi + 1e-9).map(v => [v, a.log ? tickLabel(v, true) : pct(a) ? Math.round(v * 100) + "%" : Number.isInteger(v) ? String(v) : fmt(v)]);
    }
    function frame(g) {
      const side = (ax) => { const pt = [0, 0, 0]; pt[ax] = 1; const d1 = rot(...pt)[1]; pt[ax] = -1; return rot(...pt)[1] > d1 ? -1 : 1; }; // far side
      const far = [side(0), side(1), side(2)];
      g.save(); g.lineWidth = 1; g.strokeStyle = css("--vm-grid");
      const L = (a, b) => { const P = proj(...a), Q = proj(...b); g.beginPath(); g.moveTo(P[0], P[1]); g.lineTo(Q[0], Q[1]); g.stroke(); };
      const scs = [S.x, S.y, S.z];
      for (let ax = 0; ax < 3; ax++) for (const [v] of ticks(scs[ax])) {
        const t = scs[ax].norm(v);
        for (let other = 0; other < 3; other++) { if (other === ax) continue;               // grid line on the far plane of `other`
          const free = 3 - ax - other, a = [0, 0, 0], b = [0, 0, 0];
          a[ax] = b[ax] = t; a[other] = b[other] = far[other]; a[free] = -1; b[free] = 1; L(a, b); } }
      g.strokeStyle = css("--vm-axis");
      // outline of the three far planes
      for (let ax = 0; ax < 3; ax++) { const o = [(ax + 1) % 3, (ax + 2) % 3], cs = [[-1, -1], [1, -1], [1, 1], [-1, 1]];
        g.beginPath(); cs.forEach(([u, v], k) => { const pt = [0, 0, 0]; pt[ax] = far[ax]; pt[o[0]] = u; pt[o[1]] = v; const P = proj(...pt); k ? g.lineTo(P[0], P[1]) : g.moveTo(P[0], P[1]); });
        g.closePath(); g.stroke(); }
      // 'not detected' planes on log axes with a floor
      g.setLineDash([3, 3]); g.fillStyle = css("--vm-muted"); g.font = "10px " + css("--vm-font");
      [S.x, S.y, S.z].forEach((sc, ax) => { if (!sc.a.floor) return; const t = sc.norm(Math.log10(sc.a.floor)), o = [(ax + 1) % 3, (ax + 2) % 3];
        g.beginPath(); [[-1, -1], [1, -1], [1, 1], [-1, 1]].forEach(([u, v], k) => { const pt = [0, 0, 0]; pt[ax] = t; pt[o[0]] = u; pt[o[1]] = v; const P = proj(...pt); k ? g.lineTo(P[0], P[1]) : g.moveTo(P[0], P[1]); });
        g.closePath(); g.stroke(); const pt = [0, 0, 0]; pt[ax] = t; pt[o[0]] = 1; pt[o[1]] = 1; const P = proj(...pt); g.fillText("not detected (" + "xyz"[ax] + ")", P[0] + 3, P[1] - 3); });
      g.setLineDash([]);
      // ticks + titles on the near-bottom edges
      g.fillStyle = css("--vm-muted"); g.font = "10px " + css("--vm-font");
      const ctr = proj(0, 0, 0);
      const edge = (ax) => {                                   // choose the edge for axis labels
        const cand = []; const o = [0, 1, 2].filter(k => k !== ax);
        for (const u of [-1, 1]) for (const v of [-1, 1]) { const a = [0, 0, 0]; a[o[0]] = u; a[o[1]] = v;
          if (ax !== 2 && a[2] !== -1) continue;               // x and y labels on the floor
          const P = proj(...a); cand.push([a, P]); }
        if (ax === 2) cand.sort((m, n) => m[1][0] - n[1][0]); else cand.sort((m, n) => m[1][2] - n[1][2]);
        return cand[0][0]; };
      [S.x, S.y, S.z].forEach((sc, ax) => {
        const base = edge(ax), a0 = base.slice(), a1 = base.slice(); a0[ax] = -1; a1[ax] = 1;
        const P0 = proj(...a0), P1 = proj(...a1); if (Math.hypot(P1[0] - P0[0], P1[1] - P0[1]) < 24) return;   // axis seen end-on
        const mid = [(P0[0] + P1[0]) / 2, (P0[1] + P1[1]) / 2]; let ox = mid[0] - ctr[0], oy = mid[1] - ctr[1]; const ol = Math.hypot(ox, oy) || 1; ox /= ol; oy /= ol;
        g.textAlign = ox > 0.3 ? "left" : ox < -0.3 ? "right" : "center"; g.textBaseline = oy > 0.3 ? "top" : oy < -0.3 ? "bottom" : "middle";
        let maxW = 0, tk = ticks(sc);
        if (tk.length > 1) {                                   // thin labels that would overlap on screen
          const dx = (P1[0] - P0[0]) / 2 * (sc.norm(tk[1][0]) - sc.norm(tk[0][0])), dy = (P1[1] - P0[1]) / 2 * (sc.norm(tk[1][0]) - sc.norm(tk[0][0]));
          const gap = Math.hypot(dx, dy), ux = Math.abs(dx) / (gap || 1), uy = Math.abs(dy) / (gap || 1);
          const need = Math.max(...tk.map(t => g.measureText(t[1]).width)) * ux + 12 * uy + 4;
          const step = Math.max(1, Math.ceil(need / Math.max(gap, 1e-6)));
          if (step > 1) tk = tk.filter((_, k) => k % step === 0); }
        for (const [v, lab] of tk) { const pt = base.slice(); pt[ax] = sc.norm(v); const P = proj(...pt); g.fillText(lab, P[0] + ox * 6, P[1] + oy * 6);
          maxW = Math.max(maxW, g.measureText(lab).width); }
        const off = 16 + maxW * Math.abs(ox) + 14 * Math.abs(oy);              // clear the tick labels
        g.save(); g.fillStyle = css("--vm-fg"); g.font = "11px " + css("--vm-font"); g.textAlign = "center"; g.textBaseline = "middle";
        const tw = g.measureText(sc.a.label).width, tx = mid[0] + ox * (off + tw / 2 * Math.abs(ox)), ty = mid[1] + oy * off;
        g.fillText(sc.a.label, Math.max(tw / 2 + 2, Math.min(cv.w - tw / 2 - 2, tx)), Math.max(8, Math.min(H - 8, ty))); g.restore(); });
      g.restore();
    }
    // ---- marks
    function draw() {
      const g = cv.ctx; g.clearRect(0, 0, cv.w, H); frame(g); picks = [];
      const rel = relevant();
      if (mark === "points") {
        const pts = []; for (let i = 0; i < N; i++) { if (!isFinite(X[i]) || !isFinite(Y[i]) || !isFinite(Z[i]) || !ok(i)) continue; const P = proj(X[i], Y[i], Z[i]); pts.push([P[2], i, P]); }
        pts.sort((a, b) => b[0] - a[0]);
        const r0 = p.size ? p.size / 2 : N < 2000 ? 3.6 : N < 20000 ? 2.4 : 1.6;
        for (const [, i, P] of pts) { const sel = rel && isSel(i), r = r0 * P[3] + (sel ? 1 : 0);
          g.globalAlpha = rel && !sel ? 0.15 : 0.9; g.fillStyle = colors[i]; g.beginPath(); g.arc(P[0], P[1], r, 0, 6.2832); g.fill();
          if (sel) { g.globalAlpha = 1; g.strokeStyle = css("--vm-sel"); g.lineWidth = 1.2; g.stroke(); }
          picks.push({ x: P[0], y: P[1], r: r + 3, i }); }
        g.globalAlpha = 1;
      } else if (mark === "bars") {
        const kx = AX.x.categories.length, ky = AX.y.categories.length, hx = 0.38 * 2 / kx, hy = 0.38 * 2 / ky, z0 = S.z.norm(0);
        const order = []; for (let i = 0; i < N; i++) order.push([proj(X[i], Y[i], (z0 + (isFinite(Z[i]) ? Z[i] : z0)) / 2)[2], i]);
        order.sort((a, b) => b[0] - a[0]);
        const faces = [[[0, 0, 1], [[-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], 1], [[1, 0, 0], [[1, -1, 0], [1, 1, 0], [1, 1, 1], [1, -1, 1]], 0.78],
          [[-1, 0, 0], [[-1, -1, 0], [-1, 1, 0], [-1, 1, 1], [-1, -1, 1]], 0.78], [[0, 1, 0], [[-1, 1, 0], [1, 1, 0], [1, 1, 1], [-1, 1, 1]], 0.64],
          [[0, -1, 0], [[-1, -1, 0], [1, -1, 0], [1, -1, 1], [-1, -1, 1]], 0.64]];
        for (const [, i] of order) {
          const sel = rel && isSel(i);
          if (!isFinite(Z[i])) { g.strokeStyle = css("--vm-axis"); g.setLineDash([2, 2]); g.beginPath();
            [[-1, -1], [1, -1], [1, 1], [-1, 1]].forEach(([u, v], k) => { const P = proj(X[i] + u * hx, Y[i] + v * hy, z0); k ? g.lineTo(P[0], P[1]) : g.moveTo(P[0], P[1]); }); g.closePath(); g.stroke(); g.setLineDash([]); continue; }
          const polys = [];
          for (const [nrm, cs, k] of faces) { if (rot(...nrm)[1] > 1e-6) continue;          // faces pointing away are hidden
            const poly = cs.map(([u, v, w]) => proj(X[i] + u * hx, Y[i] + v * hy, w ? Z[i] : z0));
            g.globalAlpha = rel && !sel ? 0.25 : 1; g.fillStyle = shade(colors[i], k); g.beginPath(); poly.forEach((P, j) => j ? g.lineTo(P[0], P[1]) : g.moveTo(P[0], P[1])); g.closePath(); g.fill();
            g.strokeStyle = sel ? css("--vm-sel") : "rgba(255,255,255,0.35)"; g.lineWidth = sel ? 1.5 : 0.6; g.stroke(); polys.push(poly); }
          picks.push({ polys, i });
        }
        g.globalAlpha = 1;
      } else {
        const segs = [], z0 = S.z.norm(Math.max(S.z.lo, Math.min(0, S.z.hi)));
        p.series.forEach((s, k) => { const pts = s.x.map((x, t) => [S.x.n(x), S.y.n(s.y[t]), s.z[t] === null ? NaN : S.z.n(s.z[t])]);
          for (let t = 0; t + 1 < pts.length; t++) { const a = pts[t], b = pts[t + 1]; if (!isFinite(a[2]) || !isFinite(b[2])) continue;
            segs.push([(proj(...a)[2] + proj(...b)[2]) / 2, k, a, b]); }
          pts.forEach((q, t) => { if (isFinite(q[2])) segs.push([proj(...q)[2] - 1e-4, k, q, null, t]); }); });
        segs.sort((a, b) => b[0] - a[0]);
        const selS = bus.samples;
        for (const [, k, a, b, t] of segs) { const s = p.series[k];
          if (b) { const A = proj(...a), B = proj(...b), A0 = proj(a[0], a[1], z0), B0 = proj(b[0], b[1], z0);
            g.globalAlpha = 0.22; g.fillStyle = s.color; g.beginPath(); g.moveTo(A[0], A[1]); g.lineTo(B[0], B[1]); g.lineTo(B0[0], B0[1]); g.lineTo(A0[0], A0[1]); g.closePath(); g.fill();
            g.globalAlpha = 1; g.strokeStyle = s.color; g.lineWidth = 2.4; g.beginPath(); g.moveTo(A[0], A[1]); g.lineTo(B[0], B[1]); g.stroke(); }
          else { const P = proj(...a), sel = selS.size && s.sample_ids[t].some(x => selS.has(x));
            g.fillStyle = s.color; g.beginPath(); g.arc(P[0], P[1], 3.6 * P[3] + (sel ? 1.5 : 0), 0, 6.2832); g.fill();
            if (sel) { g.strokeStyle = css("--vm-sel"); g.lineWidth = 1.5; g.stroke(); }
            picks.push({ x: P[0], y: P[1], r: 8, k, t }); } }
      }
      if (hover) { g.strokeStyle = css("--vm-fg"); g.lineWidth = 1.5;
        if (hover.polys) hover.polys.forEach(poly => { g.beginPath(); poly.forEach((P, j) => j ? g.lineTo(P[0], P[1]) : g.moveTo(P[0], P[1])); g.closePath(); g.stroke(); });
        else { g.beginPath(); g.arc(hover.x, hover.y, 6, 0, 6.2832); g.stroke(); } }
      if (drag && drag.kind === "box") { g.strokeStyle = css("--vm-sel"); g.setLineDash([4, 3]); g.strokeRect(drag.x0, drag.y0, drag.x - drag.x0, drag.y - drag.y0); g.setLineDash([]); }
    }
    function pick(mx, my) {
      for (let j = picks.length - 1; j >= 0; j--) { const q = picks[j];          // last drawn = nearest the viewer
        if (q.polys) { if (q.polys.some(poly => pointInPoly(mx, my, poly.map(P => [P[0], P[1]])))) return q; }
        else if ((q.x - mx) ** 2 + (q.y - my) ** 2 <= q.r * q.r) return q; }
      return null;
    }
    function hoverHtml(q) {
      if (mark === "lines") { const s = p.series[q.k], tl = AX.x.categories ? AX.x.categories[s.x[q.t]] : s.x[q.t];
        return tipTable(s.name, [[AX.x.label, tl], [AX.z.label, valText(AX.z, s.z[q.t])], ["observed samples", s.n[q.t]], ["samples", s.n_samples[q.t]]]); }
      const i = q.i, rows = [];
      if (mark === "bars") rows.push([AX.x.label, AX.x.categories[p.x[i]]], [AX.z.label, valText(AX.z, p.z[i])]);
      else ["x", "y", "z"].forEach(k => rows.push([AX[k].label, p[k][i] === 0 && AX[k].log ? "not detected" : p[k][i]]));
      if (p.color && mark === "points") rows.push([p.color.name, p.color.type === "categorical" ? (p.color.codes[i] >= 0 ? p.color.categories[p.color.codes[i]] : "NA") : p.color.values[i]]);
      for (const k in (p.hover || {})) rows.push([k, p.hover[k][i]]);
      return tipTable(p.entity === "pair" ? `${p.sample_ids[i]} · ${p.feature_ids[i]}` : p.ids[i], rows);
    }
    function selectIdx(idx, mode) { const Ss = [], F = [];
      idx.forEach(i => { const s = sid(i), f = fid(i); if (s !== null) Ss.push(s); if (f !== null) F.push(f); });
      bus.set(p.entity === "feature" ? undefined : Ss, p.entity === "sample" ? undefined : F, mode); }
    function selectPick(q, mode) {
      if (mark === "lines") bus.set(p.series[q.k].sample_ids[q.t], undefined, mode); else selectIdx([q.i], mode); }
    // ---- interaction
    c.addEventListener("mousedown", ev => { const [mx, my] = pos(ev, c);
      drag = st.mode === "box" && mark === "points" ? { kind: "box", x0: mx, y0: my, x: mx, y: my, moved: false }
        : { kind: "rot", mx, my, yaw: cam.yaw, pitch: cam.pitch, moved: false }; });
    window.addEventListener("mousemove", ev => { if (!drag) return; const [mx, my] = pos(ev, c);
      if (Math.abs(mx - (drag.mx ?? drag.x0)) + Math.abs(my - (drag.my ?? drag.y0)) > 3) drag.moved = true;
      if (drag.kind === "rot" && drag.moved) { cam.persp = true; cam.yaw = drag.yaw + (mx - drag.mx) * 0.01;
        cam.pitch = Math.max(-1.5707, Math.min(1.5707, drag.pitch + (my - drag.my) * 0.01)); }
      else if (drag.kind === "box") { drag.x = mx; drag.y = my; }
      draw(); });
    window.addEventListener("mouseup", ev => { if (!drag) return; const d = drag; drag = null;
      if (!d.moved) { const [mx, my] = pos(ev, c), q = pick(mx, my); if (q) selectPick(q, ev.shiftKey ? "toggle" : "replace"); else if (!ev.shiftKey) bus.clear(); return; }
      if (d.kind === "box") { const xa = Math.min(d.x0, d.x), xb = Math.max(d.x0, d.x), ya = Math.min(d.y0, d.y), yb = Math.max(d.y0, d.y);
        selectIdx(picks.filter(q => q.x >= xa && q.x <= xb && q.y >= ya && q.y <= yb).map(q => q.i), ev.shiftKey ? "add" : "replace"); }
      draw(); });
    c.addEventListener("mousemove", ev => { if (drag) return; const [mx, my] = pos(ev, c), q = pick(mx, my);
      if (q !== hover) { hover = q; draw(); } tip(ev, q ? hoverHtml(q) : null); });
    c.addEventListener("mouseleave", () => { hover = null; tip(null, null); draw(); });
    c.addEventListener("wheel", ev => { ev.preventDefault(); cam.zoom = Math.max(0.3, Math.min(8, cam.zoom * Math.exp(-ev.deltaY * 0.0015))); draw(); }, { passive: false });
    c.addEventListener("dblclick", () => { cam = Object.assign({}, HOME); draw(); });
    if (mark === "points") modeButtons(head, [["rotate", "⟳", "Drag to rotate (wheel zooms, double-click resets)"], ["box", "▭", "Box select in the current view (shift = add)"]], st);
    const PRESETS = { "3D": HOME, XY: { yaw: 0, pitch: 1.5707, persp: false }, XZ: { yaw: 0, pitch: 0, persp: false }, YZ: { yaw: -1.5707, pitch: 0, persp: false } };
    Object.keys(PRESETS).forEach(k => head.insertBefore(el("button", { class: "vm-btn", text: k,
      title: k === "3D" ? "Back to the 3D view" : `Exact 2D projection onto ${k[0].toLowerCase()} and ${k[1].toLowerCase()}`,
      onclick: () => { cam = Object.assign({}, cam, PRESETS[k], { zoom: 1 }); draw(); } }), head.querySelector(".vm-tools")));
    if (mark === "lines") { legend.appendChild(el("span", { text: AX.y.label + ":" }));
      p.series.forEach(s => legend.appendChild(el("span", { class: "vm-click", title: "Click to select these samples",
        onclick: () => bus.set([].concat(...s.sample_ids), undefined, "replace") }, [el("i", { style: `background:${s.color}` }), s.name]))); }
    else legendFor(legend, p.color, bus, mark === "points" && p.color && p.color.type === "categorical" ? cat => {
      const idx = []; for (let i = 0; i < N; i++) if (p.color.codes[i] === cat && ok(i)) idx.push(i); selectIdx(idx, "replace"); } : null);
    legend.appendChild(el("span", { text: "drag rotates · wheel zooms · XY/XZ/YZ give exact 2D projections" }));
    bus.on(draw);
    draw();
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: mark === "points" && p.entity !== "feature" };
  }

  // ============================================================== ENRICHMENT
  // Classic GSEA plot: running enrichment score, member ticks (leading edge dark), ranked metric.
  function gseaView(ctx0) {
    const { fig, wrap, head, legend, bus } = ctx0, p = fig.payload, H = fig.spec.height || 460;
    const cv = makeCanvas(wrap, H), c = cv.c, M = { l: 62, r: 16, t: 12, b: 40 };
    const N = p.n, X = p.x, hits = p.hits, lead = p.hit_lead;
    let hover = null;
    const lay = () => { const w = cv.w - M.l - M.r, h = H - M.t - M.b; return { w, top: { y: M.t, h: h * 0.6 }, tick: { y: M.t + h * 0.62, h: h * 0.1 }, met: { y: M.t + h * 0.74, h: h * 0.26 } }; };
    const px = (L, r) => M.l + r / Math.max(N - 1, 1) * L.w;
    let r0 = Infinity, r1 = -Infinity, m0 = Infinity, m1 = -Infinity;
    for (let i = 0; i < X.length; i++) { r0 = Math.min(r0, p.running[i]); r1 = Math.max(r1, p.running[i]); m0 = Math.min(m0, p.metric[i]); m1 = Math.max(m1, p.metric[i]); }
    r0 = Math.min(r0, 0); r1 = Math.max(r1, 0); m0 = Math.min(m0, 0); m1 = Math.max(m1, 0);
    const py = (b, lo, hi, v) => b.y + b.h - (v - lo) / ((hi - lo) || 1) * b.h;
    function draw() {
      const g = cv.ctx, L = lay(); g.clearRect(0, 0, cv.w, H);
      g.font = "11px " + css("--vm-font");
      // running ES
      g.strokeStyle = css("--vm-grid"); g.lineWidth = 1;
      niceTicks(r0, r1, 4).forEach(v => { const y = py(L.top, r0, r1, v); g.beginPath(); g.moveTo(M.l, y); g.lineTo(M.l + L.w, y); g.stroke();
        g.fillStyle = css("--vm-muted"); g.textAlign = "right"; g.textBaseline = "middle"; g.fillText(fmt(v), M.l - 6, y); });
      const y0 = py(L.top, r0, r1, 0); g.strokeStyle = css("--vm-axis"); g.beginPath(); g.moveTo(M.l, y0); g.lineTo(M.l + L.w, y0); g.stroke();
      g.strokeStyle = "#1a7f37"; g.lineWidth = 2; g.beginPath();
      for (let i = 0; i < X.length; i++) { const x = px(L, X[i]), y = py(L.top, r0, r1, p.running[i]); i ? g.lineTo(x, y) : g.moveTo(x, y); } g.stroke();
      // ticks
      const selF = bus.features;
      for (let k = 0; k < hits.length; k++) { const x = px(L, hits[k]), sel = selF.size && selF.has(p.hit_ids[k]);
        g.strokeStyle = sel ? css("--vm-sel") : lead[k] ? css("--vm-fg") : css("--vm-axis"); g.lineWidth = sel ? 2 : 1;
        g.beginPath(); g.moveTo(x + .5, L.tick.y); g.lineTo(x + .5, L.tick.y + L.tick.h); g.stroke(); }
      // metric
      const ym = py(L.met, m0, m1, 0); g.fillStyle = css("--vm-axis"); g.globalAlpha = 0.6; g.beginPath(); g.moveTo(M.l, ym);
      for (let i = 0; i < X.length; i++) g.lineTo(px(L, X[i]), py(L.met, m0, m1, p.metric[i]));
      g.lineTo(M.l + L.w, ym); g.closePath(); g.fill(); g.globalAlpha = 1;
      g.fillStyle = css("--vm-muted"); g.textAlign = "right"; g.textBaseline = "middle";
      [m0, m1].forEach(v => g.fillText(fmt(v), M.l - 6, py(L.met, m0, m1, v)));
      g.textAlign = "left"; g.textBaseline = "top"; g.fillText(`higher in ${p.a}`, M.l, L.met.y + L.met.h + 6);
      g.textAlign = "right"; g.fillText(`higher in ${p.b}`, M.l + L.w, L.met.y + L.met.h + 6);
      g.textAlign = "center"; g.fillStyle = css("--vm-fg"); g.fillText(`rank (${N.toLocaleString()} viruses)`, M.l + L.w / 2, L.met.y + L.met.h + 6);
      g.save(); g.translate(16, L.top.y + L.top.h / 2); g.rotate(-Math.PI / 2); g.textAlign = "center"; g.fillText("enrichment score", 0, 0); g.restore();
      const s = p.stats, txt = s.NES !== null && s.NES !== undefined ? `NES ${s.NES.toFixed(2)} · p ${fmt(s.pvalue)} · q ${fmt(s.qvalue)}` : `ES ${s.ES.toFixed(2)}`;
      g.textAlign = "right"; g.textBaseline = "top"; g.font = "600 12px " + css("--vm-font"); g.fillText(txt, M.l + L.w - 4, L.top.y + 4);
      if (hover) { g.strokeStyle = css("--vm-fg"); g.lineWidth = 1.5; const x = px(L, hits[hover.k]); g.strokeRect(x - 3, L.tick.y - 2, 6, L.tick.h + 4); }
    }
    function at(mx, my) { const L = lay(); if (my < L.tick.y - 4 || my > L.tick.y + L.tick.h + 4) return null;
      let best = -1, bd = 6; for (let k = 0; k < hits.length; k++) { const d = Math.abs(px(L, hits[k]) - mx); if (d < bd) { bd = d; best = k; } } return best >= 0 ? { k: best } : null; }
    c.addEventListener("mousemove", ev => { const [mx, my] = pos(ev, c), h = at(mx, my); hover = h; draw();
      tip(ev, h ? tipTable(p.hit_ids[h.k], [["rank", hits[h.k] + 1], ["leading edge", lead[h.k] ? "yes" : "no"]]) : null); });
    c.addEventListener("mouseleave", () => { hover = null; tip(null, null); draw(); });
    c.addEventListener("click", ev => { const [mx, my] = pos(ev, c), h = at(mx, my);
      if (h) bus.set(undefined, [p.hit_ids[h.k]], ev.shiftKey ? "toggle" : "replace"); });
    const sel = (ids, t) => head.insertBefore(el("button", { class: "vm-btn", text: t, onclick: () => bus.set(undefined, ids, "replace") }), head.querySelector(".vm-tools"));
    sel(p.hit_ids.filter((_, k) => lead[k]), "Leading edge"); sel(p.members, "All members");
    legend.appendChild(el("span", { text: `${p.set}: ${p.members.length} viruses · dark ticks = leading edge · click a tick to select it` }));
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: false };
  }

  // Dot matrix: rows × columns, colour = value (diverging), size = significance / magnitude.
  function dotmatrixView(ctx0) {
    const { fig, wrap, legend, bus } = ctx0, p = fig.payload, R = p.rows.length, C = p.cols.length, H = fig.spec.height || 300;
    const cv = makeCanvas(wrap, H), c = cv.c;
    const g0 = cv.ctx; g0.font = "11px " + css("--vm-font");
    const lw = Math.min(260, Math.max(...p.rows.map(r => g0.measureText(String(r)).width), 40) + 14);
    const cwMax = Math.max(...p.cols.map(x => g0.measureText(String(x)).width), 30);
    const M = { l: lw, r: 16, t: 10, b: Math.min(140, cwMax * 0.75 + 20) };
    let smax = 0; for (const v of p.size) if (isFinite(v)) smax = Math.max(smax, v); smax = smax || 1;
    let hover = null;
    const lay = () => { const w = cv.w - M.l - M.r, h = H - M.t - M.b; return { cw: w / Math.max(C, 1), rh: h / Math.max(R, 1) }; };
    const color = v => cmapCss(p.cmap, (v - p.vmin) / ((p.vmax - p.vmin) || 1));
    function draw() {
      const g = cv.ctx, L = lay(); g.clearRect(0, 0, cv.w, H); g.font = "11px " + css("--vm-font");
      const rmax = Math.max(3, Math.min(L.cw, L.rh) * 0.45);
      const selRow = r => p.row_members && bus.features.size && p.row_members[r].length && p.row_members[r].every(f => bus.features.has(f));
      const selCol = k => p.col_entity === "sample" && bus.samples.has(p.cols[k]);
      for (let r = 0; r < R; r++) {
        const y = M.t + (r + 0.5) * L.rh;
        g.strokeStyle = css("--vm-grid"); g.lineWidth = 1; g.beginPath(); g.moveTo(M.l, y); g.lineTo(cv.w - M.r, y); g.stroke();
        g.fillStyle = selRow(r) ? css("--vm-sel") : css("--vm-fg"); g.textAlign = "right"; g.textBaseline = "middle"; g.fillText(String(p.rows[r]), M.l - 8, y);
        for (let k = 0; k < C; k++) {
          const v = p.values[r * C + k], s = p.size[r * C + k], x = M.l + (k + 0.5) * L.cw;
          if (!isFinite(v)) { g.fillStyle = css("--vm-grid"); g.beginPath(); g.arc(x, y, 2, 0, 6.2832); g.fill(); continue; }
          const rad = 2 + (rmax - 2) * Math.sqrt(Math.max(0, s) / smax);
          g.fillStyle = color(v); g.beginPath(); g.arc(x, y, rad, 0, 6.2832); g.fill();
          if (p.outline[r * C + k] || selCol(k)) { g.strokeStyle = selCol(k) ? css("--vm-sel") : css("--vm-fg"); g.lineWidth = selCol(k) ? 2 : 1.2; g.stroke(); }
        }
      }
      g.fillStyle = css("--vm-fg");
      for (let k = 0; k < C; k++) { const x = M.l + (k + 0.5) * L.cw; g.save(); g.translate(x, H - M.b + 8); g.rotate(-0.7);
        g.textAlign = "right"; g.textBaseline = "middle"; g.fillStyle = selCol(k) ? css("--vm-sel") : css("--vm-fg"); g.fillText(String(p.cols[k]), 0, 0); g.restore(); }
      if (hover) { const x = M.l + (hover.k + 0.5) * L.cw, y = M.t + (hover.r + 0.5) * L.rh; g.strokeStyle = css("--vm-fg"); g.lineWidth = 1; g.strokeRect(x - L.cw / 2 + 1, y - L.rh / 2 + 1, L.cw - 2, L.rh - 2); }
    }
    function at(mx, my) { const L = lay(), k = Math.floor((mx - M.l) / L.cw), r = Math.floor((my - M.t) / L.rh);
      return { r: r >= 0 && r < R ? r : -1, k: k >= 0 && k < C && mx >= M.l ? k : -1 }; }
    c.addEventListener("mousemove", ev => { const [mx, my] = pos(ev, c), h = at(mx, my);
      if (h.r < 0 || h.k < 0) { hover = null; tip(null, null); draw(); return; }
      hover = h; draw();
      tip(ev, tipTable(`${p.rows[h.r]} · ${p.cols[h.k]}`, [[p.value_label, p.values[h.r * C + h.k]], [p.size_label, p.size[h.r * C + h.k]]])); });
    c.addEventListener("mouseleave", () => { hover = null; tip(null, null); draw(); });
    c.addEventListener("click", ev => { const [mx, my] = pos(ev, c), h = at(mx, my), mode = ev.shiftKey ? "add" : "replace";
      if (p.col_entity === "sample" && h.k >= 0) bus.set([p.cols[h.k]], undefined, ev.shiftKey ? "toggle" : "replace");
      else if (p.row_members && h.r >= 0 && p.row_members[h.r].length) bus.set(undefined, p.row_members[h.r], mode); });
    legend.appendChild(el("span", {}, [p.value_label + ": " + fmt(p.vmin), el("i", { class: "vm-ramp", style: `background:${rampCss(p.cmap)}` }), fmt(p.vmax)]));
    legend.appendChild(el("span", { text: `dot size = ${p.size_label} · outlined = significant` }));
    bus.on(draw);
    return { draw, resize: () => { cv.resize(); draw(); }, canvas: () => c, filterable: false };
  }

  // ================================================================ PANELS
  const VIEWS = { heatmap: heatmapView, embedding: scatterView, prevalence: scatterView, modality_comparison: scatterView,
    associations: scatterView, composition: compositionView, diversity: diversityView, rank_abundance: rankView,
    lines: linesView, upset: upsetView, tree: treeView, trajectories: trajView, geomap: geoView, anatomy: anatomyView, genome: genomeView, msa: msaView, scene3d: sceneView, gsea: gseaView, dotmatrix: dotmatrixView };

  function provenancePanel(fig) {
    const s = fig.spec, box = el("div", { class: "vm-prov" });
    if ((s.provenance || []).length) box.appendChild(el("table", {}, s.provenance.map(r => el("tr", {}, [el("td", { text: r.label }), el("td", { text: fmt(r.value) })]))));
    (s.notes || []).forEach(n => box.appendChild(el("p", { class: "vm-note", text: n })));
    const code = pyCall(s.call);
    if (code) { const pre = el("pre", { text: code });
      box.appendChild(el("div", {}, [el("div", { class: "vm-note", text: "Reproduce in Python:" }), pre,
        el("button", { class: "vm-btn", text: "Copy Python", onclick: () => navigator.clipboard && navigator.clipboard.writeText(code) })])); }
    return box;
  }
  function pyRepr(v) {
    if (v === null || v === undefined) return "None";
    if (typeof v === "boolean") return v ? "True" : "False";
    if (typeof v === "string") return JSON.stringify(v).replace(/^"|"$/g, "'").replace(/\\"/g, '"');
    if (Array.isArray(v)) return "[" + v.map(pyRepr).join(", ") + "]";
    if (typeof v === "object") return "{" + Object.keys(v).map(k => `'${k}': ${pyRepr(v[k])}`).join(", ") + "}";
    return String(v);
  }
  function pyCall(call) {
    if (!call) return "";
    const args = ["data"].concat(Object.keys(call.kwargs || {}).map(k => `${k}=${pyRepr(call.kwargs[k])}`));
    return `import viromosaic as vm\n\nfig = ${call.function}(\n    ${args.join(",\n    ")}\n)\nfig.save("figure.svg")`;
  }

  function renderFigure(host, fig, bus) {
    const head = el("div", { class: "vm-phead" }, [el("div", { class: "vm-ptitle", text: fig.spec.title || fig.spec.view })]);
    const badge = el("span", { class: "vm-badge", text: "not filtered", style: "display:none",
      title: "Computed in Python over all samples; the sample filter does not apply to this view." });
    const tools = el("span", { class: "vm-tools", style: "display:inline-flex;gap:6px" });
    head.appendChild(badge); head.appendChild(tools);
    const wrap = el("div", { class: "vm-canvaswrap" }), legend = el("div", { class: "vm-legend" }), prov = provenancePanel(fig);
    host.appendChild(head); host.appendChild(wrap); host.appendChild(legend); host.appendChild(prov);
    const gl = fig.spec.renderer === "webgl" ? VM.views[fig.spec.view + ":gl"] : null;
    if (fig.spec.renderer === "webgl" && !gl) console.info(`VIROMOSAIC: WebGL renderer not loaded; drawing "${fig.spec.view}" with Canvas 2D`);
    const fn = gl || VIEWS[fig.spec.view] || VM.views[fig.spec.view];
    if (!fn) { wrap.appendChild(el("p", { class: "vm-note", text: fig.spec.view === "heatmap_tiles"
      ? "This tiled heatmap streams data from a VIROMOSAIC server: open it with `viromosaic serve` or `vm.serve(data)`."
      : `No renderer registered for view "${fig.spec.view}".` })); return null; }
    if ((fig.spec.view === "heatmap" && fig.payload.row_entity !== "sample") || fig.spec.view === "heatmap_tiles" || (fig.spec.view === "composition" && fig.payload.mode === "sample")) host.classList.add("vm-wide");
    const v = fn({ fig, wrap, head, legend, bus });
    tools.appendChild(el("button", { class: "vm-btn", text: "Methods", title: "Methods, provenance and Python code", onclick: () => prov.classList.toggle("vm-open") }));
    tools.appendChild(el("button", { class: "vm-btn", text: "PNG", title: "Download this view as PNG", onclick: () => {
      const cnv = v.canvas(); const a = el("a", { href: cnv.toDataURL("image/png"), download: (fig.spec.view || "figure") + ".png" }); document.body.appendChild(a); a.click(); a.remove(); } }));
    bus.on(() => { badge.style.display = bus.filter && !v.filterable ? "" : "none"; });
    v.wrap = wrap;
    v.draw();
    return v;
  }

  // ---------------------------------------------------------------- filter
  // Builds sample filters from metadata and emits the equivalent data.query_samples(...) call.
  const qname = n => /^[A-Za-z_][A-Za-z0-9_]*$/.test(n) ? n : "`" + n + "`";
  function makeFilter(doc, bus) {
    const meta = doc.samples_meta;
    if (!meta) return null;
    const ids = meta.ids, cols = meta.columns, byName = {};
    cols.forEach((c, k) => byName[c.name] = k);
    let clauses = [];
    const panel = el("div", { class: "vm-filter", style: "display:none" });
    const active = cl => { const c = cols[cl.col]; return c.kind === "categorical" ? cl.cats.size < c.categories.length : (cl.lo !== null || cl.hi !== null); };
    function test(cl, r) {
      const c = cols[cl.col];
      if (c.kind === "categorical") { const k = c.codes[r]; return k >= 0 && cl.cats.has(k); }
      const v = c.values[r]; if (v === null || v === undefined || !isFinite(v)) return false;
      return (cl.lo === null || v >= cl.lo) && (cl.hi === null || v <= cl.hi);
    }
    function query() {
      return clauses.filter(active).map(cl => { const c = cols[cl.col], n = qname(c.name);
        if (c.kind === "categorical") { const ks = [...cl.cats].sort((a, b) => a - b).map(k => c.pyreprs[k]);
          return ks.length === 1 ? `${n} == ${ks[0]}` : `${n} in [${ks.join(", ")}]`; }
        const parts = []; if (cl.lo !== null) parts.push(`${n} >= ${cl.lo}`); if (cl.hi !== null) parts.push(`${n} <= ${cl.hi}`); return parts.join(" and ");
      }).join(" and ");
    }
    function state() { return clauses.map(cl => { const c = cols[cl.col];
      return c.kind === "categorical" ? { column: c.name, values: [...cl.cats].map(k => c.categories[k]) } : { column: c.name, min: cl.lo, max: cl.hi }; }); }
    function apply() {
      const act = clauses.filter(active);
      if (!act.length) { bus.setFilter(null, "", state()); render(); return; }
      const keep = []; for (let r = 0; r < ids.length; r++) if (act.every(cl => test(cl, r))) keep.push(ids[r]);
      bus.setFilter(keep, query(), state()); render();
    }
    function restore(st) {
      clauses = (st || []).filter(s => s.column in byName).map(s => { const k = byName[s.column], c = cols[k];
        if (c.kind === "categorical") return { col: k, cats: new Set((s.values || []).map(v => c.categories.indexOf(String(v))).filter(i => i >= 0)) };
        return { col: k, lo: s.min ?? null, hi: s.max ?? null }; });
      apply();
    }
    function addClause(k) { const c = cols[k];
      clauses.push(c.kind === "categorical" ? { col: k, cats: new Set(c.categories.map((_, i) => i)) } : { col: k, lo: null, hi: null }); render(); }
    function render() {
      panel.innerHTML = "";
      clauses.forEach((cl, ci) => {
        const c = cols[cl.col], row = el("div", { class: "vm-frow" }, [el("b", { text: c.name })]);
        if (c.kind === "categorical") {
          const counts = new Array(c.categories.length).fill(0); c.codes.forEach(k => k >= 0 && counts[k]++);
          c.categories.forEach((cat, k) => { const cb = el("input", { type: "checkbox" }); cb.checked = cl.cats.has(k);
            cb.addEventListener("change", () => { cb.checked ? cl.cats.add(k) : cl.cats.delete(k); apply(); });
            row.appendChild(el("label", { class: "vm-chip" }, [cb, ` ${cat} `, el("small", { text: `(${counts[k]})` })])); });
          const nmiss = c.codes.filter(k => k < 0).length;
          if (nmiss && active(cl)) row.appendChild(el("small", { class: "vm-note", text: `${nmiss} missing excluded` }));
        } else {
          const mk = (key, ph) => { const inp = el("input", { class: "vm-input vm-num", type: "number", step: "any", placeholder: ph });
            if (cl[key] !== null) inp.value = cl[key];
            inp.addEventListener("change", () => { cl[key] = inp.value === "" ? null : +inp.value; apply(); }); return inp; };
          row.appendChild(mk("lo", "min " + fmt(c.min))); row.appendChild(el("span", { text: "to" })); row.appendChild(mk("hi", "max " + fmt(c.max)));
        }
        row.appendChild(el("button", { class: "vm-btn", text: "×", title: "Remove condition", onclick: () => { clauses.splice(ci, 1); apply(); } }));
        panel.appendChild(row);
      });
      const used = new Set(clauses.map(c => c.col));
      const add = el("select", { class: "vm-select", onchange: e => { if (e.target.value !== "") addClause(+e.target.value); } },
        [el("option", { value: "", text: "+ Add condition…" })].concat(cols.map((c, k) => used.has(k) ? null : el("option", { value: k, text: `${c.name} (${c.kind === "categorical" ? c.categories.length + " values" : "numeric"})` }))));
      const n = bus.filter ? bus.filter.size : ids.length, q = query();
      const code = q ? `subset = data.query_samples(${JSON.stringify(q)})` : "subset = data";
      panel.appendChild(el("div", { class: "vm-frow" }, [add,
        el("span", { class: "vm-note", text: `${n.toLocaleString()} of ${ids.length.toLocaleString()} samples` }),
        q ? el("code", { class: "vm-query", text: code }) : null,
        q ? el("button", { class: "vm-btn", text: "Copy Python", onclick: () => navigator.clipboard && navigator.clipboard.writeText(code) }) : null,
        clauses.length ? el("button", { class: "vm-btn", text: "Clear filter", onclick: () => { clauses = []; apply(); } }) : null]));
    }
    render();
    return { panel, restore, render, toggle() { panel.style.display = panel.style.display === "none" ? "" : "none"; } };
  }

  // ------------------------------------------------- saved selections/bookmarks
  function makeSaved(doc, bus, filt, opts) {
    const key = "viromosaic:selections:" + (doc.key || doc.title);
    let list = (opts.saved || doc.selections || []).map(s => Object.assign({}, s));
    if (opts.persist !== false) {
      try { const local = JSON.parse(localStorage.getItem(key) || "[]");
        local.forEach(s => { const i = list.findIndex(x => x.name === s.name); i >= 0 ? (list[i] = s) : list.push(s); }); } catch (e) { /* storage unavailable */ }
    }
    const pick = el("select", { class: "vm-select", title: "Saved selections and bookmarks" });
    const nameIn = el("input", { class: "vm-input", placeholder: "Name, then Enter", style: "display:none;width:150px" });
    const del = el("button", { class: "vm-btn", text: "Delete", style: "display:none" });
    function persist() {
      if (opts.persist !== false) try { localStorage.setItem(key, JSON.stringify(list)); } catch (e) { /* ignore */ }
      if (opts.onSaved) opts.onSaved(list.map(s => Object.assign({}, s)));
    }
    function render() {
      pick.innerHTML = "";
      pick.appendChild(el("option", { value: "", text: list.length ? `Saved (${list.length})…` : "No saved selections" }));
      list.forEach((s, i) => pick.appendChild(el("option", { value: i,
        text: `${s.name} · ${(s.samples || []).length}s/${(s.features || []).length}f${s.query ? " · filtered" : ""}` })));
      del.style.display = "none";
    }
    pick.addEventListener("change", () => { const s = list[+pick.value]; if (!s) { del.style.display = "none"; return; }
      if (filt) filt.restore(s.filter || []);
      bus.set(s.samples || [], s.features || [], "replace"); del.style.display = ""; });
    del.addEventListener("click", () => { const i = +pick.value; if (isNaN(i) || !list[i]) return; list.splice(i, 1); persist(); render(); });
    const save = el("button", { class: "vm-btn", text: "Save", title: "Save the current selection and filter as a named bookmark",
      onclick: () => { nameIn.style.display = ""; nameIn.value = ""; nameIn.focus(); } });
    nameIn.addEventListener("keydown", ev => {
      if (ev.key === "Escape") { nameIn.style.display = "none"; return; }
      if (ev.key !== "Enter" || !nameIn.value.trim()) return;
      const s = { name: nameIn.value.trim(), samples: [...bus.samples], features: [...bus.features], query: bus.filterQuery,
        filter: bus.filterState, description: "", created: new Date().toISOString() };
      const i = list.findIndex(x => x.name === s.name); i >= 0 ? (list[i] = s) : list.push(s);
      nameIn.style.display = "none"; persist(); render(); pick.value = String(list.indexOf(s)); del.style.display = "";
    });
    render();
    return { els: [save, nameIn, pick, del], all: () => list, set(l) { list = (l || []).map(s => Object.assign({}, s)); render(); } };
  }

  function topbar(root, doc, bus, filt, saved) {
    const stat = el("span", { class: "vm-selstat" });
    const undo = el("button", { class: "vm-btn", text: "Undo", onclick: () => bus.undo() });
    const redo = el("button", { class: "vm-btn", text: "Redo", onclick: () => bus.redo() });
    const search = el("input", { class: "vm-input", type: "search", placeholder: "Search samples, features, taxa…" });
    search.addEventListener("keydown", ev => { if (ev.key !== "Enter") return; const q = search.value.trim().toLowerCase(); if (!q) return;
      const S = new Set(), F = new Set();
      doc.figures.forEach(f => { const p = f.payload;
        (p.ids || []).forEach((id, i) => { if (String(id).toLowerCase().includes(q)) { if (p.entity === "sample") S.add(id); else if (p.entity === "feature") F.add(id); else if (p.entity === "pair") { S.add(p.sample_ids[i]); F.add(p.feature_ids[i]); } } });
        if (f.spec.view === "heatmap") { (p.col_ids || []).forEach(id => String(id).toLowerCase().includes(q) && S.add(id));
          if (p.row_entity !== "sample") p.rows.forEach((r, i) => { if (String(r).toLowerCase().includes(q)) (p.row_members ? p.row_members[i] : [r]).forEach(x => F.add(x)); }); }
        if (p.hover) for (const k in p.hover) p.hover[k].forEach((v, i) => { if (v !== null && String(v).toLowerCase() === q && p.ids) { if (p.entity === "sample") S.add(p.ids[i]); else if (p.entity === "feature") F.add(p.ids[i]); } });
      });
      bus.set(S.size ? [...S] : undefined, F.size ? [...F] : undefined, ev.shiftKey ? "add" : "replace"); });
    const exportJson = () => JSON.stringify([{ name: "current", samples: [...bus.samples], features: [...bus.features], query: bus.filterQuery,
      filter: bus.filterState, description: "Exported from " + (doc.title || "VIROMOSAIC"), created: new Date().toISOString() }].concat(saved ? saved.all() : []), null, 2);
    const fbtn = filt ? el("button", { class: "vm-btn", text: "Filter", title: "Filter samples by metadata", onclick: () => filt.toggle() }) : null;
    const bar = el("div", { class: "vm-topbar" }, [
      el("span", { class: "vm-brand", html: `VIROMOSAIC<small>${esc(doc.title || "")}</small>` }), stat, search, fbtn, undo, redo,
      el("button", { class: "vm-btn", text: "Clear", onclick: () => bus.clear() })].concat(saved ? saved.els : []).concat([
      el("button", { class: "vm-btn", text: "Copy Python", title: "Python that reproduces this filter and selection", onclick: () => {
        const s = [...bus.samples], f = [...bus.features], lines = [];
        lines.push(bus.filterQuery ? `subset = data.query_samples(${JSON.stringify(bus.filterQuery)})` : "subset = data");
        if (s.length || f.length) { lines.push(`sel = subset.save_selection("selection", samples=${pyList(s)}, features=${pyList(f)})`);
          lines.push(`subset = subset.subset(${s.length ? "samples=sel.samples" : ""}${s.length && f.length ? ", " : ""}${f.length ? "features=sel.features" : ""})`); }
        navigator.clipboard && navigator.clipboard.writeText(lines.join("\n")); } }),
      el("button", { class: "vm-btn", text: "Export", title: "Download current + saved selections (JSON; data.load_selection reads it)",
        onclick: () => download("viromosaic_selections.json", exportJson(), "application/json") })
    ]));
    const host = el("div", { class: "vm-top" }, [bar, filt ? filt.panel : null]);
    root.insertBefore(host, root.firstChild);
    const upd = () => { const fl = bus.filter ? ` · filter: <b>${bus.filter.size.toLocaleString()}</b> samples` : "";
      stat.innerHTML = `Selected: <b>${bus.samples.size.toLocaleString()}</b> samples · <b>${bus.features.size.toLocaleString()}</b> features${fl}`;
      undo.disabled = !bus.past.length; redo.disabled = !bus.future.length; if (fbtn) fbtn.setAttribute("aria-pressed", String(!!bus.filter)); };
    bus.on(upd); upd();
    document.addEventListener("keydown", ev => {
      const a = document.activeElement; if (!(a === document.body || root.contains(a))) return;
      if (["INPUT", "SELECT", "TEXTAREA"].includes(ev.target.tagName)) return;
      if ((ev.metaKey || ev.ctrlKey) && ev.key.toLowerCase() === "z") { ev.preventDefault(); ev.shiftKey ? bus.redo() : bus.undo(); }
      if (ev.key === "Escape") bus.clear(); });
  }

  const VM = {
    version: "1.0",
    views: {},
    registerView(name, fn) { this.views[name] = fn; },
    decode, Bus,
    /* mount(root, doc, opts): opts.persist (localStorage bookmarks, default true),
       opts.saved (initial saved selections), opts.onSaved(list), opts.layout. Returns the app. */
    mount(root, rawDoc, opts) {
      opts = opts || {};
      const doc = decode(rawDoc), bus = new Bus(), views = [];
      root.classList.add("vm-root");
      if (!root.querySelector("[data-vm-fig]")) {
        root.appendChild(el("main", { class: "vm-" + (opts.layout || doc.layout || "grid") },
          doc.figures.map((_, i) => el("section", { class: "vm-panel", "data-vm-fig": i }))));
      }
      root.querySelectorAll("[data-vm-fig]").forEach(host => {
        const fig = doc.figures[+host.getAttribute("data-vm-fig")];
        if (fig) { const v = renderFigure(host, fig, bus); if (v) views.push(v); }
      });
      const filt = makeFilter(doc, bus);
      const saved = (doc.samples_meta || doc.selections || opts.saved) ? makeSaved(doc, bus, filt, opts) : null;
      if (doc.layout !== "single" || doc.figures.length > 1) topbar(root, doc, bus, filt, saved);
      else { const s = el("span", { class: "vm-selstat", style: "display:block;margin:6px 0" }); root.insertBefore(s, root.firstChild);
        bus.on(() => s.innerHTML = `Selected: <b>${bus.samples.size}</b> samples · <b>${bus.features.size}</b> features`); bus.emit(); }
      const widths = new Map();
      const ro = typeof ResizeObserver !== "undefined" ? new ResizeObserver(entries => entries.forEach(e => {
        const v = views.find(x => x.wrap === e.target), w = Math.round(e.contentRect.width);
        if (v && w > 0 && widths.get(v) !== w) { const first = !widths.has(v); widths.set(v, w); if (!first || w !== Math.round(v.canvas().clientWidth)) v.resize(); } })) : null;
      if (ro) views.forEach(v => ro.observe(v.wrap));
      else { let t = null; window.addEventListener("resize", () => { clearTimeout(t); t = setTimeout(() => views.forEach(v => v.resize()), 120); }); }
      if (window.matchMedia) window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => views.forEach(v => v.draw()));
      const app = { bus, views, doc, filter: filt, saved,
        setSaved: l => saved && saved.set(l), destroy: () => { if (ro) ro.disconnect(); } };
      VM.app = app; VM.bus = bus; VM.doc = doc;
      return app;
    }
  };
  global.VM = VM;
})(typeof window !== "undefined" ? window : this);
