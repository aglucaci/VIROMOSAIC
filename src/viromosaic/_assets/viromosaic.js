/* VIROMOSAIC interactive renderer (dependency-free, Canvas 2D).
 * One shared selection bus coordinates every view on a page: selecting samples or
 * features in any view highlights them everywhere. */
(function (global) {
  "use strict";

  // ------------------------------------------------------------------ utils
  function decode(o) {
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
  const CMAPS = {
    viridis: ["#440154", "#482878", "#3e4989", "#31688e", "#26828e", "#1f9e89", "#35b779", "#6ece58", "#b5de2b", "#fde725"],
    cividis: ["#00204c", "#00336f", "#39486b", "#575d6d", "#707173", "#8a8779", "#a69d75", "#c4b56c", "#e4cf5b", "#ffea46"],
    magma: ["#000004", "#180f3d", "#440f76", "#721f81", "#9e2f7f", "#cd4071", "#f1605d", "#fd9668", "#feca8d", "#fcfdbf"],
    rdbu: ["#053061", "#2166ac", "#4393c3", "#92c5de", "#d1e5f0", "#f7f7f7", "#fddbc7", "#f4a582", "#d6604d", "#b2182b", "#67001f"]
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
  function scatterView(ctx0) {
    const { fig, wrap, head, legend, bus } = ctx0, p = fig.payload, n = p.x.length;
    const H = fig.spec.height || 460, M = { l: 62, r: 14, t: 8, b: 44 };
    const cv = makeCanvas(wrap, H);
    const sid = i => p.entity === "sample" ? p.ids[i] : p.entity === "pair" ? p.sample_ids[i] : null;
    const fid = i => p.entity === "feature" ? p.ids[i] : p.entity === "pair" ? p.feature_ids[i] : null;
    const ok = i => p.entity === "feature" || bus.allowed(sid(i));
    const tx = v => p.xlog ? (v > 0 ? Math.log10(v) : NaN) : v, ty = v => p.ylog ? (v > 0 ? Math.log10(v) : NaN) : v;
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
      for (let i = 0; i < R * C; i++) {
        const s = p.states[i], o = i * 4; let rgb;
        if (s !== 0) rgb = STATE_RGB[s] || [220, 220, 220];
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
      if (bus.samples.size) { c.fillStyle = css("--vm-dim");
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
      const rows = [["sample", p.cols[j]], [p.value_label, s === 0 ? p.values[k] : null], ["state", STATE_LABEL[s] || s]];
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
        if (inMatrix) { const j = colAt(d.x0, b); if (j >= 0 && j < C) bus.set(colSamples(j), undefined, ev.shiftKey ? "toggle" : "replace"); return; }
        draw(); return;
      }
      if (onLabels || d.alt) { let ia = rowAt(Math.min(d.y0, d.y), b), ib = rowAt(Math.max(d.y0, d.y), b); ia = Math.max(0, ia); ib = Math.min(R - 1, ib);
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

  // ================================================================ PANELS
  const VIEWS = { heatmap: heatmapView, embedding: scatterView, prevalence: scatterView, modality_comparison: scatterView,
    associations: scatterView, composition: compositionView, diversity: diversityView, rank_abundance: rankView,
    lines: linesView, upset: upsetView };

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
    version: "0.2",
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
