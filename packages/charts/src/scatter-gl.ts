import { Deck, OrthographicView } from "@deck.gl/core";
import { ScatterplotLayer } from "@deck.gl/layers";
import { hexToRgb, lut } from "@viromosaic/core";
import { cssVar, fmt, modeButtons, mouse, niceTicks, rgbOf, tipTable, tooltip, type ChartHandle, type ViewHost } from "./common.js";

export interface ColorEncoding {
  type: "categorical" | "continuous";
  name: string;
  codes?: Int32Array | Uint8Array | number[];
  categories?: string[];
  colors?: string[];
  values?: Float32Array | number[];
  min?: number; max?: number; cmap?: string;
  missing_color?: string;
}

/** Same payload as the canvas scatter (viromosaic.pl.embedding / prevalence / ...). */
export interface ScatterPayload {
  entity: "sample" | "feature" | "pair";
  ids: string[];
  sample_ids?: string[];
  feature_ids?: string[];
  x: Float32Array | number[];
  y: Float32Array | number[];
  xlabel: string; ylabel: string;
  xlog?: boolean; ylog?: boolean;
  color?: ColorEncoding | null;
  hover?: Record<string, unknown[]>;
  size?: number | null;
  hline?: number | null;
  /** log axes: where zeros are drawn (a 'not detected' line); absent = zeros are not drawn */
  x_floor?: number | null; y_floor?: number | null;
}

const logPos = (v: number, floor?: number | null) => (v > 0 ? Math.log10(v) : floor && v === 0 ? Math.log10(floor) : NaN);

const M = { l: 62, r: 14, t: 8, b: 44 };

/** GPU scatter (deck.gl ScatterplotLayer): box/click selection, hover, wheel zoom, pan,
 * linked to the shared selection bus. Comfortable at 10^6 points. */
export class ScatterGL implements ChartHandle {
  readonly filterable: boolean;
  private deck: any;
  private overlay: HTMLCanvasElement;
  private box: HTMLDivElement;
  private n: number;
  private pos: Float32Array;       // world coordinates (log-transformed where requested)
  private rgba: Uint8Array;        // base colours
  private view: { x0: number; x1: number; y0: number; y1: number };
  private home: { x0: number; x1: number; y0: number; y1: number };
  private mode = "box";
  private drag: { x0: number; y0: number; x: number; y: number; shift: boolean; pan?: { x0: number; x1: number; y0: number; y1: number } } | null = null;
  private hoverIdx = -1;
  private unsub: () => void = () => {};

  constructor(private host: ViewHost, private p: ScatterPayload) {
    const n = (this.n = p.x.length);
    this.filterable = p.entity !== "feature";
    this.pos = new Float32Array(n * 2);
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let i = 0; i < n; i++) {
      const x = p.xlog ? logPos(p.x[i], p.x_floor) : p.x[i];
      const y = p.ylog ? logPos(p.y[i], p.y_floor) : p.y[i];
      this.pos[2 * i] = x; this.pos[2 * i + 1] = y;
      if (Number.isFinite(x) && Number.isFinite(y)) { x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y); }
    }
    if (!Number.isFinite(x0)) { x0 = 0; x1 = 1; y0 = 0; y1 = 1; }
    const px = (x1 - x0 || 1) * 0.05, py = (y1 - y0 || 1) * 0.05;
    this.home = { x0: x0 - px, x1: x1 + px, y0: y0 - py, y1: y1 + py };
    this.view = { ...this.home };
    this.rgba = this.baseColors();
    const wrap = host.wrap;
    wrap.style.position = "relative";
    wrap.style.height = `${host.height}px`;
    const deckDiv = document.createElement("div");
    Object.assign(deckDiv.style, { position: "absolute", left: `${M.l}px`, top: `${M.t}px`, right: `${M.r}px`, bottom: `${M.b}px` });
    this.overlay = document.createElement("canvas");
    Object.assign(this.overlay.style, { position: "absolute", left: "0", top: "0", width: "100%", height: "100%", pointerEvents: "none" });
    this.box = document.createElement("div");
    Object.assign(this.box.style, { position: "absolute", border: "1px dashed", display: "none", pointerEvents: "none" });
    wrap.append(deckDiv, this.overlay, this.box);
    this.deck = new Deck({
      parent: deckDiv,
      views: new OrthographicView({ id: "scatter", flipY: false }),
      viewState: this.viewState(),
      controller: false,
      layers: [],
      deviceProps: { type: "webgl", webgl: { preserveDrawingBuffer: true } } as any,
      onHover: (info: any) => this.onHover(info),
      getCursor: () => (this.mode === "pan" ? "grab" : "crosshair"),
    } as any);
    this.bindEvents(deckDiv);
    modeButtons(host.head, [["box", "▭", "Box select (shift = add)"], ["pan", "✥", "Pan (wheel zooms; double-click resets)"]],
      () => this.mode, m => { this.mode = m; });
    this.legend();
    this.unsub = (host.bus.on(() => this.draw()) as unknown as (() => void)) || (() => {});
  }

  private sid(i: number) { return this.p.entity === "sample" ? this.p.ids[i] : this.p.entity === "pair" ? this.p.sample_ids![i] : null; }
  private fid(i: number) { return this.p.entity === "feature" ? this.p.ids[i] : this.p.entity === "pair" ? this.p.feature_ids![i] : null; }
  private ok(i: number) { const s = this.sid(i); return this.p.entity === "feature" || s === null || this.host.bus.allowed(s); }

  private baseColors(): Uint8Array {
    const { p, n } = this;
    const out = new Uint8Array(n * 4);
    const c = p.color;
    const accent = rgbOf(cssVar("--vm-accent", "#0b6bcb"));
    const pal = c?.type === "categorical" ? (c.colors ?? []).map(hexToRgb) : [];
    const miss = hexToRgb(c?.missing_color ?? "#f2f2f2");
    const L = c?.type === "continuous" ? lut(c.cmap ?? "viridis") : null;
    for (let i = 0; i < n; i++) {
      let rgb: [number, number, number] = accent;
      if (c?.type === "categorical") { const k = Number(c.codes![i]); rgb = k >= 0 ? pal[k] : miss; }
      else if (c?.type === "continuous" && L) {
        const v = Number(c.values![i]);
        if (!Number.isFinite(v)) rgb = miss;
        else { const k = Math.max(0, Math.min(255, Math.round(((v - c.min!) / ((c.max! - c.min!) || 1)) * 255))) * 3; rgb = [L[k], L[k + 1], L[k + 2]]; }
      }
      out[4 * i] = rgb[0]; out[4 * i + 1] = rgb[1]; out[4 * i + 2] = rgb[2]; out[4 * i + 3] = 217;
    }
    return out;
  }

  private size() { const r = this.host.wrap.getBoundingClientRect(); return { w: Math.max(50, r.width - M.l - M.r), h: this.host.height - M.t - M.b }; }

  private viewState() {
    const { w, h } = this.size(), v = this.view;
    return { target: [(v.x0 + v.x1) / 2, (v.y0 + v.y1) / 2, 0], zoom: [Math.log2(w / (v.x1 - v.x0)), Math.log2(h / (v.y1 - v.y0))] };
  }

  private relevant() {
    const b = this.host.bus;
    return this.p.entity === "sample" ? b.samples.size > 0 : this.p.entity === "feature" ? b.features.size > 0 : b.samples.size + b.features.size > 0;
  }
  private isSel(i: number) {
    const b = this.host.bus, s = this.sid(i), f = this.fid(i);
    if (this.p.entity === "sample") return b.samples.has(s!);
    if (this.p.entity === "feature") return b.features.has(f!);
    return (!b.samples.size || b.samples.has(s!)) && (!b.features.size || b.features.has(f!));
  }

  draw(): void {
    const { n } = this;
    const rel = this.relevant();
    const pos = new Float32Array(this.pos);
    const col = new Uint8Array(this.rgba);
    const selIdx: number[] = [];
    for (let i = 0; i < n; i++) {
      if (!this.ok(i)) { pos[2 * i] = NaN; pos[2 * i + 1] = NaN; continue; }
      if (rel) { if (this.isSel(i)) selIdx.push(i); else col[4 * i + 3] = 40; }
    }
    const radius = this.p.size ? this.p.size / 2 : n < 2000 ? 3.6 : n < 20000 ? 2.2 : n < 200000 ? 1.4 : 1;
    const selPos = new Float32Array(selIdx.length * 2), selCol = new Uint8Array(selIdx.length * 4);
    selIdx.forEach((i, k) => { selPos[2 * k] = this.pos[2 * i]; selPos[2 * k + 1] = this.pos[2 * i + 1]; selCol.set(this.rgba.subarray(4 * i, 4 * i + 4), 4 * k); selCol[4 * k + 3] = 255; });
    const sel = rgbOf(cssVar("--vm-sel", "#d55e00"));
    this.deck.setProps({
      viewState: this.viewState(),
      layers: [
        new ScatterplotLayer({ id: "pts", data: <any> { length: n, attributes: { getPosition: { value: pos, size: 2 }, getFillColor: { value: col, size: 4, normalized: true } } },
          radiusUnits: "pixels", getRadius: radius, pickable: true } as any),
        new ScatterplotLayer({ id: "sel", data: <any> { length: selIdx.length, attributes: { getPosition: { value: selPos, size: 2 }, getFillColor: { value: selCol, size: 4, normalized: true } } },
          radiusUnits: "pixels", getRadius: radius + 1, stroked: true, getLineColor: [...sel, 255], lineWidthUnits: "pixels", getLineWidth: 1.2, pickable: false } as any),
      ],
    });
    this.drawAxes();
  }

  private drawAxes(): void {
    const c = this.overlay, dpr = window.devicePixelRatio || 1, W = this.host.wrap.clientWidth, H = this.host.height;
    c.width = W * dpr; c.height = H * dpr;
    const g = c.getContext("2d")!;
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    const { w, h } = this.size(), v = this.view, p = this.p;
    g.font = `11px ${cssVar("--vm-font", "sans-serif")}`;
    g.fillStyle = cssVar("--vm-muted", "#6b7280");
    g.strokeStyle = cssVar("--vm-axis", "#9aa0a6");
    g.strokeRect(M.l + 0.5, M.t + 0.5, w, h);
    const lab = (val: number, log?: boolean) => (log ? (Number.isInteger(val) ? (val >= -2 && val <= 3 ? String(+(10 ** val).toPrecision(3)) : `1e${val}`) : "") : fmt(val));
    const xt = p.xlog ? niceTicks(Math.floor(v.x0), Math.ceil(v.x1), 6).filter(Number.isInteger) : niceTicks(v.x0, v.x1, Math.max(3, w / 90));
    const yt = p.ylog ? niceTicks(Math.floor(v.y0), Math.ceil(v.y1), 6).filter(Number.isInteger) : niceTicks(v.y0, v.y1, Math.max(3, h / 60));
    g.textAlign = "center"; g.textBaseline = "top";
    xt.forEach(t => { const x = M.l + ((t - v.x0) / (v.x1 - v.x0)) * w; if (x >= M.l - 1 && x <= M.l + w + 1) g.fillText(lab(t, p.xlog), x, M.t + h + 4); });
    g.textAlign = "right"; g.textBaseline = "middle";
    yt.forEach(t => { const y = M.t + h - ((t - v.y0) / (v.y1 - v.y0)) * h; if (y >= M.t - 1 && y <= M.t + h + 1) g.fillText(lab(t, p.ylog), M.l - 5, y); });
    if (p.hline !== undefined && p.hline !== null) {
      const y = M.t + h - ((p.hline - v.y0) / (v.y1 - v.y0)) * h;
      g.setLineDash([4, 4]); g.beginPath(); g.moveTo(M.l, y); g.lineTo(M.l + w, y); g.stroke(); g.setLineDash([]);
    }
    g.save(); g.setLineDash([2, 3]); g.font = `10px ${cssVar("--vm-font", "sans-serif")}`;
    if (p.xlog && p.x_floor) {
      const x = M.l + ((Math.log10(p.x_floor) - v.x0) / (v.x1 - v.x0)) * w;
      if (x >= M.l && x <= M.l + w) {
        g.beginPath(); g.moveTo(x, M.t); g.lineTo(x, M.t + h); g.stroke();
        g.save(); g.translate(x + 3, M.t + 4); g.rotate(Math.PI / 2); g.textAlign = "left"; g.textBaseline = "bottom"; g.fillText("not detected", 0, 0); g.restore();
      }
    }
    if (p.ylog && p.y_floor) {
      const y = M.t + h - ((Math.log10(p.y_floor) - v.y0) / (v.y1 - v.y0)) * h;
      if (y >= M.t && y <= M.t + h) {
        g.beginPath(); g.moveTo(M.l, y); g.lineTo(M.l + w, y); g.stroke();
        g.textAlign = "right"; g.textBaseline = "bottom"; g.fillText("not detected", M.l + w - 4, y - 2);
      }
    }
    g.restore();
    g.fillStyle = cssVar("--vm-fg", "#1f2328"); g.textAlign = "center"; g.textBaseline = "bottom";
    g.fillText(p.xlabel, M.l + w / 2, M.t + h + 34);
    g.save(); g.translate(M.l - 46, M.t + h / 2); g.rotate(-Math.PI / 2); g.textBaseline = "top"; g.fillText(p.ylabel, 0, 0); g.restore();
  }

  private toWorld(px: number, py: number): [number, number] {
    const { w, h } = this.size(), v = this.view;
    return [v.x0 + ((px - M.l) / w) * (v.x1 - v.x0), v.y0 + ((M.t + h - py) / h) * (v.y1 - v.y0)];
  }

  private select(idx: number[], mode: "replace" | "add" | "toggle") {
    const S: string[] = [], F: string[] = [];
    idx.forEach(i => { const s = this.sid(i), f = this.fid(i); if (s !== null) S.push(s); if (f !== null) F.push(f); });
    this.host.bus.set(this.p.entity === "feature" ? undefined : S, this.p.entity === "sample" ? undefined : F, mode);
  }

  private bindEvents(el: HTMLElement) {
    const wrap = this.host.wrap;
    wrap.addEventListener("mousedown", ev => {
      const [x, y] = mouse(ev, wrap);
      this.drag = { x0: x, y0: y, x, y, shift: ev.shiftKey, pan: this.mode === "pan" ? { ...this.view } : undefined };
    });
    window.addEventListener("mousemove", ev => {
      if (!this.drag) return;
      const [x, y] = mouse(ev, wrap); this.drag.x = x; this.drag.y = y;
      if (this.drag.pan) {
        const { w, h } = this.size(), v0 = this.drag.pan;
        const dx = ((x - this.drag.x0) / w) * (v0.x1 - v0.x0), dy = ((y - this.drag.y0) / h) * (v0.y1 - v0.y0);
        this.view = { x0: v0.x0 - dx, x1: v0.x1 - dx, y0: v0.y0 + dy, y1: v0.y1 + dy };
        this.deck.setProps({ viewState: this.viewState() }); this.drawAxes();
      } else {
        Object.assign(this.box.style, { display: "block", left: `${Math.min(x, this.drag.x0)}px`, top: `${Math.min(y, this.drag.y0)}px`,
          width: `${Math.abs(x - this.drag.x0)}px`, height: `${Math.abs(y - this.drag.y0)}px`, borderColor: cssVar("--vm-sel", "#d55e00") });
      }
    });
    window.addEventListener("mouseup", ev => {
      const d = this.drag; if (!d) return; this.drag = null; this.box.style.display = "none";
      if (d.pan) return;
      if (Math.abs(d.x - d.x0) < 3 && Math.abs(d.y - d.y0) < 3) {
        if (this.hoverIdx >= 0) this.select([this.hoverIdx], ev.shiftKey ? "toggle" : "replace");
        else if (!ev.shiftKey) this.host.bus.clear();
        return;
      }
      const [ax, ay] = this.toWorld(Math.min(d.x0, d.x), Math.max(d.y0, d.y));
      const [bx, by] = this.toWorld(Math.max(d.x0, d.x), Math.min(d.y0, d.y));
      const idx: number[] = [];
      for (let i = 0; i < this.n; i++) {
        const x = this.pos[2 * i], y = this.pos[2 * i + 1];
        if (x >= ax && x <= bx && y >= ay && y <= by && this.ok(i)) idx.push(i);
      }
      this.select(idx, d.shift || ev.shiftKey ? "add" : "replace");
    });
    wrap.addEventListener("wheel", ev => {
      ev.preventDefault();
      const [px, py] = mouse(ev, wrap), [ax, ay] = this.toWorld(px, py), f = Math.exp(ev.deltaY * 0.0015), v = this.view;
      this.view = { x0: ax + (v.x0 - ax) * f, x1: ax + (v.x1 - ax) * f, y0: ay + (v.y0 - ay) * f, y1: ay + (v.y1 - ay) * f };
      this.deck.setProps({ viewState: this.viewState() }); this.drawAxes();
    }, { passive: false });
    wrap.addEventListener("dblclick", () => { this.view = { ...this.home }; this.draw(); });
    wrap.addEventListener("mouseleave", () => tooltip(null, null));
    void el;
  }

  private onHover(info: any) {
    const i = info && info.layer && info.layer.id === "pts" ? info.index : -1;
    this.hoverIdx = i;
    if (i < 0 || !info.srcEvent) { tooltip(null, null); return; }
    const p = this.p, rows: Array<[string, unknown]> = [[p.xlabel, p.x[i]], [p.ylabel, p.y[i]]];
    if (p.color) rows.push([p.color.name, p.color.type === "categorical" ? (Number(p.color.codes![i]) >= 0 ? p.color.categories![Number(p.color.codes![i])] : "NA") : p.color.values![i]]);
    for (const k in p.hover ?? {}) rows.push([k, p.hover![k][i]]);
    tooltip(info.srcEvent, tipTable(p.entity === "pair" ? `${p.sample_ids![i]} · ${p.feature_ids![i]}` : p.ids[i], rows));
  }

  private legend() {
    const L = this.host.legend, c = this.p.color;
    if (!L || !c) return;
    if (c.type === "categorical") {
      L.append(Object.assign(document.createElement("span"), { textContent: `${c.name}:` }));
      c.categories!.forEach((cat, k) => {
        const s = document.createElement("span"); s.className = "vm-click"; s.title = "Click to select";
        s.innerHTML = `<i style="background:${c.colors![k]}"></i>${cat}`;
        s.onclick = () => { const idx: number[] = []; for (let i = 0; i < this.n; i++) if (Number(c.codes![i]) === k && this.ok(i)) idx.push(i); this.select(idx, "replace"); };
        L.append(s);
      });
    } else {
      const s = document.createElement("span");
      s.innerHTML = `${c.name}: ${fmt(c.min)} <i class="vm-ramp" style="background:linear-gradient(90deg,#440154,#31688e,#35b779,#fde725)"></i> ${fmt(c.max)}`;
      L.append(s);
    }
    const badge = document.createElement("span");
    badge.textContent = `WebGL · ${this.n.toLocaleString()} points`;
    L.append(badge);
  }

  resize(): void { this.deck.setProps({ width: "100%", height: "100%" }); this.draw(); }
  canvas(): HTMLCanvasElement {
    // composite deck (WebGL) + axes overlay for export
    const out = document.createElement("canvas"), dpr = window.devicePixelRatio || 1;
    out.width = this.overlay.width; out.height = this.overlay.height;
    const g = out.getContext("2d")!;
    g.fillStyle = cssVar("--vm-panel", "#fff"); g.fillRect(0, 0, out.width, out.height);
    this.deck.redraw("export");
    const dc: HTMLCanvasElement = this.deck.getCanvas ? this.deck.getCanvas() : (this.deck as any).canvas;
    if (dc) g.drawImage(dc, M.l * dpr, M.t * dpr, (this.size().w) * dpr, (this.size().h) * dpr);
    g.drawImage(this.overlay, 0, 0);
    return out;
  }
  destroy(): void { this.unsub(); this.deck.finalize(); }
}
