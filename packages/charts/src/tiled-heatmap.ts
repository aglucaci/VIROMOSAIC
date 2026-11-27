import { Deck, OrthographicView } from "@deck.gl/core";
import { BitmapLayer, PathLayer, SolidPolygonLayer } from "@deck.gl/layers";
import { colorize, decodeTile, fetchArrow, loadAxes, STATE_RGB, type TileData, type TileMeta } from "@viromosaic/core";
import { cssVar, fmt, modeButtons, mouse, rgbOf, tipTable, tooltip, type ChartHandle, type ViewHost } from "./common.js";

export interface TiledHeatmapPayload {
  /** e.g. "/api/tiles/main" */
  endpoint: string;
  meta: TileMeta;
  cmap?: string;
}

type Stat = "mean" | "max" | "prevalence";
const M = { l: 150, r: 10, t: 22, b: 24 };

/** Heatmap of an arbitrarily large features × samples matrix: fetches only the Arrow tiles in
 * view at the zoom-appropriate level of a server-side multiscale pyramid and draws them as GPU
 * textures (deck.gl BitmapLayer). Every block carries mean / max / prevalence. */
export class TiledHeatmap implements ChartHandle {
  readonly filterable = true;
  private deck: any;
  private overlay: HTMLCanvasElement;
  private box: HTMLDivElement;
  private meta: TileMeta;
  private cmap: string;
  private stat: Stat = "mean";
  private view: { c0: number; c1: number; r0: number; r1: number };
  private tiles = new Map<string, TileData>();
  private pending = new Set<string>();
  private images = new Map<string, HTMLCanvasElement>();
  private rowIds: string[] = [];
  private colIds: string[] = [];
  private colIndex = new Map<string, number>();
  private rowIndex = new Map<string, number>();
  private mode = "box";
  private drag: { x0: number; y0: number; x: number; y: number; shift: boolean; alt: boolean; pan?: { c0: number; c1: number; r0: number; r1: number } } | null = null;
  private range: [number, number];
  private unsub: () => void = () => {};
  private status: HTMLSpanElement;

  constructor(private host: ViewHost, private p: TiledHeatmapPayload) {
    this.meta = p.meta;
    this.cmap = p.cmap ?? "viridis";
    this.range = [p.meta.vmin, p.meta.vmax];
    this.view = { c0: 0, c1: p.meta.cols, r0: 0, r1: p.meta.rows };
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
      views: new OrthographicView({ id: "hm", flipY: true }),
      viewState: this.viewState(),
      controller: false,
      layers: [],
      deviceProps: { type: "webgl", webgl: { preserveDrawingBuffer: true } } as any,
      getCursor: () => (this.mode === "pan" ? "grab" : "crosshair"),
    } as any);
    this.status = document.createElement("span");
    this.bindEvents();
    modeButtons(host.head, [["box", "▭", "Drag to select samples (alt-drag selects features; shift adds)"],
      ["pan", "✥", "Pan (wheel zooms; shift-wheel rows only, alt-wheel columns only; double-click resets)"]],
      () => this.mode, m => { this.mode = m; });
    if (host.head) {
      const sel = document.createElement("select");
      sel.className = "vm-select"; sel.title = "Block statistic (multiscale aggregation)";
      (["mean", "max", "prevalence"] as Stat[]).forEach(s => sel.append(new Option(`block ${s}`, s)));
      sel.onchange = () => { this.stat = sel.value as Stat; this.images.clear(); this.updateRange(); this.draw(); this.legend(); };
      host.head.insertBefore(sel, host.head.querySelector(".vm-tools"));
    }
    this.legend();
    this.unsub = (host.bus.on(() => this.draw()) as unknown as (() => void)) || (() => {});
    loadAxes(`${p.endpoint}/axes.arrow`).then(ax => {
      this.rowIds = ax.rowIds; this.colIds = ax.colIds;
      ax.colIds.forEach((id, i) => this.colIndex.set(id, i));
      ax.rowIds.forEach((id, i) => this.rowIndex.set(id, i));
      this.draw();
    }).catch(e => console.error("VIROMOSAIC: axes", e));
  }

  // ------------------------------------------------------------ geometry
  private size() { const r = this.host.wrap.getBoundingClientRect(); return { w: Math.max(50, r.width - M.l - M.r), h: this.host.height - M.t - M.b }; }
  private viewState() {
    const { w, h } = this.size(), v = this.view;
    return { target: [(v.c0 + v.c1) / 2, (v.r0 + v.r1) / 2, 0], zoom: [Math.log2(w / (v.c1 - v.c0)), Math.log2(h / (v.r1 - v.r0))] };
  }
  private level(): number {
    const { w, h } = this.size(), v = this.view;
    const cpp = Math.max((v.c1 - v.c0) / w, (v.r1 - v.r0) / h, 1);
    return Math.max(0, Math.min(this.meta.zmax, this.meta.zmax - Math.ceil(Math.log2(cpp) - 1e-9)));
  }
  private toCell(px: number, py: number): [number, number] {
    const { w, h } = this.size(), v = this.view;
    return [v.c0 + ((px - M.l) / w) * (v.c1 - v.c0), v.r0 + ((py - M.t) / h) * (v.r1 - v.r0)];
  }
  private clampView() {
    const m = this.meta, v = this.view;
    const cw = Math.min(m.cols, Math.max(4, v.c1 - v.c0)), rh = Math.min(m.rows, Math.max(4, v.r1 - v.r0));
    const c0 = Math.max(0, Math.min(m.cols - cw, v.c0)), r0 = Math.max(0, Math.min(m.rows - rh, v.r0));
    this.view = { c0, c1: c0 + cw, r0, r1: r0 + rh };
  }

  // ---------------------------------------------------------------- tiles
  private key(z: number, x: number, y: number) { return `${z}/${x}/${y}`; }
  private visible(z: number): Array<[number, number, number]> {
    const span = this.meta.tile * 2 ** (this.meta.zmax - z), v = this.view, out: Array<[number, number, number]> = [];
    const tx0 = Math.max(0, Math.floor(v.c0 / span)), tx1 = Math.min(Math.ceil(this.meta.cols / span) - 1, Math.floor((v.c1 - 1e-9) / span));
    const ty0 = Math.max(0, Math.floor(v.r0 / span)), ty1 = Math.min(Math.ceil(this.meta.rows / span) - 1, Math.floor((v.r1 - 1e-9) / span));
    for (let y = ty0; y <= ty1; y++) for (let x = tx0; x <= tx1; x++) out.push([z, x, y]);
    return out;
  }
  private request(z: number, x: number, y: number) {
    const k = this.key(z, x, y);
    if (this.tiles.has(k) || this.pending.has(k)) return;
    this.pending.add(k);
    this.status.textContent = `loading ${this.pending.size} tile(s)…`;
    fetchArrow(`${this.p.endpoint}/${z}/${x}/${y}.arrow`).then(decodeTile).then(t => {
      this.tiles.set(k, t);
    }).catch(e => console.error("VIROMOSAIC: tile", k, e)).finally(() => {
      this.pending.delete(k);
      this.status.textContent = this.pending.size ? `loading ${this.pending.size} tile(s)…` : "";
      this.draw();
    });
  }
  private image(k: string, t: TileData): HTMLCanvasElement {
    const ik = `${k}:${this.stat}:${this.range[0]}:${this.range[1]}`;
    let c = this.images.get(ik);
    if (c) return c;
    c = document.createElement("canvas");
    c.width = t.cols; c.height = t.rows;
    const g = c.getContext("2d")!, img = g.createImageData(t.cols, t.rows);
    colorize(t[this.stat], t.state, this.cmap, this.range[0], this.range[1], img.data);
    g.putImageData(img, 0, 0);
    this.images.set(ik, c);
    return c;
  }
  private updateRange() {
    // mean and max share the value scale (same units) so colours are comparable across statistics and zooms
    this.range = this.stat === "prevalence" ? [0, 1] : [this.meta.vmin, this.meta.vmax];
  }

  // ----------------------------------------------------------------- draw
  draw(): void {
    this.clampView();
    const z = this.level();
    this.visible(0).forEach(([a, b, c]) => this.request(a, b, c));
    const want = this.visible(z);
    want.forEach(([a, b, c]) => this.request(a, b, c));
    const layers: any[] = [];
    const zs = z > 0 ? [0, z] : [0];
    for (const lz of zs) for (const [a, b, c] of this.visible(lz)) {
      const k = this.key(a, b, c), t = this.tiles.get(k);
      if (!t) continue;
      const span = t.cell;
      layers.push(new BitmapLayer({ id: `tile-${k}`, image: this.image(k, t),
        bounds: [t.col0, t.row0 + t.rows * span, t.col0 + t.cols * span, t.row0],
        textureParameters: { minFilter: "nearest", magFilter: "nearest" } } as any));
    }
    layers.push(...this.overlays());
    this.deck.setProps({ viewState: this.viewState(), layers });
    this.drawOverlay(z);
  }

  private runs(n: number, keep: (i: number) => boolean): Array<[number, number]> {
    const out: Array<[number, number]> = [];
    let s = -1;
    for (let i = 0; i <= n; i++) {
      const k = i < n && keep(i);
      if (k && s < 0) s = i;
      if (!k && s >= 0) { out.push([s, i]); s = -1; }
    }
    return out;
  }
  private overlays(): any[] {
    const b = this.host.bus, m = this.meta, out: any[] = [];
    const panel = rgbOf(cssVar("--vm-panel", "#ffffff"));
    const rects: number[][][] = [];
    const heavy: number[][][] = [];
    if (this.colIds.length) {
      if (b.samples.size) this.runs(m.cols, i => !b.samples.has(this.colIds[i])).forEach(([a, e]) => rects.push([[a, 0], [e, 0], [e, m.rows], [a, m.rows]]));
      if (b.filter) this.runs(m.cols, i => !b.allowed(this.colIds[i])).forEach(([a, e]) => heavy.push([[a, 0], [e, 0], [e, m.rows], [a, m.rows]]));
    }
    if (this.rowIds.length && b.features.size)
      this.runs(m.rows, i => !b.features.has(this.rowIds[i])).forEach(([a, e]) => rects.push([[0, a], [m.cols, a], [m.cols, e], [0, e]]));
    if (rects.length) out.push(new SolidPolygonLayer({ id: "dim", data: rects, getPolygon: (d: any) => d, getFillColor: [...panel, 175] as any }));
    if (heavy.length) out.push(new SolidPolygonLayer({ id: "filtered", data: heavy, getPolygon: (d: any) => d, getFillColor: [...panel, 235] as any }));
    if (m.groups.length > 1)
      out.push(new PathLayer({ id: "groups", data: m.groups.slice(1), getPath: (g: any) => [[g.start, 0], [g.start, m.rows]],
        getColor: [...panel, 255], widthUnits: "pixels", getWidth: 2 } as any));
    return out;
  }

  private drawOverlay(z: number) {
    const c = this.overlay, dpr = window.devicePixelRatio || 1, W = this.host.wrap.clientWidth, H = this.host.height;
    c.width = W * dpr; c.height = H * dpr;
    const g = c.getContext("2d")!;
    g.setTransform(dpr, 0, 0, dpr, 0, 0);
    const { w, h } = this.size(), v = this.view, font = cssVar("--vm-font", "sans-serif");
    g.strokeStyle = cssVar("--vm-axis", "#9aa0a6"); g.strokeRect(M.l + 0.5, M.t + 0.5, w, h);
    g.font = `11px ${font}`; g.fillStyle = cssVar("--vm-fg", "#1f2328"); g.textAlign = "center"; g.textBaseline = "bottom";
    for (const gr of this.meta.groups) {
      const a = M.l + ((gr.start - v.c0) / (v.c1 - v.c0)) * w, e = M.l + ((gr.end - v.c0) / (v.c1 - v.c0)) * w;
      const xa = Math.max(a, M.l), xe = Math.min(e, M.l + w);
      if (xe - xa > 30) g.fillText(gr.name, (xa + xe) / 2, M.t - 4);
    }
    const rowPx = h / (v.r1 - v.r0);
    if (this.rowIds.length && rowPx >= 8) {
      g.font = `${Math.min(11, rowPx - 1)}px ${font}`; g.textAlign = "right"; g.textBaseline = "middle";
      const b = this.host.bus;
      for (let r = Math.floor(v.r0); r < Math.min(this.meta.rows, Math.ceil(v.r1)); r++) {
        const id = this.rowIds[r]; g.fillStyle = b.features.has(id) ? cssVar("--vm-sel", "#d55e00") : cssVar("--vm-fg", "#1f2328");
        g.fillText(id.length > 22 ? id.slice(0, 21) + "…" : id, M.l - 4, M.t + (r + 0.5 - v.r0) * rowPx);
      }
    } else {
      g.save(); g.translate(M.l - 10, M.t + h / 2); g.rotate(-Math.PI / 2); g.textAlign = "center"; g.textBaseline = "bottom";
      g.fillStyle = cssVar("--vm-muted", "#6b7280"); g.fillText(`${this.meta.rows.toLocaleString()} features (zoom in for labels)`, 0, 0); g.restore();
    }
    g.fillStyle = cssVar("--vm-muted", "#6b7280"); g.textAlign = "center"; g.textBaseline = "top"; g.font = `11px ${font}`;
    const cs = 2 ** (this.meta.zmax - z);
    g.fillText(`${this.meta.cols.toLocaleString()} samples · showing ${Math.round(v.c1 - v.c0).toLocaleString()} × ${Math.round(v.r1 - v.r0).toLocaleString()} · level ${z}/${this.meta.zmax}` +
      (cs > 1 ? ` (${cs}×${cs} cells per block)` : " (full resolution)"), M.l + w / 2, M.t + h + 5);
  }

  // -------------------------------------------------------------- events
  private hoverHtml(c: number, r: number): string | null {
    const z = this.level();
    for (const lz of z > 0 ? [z, 0] : [0]) {
      const span = this.meta.tile * 2 ** (this.meta.zmax - lz);
      const k = this.key(lz, Math.floor(c / span), Math.floor(r / span)), t = this.tiles.get(k);
      if (!t) continue;
      const i = Math.floor((r - t.row0) / t.cell), j = Math.floor((c - t.col0) / t.cell);
      if (i < 0 || j < 0 || i >= t.rows || j >= t.cols) continue;
      const q = i * t.cols + j, r0 = t.row0 + i * t.cell, c0 = t.col0 + j * t.cell;
      const rid = this.rowIds[Math.floor(r)] ?? `row ${Math.floor(r)}`, cid = this.colIds[Math.floor(c)] ?? `col ${Math.floor(c)}`;
      const stateLabel: Record<number, string> = { 0: "observed", 1: "no observed cells", 3: "not assayed" };
      const rows: Array<[string, unknown] | null> = t.cell > 1
        ? [["block", `${t.cell}×${t.cell} cells (rows ${r0}–${r0 + t.cell - 1}, samples ${c0}–${c0 + t.cell - 1})`],
          ["observed cells", t.n[q]], ["block mean", t.mean[q]], ["block max", t.max[q]], ["prevalence", t.prevalence[q]], ["non-observed", t.missing[q]]]
        : [["sample", cid], [this.meta.value_label, t.state[q] === 0 ? t.mean[q] : null], ["state", stateLabel[t.state[q]] ?? t.state[q]]];
      return tipTable(t.cell > 1 ? `${rid} … / ${cid} …` : rid, rows);
    }
    return null;
  }

  private bindEvents() {
    const wrap = this.host.wrap;
    const inside = (x: number, y: number) => { const { w, h } = this.size(); return x >= M.l && x <= M.l + w && y >= M.t && y <= M.t + h; };
    wrap.addEventListener("mousedown", ev => {
      const [x, y] = mouse(ev, wrap);
      if (!inside(x, y)) return;
      this.drag = { x0: x, y0: y, x, y, shift: ev.shiftKey, alt: ev.altKey, pan: this.mode === "pan" ? { ...this.view } : undefined };
    });
    window.addEventListener("mousemove", ev => {
      const [x, y] = mouse(ev, wrap);
      if (!this.drag) {
        if (ev.target instanceof Node && wrap.contains(ev.target) && inside(x, y)) { const [c, r] = this.toCell(x, y); tooltip(ev, this.hoverHtml(c, r)); }
        return;
      }
      this.drag.x = x; this.drag.y = y;
      if (this.drag.pan) {
        const { w, h } = this.size(), v0 = this.drag.pan;
        const dc = ((x - this.drag.x0) / w) * (v0.c1 - v0.c0), dr = ((y - this.drag.y0) / h) * (v0.r1 - v0.r0);
        this.view = { c0: v0.c0 - dc, c1: v0.c1 - dc, r0: v0.r0 - dr, r1: v0.r1 - dr };
        this.draw();
      } else {
        Object.assign(this.box.style, { display: "block", left: `${Math.min(x, this.drag.x0)}px`, top: `${Math.min(y, this.drag.y0)}px`,
          width: `${Math.abs(x - this.drag.x0)}px`, height: `${Math.abs(y - this.drag.y0)}px`, borderColor: cssVar("--vm-sel", "#d55e00") });
      }
    });
    window.addEventListener("mouseup", ev => {
      const d = this.drag; if (!d) return; this.drag = null; this.box.style.display = "none";
      if (d.pan || !this.colIds.length) return;
      const [ca, ra] = this.toCell(Math.min(d.x0, d.x), Math.min(d.y0, d.y));
      const [cb, rb] = this.toCell(Math.max(d.x0, d.x), Math.max(d.y0, d.y));
      const click = Math.abs(d.x - d.x0) < 3 && Math.abs(d.y - d.y0) < 3;
      const mode = click ? (ev.shiftKey ? "toggle" : "replace") : d.shift ? "add" : "replace";
      if (d.alt) {
        const ids = this.rowIds.slice(Math.max(0, Math.floor(ra)), Math.min(this.meta.rows, Math.floor(rb) + 1));
        this.host.bus.set(undefined, ids, mode);
      } else {
        const ids = this.colIds.slice(Math.max(0, Math.floor(ca)), Math.min(this.meta.cols, Math.floor(cb) + 1)).filter(s => this.host.bus.allowed(s));
        this.host.bus.set(ids, undefined, mode);
      }
    });
    wrap.addEventListener("wheel", ev => {
      ev.preventDefault();
      const [x, y] = mouse(ev, wrap);
      if (!inside(x, y)) return;
      const [ac, ar] = this.toCell(x, y), f = Math.exp(ev.deltaY * 0.0015), v = this.view;
      const zx = !ev.shiftKey, zy = !ev.altKey;
      this.view = { c0: zx ? ac + (v.c0 - ac) * f : v.c0, c1: zx ? ac + (v.c1 - ac) * f : v.c1,
                    r0: zy ? ar + (v.r0 - ar) * f : v.r0, r1: zy ? ar + (v.r1 - ar) * f : v.r1 };
      this.draw();
    }, { passive: false });
    wrap.addEventListener("dblclick", () => { this.view = { c0: 0, c1: this.meta.cols, r0: 0, r1: this.meta.rows }; this.draw(); });
    wrap.addEventListener("mouseleave", () => tooltip(null, null));
  }

  private legend() {
    const L = this.host.legend;
    if (!L) return;
    L.innerHTML = "";
    const lab = this.stat === "mean" ? this.meta.value_label : this.stat === "max" ? `block max (${this.meta.value_label})` : "block prevalence";
    const ramp = document.createElement("span");
    ramp.innerHTML = `${lab}: ${fmt(this.range[0])} <i class="vm-ramp" style="background:linear-gradient(90deg,#440154,#3e4989,#26828e,#35b779,#b5de2b,#fde725)"></i> ${fmt(this.range[1])}`;
    L.append(ramp);
    [[1, "No observed cells"], [3, "Not assayed"]].forEach(([s, l]) => {
      const e = document.createElement("span"); e.innerHTML = `<i style="background:rgb(${STATE_RGB[s as number]})"></i>${l}`; L.append(e);
    });
    const info = document.createElement("span");
    info.textContent = `WebGL tiles · ${this.meta.rows.toLocaleString()} × ${this.meta.cols.toLocaleString()} · ${this.meta.nnz.toLocaleString()} non-zero`;
    L.append(info, this.status);
  }

  resize(): void { this.draw(); }
  canvas(): HTMLCanvasElement {
    const out = document.createElement("canvas"), dpr = window.devicePixelRatio || 1;
    out.width = this.overlay.width; out.height = this.overlay.height;
    const g = out.getContext("2d")!;
    g.fillStyle = cssVar("--vm-panel", "#fff"); g.fillRect(0, 0, out.width, out.height);
    this.deck.redraw("export");
    const dc: HTMLCanvasElement = this.deck.getCanvas ? this.deck.getCanvas() : (this.deck as any).canvas;
    const { w, h } = this.size();
    if (dc) g.drawImage(dc, M.l * dpr, M.t * dpr, w * dpr, h * dpr);
    g.drawImage(this.overlay, 0, 0);
    return out;
  }
  destroy(): void { this.unsub(); this.deck.finalize(); }
}
