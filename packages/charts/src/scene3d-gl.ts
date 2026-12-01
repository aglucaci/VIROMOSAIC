import { AmbientLight, Deck, DirectionalLight, LightingEffect, OrbitView } from "@deck.gl/core";
import { ColumnLayer, LineLayer, PathLayer, ScatterplotLayer, SolidPolygonLayer, TextLayer } from "@deck.gl/layers";
import { cssVar, fmt, rgbOf, tipTable, tooltip, type ChartHandle, type ViewHost } from "./common.js";

type RGBA = [number, number, number, number];
type Arr = Float32Array | number[];
interface Hover { title: string[]; rows: Array<[string, unknown[]]> }
interface Select { samples?: string[][]; features?: string[]; row_samples?: string[] }
interface LayerSpec {
  type: "points" | "columns" | "surface" | "paths";
  id: string;
  positions?: Arr; colors?: Uint8Array | number[]; radius?: number | number[]; heights?: Arr;
  nx?: number; ny?: number; xs?: Arr; ys?: Arr; z?: Arr;
  paths?: Arr[]; width?: number;
  select?: Select | null;
  hover?: (Hover & Record<string, any>) | null;
}
/** Payload of ``scene3d`` with ``mark: "layers"`` (viromosaic.pl.geo_map3d, coverage3d, ...).
 * Geometry is already in a normalised cube [-1, 1]^3; this class only draws it. */
export interface Scene3DPayload {
  mark: "layers";
  entity: "sample" | "feature";
  layers: LayerSpec[];
  frame: { grid: Arr; edges: Arr; labels: Array<{ p: [number, number, number]; t: string; title?: boolean; a?: string }> };
  legend?: { type: "continuous" | "categorical"; name: string; min?: number; max?: number; unit?: string | null;
             stops?: string[]; categories?: Array<[string, string]> } | null;
  camera?: { rotationOrbit: number; rotationX: number; zoom: number };
  zscale?: number;
}

const PRESETS: Record<string, { rotationOrbit?: number; rotationX: number; ortho: boolean; title: string }> = {
  "3D": { rotationX: NaN, ortho: false, title: "Back to the 3D view" },
  Top: { rotationOrbit: 0, rotationX: 90, ortho: true, title: "Exact 2D view from above (orthographic)" },
  Front: { rotationOrbit: 0, rotationX: 0, ortho: true, title: "Exact side view along y (orthographic)" },
  Side: { rotationOrbit: 90, rotationX: 0, ortho: true, title: "Exact side view along x (orthographic)" },
};

/** GPU 3D scene (deck.gl OrbitView): lit columns, shaded surfaces, paths and points, with
 * orbit controls, hover, click selection on the shared bus and orthographic presets. */
export class Scene3DGL implements ChartHandle {
  readonly filterable = false;
  private deck: any;
  private div: HTMLDivElement;
  private ortho = false;
  private vs: any;
  private ver = 0;
  private touched = false;          // the user moved the camera: stop refitting on resize
  private fittedWidth = 0;
  private ro: ResizeObserver | null = null;
  private unsub: () => void = () => {};

  constructor(private host: ViewHost, private p: Scene3DPayload) {
    const wrap = host.wrap;
    wrap.style.position = "relative";
    wrap.style.height = `${host.height}px`;
    this.div = document.createElement("div");
    Object.assign(this.div.style, { position: "absolute", inset: "0" });
    wrap.append(this.div);
    this.vs = this.home();
    const lighting = new LightingEffect({
      ambient: new AmbientLight({ color: [255, 255, 255], intensity: 1.15 }),
      key: new DirectionalLight({ color: [255, 255, 255], intensity: 1.6, direction: [-1, -2, -3] }),
      fill: new DirectionalLight({ color: [255, 255, 255], intensity: 0.6, direction: [2, 1, -1] }),
    } as any);
    this.deck = new Deck({
      parent: this.div,
      views: this.view(),
      initialViewState: this.vs,
      controller: { inertia: true },
      effects: [lighting],
      layers: [],
      deviceProps: { type: "webgl", webgl: { preserveDrawingBuffer: true } } as any,
      onViewStateChange: ({ viewState }: any) => { this.touched = true; this.vs = viewState; return viewState; },
      onHover: (info: any) => this.onHover(info),
      onClick: (info: any, ev: any) => this.onClick(info, ev),
      getCursor: ({ isDragging, isHovering }: any) => (isDragging ? "grabbing" : isHovering ? "pointer" : "grab"),
    } as any);
    this.buttons();
    this.legend();
    this.unsub = (host.bus.on(() => this.draw()) as unknown as (() => void)) || (() => {});
    // the panel may have no width yet (dashboard grids lay out after construction): refit once it does
    if (typeof ResizeObserver !== "undefined") { this.ro = new ResizeObserver(() => this.refit()); this.ro.observe(wrap); }
    this.draw();
  }

  /** Recompute the home camera from the real panel size until the user moves the camera. */
  private refit() {
    const w = Math.round(this.host.wrap.getBoundingClientRect().width);
    if (this.touched || w <= 0 || w === this.fittedWidth) return;
    this.fittedWidth = w;
    this.vs = this.home();
    this.deck.setProps({ initialViewState: { ...this.vs } });
  }

  private view() { return new OrbitView({ id: "orbit", orbitAxis: "Z", orthographic: this.ortho, fovy: 40 } as any); }

  private home() {
    const r = this.host.wrap.getBoundingClientRect(), s = Math.min(Math.max(r.width, 200), this.host.height);
    const c = this.p.camera ?? { rotationOrbit: -35, rotationX: 32, zoom: 0 };
    const zc = -1 + (this.p.zscale ?? 1) * 0.9;
    return { target: [0, 0, zc], rotationOrbit: c.rotationOrbit, rotationX: c.rotationX,
             zoom: Math.log2(s / 3.5) + (c.zoom || 0), minZoom: 0, maxZoom: 12 };
  }

  private buttons() {
    const head = this.host.head;
    if (!head) return;
    const anchor = head.querySelector(".vm-tools");
    for (const [k, pr] of Object.entries(PRESETS)) {
      const b = document.createElement("button");
      b.className = "vm-btn"; b.textContent = k; b.title = pr.title;
      b.onclick = () => {
        const h = this.home();
        this.touched = true;
        this.ortho = pr.ortho;
        this.vs = { ...h, rotationOrbit: pr.rotationOrbit ?? h.rotationOrbit, rotationX: Number.isNaN(pr.rotationX) ? h.rotationX : pr.rotationX,
                    transitionDuration: 450 };
        this.deck.setProps({ views: this.view(), initialViewState: this.vs });
      };
      head.insertBefore(b, anchor);
    }
  }

  private legend() {
    const el = this.host.legend, L = this.p.legend;
    if (!el) return;
    const span = (html: string) => { const s = document.createElement("span"); s.innerHTML = html; el.appendChild(s); return s; };
    if (L?.type === "continuous") {
      const stops = (L.stops ?? []).join(",");
      const f = (v: number | undefined) => (v === undefined ? "" : L.unit === "%" ? `${Math.round(v * 100)}%` : fmt(v));
      span(`${esc(L.name)}: ${f(L.min)} <i class="vm-ramp" style="background:linear-gradient(90deg,${stops})"></i> ${f(L.max)}`);
    }
    if (L?.type === "categorical" || L?.categories) {
      if (L.type === "categorical") span(`${esc(L.name)}:`);
      for (const [name, col] of L.categories ?? []) span(`<i style="background:${col};border:1px solid #999"></i>${esc(name)}`);
    }
    span("drag rotates · shift-drag pans · wheel zooms · Top/Front/Side give exact 2D views");
  }

  // ---------------------------------------------------------------- selection state
  private selectedItem(L: LayerSpec, i: number): boolean | null {
    const b = this.host.bus, s = L.select;
    if (!s) return null;
    if (s.samples) { if (!b.samples.size) return null; return s.samples[i].some(x => b.samples.has(x)); }
    if (s.features) { if (!b.features.size) return null; return b.features.has(s.features[i]); }
    return null;
  }

  // ---------------------------------------------------------------------- layers
  draw(): void {
    this.ver++;
    const fg = rgbOf(cssVar("--vm-fg", "#1f2328")), muted = rgbOf(cssVar("--vm-muted", "#6b7280"));
    const grid = rgbOf(cssVar("--vm-grid", "#e5e7eb")), axis = rgbOf(cssVar("--vm-axis", "#9aa0a6"));
    const sel = rgbOf(cssVar("--vm-sel", "#d55e00"));
    const font = cssVar("--vm-font", "system-ui, sans-serif");
    const segs = (a: Arr) => { const out = []; for (let k = 0; k + 5 < a.length; k += 6) out.push([[a[k], a[k + 1], a[k + 2]], [a[k + 3], a[k + 4], a[k + 5]]]); return out; };
    const layers: any[] = [
      new LineLayer({ id: "grid", data: segs(this.p.frame.grid), getSourcePosition: (d: any) => d[0], getTargetPosition: (d: any) => d[1],
        getColor: [...grid, 255], getWidth: 1, widthUnits: "pixels" } as any),
      new LineLayer({ id: "edges", data: segs(this.p.frame.edges), getSourcePosition: (d: any) => d[0], getTargetPosition: (d: any) => d[1],
        getColor: [...axis, 255], getWidth: 1, widthUnits: "pixels" } as any),
    ];
    for (const L of this.p.layers) layers.push(...this.layer(L, sel));
    layers.push(new TextLayer({ id: "labels", data: this.p.frame.labels, getPosition: (d: any) => d.p, getText: (d: any) => d.t,
      getSize: (d: any) => (d.title ? 13 : 11), getColor: (d: any) => (d.title ? [...fg, 255] : [...muted, 255]),
      fontFamily: font, fontWeight: 500, characterSet: "auto", billboard: true, sizeUnits: "pixels",
      getTextAnchor: (d: any) => d.a ?? "middle", getAlignmentBaseline: "center", outlineWidth: 0 } as any));
    this.deck.setProps({ layers });
  }

  private layer(L: LayerSpec, sel: [number, number, number]): any[] {
    const pickable = !!(L.hover || L.select);
    if (L.type === "points" || L.type === "columns") {
      const P = L.positions!, C = L.colors!, n = P.length / 3;
      const idx = Array.from({ length: n }, (_, i) => i);
      const anySel = idx.some(i => this.selectedItem(L, i) !== null);
      const col = (i: number): RGBA => {
        const s = this.selectedItem(L, i), a = C[4 * i + 3];
        return [C[4 * i], C[4 * i + 1], C[4 * i + 2], anySel && s === false ? Math.min(a, 45) : a];
      };
      const trig = [this.ver];
      if (L.type === "points") {
        const r = L.radius ?? 3.5;
        return [new ScatterplotLayer({ id: L.id, data: idx, getPosition: (i: number) => [P[3 * i], P[3 * i + 1], P[3 * i + 2]],
          getFillColor: col, getRadius: (i: number) => (Array.isArray(r) ? r[i] : r) + (this.selectedItem(L, i) ? 1.5 : 0),
          radiusUnits: "pixels", billboard: true, stroked: true, lineWidthUnits: "pixels",
          getLineWidth: (i: number) => (this.selectedItem(L, i) ? 1.6 : 0.6),
          getLineColor: (i: number) => (this.selectedItem(L, i) ? [...sel, 255] : [60, 60, 60, 120]),
          pickable, autoHighlight: true, highlightColor: [...sel, 120], updateTriggers: { getFillColor: trig, getRadius: trig, getLineWidth: trig, getLineColor: trig } } as any)];
      }
      const H = L.heights!;
      return [new ColumnLayer({ id: L.id, data: idx, getPosition: (i: number) => [P[3 * i], P[3 * i + 1], P[3 * i + 2]],
        getElevation: (i: number) => Math.max(H[i], 0.002), radius: L.radius ?? 0.04, diskResolution: 24, extruded: true,
        getFillColor: col, material: { ambient: 0.45, diffuse: 0.7, shininess: 24, specularColor: [60, 60, 60] },
        stroked: false, pickable, autoHighlight: true, highlightColor: [...sel, 160], updateTriggers: { getFillColor: trig } } as any)];
    }
    if (L.type === "paths") {
      const C = (L as any).colors as number[][];
      const data = L.paths!.map((a, k) => ({ k, path: Array.from({ length: a.length / 3 }, (_, j) => [a[3 * j], a[3 * j + 1], a[3 * j + 2]]) }));
      return [new PathLayer({ id: L.id, data, getPath: (d: any) => d.path, getColor: (d: any) => C[d.k] ?? [120, 120, 120, 220],
        getWidth: L.width ?? 1.5, widthUnits: "pixels", jointRounded: true, capRounded: true, pickable } as any)];
    }
    // surface: one shaded quad per grid cell with four finite corners
    const nx = L.nx!, ny = L.ny!, xs = L.xs!, ys = L.ys!, Z = L.z!, C = L.colors!;
    const quads: Array<{ poly: number[][]; c: RGBA; i: number; j: number }> = [];
    const light = norm([-0.35, -0.55, 0.76]);
    const rows = new Set<number>();
    const rs = L.select?.row_samples;
    if (rs && this.host.bus.samples.size) rs.forEach((s, j) => { if (this.host.bus.samples.has(s)) rows.add(j); });
    for (let j = 0; j + 1 < ny; j++) for (let i = 0; i + 1 < nx; i++) {
      const k00 = j * nx + i, k10 = k00 + 1, k01 = k00 + nx, k11 = k01 + 1;
      const z = [Z[k00], Z[k10], Z[k11], Z[k01]];
      if (!z.every(Number.isFinite)) continue;
      const poly = [[xs[i], ys[j], z[0]], [xs[i + 1], ys[j], z[1]], [xs[i + 1], ys[j + 1], z[2]], [xs[i], ys[j + 1], z[3]]];
      const nrm = norm(cross(sub(poly[2], poly[0]), sub(poly[3], poly[1])));
      const shade = 0.62 + 0.38 * Math.max(0, dot(nrm, light) * Math.sign(nrm[2] || 1));
      const c: RGBA = [0, 0, 0, 0];
      for (let q = 0; q < 4; q++) { const kk = [k00, k10, k11, k01][q]; for (let t = 0; t < 4; t++) c[t] += C[4 * kk + t] / 4; }
      const dim = rows.size && !rows.has(j) && !rows.has(j + 1) ? 0.55 : 1;
      quads.push({ poly, c: [c[0] * shade * dim, c[1] * shade * dim, c[2] * shade * dim, c[3]], i, j });
    }
    const out: any[] = [new SolidPolygonLayer({ id: L.id, data: quads, getPolygon: (d: any) => d.poly, getFillColor: (d: any) => d.c,
      _full3d: true, extruded: false, pickable, autoHighlight: true, highlightColor: [...sel, 140] } as any)];
    if (rows.size) {
      const ridge = [...rows].map(j => ({ path: Array.from({ length: nx }, (_, i) => [xs[i], ys[j], Number.isFinite(Z[j * nx + i]) ? Z[j * nx + i] + 0.01 : NaN]) }));
      out.push(new PathLayer({ id: `${L.id}-sel`, data: ridge, getPath: (d: any) => d.path, getColor: [...sel, 255], getWidth: 2.5, widthUnits: "pixels" } as any));
    }
    return out;
  }

  // ------------------------------------------------------------------- picking
  private spec(info: any): LayerSpec | null {
    const id = info?.layer?.id;
    return id ? this.p.layers.find(L => L.id === id) ?? null : null;
  }

  private onHover(info: any) {
    const L = this.spec(info);
    if (!L || info.index < 0 || !L.hover) { tooltip(null, null); return; }
    const h = L.hover as any, ev = info.srcEvent ?? { clientX: info.x, clientY: info.y };
    const e = { clientX: ev.clientX ?? info.x, clientY: ev.clientY ?? info.y };
    if (L.type === "surface") {
      const q = info.object, k = q.j * L.nx! + q.i;
      const v = h.values?.[k], unit = h.unit;
      const rows: Array<[string, unknown]> = [[h.x_label, h.x[q.i]], [h.value_label, v === undefined || !Number.isFinite(v) ? null : unit === "%" ? `${(v * 100).toFixed(0)}%` : v]];
      if (h.extra_values) rows.push([h.extra_label, h.extra_values[k]]);
      if (h.extra) rows.push([h.extra_label, h.extra[q.j]]);
      tooltip(e, tipTable(String(h.y[q.j]), rows));
      return;
    }
    const i = info.index;
    tooltip(e, tipTable(h.title[i] ?? "", h.rows.map(([k, vals]: [string, unknown[]]) => [k, vals[i]] as [string, unknown])));
  }

  private onClick(info: any, ev: any) {
    const L = this.spec(info), b = this.host.bus, shift = !!ev?.srcEvent?.shiftKey;
    if (!L || info.index < 0 || !L.select) { if (!shift) b.clear(); return; }
    const s = L.select;
    if (L.type === "surface" && s.row_samples) b.set([s.row_samples[info.object.j]], undefined, shift ? "toggle" : "replace");
    else if (s.samples) b.set(s.samples[info.index], undefined, shift ? "add" : "replace");
    else if (s.features) b.set(undefined, [s.features[info.index]], shift ? "toggle" : "replace");
  }

  resize(): void { this.deck.setProps({ width: "100%", height: "100%" }); this.refit(); this.draw(); }
  canvas(): HTMLCanvasElement {        // deck creates its canvas asynchronously; never return null
    return (this.deck?.getCanvas?.() as HTMLCanvasElement | null) || this.div.querySelector("canvas") || (this.placeholder ??= document.createElement("canvas"));
  }
  private placeholder: HTMLCanvasElement | null = null;
  destroy(): void { this.ro?.disconnect(); this.unsub(); tooltip(null, null); this.deck.finalize(); }
}

const esc = (s: unknown) => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]!);
const sub = (a: number[], b: number[]) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
const cross = (a: number[], b: number[]) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const dot = (a: number[], b: number[]) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const norm = (a: number[]) => { const l = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / l, a[1] / l, a[2] / l]; };
