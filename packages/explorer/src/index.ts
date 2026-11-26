import { ScatterGL, TiledHeatmap, type ChartHandle } from "@viromosaic/charts";
import { fetchArrow, MosaicDataset, SelectionBus } from "@viromosaic/core";

export { MosaicDataset, SelectionBus } from "@viromosaic/core";
export { ScatterGL, TiledHeatmap } from "@viromosaic/charts";

export interface ExplorerOptions {
  container: string | HTMLElement;
  dataset: MosaicDataset;
  views?: Array<"heatmap" | "embedding">;
  /** embedding basis served at /api/embeddings/{basis}.arrow */
  basis?: string;
  /** sample metadata column used for colour/grouping (defaults to the server's groupby) */
  colorBy?: string;
  theme?: "scientific-light" | "scientific-dark";
  height?: number;
  bus?: SelectionBus;
}

const PALETTE = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#332288", "#999933", "#882255", "#44AA99"];

/** Embeddable explorer for a dataset served by `viromosaic serve`, independent of Python pages.
 *
 *   const dataset = await MosaicDataset.open("http://127.0.0.1:8765");
 *   const explorer = new MosaicExplorer({ container: "#viromosaic", dataset, views: ["embedding", "heatmap"] });
 *   await explorer.render();
 *   explorer.bus.on(b => console.log([...b.samples]));
 */
export class MosaicExplorer {
  readonly bus: SelectionBus;
  private charts: ChartHandle[] = [];
  private root: HTMLElement;
  constructor(private opts: ExplorerOptions) {
    const c = typeof opts.container === "string" ? document.querySelector<HTMLElement>(opts.container) : opts.container;
    if (!c) throw new Error(`MosaicExplorer: container ${String(opts.container)} not found`);
    this.root = c;
    this.bus = opts.bus ?? new SelectionBus();
  }

  private panel(title: string) {
    const sec = document.createElement("section");
    sec.className = "vm-panel";
    const head = document.createElement("div");
    head.className = "vm-phead";
    head.innerHTML = `<div class="vm-ptitle"></div><span class="vm-tools"></span>`;
    head.querySelector(".vm-ptitle")!.textContent = title;
    const wrap = document.createElement("div"), legend = document.createElement("div");
    wrap.className = "vm-canvaswrap"; legend.className = "vm-legend";
    sec.append(head, wrap, legend);
    this.root.append(sec);
    return { head, wrap, legend };
  }

  async render(): Promise<void> {
    const { dataset } = this;
    const views = this.opts.views ?? ["embedding", "heatmap"];
    this.root.classList.add("vm-root");
    if (this.opts.theme === "scientific-dark") this.root.dataset.theme = "dark";
    for (const v of views) {
      if (v === "heatmap") {
        const pid = Object.keys(dataset.manifest.tiles)[0];
        if (!pid) continue;
        const meta = dataset.manifest.tiles[pid];
        const host = { ...this.panel(`${meta.modality}: ${meta.rows.toLocaleString()} features × ${meta.cols.toLocaleString()} samples`), bus: this.bus, height: this.opts.height ?? 560 };
        const ch = new TiledHeatmap(host, { endpoint: dataset.tileEndpoint(pid), meta });
        ch.draw(); this.charts.push(ch);
      } else if (v === "embedding") {
        const basis = this.opts.basis ?? "pcoa";
        const t = await fetchArrow(`${dataset.base}/api/embeddings/${basis}.arrow`);
        const ids = t.getChild("sample_id")!.toArray() as string[];
        const cols = t.schema.fields.map(f => f.name).filter(n => n !== "sample_id");
        const colorBy = this.opts.colorBy ?? dataset.manifest.groupby ?? null;
        let color = null;
        if (colorBy && t.getChild(colorBy)) {
          const raw = (t.getChild(colorBy)!.toArray() as unknown as unknown[]).map(x => (x === null ? null : String(x)));
          const cats = [...new Set(raw.filter((x): x is string => x !== null))].sort();
          color = { type: "categorical" as const, name: colorBy, categories: cats, colors: cats.map((_, k) => PALETTE[k % PALETTE.length]),
                    codes: Int32Array.from(raw, x => (x === null ? -1 : cats.indexOf(x))), missing_color: "#F2F2F2" };
        }
        const host = { ...this.panel(`${basis.toUpperCase()} of samples`), bus: this.bus, height: this.opts.height ?? 460 };
        const ch = new ScatterGL(host, { entity: "sample", ids, x: t.getChild(cols[0])!.toArray() as Float32Array,
          y: t.getChild(cols[1])!.toArray() as Float32Array, xlabel: cols[0], ylabel: cols[1], color });
        ch.draw(); this.charts.push(ch);
      }
    }
    if (typeof ResizeObserver !== "undefined") new ResizeObserver(() => this.charts.forEach(c => c.resize())).observe(this.root);
  }

  private get dataset() { return this.opts.dataset; }
  destroy(): void { this.charts.forEach(c => c.destroy()); this.root.innerHTML = ""; }
}
