/* Browser bundle (IIFE) shipped in the Python package: registers GPU views with the classic
 * renderer (window.VM) and exposes the SDK as window.ViromosaicGL. */
import { Scene3DGL, ScatterGL, TiledHeatmap, type ChartHandle } from "@viromosaic/charts";
import { MosaicDataset, SelectionBus } from "@viromosaic/core";
import { MosaicExplorer } from "./index.js";

type Ctx = { fig: { spec: any; payload: any }; wrap: HTMLElement; head: HTMLElement; legend: HTMLElement; bus: any };

function adapt(make: (ctx: Ctx) => ChartHandle) {
  return (ctx: Ctx) => {
    const c = make(ctx);
    return { draw: () => c.draw(), resize: () => c.resize(), canvas: () => c.canvas(), filterable: c.filterable, destroy: () => c.destroy() };
  };
}
const host = (ctx: Ctx, h: number) => ({ wrap: ctx.wrap, head: ctx.head, legend: ctx.legend, bus: ctx.bus, height: ctx.fig.spec.height || h });

const VM = (globalThis as any).VM;
if (VM && typeof VM.registerView === "function") {
  const scatter = adapt(ctx => new ScatterGL(host(ctx, 460), ctx.fig.payload));
  for (const v of ["embedding", "prevalence", "modality_comparison", "associations"]) VM.registerView(`${v}:gl`, scatter);
  VM.registerView("scene3d:gl", adapt(ctx => new Scene3DGL(host(ctx, 560), ctx.fig.payload)));
  VM.registerView("heatmap_tiles", adapt(ctx => new TiledHeatmap(host(ctx, 560), ctx.fig.payload)));
}
(globalThis as any).ViromosaicGL = { ScatterGL, TiledHeatmap, Scene3DGL, MosaicDataset, MosaicExplorer, SelectionBus, version: "0.3.0-dev.0" };
