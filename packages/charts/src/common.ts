import type { BusLike } from "@viromosaic/core";

export interface ViewHost {
  /** element the chart draws into (its width drives the chart width) */
  wrap: HTMLElement;
  /** optional header element for mode buttons */
  head?: HTMLElement | null;
  /** optional legend element */
  legend?: HTMLElement | null;
  bus: BusLike;
  height: number;
}

export interface ChartHandle {
  draw(): void;
  resize(): void;
  canvas(): HTMLCanvasElement;
  destroy(): void;
  filterable: boolean;
}

export const cssVar = (name: string, fallback: string) =>
  (typeof document !== "undefined" && getComputedStyle(document.documentElement).getPropertyValue(name).trim()) || fallback;

export function rgbOf(css: string): [number, number, number] {
  const m = css.match(/^#([0-9a-f]{6})$/i);
  if (m) return [parseInt(m[1].slice(0, 2), 16), parseInt(m[1].slice(2, 4), 16), parseInt(m[1].slice(4, 6), 16)];
  const r = css.match(/\d+/g);
  return r ? [Number(r[0]), Number(r[1]), Number(r[2])] : [11, 107, 203];
}

let tipEl: HTMLDivElement | null = null;
export function tooltip(ev: { clientX: number; clientY: number } | null, html: string | null): void {
  if (typeof document === "undefined") return;
  if (!tipEl) {
    tipEl = document.createElement("div");
    tipEl.className = "vm-tip";
    Object.assign(tipEl.style, { position: "fixed", zIndex: "50", pointerEvents: "none", display: "none" });
    document.body.appendChild(tipEl);
  }
  if (!ev || !html) { tipEl.style.display = "none"; return; }
  tipEl.innerHTML = html;
  tipEl.style.display = "block";
  const w = tipEl.offsetWidth, h = tipEl.offsetHeight;
  let x = ev.clientX + 14, y = ev.clientY + 14;
  if (x + w > innerWidth - 8) x = ev.clientX - w - 14;
  if (y + h > innerHeight - 8) y = ev.clientY - h - 14;
  tipEl.style.left = `${Math.max(4, x)}px`;
  tipEl.style.top = `${Math.max(4, y)}px`;
}

const esc = (s: unknown) => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]!);
export function fmt(v: unknown): string {
  if (v === null || v === undefined || (typeof v === "number" && !Number.isFinite(v))) return "—";
  if (typeof v !== "number") return String(v);
  if (Number.isInteger(v) && Math.abs(v) < 1e9) return v.toLocaleString("en-US");
  const a = Math.abs(v);
  if (a !== 0 && (a < 1e-3 || a >= 1e5)) return v.toExponential(2);
  return a >= 100 ? v.toFixed(0) : a >= 1 ? v.toFixed(2) : v.toPrecision(3);
}
export function tipTable(title: string, rows: Array<[string, unknown] | null>): string {
  return `<b>${esc(title)}</b><table>` + rows.filter(Boolean).map(r => `<tr><td>${esc(r![0])}</td><td>${esc(fmt(r![1]))}</td></tr>`).join("") + "</table>";
}

export function niceTicks(lo: number, hi: number, n: number): number[] {
  if (!(hi > lo)) return [lo];
  const step0 = (hi - lo) / Math.max(n, 1), mag = 10 ** Math.floor(Math.log10(step0)), err = step0 / mag;
  const step = (err >= 7.5 ? 10 : err >= 3.5 ? 5 : err >= 1.5 ? 2 : 1) * mag;
  const out: number[] = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-6 ? 0 : +v.toPrecision(12));
  return out;
}

export function modeButtons(head: HTMLElement | null | undefined, modes: Array<[string, string, string]>,
                            get: () => string, set: (m: string) => void): void {
  if (!head) return;
  const anchor = head.querySelector(".vm-tools");
  const btns = modes.map(([m, label, title]) => {
    const b = document.createElement("button");
    b.className = "vm-btn"; b.textContent = label; b.title = title;
    b.setAttribute("aria-pressed", String(get() === m));
    b.onclick = () => { set(m); btns.forEach((x, i) => x.setAttribute("aria-pressed", String(modes[i][0] === m))); };
    head.insertBefore(b, anchor);
    return b;
  });
}

export function mouse(ev: MouseEvent, el: HTMLElement): [number, number] {
  const r = el.getBoundingClientRect();
  return [ev.clientX - r.left, ev.clientY - r.top];
}
