/** Shared selection + filter state. Every view on a page subscribes to one bus; the
 * same API is implemented by the classic `VM.Bus` so charts work in both worlds. */
export type SelectMode = "replace" | "add" | "toggle";
export type Listener = (bus: SelectionBus) => void;

export interface BusLike {
  samples: Set<string>;
  features: Set<string>;
  filter: Set<string> | null;
  allowed(id: string): boolean;
  set(samples: string[] | null | undefined, features: string[] | null | undefined, mode: SelectMode): void;
  clear(): void;
  on(fn: (bus: any) => void): void;
}

export class SelectionBus implements BusLike {
  samples = new Set<string>();
  features = new Set<string>();
  filter: Set<string> | null = null;
  filterQuery = "";
  private listeners: Listener[] = [];
  private past: Array<[Set<string>, Set<string>]> = [];
  private future: Array<[Set<string>, Set<string>]> = [];

  on(fn: Listener): () => void {
    this.listeners.push(fn);
    return () => { this.listeners = this.listeners.filter(l => l !== fn); };
  }
  allowed(id: string): boolean { return !this.filter || this.filter.has(id); }

  set(samples: string[] | null | undefined, features: string[] | null | undefined, mode: SelectMode = "replace"): void {
    this.past.push([new Set(this.samples), new Set(this.features)]);
    if (this.past.length > 100) this.past.shift();
    this.future = [];
    const apply = (cur: Set<string>, ids: string[] | null | undefined): Set<string> => {
      if (!ids) return mode === "replace" ? new Set() : cur;
      if (mode === "add") { ids.forEach(x => cur.add(x)); return cur; }
      if (mode === "toggle") { ids.forEach(x => (cur.has(x) ? cur.delete(x) : cur.add(x))); return cur; }
      return new Set(ids);
    };
    this.samples = apply(this.samples, samples ? samples.filter(x => this.allowed(x)) : samples);
    this.features = apply(this.features, features);
    this.emit();
  }
  clear(): void { this.set(null, null, "replace"); }
  setFilter(ids: Iterable<string> | null, query = ""): void {
    this.filter = ids ? new Set(ids) : null;
    this.filterQuery = query;
    if (this.filter) this.samples = new Set([...this.samples].filter(x => this.filter!.has(x)));
    this.emit();
  }
  undo(): void {
    const prev = this.past.pop();
    if (!prev) return;
    this.future.push([this.samples, this.features]);
    [this.samples, this.features] = prev;
    this.emit();
  }
  redo(): void {
    const next = this.future.pop();
    if (!next) return;
    this.past.push([this.samples, this.features]);
    [this.samples, this.features] = next;
    this.emit();
  }
  emit(): void { for (const l of this.listeners) { try { l(this); } catch (e) { console.error(e); } } }
}
