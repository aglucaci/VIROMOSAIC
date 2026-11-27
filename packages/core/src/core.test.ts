import { describe, expect, it } from "vitest";
import { colorize, decodePayload, lut, SelectionBus } from "./index.js";

describe("SelectionBus", () => {
  it("replaces, adds, toggles and undoes", () => {
    const b = new SelectionBus();
    let calls = 0;
    b.on(() => calls++);
    b.set(["a", "b"], null, "replace");
    b.set(["c"], null, "add");
    b.set(["a"], null, "toggle");
    expect([...b.samples].sort()).toEqual(["b", "c"]);
    b.undo();
    expect([...b.samples].sort()).toEqual(["a", "b", "c"]);
    b.redo();
    expect([...b.samples].sort()).toEqual(["b", "c"]);
    expect(calls).toBe(5);
  });
  it("filters selections", () => {
    const b = new SelectionBus();
    b.set(["a", "b"], ["f1"], "replace");
    b.setFilter(["b", "z"]);
    expect([...b.samples]).toEqual(["b"]);
    b.set(["a", "z"], undefined, "replace");
    expect([...b.samples]).toEqual(["z"]);
    expect([...b.features]).toEqual([]);
  });
});

describe("colour", () => {
  it("lut endpoints match viridis", () => {
    const L = lut("viridis");
    expect([L[0], L[1], L[2]]).toEqual([0x44, 0x01, 0x54]);
    expect([L[765], L[766], L[767]]).toEqual([0xfd, 0xe7, 0x25]);
  });
  it("colours states distinctly", () => {
    const rgba = colorize(new Float32Array([0, 1, 0.5]), new Uint8Array([0, 0, 3]), "viridis", 0, 1);
    expect(Array.from(rgba.slice(8, 12))).toEqual([255, 255, 255, 255]);
  });
});

describe("payload decoding", () => {
  it("decodes base64 float32 arrays", () => {
    const f = new Float32Array([1.5, -2]);
    const b64 = Buffer.from(f.buffer).toString("base64");
    const out = decodePayload<{ v: Float32Array }>({ v: { __nd__: "f32", shape: [2], b64 } });
    expect(Array.from(out.v)).toEqual([1.5, -2]);
  });
});
