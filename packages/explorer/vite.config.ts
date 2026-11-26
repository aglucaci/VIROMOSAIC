import { resolve } from "node:path";
import { defineConfig } from "vite";

// IIFE bundle shipped inside the Python wheel (no Node needed by users).
export default defineConfig({
  define: { "process.env.NODE_ENV": JSON.stringify("production") },
  build: {
    lib: { entry: resolve(__dirname, "src/bundle.ts"), name: "ViromosaicGL", formats: ["iife"], fileName: () => "viromosaic-gl.js" },
    outDir: resolve(__dirname, "../../src/viromosaic/_assets"),
    emptyOutDir: false,
    minify: true,
    sourcemap: false,
    target: "es2020",
  },
  resolve: {
    alias: {
      "@viromosaic/core": resolve(__dirname, "../core/src/index.ts"),
      "@viromosaic/charts": resolve(__dirname, "../charts/src/index.ts"),
    },
  },
});
