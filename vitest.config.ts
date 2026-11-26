import { resolve } from "node:path";
import { defineConfig } from "vitest/config";

export default defineConfig({
  test: { include: ["packages/*/src/**/*.test.ts"], environment: "node" },
  resolve: { alias: { "@viromosaic/core": resolve(__dirname, "packages/core/src/index.ts") } },
});
