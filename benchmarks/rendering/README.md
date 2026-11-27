# Browser rendering benchmark

1. `python benchmarks/rendering/prepare.py`. This writes `filter_doc.json` (random filters plus
   the samples pandas selects for each).
2. From the repository root, run `python -m http.server 8000 --bind 127.0.0.1`.
3. Open <http://127.0.0.1:8000/benchmarks/rendering/> in a visible window, click **Run**, then
   **Download rendering.json**. Save the file as `benchmarks/results/rendering.json`.
4. Run `python -m benchmarks`. `RESULTS.md` then includes the rendering table, and the
   reproducibility suite adds the browser-vs-pandas filter check.

Frame times depend on the GPU, the display's device-pixel ratio and the browser. Always report
them together with the `user_agent` and `device_pixel_ratio` recorded in the JSON.
