# Privacy & security

Viral metagenomes from human samples can carry sensitive information (participant
metadata, host reads summarised into tables, locations). These are the properties of the
current code that matter for data protection.

## HTML outputs embed their data

`fig.save("*.html")`, `vm.explore`, `Dashboard.save`, `vm.report.create` and the notebook
widget write **the figure data and the sample metadata used for filtering into the page**
(as JSON inside a `<script>` element). Anyone who has the file can read that data with a
text editor, including sample ids, metadata columns shown in hover text or filters, and
saved selections.

- Do not share HTML outputs built from controlled-access datasets.
- Subset or de-identify first if you need to share (e.g. `data.subset(...)`, drop metadata
  columns from `data.samples` before building the page).
- Static PNG/SVG/PDF exports contain only what is drawn.

## Nothing is fetched from the network

Pages inline their JavaScript and CSS and work offline. Maps use only the coordinates and
optional GeoJSON you supply (no basemap or tile service); the anatomy view uses only the SVG
you supply. The explorer stores bookmarks in the browser's `localStorage` for that page; it
sends nothing anywhere.

## `serve` binds to loopback and has no authentication

- `vm.serve` / `viromosaic serve` (FastAPI) and `vm.explore(..., serve=True)` /
  `viromosaic serve --static` (Python's `http.server`) listen on `127.0.0.1:8765` by
  default.
- There is **no authentication** and no access control: every endpoint is readable by
  anyone who can reach the port. With `--host` set to anything other than `127.0.0.1`,
  `localhost` or `::1`, a warning is printed: *anyone who can reach this host can read the
  data*.
- The static mode serves *the whole directory* that contains the explorer page, so write
  it to a dedicated directory (`viromosaic serve --static --directory explorer_dir`), not one
  holding other files.
- To share with a colleague, prefer an SSH tunnel to a loopback-bound server over binding
  to a public interface.

## User-supplied SVG (anatomy view)

`vm.pl.anatomy(data, svg=...)` embeds your SVG markup in the page. Before embedding,
`viromosaic.pl.evo.sanitize_svg` parses it as XML and keeps only an allow-list of drawing
elements: shapes, paths, text, groups, gradients, clip paths, `use` and `style`. Everything else
is removed, including `<script>`, `<foreignObject>`, `<iframe>`, `<a>` and animation elements.
It also strips every `on*` event-handler attribute and any `javascript:` or `data:text/html`
URL in `href`, `xlink:href` or `style`. DOCTYPEs are dropped. Markup that is not well-formed
XML is refused rather than partially cleaned.

This removes the common script-injection routes. It has not been audited as a complete
security boundary, so prefer SVG files from sources you trust.

## Workspaces

A `.vmz` workspace contains the full data (all layers, states, metadata, selections and
provenance, including input file *paths*). Treat it like the original data.
