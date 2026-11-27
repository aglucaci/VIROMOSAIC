"""Command-line interface: ``viromosaic <command>``. Designed for Snakemake/Nextflow use:
every command is non-interactive unless it opens a browser, and exits non-zero on failure."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from ._version import __version__

EXPORT_VIEWS = ("heatmap", "embedding", "composition", "diversity", "prevalence", "rank_abundance", "associations",
                "rarefaction", "accumulation", "upset", "beta_matrix", "phylogeny", "geo_map", "alignment", "genome",
                "trajectories", "detection_timeline")

_TEMPLATE_README = """# VIROMOSAIC study

Fill in the template tables, then build a workspace:

    viromosaic import --abundance abundance.tsv --samples samples.tsv \\
        --taxonomy taxonomy.tsv --output study.vmz
    viromosaic validate study.vmz
    viromosaic explore study.vmz

Matrix cells may contain numbers, `NA` (missing), `<LOD` (below detection) or
`not_assayed`. Observed zeros are written as `0`.
"""


def _load(path):
    from .io import read_workspace

    return read_workspace(path)


def cmd_init(a):
    d = Path(a.directory)
    d.mkdir(parents=True, exist_ok=True)
    files = {
        "README.md": _TEMPLATE_README,
        "samples.tsv": "sample_id\tparticipant_id\tsite\tcollection_date\tsequencing_depth\n",
        "abundance.tsv": "feature_id\n",
        "taxonomy.tsv": "feature_id\trealm\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\n",
        "features.tsv": "feature_id\tsequence_length\tcompleteness\tgenome_type\thost_prediction\n",
    }
    for name, text in files.items():
        p = d / name
        if p.exists() and not a.force:
            print(f"skip {p} (exists)")
            continue
        p.write_text(text)
        print(f"wrote {p}")
    return 0


def cmd_import(a):
    from .io import read

    na = None
    if a.below_detection_token:
        na = {t: "BELOW_DETECTION" for t in a.below_detection_token}
    data = read(abundance=a.abundance, samples=a.samples, features=a.features, taxonomy=a.taxonomy,
                genomes=a.genomes, annotations=a.annotations, phylogeny=a.phylogeny, participants=a.participants,
                modality=a.modality, measurement=a.measurement, orientation=a.orientation, na_tokens=na)
    for spec in a.add_modality or []:
        name, _, path = spec.partition("=")
        if not path:
            print(f"--add-modality expects NAME=PATH, got {spec!r}", file=sys.stderr)
            return 2
        data.add_modality(name, path, feature_type="viral_population", na_tokens=na)
    rep = data.validate()
    print(rep)
    data.write(a.output)
    print(f"wrote {a.output}")
    return 1 if (a.strict and not rep.ok) else 0


def cmd_validate(a):
    data = _load(a.workspace)
    rep = data.validate()
    print(data.summary())
    print(rep)
    return 0 if rep.ok else 1


def cmd_info(a):
    data = _load(a.workspace)
    print(data.summary())
    if a.provenance:
        print(data.provenance)
    return 0


def cmd_explore(a):
    from .dashboard import explore

    data = _load(a.workspace)
    out = explore(data, groupby=a.groupby, modality=a.modality, output=a.output, open_browser=not a.no_browser,
                  serve=False)
    print(f"wrote {out}")
    return 0


def cmd_serve(a):
    from .dashboard import explore

    data = _load(a.workspace)
    if not a.static:
        try:
            import fastapi  # noqa: F401
            import pyarrow  # noqa: F401
            import uvicorn  # noqa: F401
        except ImportError:
            print('note: FastAPI/pyarrow/uvicorn not installed; serving a static explorer without tiled views '
                  '(pip install "viromosaic[server]")', file=sys.stderr)
        else:
            from .server import serve

            serve(data, host=a.host, port=a.port, open_browser=not a.no_browser, groupby=a.groupby,
                  modality=a.modality, cors_origins=a.cors)
            return 0
    out_dir = Path(a.directory) if a.directory else None
    output = (out_dir / "index.html") if out_dir else None
    if out_dir:
        out_dir.mkdir(parents=True, exist_ok=True)
    explore(data, groupby=a.groupby, modality=a.modality, output=output, open_browser=not a.no_browser,
            serve=True, host=a.host, port=a.port)
    return 0


def cmd_report(a):
    from .report import SECTIONS, create

    data = _load(a.workspace)
    out = create(data, output=a.output, sections=a.sections or SECTIONS, title=a.title, groupby=a.groupby,
                 modality=a.modality)
    print(f"wrote {out}")
    return 0


def cmd_export(a):
    from . import pl

    data = _load(a.workspace)
    kw = {}
    if a.view in ("heatmap", "composition", "prevalence", "rank_abundance", "rarefaction", "accumulation",
                  "upset") and a.modality:
        kw["modality"] = a.modality
    if a.view == "heatmap":
        kw.update(groupby=a.groupby, layer=a.layer, feature_rank=a.rank, top_features=a.top)
    elif a.view == "embedding":
        kw.update(basis=a.basis, color=a.color or a.groupby)
    elif a.view == "composition":
        kw.update(groupby=a.groupby, rank=a.rank or "family")
    elif a.view == "diversity":
        kw.update(groupby=a.groupby, metric=a.metric, modality=a.modality)
    elif a.view in ("rank_abundance", "accumulation", "upset", "beta_matrix"):
        if a.view == "upset" and not a.groupby:
            raise ValueError("--view upset needs --groupby")
        kw.update(groupby=a.groupby)
        if a.view == "beta_matrix":
            kw.pop("modality", None)
    elif a.view == "rarefaction":
        kw.update(color=a.color or a.groupby)
    elif a.view == "phylogeny":
        kw.update(groupby=a.groupby, layout=a.layout, root="midpoint" if a.midpoint else None)
    elif a.view == "geo_map":
        kw.update(value=a.color)
    elif a.view == "genome":
        if not a.feature:
            raise ValueError("--view genome needs --feature")
        kw.update(feature=a.feature)
    elif a.view in ("trajectories", "detection_timeline"):
        kw.update(groupby=a.groupby, within=a.within)
        if a.view == "trajectories":
            if not a.feature:
                raise ValueError("--view trajectories needs --feature")
            kw.update(feature=a.feature)
    fig = getattr(pl, a.view)(data, **{k: v for k, v in kw.items() if v is not None})
    out = a.output or f"{a.view}.{a.format}"
    ext = Path(out).suffix.lower().lstrip(".")
    if a.output and "--format" in sys.argv and ext != a.format:
        raise ValueError(f"--format {a.format} conflicts with output extension .{ext}")
    fig.save(out, dpi=a.dpi)
    print(f"wrote {out}")
    return 0


def cmd_demo(a):
    from .datasets import synthetic

    from .datasets import add_synthetic_genomics

    data = synthetic(seed=a.seed)
    add_synthetic_genomics(data, seed=a.seed)
    data.write(a.output)
    print(data.summary())
    print(f"wrote {a.output} (synthetic data)")
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="viromosaic", description="Visual analytics for viral metagenomics.")
    p.add_argument("--version", action="version", version=f"viromosaic {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    s = sub.add_parser("init", help="create a study directory with template tables")
    s.add_argument("directory")
    s.add_argument("--force", action="store_true")
    s.set_defaults(fn=cmd_init)

    s = sub.add_parser("import", help="build a .vmz workspace from tables")
    s.add_argument("--abundance", required=True)
    s.add_argument("--samples")
    s.add_argument("--participants")
    s.add_argument("--features")
    s.add_argument("--taxonomy")
    s.add_argument("--genomes")
    s.add_argument("--annotations")
    s.add_argument("--phylogeny")
    s.add_argument("--modality", default="viral")
    s.add_argument("--measurement", default="read_count")
    s.add_argument("--orientation", default="auto", choices=["auto", "samples_by_features", "features_by_samples"])
    s.add_argument("--add-modality", action="append", metavar="NAME=PATH",
                   help="additional viral modality, e.g. viral_rna=rna_counts.tsv (repeatable)")
    s.add_argument("--below-detection-token", action="append", metavar="TOKEN")
    s.add_argument("--strict", action="store_true", help="exit 1 if validation reports errors")
    s.add_argument("--output", "-o", required=True)
    s.set_defaults(fn=cmd_import)

    s = sub.add_parser("validate", help="check a workspace; exit 1 on errors")
    s.add_argument("workspace")
    s.set_defaults(fn=cmd_validate)

    s = sub.add_parser("info", help="summarise a workspace")
    s.add_argument("workspace")
    s.add_argument("--provenance", action="store_true")
    s.set_defaults(fn=cmd_info)

    for name, fn, helptext in (("explore", cmd_explore, "write the linked explorer and open it"),
                               ("serve", cmd_serve, "serve the explorer over HTTP (loopback by default)")):
        s = sub.add_parser(name, help=helptext)
        s.add_argument("workspace")
        s.add_argument("--groupby")
        s.add_argument("--modality")
        s.add_argument("--no-browser", action="store_true")
        if name == "explore":
            s.add_argument("--output", "-o")
        else:
            s.add_argument("--host", default="127.0.0.1")
            s.add_argument("--port", type=int, default=8765)
            s.add_argument("--directory", help="where to write index.html (static mode only)")
            s.add_argument("--static", action="store_true", help="serve a static HTML explorer (no tile API)")
            s.add_argument("--cors", action="append", metavar="ORIGIN",
                           help="allow this origin to call the API (repeatable; for the JS SDK on another site)")
        s.set_defaults(fn=fn)

    s = sub.add_parser("report", help="write an interactive HTML report")
    s.add_argument("workspace")
    s.add_argument("--output", "-o", default="viromosaic_report.html")
    s.add_argument("--sections", nargs="+")
    s.add_argument("--title")
    s.add_argument("--groupby")
    s.add_argument("--modality")
    s.set_defaults(fn=cmd_report)

    s = sub.add_parser("export", help="export one view as png/svg/pdf/html/json")
    s.add_argument("workspace")
    s.add_argument("--view", required=True, choices=EXPORT_VIEWS)
    s.add_argument("--format", default="svg", choices=["png", "svg", "pdf", "html", "json"])
    s.add_argument("--output", "-o")
    s.add_argument("--modality")
    s.add_argument("--layer")
    s.add_argument("--groupby")
    s.add_argument("--rank")
    s.add_argument("--top", type=int)
    s.add_argument("--basis", default="pcoa")
    s.add_argument("--color")
    s.add_argument("--metric", default="shannon")
    s.add_argument("--feature", help="feature id (genome, trajectories)")
    s.add_argument("--within", help="stratify longitudinal series by this column (e.g. site)")
    s.add_argument("--layout", default="rectangular", choices=["rectangular", "circular", "unrooted"])
    s.add_argument("--midpoint", action="store_true", help="midpoint-root the phylogeny")
    s.add_argument("--dpi", type=int, default=300)
    s.set_defaults(fn=cmd_export)

    s = sub.add_parser("demo", help="write a synthetic example workspace")
    s.add_argument("--output", "-o", default="demo.vmz")
    s.add_argument("--seed", type=int, default=0)
    s.set_defaults(fn=cmd_demo)
    return p


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return int(args.fn(args) or 0)
    except (FileNotFoundError, KeyError, ValueError) as e:
        print(f"viromosaic {args.command}: error: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
