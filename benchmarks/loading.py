"""Time to load data: generic TSV, .vmz (zip and directory), AnnData (if installed)."""
from __future__ import annotations

import tempfile
from pathlib import Path

from ._harness import measure, save, table


def run(quick: bool = False):
    import numpy as np
    import pandas as pd

    import viromosaic as vm

    sizes = [(500, 5_000)] if quick else [(1_000, 10_000), (2_000, 20_000)]
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for n, f in sizes:
            d = vm.datasets.synthetic_large(n, f, 0.005, seed=2)
            X = d.modality().layer("raw").tocoo()
            # wide samples × features TSV (typical pipeline output), written in row chunks
            tsv = tmp / f"ab_{n}.tsv"
            R = d.modality().layer("raw")
            with open(tsv, "w") as fh:
                fh.write("sample_id\t" + "\t".join(d.modality().var_names) + "\n")
                for a in range(0, n, 200):
                    blk = pd.DataFrame(R[a:a + 200].toarray(), index=d.samples.index[a:a + 200])
                    blk.to_csv(fh, sep="\t", header=False, float_format="%g")
            meta = tmp / f"s_{n}.tsv"
            d.samples.to_csv(meta, sep="\t")
            size_mb = tsv.stat().st_size / 1e6
            m = measure(lambda: vm.read(abundance=tsv, samples=meta), memory=False)
            rows.append({"samples": n, "features": f, "nnz": X.nnz, "format": "TSV (wide)", "file_mb": size_mb,
                         "seconds": m["seconds"]})
            for kind in ("vmz (zip)", "vmz (directory)"):
                target = tmp / (f"w_{n}.vmz" if "zip" in kind else f"w_{n}")
                d.write(target)
                fsize = (target.stat().st_size if target.is_file()
                         else sum(p.stat().st_size for p in target.rglob("*") if p.is_file())) / 1e6
                m = measure(lambda: vm.read_workspace(target), memory=False)
                rows.append({"samples": n, "features": f, "nnz": X.nnz, "format": kind, "file_mb": fsize,
                             "seconds": m["seconds"]})
            try:
                import anndata as ad

                h5 = tmp / f"a_{n}.h5ad"
                ad.AnnData(X=d.modality().layer("raw").astype(np.float32),
                           obs=pd.DataFrame(index=d.samples.index), var=pd.DataFrame(index=d.modality().var_names)).write_h5ad(h5)
                m = measure(lambda: vm.io.read_h5ad(h5), memory=False)
                rows.append({"samples": n, "features": f, "nnz": X.nnz, "format": "H5AD (sparse)",
                             "file_mb": h5.stat().st_size / 1e6, "seconds": m["seconds"]})
            except ImportError:
                pass
            for r in rows[-4:]:
                print(f"  {r['samples']:>6} × {r['features']:>7}  {r['format']:16s} {r['file_mb']:8.1f} MB {r['seconds']:7.2f} s",
                      flush=True)
    path = save("loading", rows)
    return rows, path, table(rows, ["samples", "features", "nnz", "format", "file_mb", "seconds"])
