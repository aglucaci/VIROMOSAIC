"""The compiled @viromosaic/* packages must be importable as ES modules by Node (what npm users get)."""
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.skipif(shutil.which("node") is None, reason="node not available")
@pytest.mark.parametrize("pkg", ["core", "charts", "explorer"])
def test_dist_is_importable_esm(pkg):
    dist = ROOT / "packages" / pkg / "dist" / "index.js"
    if not dist.exists():
        pytest.skip("packages not built (npm run build)")
    r = subprocess.run(["node", "-e", f"import('{dist.as_uri()}').then(m => console.log(Object.keys(m).length))"],
                       capture_output=True, text=True, cwd=ROOT)
    assert r.returncode == 0, r.stderr[-800:]
    assert int(r.stdout.strip()) > 0


def test_bundle_is_prebuilt():
    assert (ROOT / "src" / "viromosaic" / "_assets" / "viromosaic-gl.js").stat().st_size > 100_000
