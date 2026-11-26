import matplotlib

matplotlib.use("Agg")

import pandas as pd
import pytest

import viromosaic as vm


@pytest.fixture(scope="session")
def _synthetic():
    return vm.datasets.synthetic(n_participants=12, visits=2, n_features=150, seed=1)


@pytest.fixture
def data(_synthetic):
    return _synthetic.copy()


@pytest.fixture
def small_tables(tmp_path):
    """The example matrix from the design doc: zeros, NA, plus a below-detection token."""
    ab = tmp_path / "abundance.tsv"
    ab.write_text("sample_id\tVirusA\tVirusB\tVirusC\tVirusD\n"
                  "S001\t120\t0\t18\tNA\n"
                  "S002\t0\t51\t0\t8\n"
                  "S003\t102\t0\t33\t0\n"
                  "S004\t0\t<LOD\t4\t21\n")
    samples = tmp_path / "samples.tsv"
    samples.write_text("sample_id\tsite\tparticipant_id\n"
                       "S001\tgut\tP1\nS002\toral\tP1\nS003\tgut\tP2\nS004\toral\tP2\nS005\tgut\tP3\n")
    tax = tmp_path / "taxonomy.tsv"
    tax.write_text("feature_id\tlineage\n"
                   "VirusA\tViruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;;\n"
                   "VirusB\tViruses;Monodnaviria;Sangervirae;Phixviricota;Malgrandaviricetes;Petitvirales;Microviridae\n"
                   "VirusC\tViruses;Riboviria;Orthornavirae;Pisuviricota;Pisoniviricetes;Picornavirales;Picornaviridae\n"
                   "VirusD\t\n")
    return {"abundance": ab, "samples": samples, "taxonomy": tax, "dir": tmp_path}
