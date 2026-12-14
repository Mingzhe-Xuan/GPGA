import csv
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]


def run_cli(*args, cwd):
    subprocess.run([sys.executable, "-I", str(ROOT / "reproduce.py"), *map(str, args)], cwd=cwd, check=True)


def test_fit_from_another_directory(tmp_path):
    run_cli("demo", "--out", tmp_path, cwd=tmp_path)
    run_cli("fit", "--identity", "example", "--counts", tmp_path/"counts.npz", "--out", tmp_path/"repeat.npz", cwd=tmp_path)
    with np.load(tmp_path/"fit.npz") as original, np.load(tmp_path/"repeat.npz") as repeated:
        np.testing.assert_array_equal(original["program"], repeated["program"])
        assert len(np.unique(original["program"])) == 4
        estimate = repeated["rna_contributions"]
        np.testing.assert_allclose(estimate, original["rna_contributions"])
        np.testing.assert_allclose(estimate.sum(axis=1), 1)
        np.testing.assert_allclose(estimate, [[.6, .3, .1], [.15, .25, .6]], atol=.025)


@pytest.mark.skipif(not (ROOT/"inputs/source-data.zip").is_file(), reason="requires the paper source-data archive")
def test_table_replay(tmp_path):
    run_cli("replay", "--out", tmp_path, cwd=tmp_path)
    with (tmp_path/"tables/table1-percent.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 13
    gpga = next(r for r in rows if r["Method"] == "GPGA")
    assert [round(float(gpga[k]), 2) for k in ("gse220605", "baron", "kang", "Avg.")] == [1.62, 2.12, 3.73, 2.49]
