"""Calculations that no end-to-end configuration covers (docs/TESTING.md).

Expected values are worked out by hand from the inputs.
"""

from __future__ import annotations

import pytest

from workflow.scripts.map_global_esvs_to_results import main as map_global_esvs
from workflow.scripts.map_global_otus_to_results import main as map_global_otus
from workflow.scripts.select_hmm_orfs import iqr_bounds, passed_ids

# vsearch --uc: an H (hit) line maps Zotu1 to global sha1abc; an N (no hit) line for Zotu2.
UC = "H\t0\t100\t100.0\t+\t0\t0\t=\tZotu1\tsha1abc\nN\t0\t100\t*\t*\t*\t*\t*\tZotu2\t*\n"
# results.csv as the ESV and OTU workflows write it: the first column is GlobalESV in both.
RESULTS = "GlobalESV,SampleName,ESVsize,ESVseq\nZotu1,s1,100,ACGT\nZotu2,s1,30,GGCC\n"


@pytest.mark.parametrize("mapper,column", [
    (map_global_esvs, "GlobalESV"),
    pytest.param(map_global_otus, "GlobalOTU", marks=pytest.mark.xfail(strict=True, reason=(
        "#35: global OTU output keeps the trial IDs under 'GlobalESV' next to 'GlobalOTU'"
    ))),
])
def test_global_ids_are_added_to_results(tmp_path, capsys, mapper, column):
    """Each results.csv row gets the global ID its ESV/OTU hit, or NoGlobalMatch; the
    trial's own IDs are labelled TrialESV."""
    (tmp_path / "global.uc").write_text(UC)
    (tmp_path / "results.csv").write_text(RESULTS)
    mapper([str(tmp_path / "global.uc"), str(tmp_path / "results.csv")])
    assert capsys.readouterr().out.splitlines() == [
        f"TrialESV,SampleName,ESVsize,ESVseq,{column}",
        "Zotu1,s1,100,ACGT,sha1abc",
        "Zotu2,s1,30,GGCC,NoGlobalMatch",
    ]


def test_hmm_outlier_test_is_two_sided():
    """HMM pseudogene filtering drops scores outside Q1 - 1.5 IQR .. Q3 + 1.5 IQR, on
    both sides, as v1.13 filter_rdp.plx does (#28)."""
    scores = {f"Zotu{i}": s for i, s in enumerate([100, 101, 102, 103, 104, 105, 106, 107], 1)}
    scores["Zotu9"] = 10.0  # far below: pseudogene-like
    scores["Zotu10"] = 300.0  # far above: dropped too
    assert passed_ids(scores) == {f"Zotu{i}" for i in range(1, 9)}


def test_hmm_scores_on_the_bounds_are_kept():
    # Q1 = 0, Q3 = 4 (numpy linear interpolation), IQR = 4: bounds are exactly -6 and 10.
    scores = {"a": -6.0, "b": 0.0, "c": 0.0, "d": 4.0, "e": 4.0, "f": 10.0}
    assert iqr_bounds(list(scores.values())) == (-6.0, 10.0)
    assert passed_ids(scores) == set(scores)

