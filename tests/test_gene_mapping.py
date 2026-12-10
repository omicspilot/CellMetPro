"""Tests for expression gene-identifier mapping (e.g. orthologs)."""

from __future__ import annotations

import logging

import pandas as pd
import pytest

from cellmetpro.core import load_gene_map, map_gene_ids


@pytest.fixture
def expression():
    return pd.DataFrame(
        {"c1": [1.0, 2.0, 4.0, 8.0], "c2": [0.0, 1.0, 0.0, 3.0]},
        index=["TP53", "ACTB", "AMY1A", "AMY1B"],
    )


def test_one_to_one_and_unmapped_dropped(expression):
    out = map_gene_ids(expression, {"TP53": "Trp53", "ACTB": "Actb"})
    assert sorted(out.index) == ["Actb", "Trp53"]
    assert out.loc["Trp53", "c1"] == 1.0


def test_many_to_one_summed(expression):
    out = map_gene_ids(expression, {"AMY1A": "Amy1", "AMY1B": "Amy1"})
    assert out.loc["Amy1"].tolist() == [12.0, 3.0]


def test_one_to_many_copied(expression):
    mapping = pd.Series(["Actb", "Actbl"], index=["ACTB", "ACTB"])
    out = map_gene_ids(expression, mapping)
    assert out.loc["Actb"].tolist() == out.loc["Actbl"].tolist() == [2.0, 1.0]


def test_low_mapping_rate_logged(expression, caplog):
    with caplog.at_level(logging.WARNING):
        map_gene_ids(expression, {"TP53": "Trp53"})
    assert "1/4 expression genes mapped" in caplog.text


def test_no_overlap_raises(expression):
    with pytest.raises(ValueError, match="No expression gene names"):
        map_gene_ids(expression, {"FOO": "Bar"})


def test_load_gene_map_tsv(tmp_path):
    path = tmp_path / "orth.tsv"
    path.write_text("human\tmouse\nTP53\tTrp53\nACTB\t\nAMY1A\tAmy1\n")
    mapping = load_gene_map(path)
    assert dict(mapping) == {"TP53": "Trp53", "AMY1A": "Amy1"}
