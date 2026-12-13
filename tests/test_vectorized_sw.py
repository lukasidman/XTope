"""Regression tests for variable-length batches in the vectorized screener."""

import csv
from pathlib import Path

import pytest

from xtope.store import ResultsStore
from xtope.vectorized_sw import (
    encode_database,
    encode_sequence,
    run_vectorized_pipeline,
    score_one_vs_all,
)


@pytest.mark.parametrize(
    ("query", "short", "expected_length"),
    [
        ("GGGGGGGGAAAAAAAA", "CCCCCCCC", 0),  # Entire run would be padding.
        ("GGGGGGCCAAAAAAAA", "CCCCCCCC", 0),  # Short real prefix followed by padding.
        ("GGACDEFGAAAAAAAA", "CCACDEFG", 6),  # Match ends at the last real residue.
        ("GGAAAAAAAAAAAAAA", "CCAAAAAA", 6),  # A real zero-encoded residue still counts.
        ("GGGGGGGGAAAAAAAA", "", 0),
    ],
)
def test_padding_does_not_change_results(query: str, short: str, expected_length: int) -> None:
    """A target should score identically alone and next to a much longer target."""
    encoded = encode_sequence(query)
    batch = encode_database({"short": short, "long": query})
    alone = encode_database({"short": short})
    combined = score_one_vs_all(encoded, batch.matrix, batch.mask)
    single = score_one_vs_all(encoded, alone.matrix, alone.mask)

    assert combined.raw_scores[0] == single.raw_scores[0]
    assert combined.max_consec[0] == single.max_consec[0] == expected_length
    assert combined.consec_end_qi[0] == single.consec_end_qi[0]
    assert combined.consec_end_tj[0] == single.consec_end_tj[0]
    if expected_length:
        assert combined.consec_end_tj[0] == len(short) - 1


def test_short_runs_are_independent_of_other_rows() -> None:
    """A qualifying neighbor must not enable an otherwise unreported short run."""
    db = encode_database({"partial": "CCDEFGCC", "exact": "ACDEFGHI"})
    scores = score_one_vs_all(encode_sequence("ACDEFGHI"), db.matrix, db.mask)
    assert scores.max_consec.tolist() == [0, 8]


def test_only_real_runs_reach_database_and_export(tmp_path: Path) -> None:
    """With the E-value gate closed, only the genuine terminal match should survive."""
    sequences = {
        "query": "GGACDEFGAAAAAAAA",
        "wide": "WWWWWWWWWWWWWWWW",
        "real": "CCACDEFG",
        "unrelated": "CCCCCCCC",
    }
    export = tmp_path / "pairs.csv"
    with ResultsStore(tmp_path / "pairs.db") as store:
        stats = run_vectorized_pipeline(sequences, store, max_evalue=0.0, prefilter=False)
        assert stats["total_pairs"] == store.similarity_count() == 1
        store.export_csv(export, max_evalue=float("inf"))

    with export.open(newline="") as stream:
        (row,) = csv.DictReader(stream)
    assert (row["query_id"], row["target_id"]) == ("query", "real")
    assert int(row["consec_match_len"]) == 6
    for side in ("query", "target"):
        start = int(row[f"consec_{side}_start"])
        end = int(row[f"consec_{side}_end"])
        assert (start, end) == (2, 7)
        assert row[f"{side}_stripped"][start : end + 1] == "ACDEFG"
