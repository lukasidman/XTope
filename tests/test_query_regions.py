"""Verify alignment slices, independent exact runs and both CLI query paths."""

import re
import sys
from pathlib import Path

import pytest

from xtope.__main__ import main
from xtope.aligner import align_pair, batch_align
from xtope.query_regions import HitRegions, format_regions, live_regions, stored_regions
from xtope.store import ResultsStore
from xtope.sw_fallback import sw_align, sw_score

QUERY = "GGACDEFGHIKGG"
TARGET = "TTTTTACDEFGHIKTT"


@pytest.fixture
def pair_db(tmp_path: Path) -> Path:
    """Make one asymmetric stored hit with the old vectorized length placeholder."""
    path = tmp_path / "pairs.db"
    with ResultsStore(path) as store:
        store.upsert_antigens_batch([
            ("Q", "HHH" + QUERY, QUERY, True),
            ("T", TARGET, TARGET, False),
        ])
        hit = align_pair(QUERY, TARGET, "Q", "T", db_size=store.total_residues()).to_dict()
        hit.update(
            aligned_region_len=len(QUERY),
            consec_match_len=9,
            consec_query_start=2, consec_query_end=10,
            consec_target_start=5, consec_target_end=13,
        )
        store.insert_similarities_batch([hit])
    return path


def _query(
    path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], *args: str,
) -> str:
    monkeypatch.setattr(sys, "argv", ["xtope", "query", "--db", str(path), *args])
    main()
    return capsys.readouterr().out


def test_affine_gap_traceback_and_wrapping() -> None:
    query = "ACDEFGHIKLMNPQRSTVWY"
    target = "ACDEFGHIKLAAAMNPQRSTVWY"
    a = sw_align(query, target)
    assert a.score == 104  # 116 for the identical residues, minus 10 + 1 + 1.
    assert a.query_aligned == "ACDEFGHIKL---MNPQRSTVWY"
    assert a.target_aligned == target
    assert a.swapped() == sw_align(target, query)
    assert sw_score(query, target) == (a.score, 23)
    assert sw_score(target, query) == (a.score, 20)
    lines = format_regions([HitRegions("T", a)], width=12).splitlines()
    assert any("Query 1–20    Target 1–23    20/23 identical" in row for row in lines)
    assert [row.split() for row in lines if row.startswith(("    Query ", "    Target "))] == [
        ["Query", "1", "ACDEFGHIKL--", "10"],
        ["Target", "1", "ACDEFGHIKLAA", "12"],
        ["Query", "11", "-MNPQRSTVWY", "20"],
        ["Target", "13", "AMNPQRSTVWY", "23"],
    ]


def test_substitutions_without_a_qualifying_run() -> None:
    hit = align_pair(QUERY, "TTTTTACDEYGHIKTT")
    assert hit.aligned_region_len == 9
    regions = live_regions(hit)
    assert regions.run is None
    lines = format_regions([regions]).splitlines()
    match_line = next(line for line in lines if "||||+||||" in line)
    query_line = next(line for line in lines if "ACDEFGHIK" in line)
    assert match_line.index("|") == query_line.index("A")
    assert "No exact run of 6" in lines[-1]


def test_exact_run_can_be_outside_the_best_alignment() -> None:
    hit = live_regions(align_pair("WWWWAAAAAAA", "AAAAAAAWWWW"))
    assert hit.alignment and hit.alignment.query_aligned == "WWWW"
    assert hit.run and hit.run.sequence == "AAAAAAA"
    assert (hit.run.query_start, hit.run.target_start) == (4, 0)


@pytest.mark.parametrize(("q", "t"), [("", "ACD"), ("ACD", ""), ("CCCC", "WWWW")])
def test_no_alignment(q: str, t: str) -> None:
    alignment = sw_align(q, t)
    assert alignment.score == 0
    assert alignment.query_aligned == alignment.target_aligned == ""
    assert batch_align(q, "Q", [("T", t)], max_evalue=float("inf"), min_aligned_len=0) == []


def test_min_length_before_top_n_uses_columns_not_endpoint() -> None:
    hits = batch_align(
        "WWWWAAAAAAA", "Q", [("short", "CCCCCCCCWWWW"), ("long", "AAAAAAA")],
        max_evalue=float("inf"), min_aligned_len=6, top_n=1,
    )
    assert [(hit.target_id, hit.aligned_region_len) for hit in hits] == [("long", 7)]


@pytest.mark.parametrize(
    ("qid", "partner", "qspan", "tspan"),
    [("Q", "T", "3–11", "6–14"), ("T", "Q", "6–14", "3–11")],
)
def test_id_query_orients_both_rows(
    pair_db: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str],
    qid: str, partner: str, qspan: str, tspan: str,
) -> None:
    output = _query(pair_db, monkeypatch, capsys, "--id", qid)
    assert "1-based, inclusive" in output
    assert f"#1  {partner}    Query {qspan}    Target {tspan}    9/9 identical" in output
    assert f"Longest exact run (9 aa)    Query {qspan}    Target {tspan}" in output
    assert re.search(r"Query\s+\d+  ACDEFGHIK  \d+", output)
    assert re.search(r"Target\s+\d+  ACDEFGHIK  \d+", output)
    assert "Stored run differs" not in output
    assert "HHH" not in output


def test_live_query_after_tag_and_summary_only(
    pair_db: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str],
) -> None:
    args = ("--seq", "hhh ggacde\nfghikgg", "--tag", "HHH", "--top-n", "1")
    output = _query(pair_db, monkeypatch, capsys, *args)
    assert "#1  Q    Query 1–13    Target 1–13" in output
    assert "#2" not in output
    summary = _query(pair_db, monkeypatch, capsys, "--id", "Q", "--summary-only")
    assert "Columns" in summary and "Matching regions" not in summary
    assert "ACDEFGHIK" not in summary
    assert re.search(r"^  1 +T +.* +9 +—", summary, re.MULTILINE)


def test_pregapped_input_is_rejected(
    pair_db: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str],
) -> None:
    with pytest.raises(SystemExit) as exc:
        _query(pair_db, monkeypatch, capsys, "--seq", "ACDE-FGHIK")
    assert exc.value.code == 2
    assert "ungapped" in capsys.readouterr().err


def test_stale_coordinates_do_not_leak_into_output(pair_db: Path) -> None:
    with ResultsStore(pair_db) as store:
        hit = store.query_similar("T")[0]
    hit["consec_target_end"] = 400
    result = stored_regions("T", TARGET, QUERY, hit)
    assert "Stored run differs" in result.notice
    assert result.run and result.run.target_start == 2
    assert "401" not in format_regions([result])
    hit["consec_match_len"] = 0  # Older databases have no recorded run.
    assert stored_regions("T", TARGET, QUERY, hit).run == result.run


def test_unverifiable_hits_keep_rank_but_hide_positions(pair_db: Path) -> None:
    with ResultsStore(pair_db) as store:
        hit = store.query_similar("Q")[0]
    for target, score in [(None, 53), ("AAA", 53), (TARGET, 0), (TARGET, 99)]:
        hit["raw_score"] = score
        regions = stored_regions("Q", QUERY, target, hit)
        assert regions.alignment is regions.run is None
        assert "#1  T  —  Region unavailable" in format_regions([regions])
