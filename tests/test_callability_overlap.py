"""Portable callability must account for evidence across the requested REF span."""

from __future__ import annotations

import gzip
import json
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import duckdb
import pysam
import pytest
from test_vcf_core import _environment

from genome_annotation_builder.pipeline import build_bundle
from genome_annotation_builder.query import _callability, _register_views, query_bundle
from genome_annotation_builder.resources import sync_pinned_resources


@pytest.fixture(scope="module", params=[False, True], ids=["direct", "catalogue"])
def bundle(tmp_path_factory: pytest.TempPathFactory, request: pytest.FixtureRequest) -> Path:
    root = tmp_path_factory.mktemp("overlap")
    config, original = _environment(root, target_catalog=request.param)
    with gzip.open(original, "rt") as source:
        text = source.read()
    # A shorter no-call lies within the first, passing reference block.
    text = text.replace(
        "1\t10\trs100001",
        "1\t8\t.\tT\t<*>\t.\tPASS\tEND=8\tGT:DP:GQ\t./.:0:0\n1\t10\trs100001",
    )
    text += (
        "1\t40\t.\tTA\t<DEL>\t60\tPASS\tEND=50\tGT:DP:GQ\t0/1:30:55\n"
        "1\t52\t.\tT\t<DEL>\t60\tPASS\t.\tGT:DP:GQ\t0/1:30:55\n"
        "1\t52\t.\tT\t*\t60\tPASS\t.\tGT:DP:GQ\t1/.:30:55\n"
        # This deletion left-aligns from position 58 to chr1:1:ACGTA:A.
        "1\t58\trs900002\tCGTAC\tC\t60\tPASS\t.\tGT:DP:GQ:AD:FT\t0/1:30:55:15,15:PASS\n"
    )
    path = root / "overlap.vcf"
    path.write_text(text, encoding="utf-8")
    config = replace(config, input_vcf=Path(pysam.tabix_index(str(path), preset="vcf")))
    sync_pinned_resources(config)
    assert build_bundle(config)["validation"]["valid"]
    return config.bundle_path


@pytest.mark.parametrize(
    ("term", "expected"),
    [
        ("chr1:1:ACGTA:A", "non_reference_observed"),
        ("chr1:2:C:G", "overlapping_variant_observed"),
        ("chr1:3:G:A", "overlapping_variant_observed"),
        ("chr1:4", "overlapping_variant_observed"),
        ("chr1:5:A:C", "overlapping_variant_observed"),
        ("chr1:6:C:A", "reference_observed"),
        ("chr1:9:AC:A", "overlapping_variant_observed"),
        ("chr1:10:C:G", "overlapping_variant_observed"),
        ("chr1:10:C:T", "non_reference_observed"),
        ("chr1:11:G:T", "non_reference_observed"),
    ],
)
def test_normalized_overlaps_and_boundaries(bundle: Path, term: str, expected: str) -> None:
    result = query_bundle(bundle, "callability", term=term, limit=1)
    assert result["conclusion"] == expected
    if expected == "overlapping_variant_observed":
        assert any(row["_table"] == "variants" for row in result["rows"])


def test_non_core_uses_only_literal_ref_and_preserves_partial_gt(bundle: Path) -> None:
    for term in ("chr1:21:A:G", "chr1:40", "chr1:41:A:C"):
        result = query_bundle(bundle, "callability", term=term)
        assert result["conclusion"] == "overlapping_variant_observed"
        (symbolic,) = [
            row for row in result["rows"] if row["_table"] == "extensions/non_core_variants"
        ]
        assert symbolic["alt"] == "<DEL>" and symbolic["source_gt"] == [0, 1]
    downstream = query_bundle(bundle, "callability", term="chr1:42:C:A")
    # END may contribute to interval callability, but cannot provide allele evidence.
    assert downstream["conclusion"] == "callable_without_explicit_reference"
    assert all(row["_table"] != "extensions/non_core_variants" for row in downstream["rows"])
    partial = query_bundle(bundle, "callability", term="chr1:52:T:C", limit=1)
    assert partial["conclusion"] == "unknown_no_call"
    assert partial["truncated"]
    assert any(row.get("source_gt") == [1, None] for row in partial["rows"])


@pytest.mark.parametrize("term", ["chr1:8", "chr1:7:GT:G"])
def test_no_call_is_visible_before_covering_reference_at_limit_one(bundle: Path, term: str) -> None:
    result = query_bundle(bundle, "callability", term=term, limit=1)
    assert result["conclusion"] == "unknown_no_call"
    assert result["truncated"]
    assert any(row.get("state") == "no_call" for row in result["rows"])


def test_masked_y_withholds_exact_and_overlapping_calls(bundle: Path) -> None:
    # Exercise the query with a masked Y interval without fabricating a full
    # GRCh38 dictionary or changing the bundle under integrity verification.
    scope = [{"chrom": "chrY", "start0": 0, "end0": 20, "scope": "all", "reason": "masked"}]
    with duckdb.connect() as connection:
        views = _register_views(connection, bundle)
        connection.execute(
            "CREATE TEMP TABLE y_calls AS SELECT * REPLACE ('chrY' AS chrom) FROM variants"
        )
        connection.execute("CREATE OR REPLACE VIEW variants AS SELECT * FROM y_calls")
        for term in ("chrY:10:C:T", "chrY:10:C:G", "chrY:3"):
            result = _callability(connection, views, term, 1, scope)
            assert (result["conclusion"], result["reason"]) == ("unknown", "masked")
            assert any(row["_table"] == "variants" for row in result["rows"])


def test_portable_query_reports_the_normalized_deletion(bundle: Path) -> None:
    script = bundle / "readmygenome/scripts/query.py"
    result = subprocess.run(
        [sys.executable, "-I", str(script), "--bundle", str(bundle), "callability", "chr1:3:G:A"],
        text=True,
        capture_output=True,
        check=True,
    )
    observed = json.loads(result.stdout)
    assert observed["conclusion"] == "overlapping_variant_observed"
    assert any(row.get("variant_id") == "chr1:1:ACGTA:A" for row in observed["rows"])
