"""Literal REF comparisons and narrowly qualified one-base reference calls."""

from __future__ import annotations

import gzip
import json
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import pysam
import pytest
from test_vcf_core import _environment

from genome_annotation_builder import bundle, vcf_ingest
from genome_annotation_builder.pipeline import build_bundle
from genome_annotation_builder.query import query_bundle
from genome_annotation_builder.resources import sync_pinned_resources
from genome_annotation_builder.validator import _reference_schema, validate_bundle


@pytest.fixture(scope="module", params=[False, True], ids=["direct", "catalogue"])
def anchors(tmp_path_factory: pytest.TempPathFactory, request: pytest.FixtureRequest) -> Path:
    root = tmp_path_factory.mktemp("anchors")
    config, original = _environment(root, target_catalog=request.param)
    with gzip.open(original, "rt") as source:
        text = source.read()
    text = text.replace(
        "#CHROM",
        '##FILTER=<ID=DV_REFCALL,Description="Synthetic rejected candidate">\n'
        '##INFO=<ID=RC_ORIGIN,Number=1,Type=String,Description="Record origin">\n#CHROM',
    )

    def anchor(
        pos: int,
        values: str = "0/0:60:31:PASS",
        *,
        end: int | None = None,
        tag: str = "DV_REFCALL_ANCHOR",
        alt: str = "<*>",
        filters: str = "DV_REFCALL",
    ) -> str:
        ref = "ACGT"[(pos - 1) % 4]
        return (
            f"1\t{pos}\t.\t{ref}\t{alt}\t10\t{filters}\tEND={end or pos};RC_ORIGIN={tag}"
            f"\tGT:GQ:MIN_DP:FT\t{values}\n"
        )

    (site,) = [line for line in text.splitlines(keepends=True) if line.startswith("1\t12\t")]
    text = text.replace(site, anchor(12))
    text += (
        anchor(33, "0:20:10:PASS")
        + anchor(34, "0/0:60:31:FAIL")
        + anchor(35, "0/0:19:31:PASS")
        + anchor(36, "0/0:60:9:PASS")
        + anchor(37, "0/.:60:31:PASS")
        + anchor(38, tag="OTHER")
        + anchor(39, end=40)
        + anchor(41, alt="C")
        + anchor(42, filters="DV_REFCALL;q10")
        + anchor(43, "0/0:60:31:FAIL", filters="PASS")
        + anchor(44, "0/1:60:31:PASS", alt="C")
        + "1\t45\t.\tACG\tA\t60\tPASS\t.\tGT:DP:GQ:FT\t0/0:31:60:PASS\n"
        + "1\t50\t.\tC\t<*>\t.\tPASS\tEND=54\tGT:DP:GQ:FT\t0/0:31:60:PASS\n"
        + "1\t52\t.\tT\t<*>\t.\tPASS\tEND=52\tGT:DP:GQ:FT\t0/0:31:60:PASS\n"
    )
    path = root / "anchors.vcf"
    path.write_text(text)
    config = replace(config, input_vcf=Path(pysam.tabix_index(str(path), preset="vcf")))
    sync_pinned_resources(config)
    assert build_bundle(config)["validation"]["valid"]
    return config.bundle_path


@pytest.mark.parametrize(
    "term",
    [
        "chr1:1:T:G",  # reference block explicitly starts with A
        "chr1:12:A:G",  # one-base reference anchor
        "chr1:10:A:T",  # carried ALT
        "chr1:21:C:G",  # symbolic record
        "chr1:46:Ct:C",  # starts within a three-base REF
        "chr1:51:GcA:G",  # a second anchor inside a wider query
    ],
)
def test_literal_ref_disagreement_overrides_coverage(anchors: Path, term: str) -> None:
    result = query_bundle(anchors, "callability", term=term, limit=1)
    assert result["conclusion"] == "unknown"
    assert result["reason"] == "query_REF_disagrees_with_evidence_REF"


@pytest.mark.parametrize(
    ("term", "expected"),
    [
        ("chr1:2:C:G", "reference_observed"),  # never extend the anchor base to END
        ("chr1:12:t:g", "reference_observed"),
        ("chr1:33:A:C", "reference_observed"),
        ("chr1:37:A:G", "unknown_no_call"),
        ("chr1:44:T:C", "non_reference_observed"),
    ],
)
def test_anchor_and_literal_ref_boundaries(anchors: Path, term: str, expected: str) -> None:
    result = query_bundle(anchors, "callability", term=term)
    assert result["conclusion"] == expected
    if term == "chr1:12:t:g":
        (row,) = [
            r for r in result["rows"] if r["_table"] == "extensions/reference_confidence_regions"
        ]
        assert row["source_ref"] == "T" and row["callable"] is True
        assert row["dp"] is None and row["minimum_dp"] == 31
        if (anchors / "extensions/target_callability_evidence.parquet").exists():
            (target,) = [
                r for r in result["rows"] if r["_table"] == "extensions/target_callability_evidence"
            ]
            assert target["resolution"] == "reference_observed" and target["callable"] is True
    if term == "chr1:44:T:C":
        assert result["rows"][0]["call_confidence"] == "low"


@pytest.mark.parametrize("pos", [34, 35, 36, 38, 39, 40, 41, 42, 43])
def test_anchor_tag_never_overrides_other_filters_or_thresholds(anchors: Path, pos: int) -> None:
    result = query_bundle(anchors, "callability", term=f"chr1:{pos}")
    assert result["conclusion"] == "low_confidence_reference_observation"
    assert all(row.get("callable") is False for row in result["rows"])


def test_portable_query_rejects_anchor_mismatch(anchors: Path) -> None:
    result = subprocess.run(
        [
            sys.executable,
            "-I",
            str(anchors / "readmygenome/scripts/query.py"),
            "--bundle",
            str(anchors),
            "callability",
            "chr1:1:T:G",
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert json.loads(result.stdout)["conclusion"] == "unknown"


def test_legacy_table_without_source_ref(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    config, _ = _environment(tmp_path)
    schema = vcf_ingest.reference_evidence_schema()
    legacy = schema.remove(schema.get_field_index("source_ref"))
    monkeypatch.setattr(vcf_ingest, "reference_evidence_schema", lambda: legacy)
    monkeypatch.setattr(bundle, "PIPELINE_VERSION", "0.2.11")
    sync_pinned_resources(config)
    assert build_bundle(config)["validation"]["valid"]
    root = config.bundle_path
    assert validate_bundle(root)["valid"]
    table = root / "extensions/reference_confidence_regions.parquet"
    assert _reference_schema(table, "genome-annotation-builder-0.2.11+release-c") == legacy
    assert _reference_schema(table, "genome-annotation-builder-0.2.12") == schema
    assert (
        query_bundle(root, "callability", term="chr1:12:T:G")["conclusion"] == "reference_observed"
    )
    assert query_bundle(root, "callability", term="chr1:13:A:G")["conclusion"] == "unknown_no_call"
