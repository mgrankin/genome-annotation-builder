"""Check normalization against projected source alleles across the bcftools boundary."""

from __future__ import annotations

import hashlib
from dataclasses import replace
from pathlib import Path
from typing import Any

import pysam
import pytest
from test_vcf_core import _environment

from genome_annotation_builder import normalization, vep_runner
from genome_annotation_builder.config import BuildConfig
from genome_annotation_builder.errors import InputValidationError
from genome_annotation_builder.vcf_ingest import ingest_reference_confidence_vcf


def _projection(
    tmp_path: Path, gt: str, *, overlap: bool = False, complex_event: bool = False
) -> tuple[BuildConfig, Path]:
    config, _ = _environment(tmp_path)
    source = tmp_path / "source.vcf"
    # Keep an unrelated SNV so removing the entire MNV still leaves a valid, nonempty BCF.
    text = f"""##fileformat=VCFv4.2
##contig=<ID=1,length=200>
##INFO=<ID=TAG,Number=1,Type=String,Description="Source label">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=FT,Number=1,Type=String,Description="Genotype filter">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE_ID
1\t10\t.\tC\tT\t60\tPASS\tTAG=control\tGT:DP:GQ:FT\t0/1:30:50:PASS
1\t21\t.\tAC\tGT\t60\tPASS\tTAG=target\tGT:DP:GQ:FT\t{gt}:40:9:LowQual
"""
    if complex_event:
        text = text.replace("AC\tGT", "A\tGCC")
    if overlap:
        text += (
            "1\t22\t.\tCG\tAA\t60\tPASS\tTAG=overlap\tGT:DP:GQ:FT\t1|0:21:41:PASS\n"
            "1\t23\t.\tG\tGA\t60\tPASS\tTAG=insertion\tGT:DP:GQ:FT\t0/1:22:42:PASS\n"
        )
    source.write_text(text, encoding="ascii")
    vcf = Path(pysam.tabix_index(str(source), preset="vcf"))
    config = replace(config, input_vcf=vcf)
    ingest_reference_confidence_vcf(
        config, hashlib.sha256(vcf.read_bytes()).hexdigest(), tmp_path / "ingest"
    )
    return config, tmp_path / "ingest" / "projected.vcf.gz"


@pytest.mark.parametrize("gt", ["1/.", "0/1"])
@pytest.mark.parametrize("overlap", [False, True])
def test_atomized_sources_keep_distinct_evidence(tmp_path: Path, gt: str, overlap: bool) -> None:
    config, projected = _projection(tmp_path, gt, overlap=overlap)
    destination = tmp_path / "normalized"
    summary = normalization.normalize_projected_vcf(config, projected, destination)
    target_gt = (1, None) if gt == "1/." else (0, 1)
    expected = [
        (10, 10, "C", "T", (0, 1), False, 30, 50),
        (21, 21, "A", "G", target_gt, False, 40, 9),
        (21, 22, "C", "T", target_gt, False, 40, 9),
    ]
    if overlap:
        expected += [
            (22, 22, "C", "A", (1, 0), True, 21, 41),
            (22, 23, "G", "A", (1, 0), True, 21, 41),
            (23, 23, "G", "GA", (0, 1), False, 22, 42),
        ]
    with pysam.VariantFile(str(destination / "normalized.vcf.gz")) as result:
        observed = []
        for record in result:
            sample = record.samples["SAMPLE"]
            (alt,) = record.alts
            observed.append(
                (
                    record.info["GAB_ORIG_POS"],
                    record.pos,
                    record.ref,
                    alt,
                    sample["GT"],
                    sample.phased,
                    sample["DP"],
                    sample["GQ"],
                )
            )
    assert sorted(observed) == expected
    assert summary["record_count"] == len(expected)


def _corrupt_atoms(path: Path, fault: str) -> None:
    """Change real norm output while preserving a readable BCF and the original source ID."""
    changed = path.with_suffix(".changed.bcf")
    with (
        pysam.VariantFile(str(path)) as source,
        pysam.VariantFile(str(changed), "wb", header=source.header) as output,
    ):
        control, first, last = source
        if fault == "drop-complex-snv":
            assert {a.alts[0] for a in (first, last)} == {"G", "ACC"}
        else:
            assert [(a.pos, a.ref, a.alts) for a in (first, last)] == [
                (21, "A", ("G",)),
                (22, "C", ("T",)),
            ]
        assert first.info["GAB_SOURCE_ID"] == last.info["GAB_SOURCE_ID"]
        output.write(control)
        for atom in (first, last):
            if (
                fault == "drop-all"
                or (fault == "drop-complex-snv" and atom.alts[0] == "G")
                or (fault == "drop-first" and atom is first)
                or (fault == "drop-last" and atom is last)
            ):
                continue
            if fault == "replace-alt" and atom is last:
                atom.alts = ("G",)
            # Change both copies to defeat a check comparing only adjacent atoms.
            if fault in {"DP", "GQ"}:
                atom.samples["SAMPLE"][fault] = 99
            if fault == "drop-filters":
                assert "LowQual" in atom.info["GAB_SOURCE_FILTERS"]
                del atom.info["GAB_SOURCE_FILTERS"]
            if fault == "replace-info":
                field = "GAB_SOURCE_INFO_B64"
                assert atom.info[field] != control.info[field]
                atom.info[field] = control.info[field]
            output.write(atom)
    changed.replace(path)


@pytest.mark.parametrize("gt", ["1/.", "0/1"])
@pytest.mark.parametrize(
    "fault",
    [
        "drop-complex-snv",
        "drop-first",
        "drop-last",
        "drop-all",
        "replace-alt",
        "GQ",
        "DP",
        "drop-filters",
        "replace-info",
    ],
)
def test_rejects_changed_atomized_evidence(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, gt: str, fault: str
) -> None:
    config, projected = _projection(tmp_path, gt, complex_event=fault == "drop-complex-snv")
    destination = tmp_path / "normalized"
    run = normalization._run
    injected = False

    def intercept(command: list[str], environment: dict[str, str]) -> dict[str, Any]:
        nonlocal injected
        result = run(command, environment)
        if not injected and command[1] == "norm" and "--atomize" in command:
            _corrupt_atoms(Path(command[command.index("--output") + 1]), fault)
            injected = True
        return result

    monkeypatch.setattr(normalization, "_run", intercept)
    with pytest.raises(InputValidationError):
        normalization.normalize_projected_vcf(config, projected, destination)
    assert injected
    assert not destination.exists()


@pytest.mark.parametrize("damage", ["GQ", "filters", "source_info", "annotation_only"])
def test_vep_identity_includes_source_evidence_only(tmp_path: Path, damage: str) -> None:
    config, projected = _projection(tmp_path, "1/.")
    destination = tmp_path / "normalized"
    normalization.normalize_projected_vcf(config, projected, destination)
    before = destination / "normalized.vcf.gz"
    after = tmp_path / "annotated.vcf"
    with pysam.VariantFile(str(before)) as source:
        header = source.header.copy()
        header.info.add("CSQ", ".", "String", "New annotation")
        with pysam.VariantFile(str(after), "w", header=header) as out:
            for row in source:
                row.translate(header)
                row.info["CSQ"] = ("synthetic",)
                if row.pos == 21:
                    if damage == "GQ":
                        row.samples["SAMPLE"]["GQ"] = 99
                    elif damage == "filters":
                        del row.info["GAB_SOURCE_FILTERS"]
                    elif damage == "source_info":
                        del row.info["GAB_SOURCE_INFO_B64"]
                out.write(row)
    same = vep_runner._vcf_identity(before) == vep_runner._vcf_identity(after)
    assert same is (damage == "annotation_only")
