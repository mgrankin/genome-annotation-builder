"""Reconcile projected evidence with the sorted normalized stream, before VEP."""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Any

import pysam

from .errors import InputValidationError
from .util import MultisetDigest


def evidence(record: pysam.VariantRecord, *, atomized: bool = False) -> str:
    """Retain the complete projection payload but ignore new annotations such as CSQ."""
    sample = record.samples["SAMPLE"]
    gt = sample.get("GT")
    if not gt:
        raise InputValidationError("missing projected genotype")
    ad = sample.get("AD")
    if atomized:
        # A spanning-star companion can change allele indices and the shape
        # of AD. The projected biallelic depths are explicitly preserved.
        gt = tuple(None if n is None else int(n > 0) for n in gt)
        depths = record.info.get("GAB_REF_AD"), record.info.get("GAB_ALT_AD")
        ad = None if None in depths else depths
    provenance = sorted((k, record.info[k]) for k in record.info if k.startswith("GAB_"))
    return repr(
        (
            record.contig,
            record.id,
            record.qual,
            tuple(record.filter),
            provenance,
            gt,
            len(gt) > 1 and sample.phased,
            sample.get("DP"),
            sample.get("GQ"),
            ad,
        )
    )


def _atom(key: str, pos: int, ref: str, alt: str) -> str:
    return f"{key}\t{pos}\t{ref}\t{alt}"


def _length_change(record: pysam.VariantRecord) -> bool:
    ref, alt = record.info.get("GAB_ORIG_REF"), record.info.get("GAB_ORIG_ALT")
    if not ref or not alt:
        raise InputValidationError("missing original alleles during atom reconciliation")
    return len(ref) != len(alt)


class AtomCensus:
    """Bounded multiset accounting independent of input and output contig order."""

    def __init__(self) -> None:
        self.substitutions = MultisetDigest()
        self.indel_sources = MultisetDigest()
        self.indel_atoms = MultisetDigest()

    def projected(self, path: Path) -> None:
        with pysam.VariantFile(str(path)) as source:
            for record in source:
                (alt,) = record.alts
                ref = record.ref
                if ref == alt:
                    raise InputValidationError("projected reference equals ALT")
                key = evidence(record)
                if len(ref) != len(alt):
                    self.indel_sources.add(key)
                    continue
                # A substitution contributes one SNV per changed base, even
                # when the original GT has an unknown slot.
                for pos, (before, after) in enumerate(zip(ref, alt, strict=True), record.pos):
                    if before != after:
                        self.substitutions.add(_atom(key, pos, before, after))

    def normalized(self, record: pysam.VariantRecord) -> None:
        key = evidence(record)
        (alt,) = record.alts
        atom = _atom(key, record.pos, record.ref, alt)
        if _length_change(record):
            self.indel_atoms.add(atom)
            if len(record.ref) != len(alt):
                self.indel_sources.add(key)
        else:
            self.substitutions.add(atom)

    def replay_indels(self, command: list[str], environment: dict[str, str]) -> None:
        """Stream a fresh norm pass for shifted indels and their companion substitutions.

        This checks preservation across both external stages, not the underlying
        normalization algorithm. No second BCF or coordinate sort is needed.
        """
        with subprocess.Popen(
            command, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, env=environment
        ) as process:
            assert process.stdout is not None
            with process.stdout, pysam.VariantFile(process.stdout) as records:
                for record in records:
                    if _length_change(record):
                        self.indel_atoms.add(
                            _atom(
                                evidence(record, atomized=True),
                                record.pos,
                                record.ref.upper(),
                                record.alts[0].upper(),
                            )
                        )
            if process.wait():
                raise InputValidationError("indel atom replay failed")

    def verify(self, actual: AtomCensus) -> dict[str, Any]:
        proof = {}
        for label in ("substitutions", "indel_sources", "indel_atoms"):
            expected = getattr(self, label).as_dict()
            if expected != getattr(actual, label).as_dict():
                raise InputValidationError(f"normalized atoms or source evidence differ: {label}")
            proof[label] = expected
        return proof
