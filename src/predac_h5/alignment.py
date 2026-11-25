"""Map H5Nx HA1 sequences to the bundled 320-column query coordinates."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

from Bio.Align import PairwiseAligner, substitution_matrices

from .io import SequenceRecord, read_fasta
from .resources import STANDARD_FASTA, require_data_file

ALIGNED_LENGTH = 320
REFERENCE_ALIGNED_LENGTH = 324


@dataclass(frozen=True)
class AlignmentResult:
    sequence: str
    method: str


def load_template() -> str:
    records = read_fasta(require_data_file(STANDARD_FASTA))
    template = records[0][1].ljust(ALIGNED_LENGTH, "-")[:ALIGNED_LENGTH]
    if len(template) != ALIGNED_LENGTH:
        raise RuntimeError("packaged alignment template has the wrong length")
    return template


def _aligner() -> PairwiseAligner:
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    return aligner


def align_sequence(
    sequence: str,
    template: str,
    *,
    prealigned: bool = False,
    aligner: PairwiseAligner | None = None,
) -> AlignmentResult:
    value = sequence.strip().upper()
    compact = value.replace("-", "")
    if prealigned:
        if len(value) != ALIGNED_LENGTH:
            raise ValueError(
                f"sequence length is {len(value)}; prealigned input must be 320 aa"
            )
        return AlignmentResult(value, "prealigned")
    if not compact:
        raise ValueError("sequence contains no amino acids")

    aligner = aligner or _aligner()
    alignment = aligner.align(template, compact)[0]
    mapped = ["-"] * len(template)
    template_blocks, query_blocks = alignment.aligned
    for (ref_start, ref_end), (query_start, query_end) in zip(
        template_blocks, query_blocks
    ):
        for ref_index, query_index in zip(
            range(ref_start, ref_end), range(query_start, query_end)
        ):
            mapped[ref_index] = compact[query_index]
    return AlignmentResult("".join(mapped), "pairwise-to-template")


def align_records(
    records: Sequence[SequenceRecord],
    *,
    prealigned: bool = False,
    template: str | None = None,
) -> tuple[dict[str, str], dict[str, str]]:
    template = template or load_template()
    aligner = _aligner()
    aligned: dict[str, str] = {}
    methods: dict[str, str] = {}
    for record in records:
        result = align_sequence(
            record.sequence,
            template,
            prealigned=prealigned,
            aligner=aligner,
        )
        aligned[record.uid] = result.sequence
        methods[record.uid] = result.method
    return aligned, methods


def load_aligned_references(
    records: Sequence[SequenceRecord],
) -> dict[str, str]:
    """Load references in the model's native 324-column representation."""
    result = {}
    for record in records:
        sequence = record.sequence.strip().upper()
        if len(sequence) == ALIGNED_LENGTH:
            sequence = sequence.ljust(REFERENCE_ALIGNED_LENGTH, "-")
        elif len(sequence) != REFERENCE_ALIGNED_LENGTH:
            raise ValueError(
                f"reference {record.name} has length {len(sequence)}; "
                f"expected {ALIGNED_LENGTH} or {REFERENCE_ALIGNED_LENGTH} aa"
            )
        result[record.uid] = sequence
    return result


def load_aligned_vaccines(
    records: Sequence[SequenceRecord],
) -> dict[str, str]:
    """Backward-compatible alias for load_aligned_references."""
    return load_aligned_references(records)
