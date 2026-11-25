from predac_h5.alignment import (
    ALIGNED_LENGTH,
    REFERENCE_ALIGNED_LENGTH,
    align_sequence,
    load_aligned_references,
    load_template,
)
from predac_h5.io import SequenceRecord, load_vaccines, read_fasta


def test_example_fasta_can_be_aligned():
    records = read_fasta("examples/example_queries.fasta")
    assert len(records) == 18
    assert {len(sequence) for _, sequence in records} == {ALIGNED_LENGTH}


def test_raw_sequence_is_projected_to_template():
    template = load_template()
    raw = template[:150] + template[151:]
    record = SequenceRecord("q1", "test", raw, "query")
    result = align_sequence(record.sequence, template)
    assert len(result.sequence) == ALIGNED_LENGTH
    assert result.method == "pairwise-to-template"


def test_gapped_sequence_is_projected_by_removing_input_gaps():
    template = load_template()
    gapped = template[:150] + "-" + template[150:]
    result = align_sequence(gapped, template)
    assert result.sequence == template
    assert result.method == "pairwise-to-template"


def test_prealigned_length_is_enforced():
    template = load_template()
    raw = template[:319]
    try:
        align_sequence(raw, template, prealigned=True)
    except ValueError as exc:
        assert "320 aa" in str(exc)
    else:
        raise AssertionError("prealigned validation did not fail")


def test_references_keep_native_324_column_alignment():
    aligned = load_aligned_references(load_vaccines())
    assert len(aligned) == 42
    assert {len(sequence) for sequence in aligned.values()} == {
        REFERENCE_ALIGNED_LENGTH
    }
