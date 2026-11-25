# Methods

## Model

The bundled classifier is the PREDAC-H5 2.0 random forest model for HPAI H5Nx
HA1 antigenic-variant prediction. It uses 128
non-constant positions from a 324-column mismatch representation of paired
HA1 sequences. Each position is 1 when the amino acids differ or either
position is a gap, and 0 otherwise.

The model returns `P(Variant)`. For continuity with the web interface, the
reported score is:

```text
odds = P(Variant) / (1 - P(Variant))
```

A pair is classified as `Variant` when `P(Variant) >= 0.5`, which corresponds
to odds of at least 1.

## Sequence alignment

The model expects sequences in the packaged H5Nx HA1 coordinate system.
Queries are globally aligned to the bundled template using BLOSUM62 and
projected onto its 320 columns. The model pair representation has 324 columns,
so the final four query columns are gap-padded internally. Active references
are already aligned to 324 columns and are not truncated. With
`--prealigned`, a 320-column query is used without realignment.

This is a local alignment implementation, not a recreation of the PHP and
MUSCLE service. Predictions from pre-aligned sequences are directly comparable
to the web service.

## Closest vaccine

Every query is compared with all 42 active vaccine strains. Candidates are
ordered by:

1. variant probability, ascending;
2. amino acid difference, ascending;
3. vaccine name, ascending.

The first candidate is reported as the closest vaccine.

The full active catalogue contains 190 records: 187 from the curated 2.0
table and 3 legacy vaccine records retained because they are absent from the
new table. Of the 38 archived vaccine records, 35 map to canonical curated
entries; all 38 legacy names remain selectable.

Use `--vaccines all` for all 42 vaccine candidates. Use `--references all` or
an explicit comma-separated list to include non-vaccine records and the full
190-record catalogue in context analysis.

## Tree and network

The website-compatible network displays `Similar` edges in grey between input
strains and reference strains. `network.graphml` contains the same edge set,
while `all_relationships.graphml` retains every scored pair.

The tree follows the website method and requires PhyML. A missing executable
is reported as an error; it is never silently replaced by a different tree
method. Use `--skip-tree` when a tree is not required.

## Catalogue terminology

H5Nx is used for the service and model descriptions because the H5 HA1
reference set includes H5N1, H5N2, H5N6 and H5N8. Historical file names such
as `standardSeq_H5N1.fasta` and `vaccine_H5N1.fasta` are retained for
reproducibility and compatibility with the original web backend.
