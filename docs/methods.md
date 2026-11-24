# Methods

## Model

The bundled classifier is the PREDAC-H5 2.0 random forest model. It uses 128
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

The model expects sequences in the H5N1 HA1 coordinate system. Bundled vaccine
sequences are already aligned to 320 amino acid columns. By default, query
gaps are removed and each sequence is globally aligned to a bundled H5N1
template using BLOSUM62, then projected onto the 320 template columns. This
reproduces the coordinate handling of the web backend for the supplied test
set. With `--prealigned`, a 320-column input is used without realignment.

This is a local alignment implementation, not a recreation of the PHP and
MUSCLE service. Predictions from pre-aligned sequences are directly comparable
to the web service.

## Closest vaccine

Every query is compared with all 38 bundled vaccine strains. Candidates are
ordered by:

1. variant probability, ascending;
2. amino acid difference, ascending;
3. vaccine name, ascending.

The first candidate is reported as the closest vaccine.

## Tree and network

The network figure shows query-reference pairs, with `Similar` and `Variant`
edges distinguished by colour. The GraphML file retains all query-context
pairs. The tree is a neighbor-joining tree calculated from pairwise p-distances
over aligned, standard amino acid positions. It is a compact local
visualization and is not a maximum-likelihood tree.
