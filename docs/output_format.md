# Output columns

## `tables/closest_vaccine.csv`

| Column | Meaning |
|---|---|
| `query` | Input sequence name |
| `closest_vaccine` | Vaccine strain with the lowest predicted variant probability |
| `relationship` | `Variant` or `Similar` |
| `probability` | Random forest probability of an antigenic variant |
| `odds_ratio` | `p / (1 - p)` |
| `amino_acid_differences` | Non-gap amino acid substitutions |
| `substitutions` | Substitutions formatted as `reference_position_query` |

The closest vaccine is selected from the 42 active vaccine records.

## `tables/all_query_vaccine_scores.csv`

Contains every query-vaccine pair, including probability, odds ratio,
relationship, amino acid difference and substitution list.

## `tables/antigenic_pairs.csv`

Contains pairwise predictions among queries and selected context references.
References may come from the full 190-record H5Nx catalogue through
`--references`.

## `tables/reference_summary.csv`

Summarizes the number and fraction of queries predicted as variants against
each context reference strain.

## Figures

- `network.png`: query-reference relationship graph.
- `closest_vaccine.png`: odds ratio for the closest vaccine of each query.
- `reference_fraction.png`: percentage of variant predictions per reference.
- `tree.png`: PhyML maximum-likelihood tree.

The PNG files are 240 dpi; matching SVG files are included for editing.

## Interactive report

`report.html` mirrors the five result tabs used by the PREDAV-H5 website for
HPAI H5Nx:
antigenic network, variants against reference strains, pairwise relationships,
closest vaccine strains, and phylogenetic tree. Required JavaScript and CSS
are copied to `assets/`, so the report works offline.

The website-compatible network uses `data/network.graphml`, which contains
only predicted Similar edges. Complete scores are available in
`data/all_relationships.graphml`.
