# PREDAC-H5 local

Local batch implementation of the PREDAC-H5 2.0 random forest model for HPAI
H5Nx HA1 antigenic-variant prediction. The model supports the H5 HA1 spectrum
represented by the H5N1, H5N2, H5N6 and H5N8 reference catalogue. It runs
without PHP, Redis, Celery or MUSCLE. PhyML is used for website-compatible
phylogenetic tree output.

## Features

- Batch prediction for FASTA or CSV input.
- Comparison against 42 vaccine strains in a 190-record H5Nx reference
  catalogue.
- H5N1, H5N2, H5N6 and H5N8 subtype and clade metadata for catalogue search.
- Additive catalogue provenance: the original 38-strain vaccine archive is
  preserved and legacy names remain accepted.
- Closest vaccine, predicted probability, odds ratio, relationship and amino
  acid substitutions for every query.
- A website-compatible interactive result page with Cytoscape network,
  ECharts variant chart, paginated colored tables and phyd3 tree.
- Pairwise relationship tables, GraphML networks, PhyML tree and
  publication-ready PNG/SVG figures.

## Installation

Python 3.11 is recommended because the serialized model was created with
scikit-learn 1.3.0.

### Conda

```bash
conda env create -f environment.yml
conda activate predac-h5
pip install -e .
```

### Virtual environment

```bash
python3.11 -m venv .venv
source .venv/bin/activate
pip install -e ".[test]"
```

On Windows PowerShell:

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -e ".[test]"
```

## Usage

```bash
predac-h5 run \
  --input examples/example_queries.fasta \
  --output-dir results \
  --name demo \
  --vaccines "A/Vietnam/1203/2004,A/Vietnam/1194/2004"
```

Open `results/demo/report.html`.

Without `--vaccines`, the closest vaccine identified for each query is used
as the context reference. Use `--vaccines all` to include all 42 vaccine
strains in the pairwise analysis.

The full 190-record catalogue can be used for network, pairwise and tree
analysis with `--references all` or a comma-separated list. Explicit
`--references` selections take precedence over `--vaccines` when both are
supplied.

The batch limit is 2,000 query sequences. Tree construction and the pairwise
tables scale quadratically with the number of query sequences, so use
`--skip-tree` for large batches when the tree is not required. Tree generation
requires PhyML, which is included in the Conda environment. Use `--phyml PATH`
or `PREDAC_H5_PHYML` to select an existing executable.

Other commands:

```bash
predac-h5 vaccines
predac-h5 references
predac-h5 references --details --subtype H5N8
predac-h5 references --details --clade 2.3.4.4b
predac-h5 model-info
predac-h5 run --help
```

## Input

FASTA input may contain multiple H5Nx HA1 sequences. By default, input gaps
are removed and each sequence is aligned to the packaged HA1 template with a
BLOSUM62 global alignment before being mapped to the 320-column query
coordinate system. The model consumes 324 columns internally; the final four
query columns are gap-padded after alignment. Bundled references retain their
native 324-column alignment. Use `--prealigned` when the query is already
valid in the 320-column coordinate system and should be used without
realignment.

CSV and TSV input require `name` and `sequence` columns. The aliases `id`,
`sequence_id`, `seq`, and `ha1` are also accepted.

## Output

Each run is written to `results/<run-name>/`:

```text
report.html
assets/
  cytoscape.min.js
  echarts.min.js
  phyd3.min.js
tables/
  closest_vaccine.csv
  top_vaccine_candidates.csv
  all_query_vaccine_scores.csv
  antigenic_pairs.csv
  reference_summary.csv
figures/
  network.png / .svg
  closest_vaccine.png / .svg
  reference_fraction.png / .svg
  tree.png / .svg
data/
  aligned_sequences.fasta
  network.graphml
  all_relationships.graphml
  tree.nwk
  run_summary.json
legacy/
  antigenicGenetic
  targetMostSimilarVaccine
  variant2refer
  variantRatio2refer
  network.graphml
  tree.nwk
```

The `legacy` files use tab-separated fields compatible with the historical web
result format. `network.graphml` contains only the Similar edges displayed by
the website, while `all_relationships.graphml` retains every scored pair. The
Conda environment includes PhyML for website-compatible tree generation.

## Interpretation

The random forest outputs `P(Variant)`. The displayed odds ratio is
`p / (1 - p)`, so 1.0 is the classification boundary. An odds ratio below 1
indicates a similar pair, and a value at or above 1 indicates a predicted
antigenic variant.

The model is intended for HPAI H5Nx HA1 sequences. The catalogue includes
H5N1, H5N2, H5N6 and H5N8 records so that users can compare against the full
H5 HA1 reference panel maintained by PREDAC-H5.

## Reference catalogue maintenance

The active catalogue is append-only with respect to previous releases. The
original 38 vaccine sequences remain in `vaccine_H5N1.fasta`; the active
merged catalogue contains canonical curatorial records plus the three legacy
vaccine records that have no equivalent in the newer table. Legacy names,
accessions and sequence relationships are recorded in
`legacy_vaccine_aliases.csv` and `reference_provenance.json`.

See `docs/reference_catalogue.md` for counts, file schemas and the rebuild
command.

## Testing

```bash
pytest
predac-h5 run -i examples/example_queries.fasta -o tmp/predac-h5-test --name smoke
```

To use an existing PhyML executable outside Conda:

```bash
export PREDAC_H5_PHYML=/path/to/phyml
predac-h5 run -i examples/example_queries.fasta -o results --name demo
```

## Citation

If you use the model or bundled reference sequences, cite the PREDAC-H5
publication and record the software version used for the analysis. See
`CITATION.cff` and `DATA_NOTICE.md`.
