# PREDAC-H5 local

Local batch implementation of the PREDAC-H5 2.0 random forest model for H5N1
HA1 antigenic-variant prediction. It runs without PHP, Redis, Celery or MUSCLE.
PhyML is used for website-compatible phylogenetic tree output.

## Features

- Batch prediction for FASTA or CSV input.
- Comparison against the bundled catalogue of 38 H5N1 vaccine strains.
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
as the context reference. Use `--vaccines all` to include all 38 vaccine
strains in the pairwise analysis.

The batch limit is 2,000 query sequences. Tree construction and the pairwise
tables scale quadratically with the number of query sequences, so use
`--skip-tree` for large batches when the tree is not required. Tree generation
requires PhyML, which is included in the Conda environment. Use `--phyml PATH`
or `PREDAC_H5_PHYML` to select an existing executable.

Other commands:

```bash
predac-h5 vaccines
predac-h5 model-info
predac-h5 run --help
```

## Input

FASTA input may contain multiple HA1 sequences. By default, input gaps are
removed and each sequence is aligned to the bundled H5N1 template with a
BLOSUM62 global alignment before being mapped to the 320-column HA1 coordinate
system. Use `--prealigned` when the input is already valid in this coordinate
system and should be used without realignment.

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

The model is restricted to H5N1 HA1. Do not apply it to other influenza
subtypes without retraining and independent validation.

## Testing

```bash
pytest
predac-h5 run -i examples/example_queries.fasta -o /tmp/predac-h5-test --name smoke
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
