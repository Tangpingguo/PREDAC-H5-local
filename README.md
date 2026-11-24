# PREDAC-H5 local

Local batch implementation of the PREDAC-H5 2.0 random forest model for H5N1
HA1 antigenic-variant prediction. It runs without PHP, Redis, Celery, MUSCLE or
PhyML.

## Features

- Batch prediction for FASTA or CSV input.
- Comparison against the bundled catalogue of 38 H5N1 vaccine strains.
- Closest vaccine, predicted probability, odds ratio, relationship and amino
  acid substitutions for every query.
- Pairwise relationship tables, GraphML network, neighbor-joining tree and
  publication-ready PNG/SVG figures.
- Self-contained HTML report and CSV tables in a single result directory.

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
`--skip-tree` for large batches when the tree is not required.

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
result format. The tree is a neighbor-joining tree calculated from HA1
p-distances; it is not a PhyML maximum-likelihood tree.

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

## Citation

If you use the model or bundled reference sequences, cite the PREDAC-H5
publication and record the software version used for the analysis. See
`CITATION.cff` and `DATA_NOTICE.md`.
