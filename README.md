# PREDAC-H5 local

PREDAC-H5 local is a batch analysis tool for predicting antigenic variation
among H5Nx influenza viruses based on their HA1 protein sequences. It supports
sequences from H5N1, H5N2, H5N6 and H5N8 viruses and uses the PREDAC-H5 2.0
random forest model to predict pairwise antigenic relationships among input
sequences and selected reference strains, classifying each pair as
antigenically similar or an antigenic variant.

## Features

- Batch prediction for FASTA or CSV input.
- Comparison against 42 curated representative vaccine strains.
- H5N1, H5N2, H5N6 and H5N8 subtype, clade and provenance information.
- Closest vaccine, predicted probability, odds ratio, relationship and amino
  acid substitutions for every query.
- An interactive result page with antigenic networks, variant charts,
  paginated pairwise relationship tables and phylogenetic trees, plus GraphML
  network files and publication-ready PNG/SVG figures.

## Installation

Install Git first. Open a terminal in the directory where you want to keep
the software, then download the repository and enter its directory:

```bash
git clone https://github.com/Tangpingguo/PREDAC-H5-local.git
cd PREDAC-H5-local
```

If the repository is private, authenticate with a GitHub account that has
access when prompted. Run the following commands from the `PREDAC-H5-local`
directory. Choose **one** of the installation methods below.

Python 3.11 is recommended. The installation specifies scikit-learn 1.3.0 to
match the version used to create the serialized model.

### Option 1: Conda

With Conda installed, create and activate the environment, then install the
software:

```bash
conda env create -f environment.yml
conda activate predac-h5
python -m pip install -e .
```

The Conda environment includes PhyML for phylogenetic tree generation.

### Option 2: Python virtual environment

With Python 3.11 installed, create and activate a virtual environment, then
install the software. On Linux or macOS:

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
```

On Windows PowerShell:

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -e .
```

For this option, install PhyML separately and make it available on `PATH` to
generate phylogenetic trees. Use `--phyml PATH` to specify its executable, or
use `--skip-tree` when a tree is not required.

### Verify the installation

With the selected environment active, check that the command is available:

```bash
predac-h5 --version
predac-h5 run --help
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

The full reference catalogue can be used for network, pairwise and tree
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
```

`network.graphml` contains only the Similar edges displayed by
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

## Reference catalogue

The H5Nx reference catalogue includes 42 curated representative vaccine
strains and additional reference strains, covering H5N1, H5N2, H5N6 and H5N8.
The catalogue includes subtype, clade and provenance information. See
`docs/reference_catalogue.md` for file schemas and the rebuild command.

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
