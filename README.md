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

Download and extract the repository. If necessary, rename the extracted
directory to `PREDAC-H5-local`, then enter it:

```bash
cd PREDAC-H5-local
```

### Conda

Create and activate the environment, then install the software:

```bash
conda env create -f environment.yml
conda activate predac-h5
python -m pip install -e .
```

The Conda environment includes PhyML for phylogenetic tree generation.

### Python virtual environment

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

For the virtual environment, install PhyML separately and make it available on
`PATH` to generate phylogenetic trees. Use `--phyml PATH` to specify its
executable, or use `--skip-tree` when a tree is not required.

### Verify the installation

With the selected environment active, check that the command is available:

```bash
predac-h5 --version
predac-h5 run --help
```

## Usage

### Main parameters

- `--input` (`-i`): Input FASTA, CSV or TSV file containing HA1 sequences.
- `--output-dir` (`-o`): Output directory. Default: `results`.
- `--name`: Name of the result folder. By default, the current date and time
  are used.
- `--vaccines`: Vaccine strains included as references in the pairwise
  analysis. Provide comma-separated names, or use `all` for all 42 strains.
  The default is `A/Vietnam/1203/2004,A/Vietnam/1194/2004`.
- `--skip-tree`: Skip phylogenetic tree generation.

Each query is compared with all 42 vaccine strains to identify its closest
vaccine. The `--vaccines` parameter selects which vaccine references are
included in the pairwise analysis.

### Examples

Run the example with the default vaccine references:

```bash
predac-h5 run --input examples/example_queries.fasta --output-dir results --name demo
```

Open `results/demo/report.html` to view the results.

Select vaccine references by name:

```bash
predac-h5 run --input examples/example_queries.fasta --name selected --vaccines "A/Hubei/1/2010,A/Anhui/1/2005"
```

Include all 42 vaccine strains in the pairwise analysis:

```bash
predac-h5 run --input examples/example_queries.fasta --name all-vaccines --vaccines all
```

List all 42 vaccine strain names:

```bash
predac-h5 vaccines
```

For all available parameters, run `predac-h5 run --help`.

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

The model is intended for HPAI H5Nx HA1 sequences, including sequences from
H5N1, H5N2, H5N6 and H5N8 viruses.

## Reference catalogue

The reference set contains 42 curated representative vaccine strains, with
subtype, clade and provenance information. See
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
