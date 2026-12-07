# H5Nx reference catalogue

## Active catalogue

The packaged H5Nx catalogue contains:

| Category | Records | Description |
|---|---:|---|
| Reference strains | 190 | All records available to the local service |
| Vaccine strains | 42 | Vaccine records included in the reference catalogue |

Subtype totals are 168 H5N1, 12 H5N6, 8 H5N8 and 2 H5N2 records.

Source records, name mappings and provenance information are retained for
scientific traceability.

## Packaged files

| File | Purpose |
|---|---|
| `reference_H5Nx.fasta` | 190 active 324-column reference sequences |
| `reference_metadata.csv` | Name, subtype, clade, vaccine status and provenance |
| `legacy_vaccine_aliases.csv` | Reference name and accession mappings |
| `reference_provenance.json` | Source counts, update policy and source checksums |
| `vaccine_H5N1.fasta` | Source sequences retained for catalogue traceability |

## Querying and rebuilding

```bash
predac-h5 references
predac-h5 references --details
predac-h5 references --details --subtype H5N8
predac-h5 references --details --clade 2.3.4.4b
predac-h5 vaccines
```

Rebuild the generated files from the curated table, curated FASTA, archived
vaccine FASTA and legacy clade map:

```bash
python scripts/build_reference_catalogue.py \
  --curated-metadata /path/to/HA1_aligned_unique_2.0_virus_names.csv \
  --curated-fasta /path/to/HA1_aligned_unique_2.0.fasta \
  --legacy-vaccine-fasta src/predac_h5/data/vaccine_H5N1.fasta \
  --legacy-clade-map /path/to/vaccine2abr_H5N1 \
  --output-dir src/predac_h5/data
```
