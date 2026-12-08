# H5Nx reference catalogue

## Vaccine references

The analysis provides 42 curated vaccine strains as references. Source records,
name mappings and provenance information are retained for scientific traceability.

## Packaged files

| File | Purpose |
|---|---|
| `reference_H5Nx.fasta` | Source 324-column reference sequences |
| `reference_metadata.csv` | Name, subtype, clade, vaccine status and provenance |
| `legacy_vaccine_aliases.csv` | Reference name and accession mappings |
| `reference_provenance.json` | Source counts, update policy and source checksums |
| `vaccine_H5N1.fasta` | Source sequences retained for catalogue traceability |

## Querying and rebuilding

```bash
predac-h5 vaccines
predac-h5 vaccines --details
predac-h5 vaccines --details --subtype H5N8
predac-h5 vaccines --details --clade 2.3.4.4b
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
