# H5Nx reference catalogue

## Active catalogue

The packaged catalogue is formed by an additive merge:

| Source | Records | Description |
|---|---:|---|
| Curated 2.0 table | 187 | Current canonical H5N1/H5N2/H5N6/H5N8 records |
| Legacy-only vaccine records | 3 | Old vaccines absent from the curated table |
| Active total | 190 | All records available to the local service |
| Active vaccine records | 42 | 39 curated vaccines plus 3 legacy-only vaccines |

Subtype totals are 168 H5N1, 12 H5N6, 8 H5N8 and 2 H5N2 records.

## Preservation policy

The update never deletes the previous vaccine library. The original 38 records
remain byte-for-byte unchanged in `vaccine_H5N1.fasta`. Thirty-five of those
records map to canonical records in the curated 2.0 table. Their old names and
accessions remain valid selectors. The remaining three records are retained as
active legacy entries.

When a legacy and curated sequence differ, the curated sequence is used as the
current canonical sequence. The original sequence remains in the archived
FASTA, and the difference is recorded in `legacy_vaccine_aliases.csv`.

## Packaged files

| File | Purpose |
|---|---|
| `reference_H5Nx.fasta` | 190 active 324-column reference sequences |
| `reference_metadata.csv` | Name, subtype, clade, vaccine status and provenance |
| `legacy_vaccine_aliases.csv` | Old-to-current name mapping for all 38 archived vaccines |
| `reference_provenance.json` | Source counts, policy and legacy FASTA checksum |
| `vaccine_H5N1.fasta` | Unmodified archival copy of the original 38 sequences |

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
