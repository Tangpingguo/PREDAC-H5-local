# Data and model notice

This package includes:

- the serialized PREDAC-H5 2.0 random forest classifier;
- 128 selected HA1 site features;
- a 190-record H5Nx reference catalogue containing 168 H5N1, 12 H5N6,
  8 H5N8 and 2 H5N2 records;
- 42 vaccine records in that active catalogue;
- the original 38-record H5N1 vaccine archive, preserved without modification;
- alignment templates derived from the reference set.

The code is released under the MIT License. Sequence records, labels and the
trained model retain their original scientific provenance. Users should cite
the PREDAC-H5 publication and the original sequence data providers when
redistributing or publishing results.

The model is used for HPAI H5Nx HA1 antigenic-variant prediction. Catalogue
and model descriptions use H5Nx because the service covers the H5 HA1
reference spectrum including H5N1, H5N2, H5N6 and H5N8.

## Catalogue update policy

Reference updates are additive. New curated records become the canonical
entries, while every previous record remains available through the archived
FASTA, legacy names, accessions and provenance tables. No old vaccine record
is deleted during an update. Sequence differences between a legacy entry and
its curated successor are recorded in `legacy_vaccine_aliases.csv`; the old
sequence remains unchanged in `vaccine_H5N1.fasta`.
