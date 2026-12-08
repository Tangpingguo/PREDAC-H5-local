# Data and model notice

This package includes:

- the serialized PREDAC-H5 2.0 random forest classifier;
- 128 selected HA1 site features;
- 42 vaccine reference strains in a curated H5Nx sequence catalogue;
- alignment templates derived from the reference set.

The code is released under the MIT License. Sequence records, labels and the
trained model retain their original scientific provenance. Users should cite
the PREDAC-H5 publication and the original sequence data providers when
redistributing or publishing results.

The model is used for HPAI H5Nx HA1 antigenic-variant prediction. Catalogue
and model descriptions use H5Nx because the service covers the H5 HA1
reference spectrum including H5N1, H5N2, H5N6 and H5N8.

## Catalogue update policy

Reference updates are additive. The catalogue provides subtype, clade,
accession and provenance information; related source records and name mappings
are retained for scientific traceability.
