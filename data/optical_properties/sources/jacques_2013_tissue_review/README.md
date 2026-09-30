# Jacques tissue optical-property review tables

Full OMLC-distributed Tables 1–3; individual fits, source samples, aggregate statistics and composition retain separate schemas.

[Machine-readable provenance](metadata.toml)

## Evidence and use

- [distributor files](https://omlc.org/news/dec14/Jacques_PMB2013/index.html): Actual CSV and MAT link targets for Tables 1, 2 and 3; legend/readme inside MAT files.
- Specific primary subset: [peters_jacques_breast_scattering](../peters_jacques_breast_scattering/README.md).
- Composition view: [jacques_2013_tissue_composition](../../../tissue_composition/sources/jacques_2013_tissue_composition/README.md).

## Interpretation

- Each entry retains its own reference label; the compilation must not be attributed wholesale to Peters.
- Table-local indices are not cross-table tissue identifiers.
- Both published fit parameter sets are retained as alternatives; no fit is selected or evaluated.
- Rounded CSV coefficients are checked against full MAT precision with half-last-digit tolerance.
- Unavailable -1/na values become empty fields; genuine zeros remain zero.
- Predictions beyond each record's sample support are extrapolated, including 944 nm for the Peters breast subset.

## Remaining limitations

- The compilation does not identify the extraction method and conditions for every underlying primary record.
- Primary bibliography labels are preserved verbatim; ambiguous individual citations have not been expanded by guessing.
- Redistribution of the compilation and extracted tables has not been authorized in this update.

## References

- [S. L. Jacques. Optical properties of biological tissues: a review. Physics in Medicine & Biology 58, R37–R61 (2013).](https://omlc.org/news/dec14/Jacques_PMB2013/index.html) DOI: `10.1088/0031-9155/58/11/R37`.

## Local files and acquisition

Exact SHA-256 identities, byte counts, shared storage paths and file-specific rights decisions are in [metadata.toml](metadata.toml).

- `table1_csv`: `table1_JacquesPMB2013.csv`. [Distributor](https://omlc.org/news/dec14/Jacques_PMB2013/table1_JacquesPMB2013.csv). Current publication flag: false.
- `table1_mat`: `table1_JacquesPMB2013.mat`. [Distributor](https://omlc.org/news/dec14/Jacques_PMB2013/table1_JacquesPMB2013.mat). Current publication flag: false.
- `table2_csv`: `table2_JacquesPMB2013.csv`. [Distributor](https://omlc.org/news/dec14/Jacques_PMB2013/table2_JacquesPMB2013.csv). Current publication flag: false.
- `table2_mat`: `table2_JacquesPMB2013.mat`. [Distributor](https://omlc.org/news/dec14/Jacques_PMB2013/table2_JacquesPMB2013.mat). Current publication flag: false.
- `table3_csv`: `table3_JacquesPMB2013.csv`. [Distributor](https://omlc.org/news/dec14/Jacques_PMB2013/table3_JacquesPMB2013.csv). Current publication flag: false.
- `table3_mat`: `table3_JacquesPMB2013.mat`. [Distributor](https://omlc.org/news/dec14/Jacques_PMB2013/table3_JacquesPMB2013.mat). Current publication flag: false.
- `distributor_html`: `jacques_index.html`. [Distributor](https://omlc.org/news/dec14/Jacques_PMB2013/index.html). Current publication flag: false.

## Dataset mapping

| Dataset ID | Source units | Records | Source locator |
| --- | --- | ---: | --- |
| table1_published_scattering_fits | a and a_prime: cm^-1; b, f_ray and b_mie: dimensionless | 56 | Table 1; MAT arrays with source order preserved |
| table1_reduced_scattering_samples | cm^-1 | 942 | Table 1; MAT arrays with source order preserved |
| table2_parameter_statistics | amplitude mean/SD: cm^-1; other mean/SD: dimensionless; counts: integer | 35 | Table 2; MAT arrays with source order preserved |

## Publication boundary

Originals, extracted tables and numerical model artifacts stay in ignored local layers. Authored provenance can be versioned. Scientific verification does not change the earlier rights decision; uncertain permission does not mean a proven prohibition.

## Supporting context

- Both published scattering fits and full MAT precision remain preserved. Analytic fits are alternatives to historical PCHIP, not automatic corrections; evaluation outside source sample support is a model prediction/extrapolation. No default selected or fit evaluated in this update.
