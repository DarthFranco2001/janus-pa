# Peters breast scattering via Jacques / OMLC

Two three-point breast reduced-scattering entries attributed to Peters (1990) in the Jacques (2013) compilation distributed by OMLC. Both entries share one recovered MAT file.

This record carries forward the September 29, 2026 audit. Recovered package filenames and hashes were checked without extracting source files into the repository. See [metadata.toml](metadata.toml) for machine-readable fields and the [source policy](../README.md) for field semantics.

## References and acquisition

- **primary_experiment**: V. G. Peters, D. R. Wyman, M. S. Patterson and G. L. Frank. Optical properties of normal and diseased human breast tissues in the visible and near infrared. Physics in Medicine & Biology 35(9), 1317–1334 (1990). [Canonical source](https://doi.org/10.1088/0031-9155/35/9/010). DOI: `10.1088/0031-9155/35/9/010`. Publisher: IOP Publishing. Distributor: unknown.
- **secondary_compilation**: S. L. Jacques. Optical properties of biological tissues: a review. Physics in Medicine & Biology 58, R37–R61 (2013). [Canonical source](https://omlc.org/news/dec14/Jacques_PMB2013/index.html). DOI: `10.1088/0031-9155/58/11/R37`. Publisher: IOP Publishing. Distributor: OMLC.

## Recovered files and rights

The source files below are identified for local acquisition and verification; they are not included here. A hash identifies recovered bytes and provides no license grant.

### `table1_JacquesPMB2013.mat`

- Package member: `espectros_recuperados/originales/table1_JacquesPMB2013.mat`.
- Role: `recovered_source_file`; format: MATLAB MAT.
- SHA-256: `ea8c8d6af30c8652a374cc7d37c83433ec4d713a350abfd1ff0a7f9f434a4fdb` (15810 bytes).
- Acquisition URL: [Source file](https://omlc.org/news/dec14/Jacques_PMB2013/table1_JacquesPMB2013.mat).
- Acquisition date: unknown. Package-reported capture date: `unknown`.
- `redistribution_status = "uncertain"`; `include_original_in_git = "uncertain"`; `publish_now = false`.
- License identifier, permission reference and file-specific rights holder: unknown. Extracted-data redistribution status: uncertain.

No explicit MAT redistribution license was located. The complete compilation includes many other sources. Rights for six selected numerical facts require a separate assessment from redistribution of the full MAT.

## Datasets, units and conditions

### `breast_adipose_reduced_scattering`

- Material/tissue: adipose breast.
- Property: `reduced_scattering_coefficient`; original units: `cm^-1`.
- Recovered coverage: 540–900 nm; records: 3.
- Locator: `tissue(52).nm; tissue(52).musp (MATLAB one-based indexing)`.
- Data status: compiled, tabulated_secondary; digitized: `unknown`; derived: `unknown`.
- Conditions (partially_verified): Ex vivo human breast tissue. Peters describes thin sections for attenuation, 1 mm specimens for reflectance/transmittance and Monte Carlo inversion. Exact specimen conditions corresponding to these compilation entries remain unresolved.

### `breast_carcinoma_reduced_scattering`

- Material/tissue: carcinoma breast.
- Property: `reduced_scattering_coefficient`; original units: `cm^-1`.
- Recovered coverage: 540–900 nm; records: 3.
- Locator: `tissue(50).nm; tissue(50).musp (MATLAB one-based indexing)`.
- Data status: compiled, tabulated_secondary; digitized: `unknown`; derived: `unknown`.
- Conditions (partially_verified): Ex vivo human breast tissue. Peters describes thin sections for attenuation, 1 mm specimens for reflectance/transmittance and Monte Carlo inversion. Exact specimen conditions corresponding to these compilation entries remain unresolved.

## Source-specific caveats

- The MAT identifies Peters et al 1990 as the reference for both selected entries. They must not be attributed to Ghosh.
- Jacques combines tabulated and digitized sources without identifying the method for these individual entries; digitized remains unknown.
- The recovered support is 540–900 nm, despite the broader range of the Peters study. Evaluation at 944 nm extrapolates the three recovered points.
- The abafm fields contain fitted model parameters and are not additional measured spectral samples.
- mu_s = mu_s_prime / (1 - g) is a model derivation using separately sourced anisotropy. Preserve the Peters/Jacques and Ghosh provenance independently.

## Unresolved verification

- Identify the exact primary table or figure and extraction method for all six selected points.
- Verify specimen conditions for the selected entries.
- Resolve MAT redistribution permission and separately assess the selected numerical subset.

## Processing boundary

Preserve locally acquired source bytes. Extraction and documented unit conversions belong in future local `curated/` outputs; normalization, interpolation, extrapolation, fitting and model assumptions belong in future local `derived/` outputs. Record each transformation and its source. Extrapolation is forbidden by default and must be an explicit model decision. These directories and processing code are not created by this provenance layer.
