# Friebel blood scattering and anisotropy

Two recovered figure digitizations attributed to the Friebel human-blood study; these are not official publisher tables.

This record carries forward the September 29, 2026 audit. Recovered package filenames and hashes were checked without extracting source files into the repository. See [metadata.toml](metadata.toml) for machine-readable fields and the [source policy](../README.md) for field semantics.

## References and acquisition

- **experimental_publication**: M. Friebel, A. Roggan, G. Müller and M. Meinke. Determination of optical properties of human blood in the spectral range 250 to 1100 nm using Monte Carlo simulations with hematocrit-dependent effective scattering phase functions. Journal of Biomedical Optics 11(3), 034021 (2006). [Canonical source](https://doi.org/10.1117/1.2203659). DOI: `10.1117/1.2203659`. Publisher: SPIE. Distributor: unknown.

## Recovered files and rights

The source files below are identified for local acquisition and verification; they are not included here. A hash identifies recovered bytes and provides no license grant.

### `blood_scattering_spectra.csv`

- Package member: `espectros_recuperados/originales/blood_scattering_spectra.csv`.
- Role: `recovered_source_file`; format: CSV.
- SHA-256: `c99efd3d9f9bed528608b0bd468c49107edd877a5bd88baeda9545cf6954eb3c` (1220 bytes).
- Acquisition URL: unknown; the publication URL is not a download location for this recovered file.
- Acquisition date: unknown. Package-reported capture date: `unknown`.
- `redistribution_status = "uncertain"`; `include_original_in_git = "uncertain"`; `publish_now = false`.
- License identifier, permission reference and file-specific rights holder: unknown. Extracted-data redistribution status: uncertain.

The recovered CSV has no identified license or digitizer. Article-specific reuse terms, figure/curve identity and extraction authorship are unresolved. General SPIE policy does not establish CC BY for this 2006 article.

### `blood_anisotropy_spectra.csv`

- Package member: `espectros_recuperados/originales/blood_anisotropy_spectra.csv`.
- Role: `recovered_source_file`; format: CSV.
- SHA-256: `83b5b20241991c1af9a0544ad53f2551d8202e7c68a18f9e176d7a5d8992503b` (2209 bytes).
- Acquisition URL: unknown; the publication URL is not a download location for this recovered file.
- Acquisition date: unknown. Package-reported capture date: `unknown`.
- `redistribution_status = "uncertain"`; `include_original_in_git = "uncertain"`; `publish_now = false`.
- License identifier, permission reference and file-specific rights holder: unknown. Extracted-data redistribution status: uncertain.

The recovered CSV has no identified license or digitizer. Article-specific reuse terms, figure/curve identity and extraction authorship are unresolved. General SPIE policy does not establish CC BY for this 2006 article.

## Datasets, units and conditions

### `blood_scattering`

- Material/tissue: Human blood.
- Property: `scattering_coefficient`; original units: `unknown`.
- Recovered coverage: 263.282–1090.212 nm; records: 33.
- Locator: `Two-column CSV with semicolon delimiter and comma decimal separator`.
- Data status: digitized; digitized: `reported`; derived: `unknown`.
- Conditions (partially_verified): The article abstract reports flowing human blood at hematocrits 0.84% and 42.1%, integrating-sphere measurements and Monte Carlo inversion. It describes an effective Reynolds–McCormick phase function with alpha = 1.7 for 42.1%. Assignment of these CSV curves to 42.1% comes from historical files and is not verified against the figure.

### `blood_anisotropy`

- Material/tissue: Human blood.
- Property: `anisotropy_factor`; original units: `dimensionless`.
- Recovered coverage: 263.232–1083.828 nm; records: 58.
- Locator: `Two-column CSV with semicolon delimiter and comma decimal separator`.
- Data status: digitized; digitized: `reported`; derived: `unknown`.
- Conditions (partially_verified): The article abstract reports flowing human blood at hematocrits 0.84% and 42.1%, integrating-sphere measurements and Monte Carlo inversion. It describes an effective Reynolds–McCormick phase function with alpha = 1.7 for 42.1%. Assignment of these CSV curves to 42.1% comes from historical files and is not verified against the figure.

## Source-specific caveats

- The article range is 250–1100 nm; each recovered digitization has its own narrower support.
- Scattering is interpreted as mm^-1 by the historical model; the original figure axis still needs verification. The metadata keeps original_units unknown and records mm^-1 separately.
- Preserve all 58 anisotropy rows, including the repeated wavelength near 422.0301 nm. Averaging duplicate values is a later transformation, not a correction to the original.
- Historical parser details: semicolon delimiter, comma decimal separator; the misspelling blood_scaterring_spectra.csv is a historical alias only.
- The audit could not inspect the SPIE full text; abstract-level conditions do not establish the exact digitized curves.

## Unresolved verification

- Identify exact figures and curves and confirm the 42.1% hematocrit attribution.
- Verify scattering units against the original figure axis.
- Identify digitizer, extraction date, uncertainty and CSV distributor.
- Verify temperature, oxygenation and sample preparation for the selected curves.
- Verify article-specific licensing and separate rights for the CSV digitizations and extracted numbers.

## Processing boundary

Preserve locally acquired source bytes. Extraction and documented unit conversions belong in future local `curated/` outputs; normalization, interpolation, extrapolation, fitting and model assumptions belong in future local `derived/` outputs. Record each transformation and its source. Extrapolation is forbidden by default and must be an explicit model decision. These directories and processing code are not created by this provenance layer.
