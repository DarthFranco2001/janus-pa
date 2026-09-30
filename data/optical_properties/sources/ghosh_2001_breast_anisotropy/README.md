# Ghosh breast-tissue anisotropy

Two scalar anisotropy estimates for normal and malignant human breast tissue, transcribed into historical project code. No publisher-supplied Ghosh data file was recovered.

This record carries forward the September 29, 2026 audit. Recovered package filenames and hashes were checked without extracting source files into the repository. See [metadata.toml](metadata.toml) for machine-readable fields and the [source policy](../README.md) for field semantics.

## References and acquisition

- **primary_experiment**: N. Ghosh, S. K. Mohanty, S. K. Majumder and P. K. Gupta. Measurement of optical transport properties of normal and malignant human breast tissue. Applied Optics 40(1), 176–184 (2001). [Canonical source](https://opg.optica.org/ao/abstract.cfm?uri=ao-40-1-176). DOI: `10.1364/AO.40.000176`. Publisher: Optical Society of America (now Optica Publishing Group). Distributor: unknown.

## Recovered files and rights

The source files below are identified for local acquisition and verification; they are not included here. A hash identifies recovered bytes and provides no license grant.

### `ghosh.py`

- Package member: `espectros_recuperados/originales/ghosh.py`.
- Role: `project_code_transcription`; format: Python.
- SHA-256: `d3438fb81faf0c0267595eeaeba0f0bcd485b0f27219b3240c041522489936dc` (861 bytes).
- Acquisition URL: unknown; the publication URL is not a download location for this recovered file.
- Acquisition date: unknown. Package-reported capture date: `unknown`.
- `redistribution_status = "uncertain"`; `include_original_in_git = "uncertain"`; `publish_now = false`.
- License identifier, permission reference and file-specific rights holder: unknown. Extracted-data redistribution status: uncertain.

This recovered file is project code with transcribed scalar estimates, not a Ghosh publisher original. Its authorship and applicable repository license require separate review. The article shows copyright 2001 OSA with no open license found by the audit; that does not determine the code license.

## Datasets, units and conditions

### `normal_breast_anisotropy`

- Material/tissue: Normal human breast tissue.
- Property: `anisotropy_factor`; original units: `dimensionless`.
- Recovered coverage: unknown; no verified spectral interval; records: 1.
- Locator: `ghosh.py scalar transcription; source publication Table 1, Henyey–Greenstein estimate`.
- Data status: measured, fitted, transcribed; digitized: `false`; derived: `true`.
- Conditions (partially_verified): Human breast tissue; Table 1 Henyey–Greenstein fit to angular measurements between 10 and 165 degrees. Exact goniometry wavelength remains unverified.

Source estimate obtained by a phase-function fit; wavelength independence and phantom tissue mapping are additional model assumptions.

### `malignant_breast_anisotropy`

- Material/tissue: Malignant human breast tissue.
- Property: `anisotropy_factor`; original units: `dimensionless`.
- Recovered coverage: unknown; no verified spectral interval; records: 1.
- Locator: `ghosh.py scalar transcription; source publication Table 1, Henyey–Greenstein estimate`.
- Data status: measured, fitted, transcribed; digitized: `false`; derived: `true`.
- Conditions (partially_verified): Human breast tissue; Table 1 Henyey–Greenstein fit to angular measurements between 10 and 165 degrees. Exact goniometry wavelength remains unverified.

Source estimate obtained by a phase-function fit; wavelength independence and phantom tissue mapping are additional model assumptions.

## Source-specific caveats

- The audit verified Table 1 estimates of 0.88 ± 0.01 and 0.96 ± 0.01. The uncertainty type is not established here.
- Mapping normal breast tissue to an adipose background and malignant tissue to carcinoma is a model adaptation, not a source-label equivalence.
- Using these scalars unchanged at 810 and 944 nm is a model assumption. Do not describe them as direct measurements at those wavelengths.
- Table 2 contains separate reduced-scattering data over 450–650 nm in mm^-1; those are not the 540/700/900 nm Peters/Jacques entries. Table 2 coverage does not establish the Table 1 goniometry wavelength.
- The recovered package calls ghosh.py an original, but its scientific role is project transcription, not a third-party original dataset.

## Unresolved verification

- Verify the goniometry wavelength in the primary full text.
- Verify the reported uncertainty definition and detailed sample conditions.
- Review authorship and licensing of ghosh.py independently of article rights.
- Resolve permission or documented basis for any future article/table redistribution.

## Processing boundary

Preserve locally acquired source bytes. Extraction and documented unit conversions belong in future local `curated/` outputs; normalization, interpolation, extrapolation, fitting and model assumptions belong in future local `derived/` outputs. Record each transformation and its source. Extrapolation is forbidden by default and must be an explicit model decision. These directories and processing code are not created by this provenance layer.
