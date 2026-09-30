# Dumani GC-AuNP photoacoustic spectrum

A private workbook containing a photoacoustic average and its normalized spectral shape, attributed to Diego Dumani and associated with the 2017 GC-AuNP publication.

This record carries forward the September 29, 2026 audit. Recovered package filenames and hashes were checked without extracting source files into the repository. See [metadata.toml](metadata.toml) for machine-readable fields and the [source policy](../README.md) for field semantics.

## References and acquisition

- **associated_publication**: Diego Dumani, In-Cheol Sun and Stanislav Emelianov. In vivo photoacoustic detection of lymph node metastasis using glycol-chitosan-coated gold nanoparticles. 2017 IEEE International Ultrasonics Symposium (IUS), 1–4. [Canonical source](https://ieeexplore.ieee.org/document/8092744/). DOI: `10.1109/ULTSYM.2017.8092744`. Publisher: IEEE. Distributor: unknown.

## Recovered files and rights

The source files below are identified for local acquisition and verification; they are not included here. A hash identifies recovered bytes and provides no license grant.

### `Spectra.xlsx`

- Package member: `espectros_recuperados/originales/Spectra.xlsx`.
- Role: `private_experimental_workbook`; format: XLSX.
- SHA-256: `7f2b71adf7cb83bb99b215e3a118cd8ae09eecf90e486854fbe311e97c35e1c7` (31598 bytes).
- Acquisition URL: unknown; the publication URL is not a download location for this recovered file.
- Acquisition date: unknown. Package-reported capture date: `unknown`.
- `redistribution_status = "uncertain"`; `include_original_in_git = "no"`; `publish_now = false`.
- License identifier, permission reference and file-specific rights holder: unknown. Extracted-data redistribution status: uncertain.

Spectra.xlsx is a private workbook with no documented publication authorization or license. Its internal author supports attribution but does not establish published-supplement status or permission. Keep the workbook and numerical subsets private pending verification.

## Datasets, units and conditions

### `gcau_pa_average`

- Material/tissue: Glycol-chitosan-coated gold nanoparticles (GC-AuNPs), attributed.
- Property: `photoacoustic_signal_average`; original units: `unknown`.
- Recovered coverage: 680–970 nm; records: 59.
- Locator: `Sheet1!H2:H60 for wavelength`.
- Data status: measured, averaged; digitized: `unknown`; derived: `true`.
- Conditions (unknown): Concentration, aggregation/internalization state, fluence, geometry and calibration of these rows are not established.

Values: `Sheet1!I2:I60`.

Column label indicates averaging; averaging protocol and raw acquisition are unknown.

### `gcau_pa_normalized`

- Material/tissue: Glycol-chitosan-coated gold nanoparticles (GC-AuNPs), attributed.
- Property: `normalized_photoacoustic_signal`; original units: `dimensionless`.
- Recovered coverage: 680–970 nm; records: 59.
- Locator: `Sheet1!H2:H60 for wavelength`.
- Data status: derived, normalized; digitized: `unknown`; derived: `true`.
- Conditions (unknown): Concentration, aggregation/internalization state, fluence, geometry and calibration of these rows are not established.

Values: `Sheet1!J2:J60`.

## Source-specific caveats

- PA Average has no stated unit. A normalized PA spectrum is not an absolute molar extinction spectrum.
- The internal workbook author does not prove that the file is an IEEE supplement or that these rows belong to a particular experiment in the publication.
- The historical effective scaling epsilon_GC_AuNP_eff(680 nm) = epsilon_Hb(680 nm) is a model transformation, not measured absolute nanoparticle extinction.
- An absorption-only nanoparticle contribution or unchanged tissue scattering would require an explicit model assumption; the workbook does not establish either.
- include_original_in_git = no is the current exclusion decision; redistribution_status = uncertain records unresolved permission rather than a proven legal prohibition.

## Unresolved verification

- Obtain authorization identifying the workbook version and whether the full workbook or only columns H–J may be shared.
- Verify provenance and connection to the published experiment.
- Establish signal units, averaging method, concentration, aggregation/internalization state, fluence, geometry and calibration.
- Do not infer absolute extinction or nanoparticle concentration without independent calibration.

## Processing boundary

Preserve locally acquired source bytes. Extraction and documented unit conversions belong in future local `curated/` outputs; normalization, interpolation, extrapolation, fitting and model assumptions belong in future local `derived/` outputs. Record each transformation and its source. Extrapolation is forbidden by default and must be an explicit model decision. These directories and processing code are not created by this provenance layer.
