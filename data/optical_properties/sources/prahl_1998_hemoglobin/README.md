# Prahl / OMLC hemoglobin extinction

A secondary compilation of decadic molar extinction spectra for deoxygenated and oxygenated hemoglobin in water, supplied by Gratzer and Kollias and tabulated by Prahl.

This record carries forward the September 29, 2026 audit. Recovered package filenames and hashes were checked without extracting source files into the repository. See [metadata.toml](metadata.toml) for machine-readable fields and the [source policy](../README.md) for field semantics.

## References and acquisition

- **secondary_compilation**: Scott Prahl. Tabulated Molar Extinction Coefficient for Hemoglobin in Water. OMLC, March 4, 1998. [Canonical source](https://omlc.org/spectra/hemoglobin/summary.html). DOI: `unknown`. Publisher: OMLC. Distributor: OMLC.

## Recovered files and rights

The source files below are identified for local acquisition and verification; they are not included here. A hash identifies recovered bytes and provides no license grant.

### `prahl_hemoglobin_summary.html`

- Package member: `espectros_recuperados/originales/prahl_hemoglobin_summary.html`.
- Role: `recovered_source_file`; format: HTML.
- SHA-256: `c5b3a312f3c8e135bf69845ba11afa94d92db0a3f784d344d92afcf9dc290c66` (8312 bytes).
- Acquisition URL: [Source file](https://omlc.org/spectra/hemoglobin/summary.html).
- Acquisition date: unknown. Package-reported capture date: `2026-09-27`.
- `redistribution_status = "uncertain"`; `include_original_in_git = "uncertain"`; `publish_now = false`.
- License identifier, permission reference and file-specific rights holder: unknown. Extracted-data redistribution status: uncertain.

The recovered HTML carries copyright SAP, 1998. The audit found no explicit redistribution license for the HTML or permission to republish the complete compilation. Public access does not establish permission.

## Datasets, units and conditions

### `hb_molar_extinction`

- Material/tissue: Deoxygenated hemoglobin in water.
- Property: `molar_extinction_coefficient`; original units: `cm^-1 M^-1`.
- Recovered coverage: 250–1000 nm; records: 376.
- Locator: `HTML preformatted table: wavelength column and Hb column`.
- Data status: compiled, tabulated; digitized: `false`; derived: `false`.
- Conditions (partially_verified): Hemoglobin in water; temperature, pH and complete experimental protocol unknown.

### `hbo2_molar_extinction`

- Material/tissue: Oxygenated hemoglobin in water.
- Property: `molar_extinction_coefficient`; original units: `cm^-1 M^-1`.
- Recovered coverage: 250–1000 nm; records: 376.
- Locator: `HTML preformatted table: wavelength column and HbO2 column`.
- Data status: compiled, tabulated; digitized: `false`; derived: `false`.
- Conditions (partially_verified): Hemoglobin in water; temperature, pH and complete experimental protocol unknown.

## Source-specific caveats

- This is a compilation, not one experiment conducted by Prahl.
- Identity with the TXT used by the historical MATLAB workflow has not been established.
- Conversion to Napierian absorption must include ln(10). For the stated units, kappa [m^2 mol^-1] = 0.1 * ln(10) * epsilon [cm^-1 M^-1]. Unit conversion alone is insufficient.

## Unresolved verification

- No DOI identified for the OMLC page.
- Resolve file-specific and complete-spectrum redistribution permission.
- Identify underlying measurement protocols, temperature and pH.
- Establish whether this HTML matches the historical MATLAB input.

## Processing boundary

Preserve locally acquired source bytes. Extraction and documented unit conversions belong in future local `curated/` outputs; normalization, interpolation, extrapolation, fitting and model assumptions belong in future local `derived/` outputs. Record each transformation and its source. Extrapolation is forbidden by default and must be an explicit model decision. These directories and processing code are not created by this provenance layer.
