# Hale–Querry water absorption via OMLC

An OMLC absorption table based on the Hale–Querry compilation of water optical constants; the article and recovered TXT describe different representations.

This record carries forward the September 29, 2026 audit. Recovered package filenames and hashes were checked without extracting source files into the repository. See [metadata.toml](metadata.toml) for machine-readable fields and the [source policy](../README.md) for field semantics.

## References and acquisition

- **primary_publication_compilation**: G. M. Hale and M. R. Querry. Optical Constants of Water in the 200-nm to 200-μm Wavelength Region. Applied Optics 12(3), 555–563 (1973). [Canonical source](https://doi.org/10.1364/AO.12.000555). DOI: `10.1364/AO.12.000555`. Publisher: Optical Society of America (now Optica Publishing Group). Distributor: unknown.
- **secondary_tabulation**: OMLC water absorption data, hale73.txt, attributed to Hale and Querry (1973). [Canonical source](https://omlc.org/spectra/water/data/hale73.txt). DOI: `unknown`. Publisher: OMLC. Distributor: OMLC.

## Recovered files and rights

The source files below are identified for local acquisition and verification; they are not included here. A hash identifies recovered bytes and provides no license grant.

### `hale_querry_water_absorption.txt`

- Package member: `espectros_recuperados/originales/hale_querry_water_absorption.txt`.
- Role: `recovered_source_file`; format: text.
- SHA-256: `c636c60fc0f44c6630de1dd5b9291139837fd2ce3aeea943da07fcd06efdeb6b` (3505 bytes).
- Acquisition URL: [Source file](https://omlc.org/spectra/water/data/hale73.txt).
- Acquisition date: unknown. Package-reported capture date: `2026-09-27`.
- `redistribution_status = "uncertain"`; `include_original_in_git = "uncertain"`; `publish_now = false`.
- License identifier, permission reference and file-specific rights holder: unknown. Extracted-data redistribution status: uncertain.

The audit found no dataset-specific redistribution license in the TXT or OMLC data page. Article access or article licensing does not automatically cover the OMLC transformation.

## Datasets, units and conditions

### `water_absorption`

- Material/tissue: Water.
- Property: `absorption_coefficient`; original units: `cm^-1`.
- Recovered coverage: 200–200000 nm; records: 231.
- Locator: `Numeric wavelength and absorption columns in TXT`.
- Data status: compiled, tabulated_secondary; digitized: `unknown`; derived: `unknown`.
- Conditions (partially_verified): The publication compiles optical constants for water at 25 degrees Celsius, using review, smoothing and Kramers–Kronig analysis of earlier data.

## Source-specific caveats

- The publication reports dimensionless n and k; the recovered TXT reports mu_a in cm^-1.
- mu_a = 4*pi*k/lambda requires coherent units. The exact historical transformation producing OMLC rows remains unresolved.
- The full spectrum must not be classified as direct measurements made by Hale and Querry.
- A value tabulated at 810 nm in the TXT is not proof of tabulation at that wavelength in the original article.

## Unresolved verification

- Document the exact OMLC transformation and row provenance.
- Resolve redistribution permission for the TXT and extracted numerical table.

## Processing boundary

Preserve locally acquired source bytes. Extraction and documented unit conversions belong in future local `curated/` outputs; normalization, interpolation, extrapolation, fitting and model assumptions belong in future local `derived/` outputs. Record each transformation and its source. Extrapolation is forbidden by default and must be an explicit model decision. These directories and processing code are not created by this provenance layer.
