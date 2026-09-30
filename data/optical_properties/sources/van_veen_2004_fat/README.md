# Van Veen mammalian-fat absorption

The original, unrounded OMLC spectrum for purified oil from pig lard, associated with the 2004 OSA meeting paper.

This record carries forward the September 29, 2026 audit. Recovered package filenames and hashes were checked without extracting source files into the repository. See [metadata.toml](metadata.toml) for machine-readable fields and the [source policy](../README.md) for field semantics.

## References and acquisition

- **experimental_publication**: R. L. P. van Veen, H. J. C. M. Sterenborg, A. Pifferi, A. Torricelli and R. Cubeddu. Determination of VIS-NIR absorption coefficients of mammalian fat, with time- and spatially resolved diffuse reflectance and transmission spectroscopy. Biomedical Topical Meeting, OSA Technical Digest, SF4 (2004). [Canonical source](https://doi.org/10.1364/BIO.2004.SF4). DOI: `10.1364/BIO.2004.SF4`. Publisher: Optical Society of America (now Optica Publishing Group). Distributor: unknown.
- **dataset_distribution**: OMLC mammalian fat absorption: methods and original data download. [Canonical source](https://omlc.org/spectra/fat/). DOI: `unknown`. Publisher: OMLC. Distributor: OMLC.

## Recovered files and rights

The source files below are identified for local acquisition and verification; they are not included here. A hash identifies recovered bytes and provides no license grant.

### `van_veen_fat_absorption_original.txt`

- Package member: `espectros_recuperados/originales/van_veen_fat_absorption_original.txt`.
- Role: `recovered_source_file`; format: text.
- SHA-256: `e0e03afb074b0b845466cccc8f23e04c789b8a70cff5b3cb9c51217fd33f23ce` (20507 bytes).
- Acquisition URL: [Source file](https://omlc.org/spectra/fat/fat.orig.txt).
- Acquisition date: unknown. Package-reported capture date: `2026-09-27`.
- `redistribution_status = "uncertain"`; `include_original_in_git = "uncertain"`; `publish_now = false`.
- License identifier, permission reference and file-specific rights holder: unknown. Extracted-data redistribution status: uncertain.

No explicit TXT redistribution license was located. OSA copyright on the proceedings paper does not determine who can authorize redistribution of this separate TXT.

## Datasets, units and conditions

### `fat_absorption`

- Material/tissue: Purified oil from pig lard.
- Property: `absorption_coefficient`; original units: `m^-1`.
- Recovered coverage: 428.905–1097.92 nm; records: 1023.
- Locator: `Numeric wavelength and absorption columns in TXT`.
- Data status: measured, processed; digitized: `false`; derived: `true`.
- Conditions (partially_verified): Purified mammalian fat; transmission at 37, 60 and 80 degrees Celsius and reflectance measurements are described. Scattering correction is included in the presented spectrum.

Measured spectrum processed with scattering correction; exact temperature or combination represented by recovered rows is unknown.

## Source-specific caveats

- This is fat.orig.txt, not the rounded whole-nanometer OMLC variant.
- The material is not directly measured human breast adipose tissue; assigning it to that tissue is a model assumption.
- Do not treat all 1023 rows as belonging to a single verified temperature.

## Unresolved verification

- Verify the temperature or measurement combination represented by the recovered spectrum.
- Resolve TXT rights separately from proceedings-paper rights and numerical-spectrum rights.

## Processing boundary

Preserve locally acquired source bytes. Extraction and documented unit conversions belong in future local `curated/` outputs; normalization, interpolation, extrapolation, fitting and model assumptions belong in future local `derived/` outputs. Record each transformation and its source. Extrapolation is forbidden by default and must be an explicit model decision. These directories and processing code are not created by this provenance layer.
