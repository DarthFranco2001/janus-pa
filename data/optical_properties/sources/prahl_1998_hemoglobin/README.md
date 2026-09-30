# Prahl / OMLC hemoglobin extinction

A secondary compilation of decadic molar extinction spectra for deoxygenated and oxygenated hemoglobin in water, supplied by Gratzer and Kollias and tabulated by Prahl.

[Machine-readable provenance](metadata.toml)

## Evidence and use

The recovered-file rights audit remains unchanged. The OMLC introductory conversion notes were checked for the reference molar mass and whole-blood concentration; this is distributor evidence, not a new primary experiment.

## Interpretation

- This is a compilation, not one experiment conducted by Prahl.
- Identity with the TXT used by the historical MATLAB workflow has not been established.
- Conversion to Napierian absorption must include ln(10). For the stated units, kappa [m^2 mol^-1] = 0.1 * ln(10) * epsilon [cm^-1 M^-1]. Unit conversion alone is insufficient.
- The checksum identifies the recovered HTML version used for curation. Missing historical MATLAB TXT identity does not block this explicitly identified dataset.

## Remaining limitations

- No DOI identified for the OMLC page.
- Resolve file-specific and complete-spectrum redistribution permission.
- Identify underlying measurement protocols, temperature and pH.
- Establish whether this HTML matches the historical MATLAB input.

## References

- [Scott Prahl. Tabulated Molar Extinction Coefficient for Hemoglobin in Water. OMLC, March 4, 1998.](https://omlc.org/spectra/hemoglobin/summary.html) DOI: `unknown`.

## Local files and acquisition

Exact SHA-256 identities, byte counts, shared storage paths and file-specific rights decisions are in [metadata.toml](metadata.toml).

- `hemoglobin_html`: `prahl_hemoglobin_summary.html`. [Distributor](https://omlc.org/spectra/hemoglobin/summary.html). Current publication flag: false.

## Dataset mapping

| Dataset ID | Source units | Records | Source locator |
| --- | --- | ---: | --- |
| hb_molar_extinction | cm^-1 M^-1 | 376 | HTML preformatted table: wavelength column and Hb column |
| hbo2_molar_extinction | cm^-1 M^-1 | 376 | HTML preformatted table: wavelength column and HbO2 column |

## Publication boundary

Originals, extracted tables and numerical model artifacts stay in ignored local layers. Authored provenance can be versioned. Scientific verification does not change the earlier rights decision; uncertain permission does not mean a proven prohibition.

## Supporting context

- OMLC uses reference Hb molar mass 64,500 g/mol and nominal 150 g Hb/L of whole blood. Adopting that concentration is a model choice; do not multiply an already whole-blood concentration by hematocrit again.
