# Friebel blood scattering and anisotropy

Two recovered figure digitizations attributed to the Friebel human-blood study; these are not official publisher tables.

[Machine-readable provenance](metadata.toml)

## Evidence and use

- [primary publication text](https://doi.org/10.1117/1.2203659): Section 2.1; Section 3.4 p.034021-7; Figure 6 caption p.034021-8.
- The supplied user account supports historical attribution or digitization authorship. Its local path and checksum are recorded separately from publication evidence.

## Interpretation

- The article range is 250–1100 nm; each recovered digitization has its own narrower support.
- Preserve all 58 anisotropy rows, including the repeated wavelength near 422.0301 nm. Averaging duplicate values is a later transformation, not a correction to the original.
- Historical parser details: semicolon delimiter, comma decimal separator; the misspelling blood_scaterring_spectra.csv is a historical alias only.
- The user manually digitized blood scattering and anisotropy from Figure 6. Scattering source units are confirmed as mm^-1; convert to canonical m^-1 with factor 1000.
- Exact CSV-to-curve identity remains unresolved. Do not assign an iMCS, measured or comparison-curve label without quantitative confirmation.
- Section 3.4 says measured g in the 600–1100 nm interval does not exceed 0.97, whereas all 17 recovered rows in that interval exceed it. Preserve those rows and flag attribution for review; do not silently identify them as the measured curve.

Verified publication conditions: Hct 42.1%, oxygen saturation >99%, pH 7.4, 20 degrees C and wall shear rate 600 s^-1. These conditions do not resolve the exact CSV-to-curve identity.

## Remaining limitations

- Identify exact digitized curves and establish their hematocrit/measurement versus comparison-curve identity, including the near-infrared anisotropy discrepancy.
- Digitization uncertainty is not quantified; extraction date, software and CSV distribution history are unknown.
- Article-specific and digitization redistribution permissions remain unresolved.

## References

- [M. Friebel, A. Roggan, G. Müller and M. Meinke. Determination of optical properties of human blood in the spectral range 250 to 1100 nm using Monte Carlo simulations with hematocrit-dependent effective scattering phase functions. Journal of Biomedical Optics 11(3), 034021 (2006).](https://doi.org/10.1117/1.2203659) DOI: `10.1117/1.2203659`.

## Local files and acquisition

Exact SHA-256 identities, byte counts, shared storage paths and file-specific rights decisions are in [metadata.toml](metadata.toml).

- `blood_scattering_csv`: `blood_scattering_spectra.csv`. Acquisition URL unknown. Current publication flag: false.
- `blood_anisotropy_csv`: `blood_anisotropy_spectra.csv`. Acquisition URL unknown. Current publication flag: false.

## Dataset mapping

| Dataset ID | Source units | Records | Source locator |
| --- | --- | ---: | --- |
| blood_scattering | mm^-1 | 33 | Two-column CSV with semicolon delimiter and comma decimal separator |
| blood_anisotropy | dimensionless | 58 | Two-column CSV with semicolon delimiter and comma decimal separator |

## Publication boundary

Originals, extracted tables and numerical model artifacts stay in ignored local layers. Authored provenance can be versioned. Scientific verification does not change the earlier rights decision; uncertain permission does not mean a proven prohibition.

## Supporting context


- [friebel_2009_oxygenation](../friebel_2009_oxygenation/README.md): oxygenation_comparison_not_curve_identification.
- [meinke_2007_hematocrit_model](../meinke_2007_hematocrit_model/README.md): future_hematocrit_model.
- [bosschaart_2014_whole_blood](../bosschaart_2014_whole_blood/README.md): whole_blood_composition_context.
