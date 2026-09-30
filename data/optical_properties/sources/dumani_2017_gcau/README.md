# Dumani GC-AuNP photoacoustic spectrum

A private workbook containing a photoacoustic average and its normalized spectral shape, attributed to Diego Dumani and associated with the 2017 GC-AuNP publication.

[Machine-readable provenance](metadata.toml)

## Evidence and use

The original recovered-file and rights audit remains the evidence basis; this update does not claim a new primary-publication review.

## Interpretation

- PA Average has no stated unit. A normalized PA spectrum is not an absolute molar extinction spectrum.
- The internal workbook author does not prove that the file is an IEEE supplement or that these rows belong to a particular experiment in the publication.
- The historical effective scaling epsilon_GC_AuNP_eff(680 nm) = epsilon_Hb(680 nm) is a model transformation, not measured absolute nanoparticle extinction.
- An absorption-only nanoparticle contribution or unchanged tissue scattering would require an explicit model assumption; the workbook does not establish either.
- include_original_in_git = no is the current exclusion decision; redistribution_status = uncertain records unresolved permission rather than a proven legal prohibition.

## Remaining limitations

- Obtain authorization identifying the workbook version and whether the full workbook or only columns H–J may be shared.
- Verify provenance and connection to the published experiment.
- Establish signal units, averaging method, concentration, aggregation/internalization state, fluence, geometry and calibration.
- Do not infer absolute extinction or nanoparticle concentration without independent calibration.

## References

- [Diego Dumani, In-Cheol Sun and Stanislav Emelianov. In vivo photoacoustic detection of lymph node metastasis using glycol-chitosan-coated gold nanoparticles. 2017 IEEE International Ultrasonics Symposium (IUS), 1–4.](https://ieeexplore.ieee.org/document/8092744/) DOI: `10.1109/ULTSYM.2017.8092744`.

## Local files and acquisition

Exact SHA-256 identities, byte counts, shared storage paths and file-specific rights decisions are in [metadata.toml](metadata.toml).

- `private_workbook`: `Spectra.xlsx`. Acquisition URL unknown. Current publication flag: false.

## Dataset mapping

| Dataset ID | Source units | Records | Source locator |
| --- | --- | ---: | --- |
| gcau_pa_average | unknown | 59 | Sheet1!H2:H60 for wavelength |
| gcau_pa_normalized | dimensionless | 59 | Sheet1!H2:H60 for wavelength |

## Publication boundary

Originals, extracted tables and numerical model artifacts stay in ignored local layers. Authored provenance can be versioned. Scientific verification does not change the earlier rights decision; uncertain permission does not mean a proven prohibition.
