# Ghosh breast-tissue anisotropy

Two scalar anisotropy estimates for normal and malignant human breast tissue, transcribed into historical project code. No publisher-supplied Ghosh data file was recovered.

[Machine-readable provenance](metadata.toml)

## Evidence and use

- [primary publication](https://opg.optica.org/ao/abstract.cfm?uri=ao-40-1-176): Table 1, single Henyey–Greenstein fit; angular interval 10–165 degrees.
- [primary publication publisher preview](https://www.researchgate.net/publication/5495446_Measurement_of_optical_transport_properties_of_normal_and_malignant_human_breast_tissue): Introduction, p.176: goniometric measurement at 632 nm.

## Interpretation

- The single-Henyey–Greenstein estimates and their reported uncertainty remain in the private curated records; the uncertainty definition is unresolved.
- Mapping normal breast tissue to an adipose background and malignant tissue to carcinoma is a model adaptation, not a source-label equivalence.
- Wavelength-independent use outside the measured 632 nm, including 810 and 944 nm, is a model assumption and not a measurement at those wavelengths.
- Table 2 contains separate reduced-scattering data over 450–650 nm in mm^-1; those are not the 540/700/900 nm Peters/Jacques entries. Table 2 coverage does not establish the Table 1 goniometry wavelength.
- The recovered package calls ghosh.py an original, but its scientific role is project transcription, not a third-party original dataset.

## Remaining limitations

- Verify the reported uncertainty definition and detailed sample conditions.
- Review authorship and licensing of ghosh.py independently of article rights.
- Resolve permission or documented basis for any future article/table redistribution.

## References

- [N. Ghosh, S. K. Mohanty, S. K. Majumder and P. K. Gupta. Measurement of optical transport properties of normal and malignant human breast tissue. Applied Optics 40(1), 176–184 (2001).](https://opg.optica.org/ao/abstract.cfm?uri=ao-40-1-176) DOI: `10.1364/AO.40.000176`.

## Local files and acquisition

Exact SHA-256 identities, byte counts, shared storage paths and file-specific rights decisions are in [metadata.toml](metadata.toml).

- `project_transcription`: `ghosh.py`. Acquisition URL unknown. Current publication flag: false.

## Dataset mapping

| Dataset ID | Source units | Records | Source locator |
| --- | --- | ---: | --- |
| normal_breast_anisotropy | dimensionless | 1 | ghosh.py scalar transcription; source publication Table 1, Henyey–Greenstein estimate |
| malignant_breast_anisotropy | dimensionless | 1 | ghosh.py scalar transcription; source publication Table 1, Henyey–Greenstein estimate |

## Publication boundary

Originals, extracted tables and numerical model artifacts stay in ignored local layers. Authored provenance can be versioned. Scientific verification does not change the earlier rights decision; uncertain permission does not mean a proven prohibition.

## Supporting context


- [xu_2017_pprm_breast](../xu_2017_pprm_breast/README.md): future_candidate_not_approved_replacement.
