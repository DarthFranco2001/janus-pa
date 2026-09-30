# Wang breast tissue composition

Published reconstructed patient-region composition, kept separate from historical phantom mixture choices.

[Machine-readable provenance](metadata.toml)

## Evidence and use

- [primary publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC2912606/): Table 2 and paragraph before Figure 3: patient 1 corresponds to Figure 3 invasive ductal carcinoma.
- The supplied user account supports historical attribution or digitization authorship. Its local path and checksum are recorded separately from publication evidence.

## Interpretation

- These are reconstructed patient-region properties, not universal physiological constants or pure component spectra.
- Preserve independent reported means and SD without enforcing concentration sums or water/lipid closure.
- The historical water/fat choices were attributed to Wang by the explicit user account. Numerical similarity is not evidence of an exact normalization or rounding procedure.

## Remaining limitations

- The exact historical normalization/rounding procedure is not established; model choices are recorded separately.
- Any future redistribution requires separate review.

## References

- [J. Wang, B. W. Pogue, S. Jiang and K. D. Paulsen. Near-infrared tomography of breast cancer hemoglobin, water, lipid, and scattering using combined frequency domain and cw measurement. Optics Letters 35(1), 82–84 (2010).](https://pmc.ncbi.nlm.nih.gov/articles/PMC2912606/) DOI: `10.1364/OL.35.000082`.

## Local files and acquisition

Exact SHA-256 identities, byte counts, shared storage paths and file-specific rights decisions are in [metadata.toml](metadata.toml).

- `table2_transcription`: `table2_composition_transcription.json`. [Distributor](https://pmc.ncbi.nlm.nih.gov/articles/PMC2912606/). Current publication flag: false.

## Dataset mapping

| Dataset ID | Source units | Records | Source locator |
| --- | --- | ---: | --- |
| table2_patient_composition | hemoglobin: micromol/L; saturation and volume fractions: percent | 6 | Table 2, three patients, background and tumor; composition columns and reported SD only |

## Publication boundary

Originals, extracted tables and numerical model artifacts stay in ignored local layers. Authored provenance can be versioned. Scientific verification does not change the earlier rights decision; uncertain permission does not mean a proven prohibition.

## Supporting context

- Normalizing water and lipid imposes a two-component approximation; it is not automatically more accurate. Curated means and uncertainties remain unnormalized.
- Table 2 also reports hemoglobin. Using only its water/lipid fractions does not reproduce the complete reported composition.
