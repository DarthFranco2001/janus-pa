# Peters breast scattering via Jacques / OMLC

Two three-point breast reduced-scattering entries attributed to Peters (1990) in the Jacques (2013) compilation distributed by OMLC. Both entries share one recovered MAT file.

[Machine-readable provenance](metadata.toml)

## Evidence and use

The original recovered-file and rights audit remains the evidence basis; this update does not claim a new primary-publication review.
- Parent source: [jacques_2013_tissue_review](../jacques_2013_tissue_review/README.md).

## Interpretation

- The MAT identifies Peters et al 1990 as the reference for both selected entries. They must not be attributed to Ghosh.
- Jacques combines tabulated and digitized sources without identifying the method for these individual entries; digitized remains unknown.
- The recovered support is 540–900 nm, despite the broader range of the Peters study. Evaluation at 944 nm extrapolates the three recovered points.
- The abafm fields contain fitted model parameters and are not additional measured spectral samples.
- mu_s = mu_s_prime / (1 - g) is a model derivation using separately sourced anisotropy. Preserve the Peters/Jacques and Ghosh provenance independently.
- The full compilation is cataloged under jacques_2013_tissue_review. Peters identifiers and selected CSV paths remain stable; the original MAT is stored only once.

## Remaining limitations

- Identify the exact primary table or figure and extraction method for all six selected points.
- Verify specimen conditions for the selected entries.
- Resolve MAT redistribution permission and separately assess the selected numerical subset.

## References

- [V. G. Peters, D. R. Wyman, M. S. Patterson and G. L. Frank. Optical properties of normal and diseased human breast tissues in the visible and near infrared. Physics in Medicine & Biology 35(9), 1317–1334 (1990).](https://doi.org/10.1088/0031-9155/35/9/010) DOI: `10.1088/0031-9155/35/9/010`.
- [S. L. Jacques. Optical properties of biological tissues: a review. Physics in Medicine & Biology 58, R37–R61 (2013).](https://omlc.org/news/dec14/Jacques_PMB2013/index.html) DOI: `10.1088/0031-9155/58/11/R37`.

## Local files and acquisition

Exact SHA-256 identities, byte counts, shared storage paths and file-specific rights decisions are in [metadata.toml](metadata.toml).

- `scattering_mat`: `table1_JacquesPMB2013.mat`. [Distributor](https://omlc.org/news/dec14/Jacques_PMB2013/table1_JacquesPMB2013.mat). Current publication flag: false.

## Dataset mapping

| Dataset ID | Source units | Records | Source locator |
| --- | --- | ---: | --- |
| breast_adipose_reduced_scattering | cm^-1 | 3 | tissue(52).nm; tissue(52).musp (MATLAB one-based indexing) |
| breast_carcinoma_reduced_scattering | cm^-1 | 3 | tissue(50).nm; tissue(50).musp (MATLAB one-based indexing) |

## Publication boundary

Originals, extracted tables and numerical model artifacts stay in ignored local layers. Authored provenance can be versioned. Scientific verification does not change the earlier rights decision; uncertain permission does not mean a proven prohibition.

## Supporting context

- Both published scattering fits and full MAT precision remain preserved. Analytic fits are alternatives to historical PCHIP, not automatic corrections; evaluation outside source sample support is a model prediction/extrapolation. No default selected or fit evaluated in this update.
- [xu_2017_pprm_breast](../xu_2017_pprm_breast/README.md): candidate_using_Peters_data_with_distinct_fitted_predictions.
