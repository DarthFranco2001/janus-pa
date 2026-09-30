# Jacques Table 3 tissue composition

A composition view of the parent compilation, with 47 source records and shared originals.

[Machine-readable provenance](metadata.toml)

## Evidence and use

The original recovered-file and rights audit remains the evidence basis; this update does not claim a new primary-publication review.
- Parent source: [jacques_2013_tissue_review](../../../optical_properties/sources/jacques_2013_tissue_review/README.md).

## Interpretation

- Source species and reference labels are retained; Human is the source legend default only.
- Hemoglobin concentration and blood fraction are related representations; do not add them as separate contributions.
- The source uses reference blood hemoglobin of 150 g/L. A blood fraction of one means 100%, not 1%.
- Water and fat are not renormalized.
- The original melanosome surface-volume wording is retained in shared raw CSV/MAT/HTML; no additional conversion is implemented.

## Remaining limitations

- Primary per-record conditions and full bibliographic disambiguation remain limited by the compilation.
- The melanosome surface-volume convention is not sufficiently verified for an extra conversion.

## References

- [S. L. Jacques. Optical properties of biological tissues: a review. Physics in Medicine & Biology 58, R37–R61 (2013).](https://omlc.org/news/dec14/Jacques_PMB2013/index.html) DOI: `10.1088/0031-9155/58/11/R37`.


## Dataset mapping

| Dataset ID | Source units | Records | Source locator |
| --- | --- | ---: | --- |
| table3_tissue_composition | HGb: micromol/L; B,S,W,F,M: percent | 47 | Table 3; MAT tissue fields ref, HGb, B, S, W, F, M |

## Publication boundary

Originals, extracted tables and numerical model artifacts stay in ignored local layers. Authored provenance can be versioned. Scientific verification does not change the earlier rights decision; uncertain permission does not mean a proven prohibition.
