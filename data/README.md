# Scientific data catalog

## Layout and stable identifiers

- [Optical properties](optical_properties/sources/README.md): the seven existing IDs remain stable. `jacques_2013_tissue_review` catalogs the full scattering tables; the Peters ID retains its selected source samples and shared MAT storage path.
- [Tissue composition](tissue_composition/sources/README.md): `jacques_2013_tissue_composition` references the parent's Table 3 originals; `wang_2010_breast_composition` contains published patient-region composition.
- [Geometry](geometry/sources/README.md): Murray and Kruger are bibliographic/model-motivation records only. No geometry numeric layer is needed.

Each domain uses public `sources/` for authored metadata and ignored local `raw/`, `curated/`, `derived/` when needed. Original files and numerical tables are not licensed by the repository's code license. Ignore rules prevent ordinary staging; they are not access control, and forced staging must not be used for private data.

## Schemas and semantics

Schema version 1 is extended additively. TOML file records use `repository_raw_path` relative to the repository root; datasets can use `file_source_id` to share an original owned by another source. `relationships` carry a source ID and repository-relative metadata path. Private CSV sidecars retain `source_id`, `source_dataset_id`, columns with units/types/nullability, row counts, hashes, conversions and input identities. `path` is relative to the catalog's `path_base`; `repository_path` is always repository-relative. Historical `raw_input.path` is relative to its optical domain.

| Data kind | Canonical fields |
| --- | --- |
| Optical spectra | `wavelength_nm` plus descriptive absorption, scattering, reduced-scattering or anisotropy columns; m^-1, m^2/mol or dimensionless |
| Jacques published fits | Source index, tissue, category, reference, `reference_wavelength_nm`, `eq1_a_m_inv`, `eq1_b`, `eq2_a_prime_m_inv`, `eq2_f_ray`, `eq2_b_mie` |
| Jacques source samples | Source identity, sample index, `wavelength_nm`, `reduced_scattering_coefficient_m_inv` |
| Jacques group statistics | Group, parameter, equation, mean, SD, parameter-specific cited-value count, `value_unit` |
| Jacques composition | Source index, tissue/species/reference, `total_hemoglobin_mol_m3`, blood/saturation/water/fat/melanosome fractions |
| Wang composition | Patient, region, hemoglobin concentrations and dimensionless saturation/water/lipid fractions, each with reported SD |

Published fit parameters remain source data; evaluating them would create a derived prediction. Curated data retain samples, missing values, duplicates and source meanings. No interpolation, extrapolation, new fitting, mixture normalization or source combination is performed. Table indices have meaning only within their source table. PA signals remain signals.

## Maintenance

From the repository root, with the project's NumPy/SciPy environment:

```sh
python scripts/data_catalog.py --ingest
python scripts/data_catalog.py --validate
```

The additive importer expects the existing private recovered layers and the explicitly acquired raw files listed by the registry. It does not download files or reconstruct the original seven-source recovery from scratch. The archived initial builder and source snapshot remain in the private history directory for recovery of that earlier package. Re-running ingestion is deterministic for the numeric tables. Validation also works with Python 3.12's standard library alone.

Validation checks source relationships, raw hashes and sizes, TOML/JSON syntax, CSV columns/units/counts, source conversions, retained missing values and zeros, parent/subset consistency, local documentation links, ignore coverage and the tracked-file index. If private data are already tracked, it reports the problem without deleting data or rewriting history.

## Source metadata field definitions


- Top-level `source_id`, `title`, `summary`, `audit_date`, `evidence_basis`,
  `caveats` and `unresolved` describe the family. `audit_date` is an ISO date
  string and is not the acquisition date.
- `[[references]]` records citation, role, DOI, canonical URL, publisher and
  distributor. A distributor and an experimental source may be different.
- `[[files]]` records the exact `original_filename`, full archive
  `package_member`, SHA-256, byte count, acquisition URL/status and file-level
  rights decisions. A source URL of `unknown` must not be treated as a URL.
  `rights_evidence_urls` identifies pages considered by the audit; it does
  not imply that those pages grant a license.
- `[[datasets]]` links to a file through `file_id` and to references through
  reference IDs. It records material, property, original units, locators,
  sample counts, recovered wavelength support and verified conditions.
  Unknown reference IDs are explicitly `"unknown"`.
- `wavelength_min` and `wavelength_max` describe recovered support, not the
  article's entire study range. Separate publication coverage and historical
  interpretations must not override these fields. Unknown scalar coverage
  is a status/string, never a fabricated numerical interval.
- `data_status` is an array: `measured` denotes experimental origin,
  `compiled` an assembled source, `tabulated`/`tabulated_secondary` its
  numerical presentation, `digitized` a reported figure extraction,
  `transcribed` project transcription, and `processed`, `averaged`, `fitted`,
  `normalized` or `derived` describe transformations already represented.
  Multiple labels can apply. `measured` alone does not imply an unprocessed
  instrument output.
- `digitized` and `derived` accept booleans or `"unknown"`; `digitized` also
  accepts `"reported"` when figure extraction is documented historically but
  the exact figure has not been checked. `derived = true` describes processing
  already present in the recovered representation, not a new Janus-PA output.
- TOML has no null. Unknown scalar fields use `"unknown"`, and unverified
  interpretations have separate status/evidence fields. Unknown numeric
  bounds are omitted in favor of `wavelength_coverage_status = "unknown"`.
  Never use `false`, zero or an empty string to mean unknown. An empty
  evidence-URL list means no file-specific URL was identified.
- `[documentation].publish_now = true` applies only to these authored records.
  `[[files]].publish_now` and `[[datasets]].publish_extracted_data_now` apply to
  third-party files and numerical data; both are false throughout.
- `[processing_policy]` documents permitted transformation boundaries. The catalog
  tooling checks ingestion and schemas; it supplies no simulation interpolation API.

