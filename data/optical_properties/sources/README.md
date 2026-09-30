# Optical-property source provenance

This directory contains Janus-PA-authored citations, acquisition references,
file identities, scientific caveats and publication decisions. It contains no
third-party source files, spectra, copied figures, article PDFs or converted
tables. These English provenance records are intended for version control.

## Evidence and scope

The scientific and rights baseline is the audit supplied as `Pasted text.txt`
in the conversation **Estado inicial del repositorio**, dated September 29,
2026. Filenames and SHA-256 hashes were checked directly against the recovered
`espectros_recuperados.zip` package and its `source_manifest.json`, in memory.
All 22 manifest entries matched. The eight files identified below are the
seven source/data files and the Ghosh project transcription relevant here.
Neither the attachment nor the package is redistributed in this directory.
The audit's primary-source findings are preserved; this preparation does not
claim a new full-text or licensing review. Capture dates explicitly identified
as package-reported have not been independently verified.

The eight optical datasets in the audit matrix collapse into six source
families because blood scattering/anisotropy and breast adipose/carcinoma
share provenance. Ghosh anisotropy is the additional seventh family. Wang
composition data mentioned in older package documentation are outside this
audited scope and have no record here.

## Directory index

| Stable source ID | Contents described | Recovered file(s), excluded from Git |
|---|---|---|
| [prahl_1998_hemoglobin](prahl_1998_hemoglobin/README.md) | Prahl / OMLC hemoglobin extinction | `prahl_hemoglobin_summary.html` |
| [hale_querry_1973_water](hale_querry_1973_water/README.md) | Hale–Querry water absorption via OMLC | `hale_querry_water_absorption.txt` |
| [van_veen_2004_fat](van_veen_2004_fat/README.md) | Van Veen mammalian-fat absorption | `van_veen_fat_absorption_original.txt` |
| [friebel_2006_blood](friebel_2006_blood/README.md) | Friebel blood scattering and anisotropy | `blood_scattering_spectra.csv`, `blood_anisotropy_spectra.csv` |
| [peters_jacques_breast_scattering](peters_jacques_breast_scattering/README.md) | Peters breast scattering via Jacques / OMLC | `table1_JacquesPMB2013.mat` |
| [ghosh_2001_breast_anisotropy](ghosh_2001_breast_anisotropy/README.md) | Ghosh breast-tissue anisotropy | `ghosh.py` |
| [dumani_2017_gcau](dumani_2017_gcau/README.md) | Dumani GC-AuNP photoacoustic spectrum | `Spectra.xlsx` |

Each source folder contains exactly `README.md` and `metadata.toml`. A source
family can describe several datasets and files without duplicating a shared
original. In particular, Peters → Jacques supplies breast reduced scattering;
Ghosh supplies separately sourced anisotropy. A future combination must retain
both provenance chains.

## Publication policy

- Publish the repository-authored provenance documentation now.
- Keep all recovered source files outside Git. Obtain them lawfully from their
  listed distributor or an authorized private supplier and verify the hash
  against the version described here. A changed hash requires a version review;
  do not silently replace the recorded hash.
- The audit found no sufficient file-specific redistribution permission for
  these recovered files. `uncertain` means permission has not been established;
  it does not mean a prohibition has been proved.
- `include_original_in_git` preserves the audit's decision vocabulary:
  `yes`, `no` or `uncertain`. Every file currently has `publish_now = false`.
  The Dumani workbook has `include_original_in_git = "no"`, the present
  exclusion decision for a private file with unresolved authorization.
- Rights in an article, a distributor's compilation, a digitization, project
  code and an extracted numerical subset are separate questions. A paper's
  license does not automatically cover its associated TXT, MAT, CSV or XLSX.
- Keep `extracted_data_redistribution_status` separate from original-file
  permission. Extraction, normalization or fitting does not automatically
  remove source restrictions. Do not apply the Janus-PA code license to
  third-party material by default.
- Before changing a file publication decision, retain evidence identifying
  the exact file/version, rights holder, permitted uses and any conditions.
  This is the project's evidence-based publication policy, not a universal
  legal conclusion.

## Directory semantics

- `sources/` (this directory): version-controlled documentation only.
- `raw/`: locally held, immutable source files. The existing empty directory
  is left untouched. It is ignored by Git.
- Future `curated/`: local extractions and documented unit conversions with
  original sample support and provenance. It is not created by this change.
- Future `derived/`: local normalization, fitting, interpolation,
  extrapolation and model combinations. It is not created by this change.

Ignore rules also cover the future `curated/` and `derived/` locations. Do not
force-add source material or place data files in `sources/`. This change
implements no importer, download automation, spectral table or simulation.

## Metadata schema (version 1)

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
- `[processing_policy]` records future transformation boundaries. It is
  documentation, not an implemented validation or interpolation API.

## Outstanding manual verification

1. OMLC/Prahl/Jacques/Van Veen: file-specific and numerical-table reuse
   permissions; Prahl's historical-input identity; the OMLC water conversion;
   and the temperature represented by the fat spectrum.
2. Friebel: exact figures/curves, scattering units, hematocrit assignment,
   digitizer, uncertainty, sample conditions and applicable licenses.
3. Peters/Jacques: primary table or figure, extraction method and specimen
   conditions for the six recovered points.
4. Ghosh: goniometry wavelength, uncertainty definition, sample conditions
   and the authorship/license of the recovered project transcription.
5. Dumani: authorization for the workbook or H–J subset, experiment identity,
   signal units and calibration. Absolute molar extinction is not established.

Each source README and TOML lists its detailed unresolved items. Wavelength
extrapolation, tissue-label mappings, constant anisotropy and the GC-AuNP
anchor to Hb must remain explicit model choices.

## Syntax validation

From the repository root with Python 3.11 or later:

```sh
python - <<'PY'
from pathlib import Path
import tomllib
for path in sorted(Path("data/optical_properties/sources").glob("*/metadata.toml")):
    with path.open("rb") as stream:
        record = tomllib.load(stream)
    assert record["source_id"] == path.parent.name
    assert all(not f["publish_now"] for f in record["files"])
    print(path)
PY
```
