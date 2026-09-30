"""Ingest and validate local scientific tables using the existing Janus-PA catalog.

Usage: python scripts/data_catalog.py --repo . --ingest
       python scripts/data_catalog.py --repo . --validate

Ingestion uses already acquired raw files and source records. It downloads nothing,
evaluates no scattering fits, and never writes simulation code or parameters.
Dependencies for MAT ingestion: NumPy and SciPy. Validation uses the standard library.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import subprocess
import zipfile
from pathlib import Path

import tomllib

JACQUES = "jacques_2013_tissue_review"
COMPOSITION = "jacques_2013_tissue_composition"
WANG = "wang_2010_breast_composition"
BLOOD = "friebel_2006_blood"
GHOSH = "ghosh_2001_breast_anisotropy"
PARAMETERS = ("a", "b", "a_prime", "f_ray", "b_mie")
AMPLITUDES = {"a", "a_prime"}


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    )


def source_registry(repo):
    return {
        p.parent.name: (p, tomllib.loads(p.read_text()))
        for p in sorted((repo / "data").glob("*/sources/*/metadata.toml"))
    }


def get_input(repo, registry, sid, fid):
    f = next(x for x in registry[sid][1]["files"] if x["id"] == fid)
    path = repo / f["repository_raw_path"]
    if digest(path) != f["sha256"]:
        raise ValueError(f"Raw checksum mismatch: {path}")
    return path


def csv_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def equivalent(a, b, tolerance=1e-12):
    if not math.isclose(float(a), float(b), rel_tol=tolerance, abs_tol=tolerance):
        raise ValueError(f"Numeric mismatch: {a!r} != {b!r}")


def ingest(repo):
    import numpy as np
    from scipy.io import loadmat

    registry = source_registry(repo)
    generated = []

    def write_table(domain, sid, name, columns, rows, dataset_id, inputs, **details):
        base = repo / "data" / domain
        path = base / "curated" / sid / (name + ".csv")
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow([c["name"] for c in columns])
            writer.writerows(rows)
        metadata = {
            "schema_version": 1,
            "path": str(path.relative_to(base)),
            "source_id": sid,
            "source_dataset_id": dataset_id,
            "layer": "curated",
            "row_count": len(rows),
            "sha256": digest(path),
            "columns": columns,
            "path_base": f"data/{domain}",
            "privacy": "private; do not commit or publish",
            "csv": {
                "encoding": "UTF-8",
                "delimiter": ",",
                "decimal_separator": ".",
                "header": True,
                "missing_value": "",
            },
            "source_row_order_preserved": True,
            "interpolated": False,
            "extrapolated": False,
            "new_fit_performed": False,
            "duplicate_policy": "preserve all source rows",
            "source_metadata": {
                "repository_path": str(registry[sid][0].relative_to(repo)),
                "sha256": digest(registry[sid][0]),
            },
            "inputs": [
                {"repository_path": str(p.relative_to(repo)), "sha256": digest(p)}
                for p in inputs
            ],
            **details,
        }
        save_json(path.with_suffix(".metadata.json"), metadata)
        generated.append(path)
        return path

    def col(name, unit="1", kind="number", nullable=False):
        return {"name": name, "unit": unit, "type": kind, "nullable": nullable}

    # Table 1: preserve complete MAT precision and source order, including duplicates.
    mat1 = get_input(repo, registry, JACQUES, "table1_mat")
    csv1 = get_input(repo, registry, JACQUES, "table1_csv")
    t1 = loadmat(mat1, simplify_cells=True)
    tissues = t1["tissue"]
    assert len(tissues) == 56
    fit_rows, spectral_rows, precision_rows = [], [], []
    csv_parameters = {}
    for line in csv1.read_text().splitlines():
        # Unquoted commas occur inside tissue labels; only the first six fields
        # contain the index and fit parameters. The last field is the reference.
        cells = line.split(",")
        if cells[0].isdigit():
            csv_parameters[int(cells[0])] = cells
    assert set(csv_parameters) == set(range(1, 57))
    for index, entry in enumerate(tissues, 1):
        raw_params = np.asarray(entry["abafm"], dtype=float)
        assert raw_params.shape == (5,)
        params = [
            "" if v == -1 else float(v) * (100 if p in AMPLITUDES else 1)
            for p, v in zip(PARAMETERS, raw_params)
        ]
        identity = [index, str(entry["name"]), str(entry["type"]), str(entry["ref"])]
        fit_rows.append(identity + [500] + params)
        cells = csv_parameters[index]
        assert ",".join(cells[6:-1]).strip() == str(entry["name"]).strip()
        assert cells[-1].strip() == str(entry["ref"]).strip()
        for parameter, value, token in zip(PARAMETERS, raw_params, cells[1:6]):
            published = float(token)
            if value == -1:
                assert published == -1
                status = "missing_in_both"
            else:
                assert published != -1
                decimals = len(token.split(".")[1]) if "." in token else 0
                assert abs(value - published) <= 0.5 * 10 ** (-decimals) + 1e-10
                status = "consistent_with_csv_rounding"
            precision_rows.append(
                [index, parameter, token, "" if value == -1 else float(value), status]
            )
        wavelengths = np.atleast_1d(entry["nm"]).astype(float)
        values = np.atleast_1d(entry["musp"]).astype(float)
        assert wavelengths.shape == values.shape
        for sample_index, (w, v) in enumerate(zip(wavelengths, values), 1):
            assert w > 0 and v >= 0
            spectral_rows.append(identity + [sample_index, float(w), float(v) * 100])
    ids = [
        col("source_row_index", "1", "integer"),
        col("source_tissue_label", "text", "string"),
        col("source_category", "text", "string"),
        col("source_reference_label", "text", "string"),
    ]
    write_table(
        "optical_properties",
        JACQUES,
        "table1_published_scattering_fits",
        ids
        + [
            col("reference_wavelength_nm", "nm"),
            col("eq1_a_m_inv", "m^-1", nullable=True),
            col("eq1_b", nullable=True),
            col("eq2_a_prime_m_inv", "m^-1", nullable=True),
            col("eq2_f_ray", nullable=True),
            col("eq2_b_mie", nullable=True),
        ],
        fit_rows,
        "table1_published_scattering_fits",
        [mat1],
        data_kind="published_fits",
        equations={
            "eq1": "mu_s_prime = a*(wavelength_nm/500)**(-b)",
            "eq2": "mu_s_prime = a_prime*(f_ray*(wavelength_nm/500)**(-4)+(1-f_ray)*(wavelength_nm/500)**(-b_mie))",
        },
        conversion={
            "amplitudes": "cm^-1 * 100 -> m^-1",
            "other_parameters": "dimensionless; unchanged",
        },
        missing_policy="Source -1 -> empty; genuine zeros preserved",
        model_policy="Alternative fits; no default chosen and no predictions generated. b, f_ray and b_mie are not anisotropy.",
        extrapolation_policy="Fit evaluations outside each entry's source sample range are extrapolated predictions.",
    )
    write_table(
        "optical_properties",
        JACQUES,
        "table1_reduced_scattering_samples",
        ids
        + [
            col("source_sample_index", "1", "integer"),
            col("wavelength_nm", "nm"),
            col("reduced_scattering_coefficient_m_inv", "m^-1"),
        ],
        spectral_rows,
        "table1_reduced_scattering_samples",
        [mat1],
        data_kind="spectral_samples",
        conversion={"factor": 100, "original_unit": "cm^-1", "canonical_unit": "m^-1"},
        extraction_note="Compiled source samples may themselves originate in graphs, tables or earlier models; no new fit or digitization is performed.",
        stable_subset_relationship="Peters rows 50 and 52 also remain at their existing curated paths for compatibility.",
    )
    # Precision comparisons are extraction diagnostics, not new model fits.
    diagnostic = (
        repo
        / "data/optical_properties/derived"
        / JACQUES
        / "table1_precision_audit.json"
    )
    save_json(
        diagnostic,
        {
            "source_id": JACQUES,
            "data_kind": "source_precision_validation",
            "columns": [
                "source_row_index",
                "parameter",
                "source_csv_token",
                "source_mat_value",
                "status",
            ],
            "rows": precision_rows,
            "inputs": [
                {"repository_path": str(p.relative_to(repo)), "sha256": digest(p)}
                for p in [mat1, csv1]
            ],
            "note": "CSV token precision retained; MAT coefficients remain authoritative. No fit evaluated.",
        },
    )

    # Table 2: a separate count for each parameter, not a patient count.
    mat2 = get_input(repo, registry, JACQUES, "table2_mat")
    csv2 = get_input(repo, registry, JACQUES, "table2_csv")
    t2 = loadmat(mat2, simplify_cells=True)
    assert t2["mn"].shape == t2["sd"].shape == t2["nn"].shape == (7, 5)
    stats = []
    raw_csv_stats = [
        l.split(",")[1:]
        for l in csv2.read_text().splitlines()
        if l.startswith(("Mean:", "SD:", "n:"))
    ]
    assert len(raw_csv_stats) == 21
    for i in range(7):
        for k, matrix in enumerate(["mn", "sd", "nn"]):
            for j in range(5):
                equivalent(t2[matrix][i, j], raw_csv_stats[i * 3 + k][j])
        for j, parameter in enumerate(PARAMETERS):
            scale = 100 if parameter in AMPLITUDES else 1
            n = int(t2["nn"][i, j])
            assert n == t2["nn"][i, j] and n >= 0
            stats.append(
                [
                    i + 1,
                    t2["name"][i]["s"],
                    parameter,
                    "eq1" if j < 2 else "eq2",
                    float(t2["mn"][i, j]) * scale,
                    float(t2["sd"][i, j]) * scale,
                    n,
                    "m^-1" if scale == 100 else "1",
                ]
            )
    write_table(
        "optical_properties",
        JACQUES,
        "table2_parameter_statistics",
        [
            col("source_group_index", "1", "integer"),
            col("source_group_label", "text", "string"),
            col("parameter", "text", "string"),
            col("equation", "text", "string"),
            col("mean", "specified_by_value_unit"),
            col("standard_deviation", "specified_by_value_unit"),
            col("cited_value_count", "1", "integer"),
            col("value_unit", "text", "string"),
        ],
        stats,
        "table2_parameter_statistics",
        [mat2],
        data_kind="aggregate_parameter_statistics",
        group_count=7,
        conversion={
            "amplitude_means_and_sd": "cm^-1 * 100 -> m^-1",
            "counts": "unchanged integers",
        },
        note="Counts describe cited values and vary by parameter. No patient counts, mean spectrum, covariance or replacement of specific tissue records is implied.",
    )

    # Table 3: identifiers are local to this table, not a cross-table tissue key.
    mat3 = get_input(repo, registry, JACQUES, "table3_mat")
    csv3 = get_input(repo, registry, JACQUES, "table3_csv")
    t3 = loadmat(mat3, simplify_cells=True)
    assert len(t3["tissue"]) == 47
    csv_composition = [
        l.rsplit(",", 6)
        for l in csv3.read_text().splitlines()
        if re.match(r"^\s*\d+\s", l)
    ]
    assert len(csv_composition) == 47
    composition = []
    for i, (entry, csv_entry) in enumerate(zip(t3["tissue"], csv_composition), 1):
        label = str(entry["ref"])
        assert csv_entry[0].strip() == label
        match = re.fullmatch(r"(\d+) (.*) \(([^()]*)\)", label)
        assert match and int(match[1]) == i
        tissue_label, reference = match[2], match[3]
        species = next(
            (
                s
                for s in ["Canine", "Rat", "Sheep&horse"]
                if tissue_label.startswith(s + " ")
            ),
            "Human",
        )
        values = []
        for key, token in zip(["HGb", "B", "S", "W", "F", "M"], csv_entry[1:]):
            v = float(entry[key])
            if v == -1:
                assert token.strip().lower() in ["na", "-1"]
                values.append("")
            else:
                equivalent(v, token)
                values.append(v * (0.001 if key == "HGb" else 0.01))
        composition.append([i, label, tissue_label, species, reference] + values)
    write_table(
        "tissue_composition",
        COMPOSITION,
        "table3_tissue_composition",
        [
            col("source_row_index", "1", "integer"),
            col("source_record_label", "text", "string"),
            col("source_tissue_label", "text", "string"),
            col("source_species_label", "text", "string"),
            col("source_reference_label", "text", "string"),
            col("total_hemoglobin_mol_m3", "mol/m^3", nullable=True),
        ]
        + [
            col(p, "1", nullable=True)
            for p in [
                "blood_volume_fraction",
                "oxygen_saturation",
                "water_volume_fraction",
                "fat_volume_fraction",
                "melanosome_volume_fraction",
            ]
        ],
        composition,
        "table3_tissue_composition",
        [mat3],
        data_kind="tissue_composition",
        conversion={
            "HGb": "micromol/L * 1e-3 -> mol/m^3",
            "B_S_W_F_M": "percent / 100 -> fraction",
        },
        missing_policy="MAT -1 and CSV na -> empty; zero remains zero",
        species_policy="Retain explicit species; Human only where the source legend supplies that default.",
        interpretation="HGb and blood fraction are related descriptions, not additive Hb contributions. Reference blood concentration is 150 g/L. B=1 as a fraction is distinct from 1 percent in the original column.",
        normalization="None; water and fat are not forced to sum to one.",
        melanosome_conversion="Not performed; original conflicting surface-volume wording remains in the raw CSV/MAT and distributor HTML.",
    )

    # Wang: publication Table 2, preserving patients and regions and reported SD.
    wp = get_input(repo, registry, WANG, "table2_transcription")
    wd = json.loads(wp.read_text())
    assert wd["table"] == "Table 2" and len(wd["records"]) == 6
    names = [
        ("total_hemoglobin", "mol/m^3"),
        ("oxygen_saturation", "1"),
        ("oxyhemoglobin", "mol/m^3"),
        ("deoxyhemoglobin", "mol/m^3"),
        ("water_volume_fraction", "1"),
        ("lipid_volume_fraction", "1"),
    ]
    columns = [
        col("patient_id", "1", "integer"),
        col("source_region", "text", "string"),
    ]
    for name, unit in names:
        suffix = "_mol_m3" if unit == "mol/m^3" else ""
        columns += [col(name + suffix, unit), col(name + suffix + "_sd", unit)]
    wang_rows = []
    for row in wd["records"]:
        values = []
        for name, unit in names:
            scale = 0.001 if unit == "mol/m^3" else 0.01
            values.extend(float(x) * scale for x in row[name])
        wang_rows.append([row["patient_id"], row["region"]] + values)
    write_table(
        "tissue_composition",
        WANG,
        "table2_patient_composition",
        columns,
        wang_rows,
        "table2_patient_composition",
        [wp],
        data_kind="tissue_composition",
        uncertainty_definition="Reported standard deviations of reconstructed background/ROI properties.",
        conversion={
            "concentrations_and_sd": "micromol/L * 1e-3 -> mol/m^3",
            "percentages_and_sd": "divide by 100",
        },
        normalization="None. HbT, HbO2 and Hb remain independently reported quantities with their published rounding.",
        source_locator="Table 2 and paragraph immediately before Figure 3; patient 1 is the Figure 3 subject.",
        extraction_scope="Composition columns only; scattering amplitude/power are not reclassified as composition.",
    )

    # Resolve source clarifications in the existing optical CSV locations.
    blood_input = get_input(repo, registry, BLOOD, "blood_scattering_csv")
    blood_values = [
        [float(x.strip().replace(",", ".")) for x in line.split(";")]
        for line in blood_input.read_text().splitlines()
        if line.strip()
    ]
    write_table(
        "optical_properties",
        BLOOD,
        "blood_scattering",
        [col("wavelength_nm", "nm"), col("scattering_coefficient_m_inv", "m^-1")],
        [[w, v * 1000] for w, v in blood_values],
        "blood_scattering",
        [blood_input],
        data_kind="digitized_spectral_samples",
        conversion={"factor": 1000, "original_unit": "mm^-1", "canonical_unit": "m^-1"},
        evidence_status="User-confirmed digitization and figure-unit account; primary paper conditions checked separately.",
        curve_attribution="Exact digitized curve remains unresolved. Do not infer measured versus comparison-curve identity from numerical similarity.",
    )
    pending = (
        repo
        / "data/optical_properties/curated"
        / BLOOD
        / "blood_scattering_pending.json"
    )
    save_json(
        pending,
        {
            "source_id": BLOOD,
            "status": "resolved_unit_curation_available",
            "replacement": f"curated/{BLOOD}/blood_scattering.csv",
            "remaining_issue": "Exact digitized curve identity and extraction uncertainty remain unresolved.",
        },
    )
    for path in (repo / "data/optical_properties/curated" / GHOSH).glob("*.csv"):
        rows = csv_rows(path)
        for row in rows:
            row["wavelength_nm"] = str(
                registry[GHOSH][1]["datasets"][0]["reported_goniometry_wavelength_nm"]
            )
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(
                stream, fieldnames=list(rows[0]), lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(rows)
        meta_path = path.with_suffix(".metadata.json")
        meta = json.loads(meta_path.read_text())
        meta.update(
            sha256=digest(path),
            wavelength_status="632 nm, verified in primary publisher preview, Introduction p.176",
            wavelength_support_nm=[632, 632],
            unique_wavelength_count=1,
            note="Single-wavelength source estimate, not a spectral g model. Original normal/malignant labels retained.",
        )
        save_json(meta_path, meta)

    # Update current sidecar provenance; raw snapshot metadata is retained as history.
    for domain in ["optical_properties", "tissue_composition"]:
        base = repo / "data" / domain
        for path in (base / "curated").rglob("*.metadata.json"):
            meta = json.loads(path.read_text())
            sid = meta["source_id"]
            sp, src = registry[sid]
            meta["source_metadata"] = {
                "repository_path": str(sp.relative_to(repo)),
                "sha256": digest(sp),
            }
            if meta.get("source_dataset_id"):
                dataset = next(
                    d for d in src["datasets"] if d["id"] == meta["source_dataset_id"]
                )
                meta["source_dataset_metadata"] = dataset
            meta["unresolved"] = src.get("unresolved", [])
            meta["source_caveats"] = src.get("caveats", [])
            save_json(path, meta)
    # Preserve every historical derived CSV; refresh only its provenance links.
    for path in (repo / "data/optical_properties/derived").glob("*/*.metadata.json"):
        meta = json.loads(path.read_text())
        for item in meta.get("inputs", []):
            if "path" in item:
                item["sha256"] = digest(repo / "data/optical_properties" / item["path"])
        if meta.get("source_id") == BLOOD:
            meta.update(
                historical_snapshot=True,
                superseded_by=f"curated/{BLOOD}/blood_scattering.csv",
                current_status="Original numerical artifact retained; source unit is now documented as mm^-1. Curve attribution remains qualified.",
            )
            meta["source_dataset_metadata"] = registry[BLOOD][1]["datasets"][0]
            meta["unresolved"] = registry[BLOOD][1]["unresolved"]
            meta["source_caveats"] = registry[BLOOD][1]["caveats"]
            meta["source_metadata"] = {
                "repository_path": str(registry[BLOOD][0].relative_to(repo)),
                "sha256": digest(registry[BLOOD][0]),
            }
        if meta.get("source_id") == "peters_jacques_breast_scattering":
            meta["assumptions"] = [
                s.replace(
                    "goniometry wavelength unknown",
                    "measured at 632 nm; constant use at other wavelengths is a model assumption",
                )
                for s in meta.get("assumptions", [])
            ]
        save_json(path, meta)
    refresh_catalogs(repo)
    return generated


def refresh_catalogs(repo):
    for domain in ["optical_properties", "tissue_composition"]:
        base = repo / "data" / domain
        for layer in ["curated", "derived"]:
            if not (base / layer).exists():
                continue
            tables = []
            for path in sorted((base / layer).glob("*/*.csv")):
                meta = json.loads(path.with_suffix(".metadata.json").read_text())
                tables.append(
                    {k: meta[k] for k in ["path", "sha256", "row_count", "columns"]}
                )
            artifacts = []
            if layer == "derived":
                for path in sorted((base / layer).glob("*/*.json")):
                    if path.name.endswith(".metadata.json"):
                        continue
                    data = json.loads(path.read_text())
                    artifacts.append(
                        {
                            "path": str(path.relative_to(base)),
                            "sha256": digest(path),
                            "data_kind": data["data_kind"],
                            "source_id": data["source_id"],
                        }
                    )
            save_json(
                base / layer / "catalog.json",
                {
                    "schema_version": 1,
                    "layer": layer,
                    "path_base": f"data/{domain}",
                    "tables": tables,
                    "artifacts": artifacts,
                    "privacy": "All numeric tables are private and excluded from Git.",
                },
            )


def validate(repo, git_checks=True):
    if not __debug__:
        raise RuntimeError(
            "Validation requires normal Python execution; do not use -O."
        )
    for path in (repo / "data").rglob("*.toml"):
        tomllib.loads(path.read_text())
    registry = source_registry(repo)
    assert len(registry) == len(
        list((repo / "data").glob("*/sources/*/metadata.toml"))
    ), "Duplicate source ID"
    raw_paths = set()
    for sid, (path, source) in registry.items():
        assert sid == source["source_id"]
        for evidence in [source.get("user_account", {})]:
            if "repository_path" in evidence:
                assert digest(repo / evidence["repository_path"]) == evidence["sha256"]
        refs = {r["id"] for r in source.get("references", [])}
        for relation in source.get("relationships", []):
            target = relation["source_id"]
            assert target in registry
            assert (repo / relation["metadata_path"]).resolve() == registry[target][
                0
            ].resolve()
        files = {f["id"]: f for f in source.get("files", [])}
        for file in files.values():
            assert file.get("publish_now") is False
            if "repository_raw_path" in file:
                raw = repo / file["repository_raw_path"]
                raw_paths.add(raw)
                assert raw.is_file() and digest(raw) == file["sha256"], raw
                assert raw.stat().st_size == file["byte_count"], raw
        for d in source.get("datasets", []):
            if "file_id" in d:
                owner = registry[d.get("file_source_id", sid)][1]
                assert d["file_id"] in {f["id"] for f in owner.get("files", [])}
            for k in ["primary_reference_id", "intermediary_reference_id"]:
                if d.get(k, "unknown") != "unknown":
                    assert d[k] in refs
            assert d.get("publish_extracted_data_now") is False
            if "curated_repository_path" in d:
                assert (repo / d["curated_repository_path"]).is_file()
    json_count = 0
    for path in (repo / "data").rglob("*.json"):
        json.loads(path.read_text())
        json_count += 1
    csv_count = total_rows = 0
    for catalog_path in (repo / "data").glob("*/curated/catalog.json"):
        catalog = json.loads(catalog_path.read_text())
        base = repo / catalog["path_base"]
        listed = set()
        for entry in catalog["tables"]:
            path = base / entry["path"]
            listed.add(path.resolve())
            meta = json.loads(path.with_suffix(".metadata.json").read_text())
            assert digest(path) == entry["sha256"] == meta["sha256"]
            rows = csv_rows(path)
            assert len(rows) == entry["row_count"] == meta["row_count"]
            assert list(rows[0]) == [c["name"] for c in meta["columns"]]
            sid = meta["source_id"]
            assert sid in registry
            ds = next(
                d
                for d in registry[sid][1]["datasets"]
                if d["id"] == meta["source_dataset_id"]
            )
            assert len(rows) == ds["sample_count"], (sid, ds["id"])
            for row in rows:
                assert None not in row and all(v is not None for v in row.values())
                for c in meta["columns"]:
                    v = row[c["name"]]
                    if v == "":
                        assert c.get("nullable", False), (path, c["name"])
                    elif c["type"] in ["number", "integer"]:
                        n = float(v)
                        assert math.isfinite(n)
                        if c["type"] == "integer":
                            assert n.is_integer()
                        if c["name"] == "wavelength_nm":
                            assert n > 0 and c["unit"] == "nm"
                        if c["name"].endswith("_m_inv"):
                            assert c["unit"] == "m^-1" and n >= 0
                        if c["name"].endswith("_mol_m3"):
                            assert c["unit"] == "mol/m^3" and n >= 0
                        if "fraction" in c["name"] or c["name"] in [
                            "anisotropy",
                            "oxygen_saturation",
                            "eq2_f_ray",
                        ]:
                            assert 0 <= n <= 1
            for item in meta.get("inputs", []):
                q = (
                    repo / item["repository_path"]
                    if "repository_path" in item
                    else base / item["path"]
                )
                assert q.is_file() and digest(q) == item["sha256"]
            sm = meta["source_metadata"]
            q = (
                repo / sm["repository_path"]
                if "repository_path" in sm
                else base / sm["path"]
            )
            assert digest(q) == sm["sha256"]
            if "raw_input" in meta:
                assert (
                    digest(base / meta["raw_input"]["path"])
                    == meta["raw_input"]["sha256"]
                )
            assert (
                not meta["interpolated"]
                and not meta["extrapolated"]
                and not meta["new_fit_performed"]
            )
            csv_count += 1
            total_rows += len(rows)
        assert listed == {p.resolve() for p in (base / "curated").glob("*/*.csv")}
    # Stable subset and model checks independent of the MAT extraction loop.
    optical = repo / "data/optical_properties"
    samples = csv_rows(
        optical / "curated" / JACQUES / "table1_reduced_scattering_samples.csv"
    )
    fits = csv_rows(
        optical / "curated" / JACQUES / "table1_published_scattering_fits.csv"
    )
    assert len(fits) == 56 and {int(r["source_row_index"]) for r in fits} == set(
        range(1, 57)
    )
    assert sum(r["eq2_f_ray"] == "" for r in fits) > 0
    # A rounded CSV zero can correspond to a small positive MAT coefficient.
    # Preserve the MAT value; true zero preservation is checked in Table 3 below.
    source_csv = get_input(repo, registry, JACQUES, "table1_csv")
    for line in source_csv.read_text().splitlines():
        cells = line.split(",")
        if not cells[0].isdigit():
            continue
        row = fits[int(cells[0]) - 1]
        for key, token, factor in zip(
            ["eq1_a_m_inv", "eq1_b", "eq2_a_prime_m_inv", "eq2_f_ray", "eq2_b_mie"],
            cells[1:6],
            [100, 1, 100, 1, 1],
        ):
            if float(token) == -1:
                assert row[key] == ""
            else:
                decimals = len(token.split(".")[1]) if "." in token else 0
                assert (
                    abs(float(row[key]) / factor - float(token))
                    <= 0.5 * 10 ** (-decimals) + 1e-10
                )
    for i, tissue, category in [
        (50, "carcinoma", "other fibrous tissues"),
        (52, "adipose", "fatty tissues"),
    ]:
        assert fits[i - 1]["source_category"] == category
        old = csv_rows(
            optical
            / "curated/peters_jacques_breast_scattering"
            / (tissue + "_reduced_scattering.csv")
        )
        full = [r for r in samples if int(r["source_row_index"]) == i]
        assert len(old) == len(full) == 3
        for a, b in zip(old, full):
            for key in ["wavelength_nm", "reduced_scattering_coefficient_m_inv"]:
                equivalent(a[key], b[key])
    stats = csv_rows(optical / "curated" / JACQUES / "table2_parameter_statistics.csv")
    assert len(stats) == 35 and len({r["source_group_index"] for r in stats}) == 7
    assert any(
        len({r["cited_value_count"] for r in stats if r["source_group_index"] == g}) > 1
        for g in {r["source_group_index"] for r in stats}
    )
    comp = csv_rows(
        repo
        / "data/tissue_composition/curated"
        / COMPOSITION
        / "table3_tissue_composition.csv"
    )
    assert len(comp) == 47 and len({r["source_species_label"] for r in comp}) == 4
    source_comp = [
        line.rsplit(",", 6)
        for line in get_input(repo, registry, JACQUES, "table3_csv")
        .read_text()
        .splitlines()
        if re.match(r"^\s*\d+\s", line)
    ]
    zeros = missing = 0
    for row, original in zip(comp, source_comp):
        assert row["source_record_label"] == original[0].strip()
        for key, token, factor in zip(
            [
                "total_hemoglobin_mol_m3",
                "blood_volume_fraction",
                "oxygen_saturation",
                "water_volume_fraction",
                "fat_volume_fraction",
                "melanosome_volume_fraction",
            ],
            original[1:],
            [0.001, 0.01, 0.01, 0.01, 0.01, 0.01],
        ):
            if token.strip().lower() in ["na", "-1"]:
                assert row[key] == ""
                missing += 1
            else:
                equivalent(row[key], float(token) * factor)
                if float(token) == 0:
                    assert float(row[key]) == 0
                    zeros += 1
    assert zeros > 0 and missing > 0
    wang_raw = json.loads(
        get_input(repo, registry, WANG, "table2_transcription").read_text()
    )
    wang_curated = csv_rows(
        repo
        / "data/tissue_composition/curated"
        / WANG
        / "table2_patient_composition.csv"
    )
    assert len(wang_curated) == len(wang_raw["records"]) == 6
    for row, original in zip(wang_curated, wang_raw["records"]):
        assert (
            int(row["patient_id"]) == original["patient_id"]
            and row["source_region"] == original["region"]
        )
        for key in [
            "total_hemoglobin",
            "oxygen_saturation",
            "oxyhemoglobin",
            "deoxyhemoglobin",
            "water_volume_fraction",
            "lipid_volume_fraction",
        ]:
            concentration = "hemoglobin" in key
            name = key + ("_mol_m3" if concentration else "")
            for suffix, value in zip(["", "_sd"], original[key]):
                equivalent(
                    row[name + suffix], value * (0.001 if concentration else 0.01)
                )
    # Recheck the unchanged recovery against the archived ZIP, not current source hashes.
    manifest = json.loads((optical / "raw/manifest.json").read_text())
    package = optical / "raw/recovery_package/espectros_recuperados.zip"
    assert digest(package) == manifest["package_sha256"]
    with zipfile.ZipFile(package) as archive:
        assert archive.testzip() is None
        for entry in manifest["files"]:
            raw = optical / entry["path"]
            assert digest(raw) == entry["sha256"]
            assert raw.stat().st_size == entry["bytes"]
            if entry.get("package_member"):
                assert (
                    hashlib.sha256(archive.read(entry["package_member"])).hexdigest()
                    == entry["sha256"]
                )
    # Independently parse the original optical text tables and check every conversion.
    prahl = get_input(
        repo, registry, "prahl_1998_hemoglobin", "hemoglobin_html"
    ).read_text()
    triples = [
        [float(x) for x in line.split()]
        for line in prahl.splitlines()
        if re.fullmatch(r"\s*\d+(?:\.\d+)?\s+\d+(?:\.\d+)?\s+\d+(?:\.\d+)?\s*", line)
    ]
    assert len(triples) == 376
    for species, column in [("hbo2", 1), ("hb", 2)]:
        rows = csv_rows(
            optical
            / "curated/prahl_1998_hemoglobin"
            / (species + "_molar_absorption.csv")
        )
        for row, original in zip(rows, triples):
            equivalent(row["wavelength_nm"], original[0])
            equivalent(
                row["molar_absorption_m2_per_mol"],
                original[column] * 0.1 * math.log(10),
            )
    for sid, fid, name, scale in [
        ("hale_querry_1973_water", "water_txt", "water_absorption", 100),
        ("van_veen_2004_fat", "fat_txt", "fat_absorption", 1),
        (BLOOD, "blood_scattering_csv", "blood_scattering", 1000),
        (BLOOD, "blood_anisotropy_csv", "blood_anisotropy", 1),
    ]:
        raw_values = []
        for line in get_input(repo, registry, sid, fid).read_text().splitlines():
            fields = line.strip().replace(",", ".").replace(";", " ").split()
            if len(fields) != 2:
                continue
            try:
                raw_values.append([float(x) for x in fields])
            except ValueError:
                continue
        rows = csv_rows(optical / "curated" / sid / (name + ".csv"))
        assert len(raw_values) == len(rows)
        value_key = list(rows[0])[1]
        for row, original in zip(rows, raw_values):
            equivalent(row["wavelength_nm"], original[0])
            equivalent(row[value_key], original[1] * scale)
    blood_g = csv_rows(optical / "curated" / BLOOD / "blood_anisotropy.csv")
    assert len(blood_g) == 58 and len({r["wavelength_nm"] for r in blood_g}) == 57
    # Historical model outputs are retained and their formulas still hold.
    for tissue, g_label in [("adipose", "normal"), ("carcinoma", "malignant")]:
        g = csv_rows(
            optical / "curated" / GHOSH / (g_label + "_breast_anisotropy.csv")
        )[0]
        equivalent(
            g["wavelength_nm"],
            registry[GHOSH][1]["datasets"][0]["reported_goniometry_wavelength_nm"],
        )
        mu_sp = csv_rows(
            optical
            / "curated/peters_jacques_breast_scattering"
            / (tissue + "_reduced_scattering.csv")
        )
        mu_s = csv_rows(
            optical
            / "derived/peters_jacques_breast_scattering"
            / (tissue + "_scattering_historical.csv")
        )
        for a, b in zip(mu_sp, mu_s):
            equivalent(b["assumed_anisotropy"], g["anisotropy"])
            equivalent(
                b["scattering_coefficient_m_inv"],
                float(a["reduced_scattering_coefficient_m_inv"])
                / (1 - float(g["anisotropy"])),
            )
    derived_count = 0
    for path in optical.glob("derived/*/*.csv"):
        meta = json.loads(path.with_suffix(".metadata.json").read_text())
        assert digest(path) == meta["sha256"]
        assert len(csv_rows(path)) == meta["row_count"]
        for item in meta.get("inputs", []):
            q = (
                repo / item["repository_path"]
                if "repository_path" in item
                else optical / item["path"]
            )
            assert digest(q) == item["sha256"]
        derived_count += 1
    for catalog_path in (repo / "data").glob("*/derived/catalog.json"):
        catalog = json.loads(catalog_path.read_text())
        base = repo / catalog["path_base"]
        for artifact in catalog.get("artifacts", []):
            path = base / artifact["path"]
            assert digest(path) == artifact["sha256"]
            value = json.loads(path.read_text())
            assert (
                artifact["source_id"] in registry
                and value["data_kind"] == artifact["data_kind"]
            )
            for item in value.get("inputs", []):
                assert digest(repo / item["repository_path"]) == item["sha256"]
            if "account" in value:
                assert (
                    digest(repo / value["account"]["repository_path"])
                    == value["account"]["sha256"]
                )
    # All Markdown local links under authored data documentation must resolve.
    for p in (repo / "data").glob("*/sources/**/*.md"):
        for target in re.findall(r"\]\(([^)]+)\)", p.read_text()):
            if "://" not in target and not target.startswith("#"):
                assert (p.parent / target.split("#")[0]).exists(), (p, target)
    private = [
        p
        for domain in (repo / "data").iterdir()
        if domain.is_dir()
        for layer in ["raw", "curated", "derived"]
        for p in (domain / layer).rglob("*")
        if p.is_file()
    ]
    if git_checks:
        paths = [str(p.relative_to(repo)) for p in private]
        result = subprocess.run(
            ["git", "-C", str(repo), "check-ignore", "--stdin"],
            input="\n".join(paths) + "\n",
            text=True,
            capture_output=True,
            check=True,
        )
        assert set(result.stdout.splitlines()) == set(paths)
        tracked = (
            subprocess.run(
                ["git", "-C", str(repo), "ls-files", "-z"],
                capture_output=True,
                check=True,
            )
            .stdout.decode()
            .split("\0")
        )
        restricted = [
            p for p in tracked if re.match(r"data/[^/]+/(raw|curated|derived)/", p)
        ]
        if restricted:
            raise ValueError(
                "Protected data already tracked; no automatic history rewrite: "
                + repr(restricted)
            )
    return {
        "status": "passed",
        "source_records": len(registry),
        "raw_file_identities_checked": len(raw_paths),
        "json_files_checked": json_count,
        "curated_csv_count": csv_count,
        "curated_rows": total_rows,
        "jacques_spectral_samples": len(samples),
        "jacques_fit_entries": len(fits),
        "jacques_statistics_groups": 7,
        "jacques_statistics_rows": len(stats),
        "jacques_composition_records": len(comp),
        "historical_derived_csv_preserved": derived_count,
        "private_files_checked": len(private),
        "git_checks_performed": git_checks,
    }


def main():
    if not __debug__:
        raise RuntimeError(
            "Ingestion and validation require normal Python execution; do not use -O."
        )
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path("."))
    parser.add_argument("--ingest", action="store_true")
    parser.add_argument("--validate", action="store_true")
    parser.add_argument(
        "--no-git", action="store_true", help="Only for a staging copy outside Git"
    )
    args = parser.parse_args()
    if args.ingest:
        ingest(args.repo.resolve())
    result = validate(args.repo.resolve(), git_checks=not args.no_git)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
