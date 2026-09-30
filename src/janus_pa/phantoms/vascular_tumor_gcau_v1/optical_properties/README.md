# Optical properties of vascular_tumor_gcau_v1

The pipeline is:

```text
curated optical tables + parameters.toml
    -> load_optical_data / load_optical_parameters
    -> compose_optical_properties(requested wavelengths)
    -> three base materials + additive GC absorption
geometry masks + composition + wavelength index
    -> build_optical_maps -> mu_a, mu_s, g (x, y, z)
```

## Use

```python
from dataclasses import replace

from janus_pa.phantoms.vascular_tumor_gcau_v1.build_geometry import build_geometry
from janus_pa.phantoms.vascular_tumor_gcau_v1.optical_properties import (
    build_optical_maps,
    compose_optical_properties,
    load_optical_data,
    load_optical_parameters,
)

data = load_optical_data()
parameters = replace(load_optical_parameters(), eta=0.30)
properties = compose_optical_properties([810.0, 944.0], data, parameters)
geometry = build_geometry()
maps_810 = build_optical_maps(geometry, properties, wavelength_index=0)
maps_944 = build_optical_maps(geometry, properties, wavelength_index=1)
```

These wavelengths illustrate consumption of a supplied pair; this package
does not select wavelengths. Scalar composition, e.g. at `810.0`, requires no
map index. For array composition, each call explicitly selects one element and
returns three 3-D arrays with exactly the geometry shape. Maps are writable;
composition arrays are copied and read-only. Geometry masks are never modified.

In a source checkout, data lookup is independent of the working directory.
Installed packages must pass `data_root=Path(...)` pointing to the external
`data` directory. Private data are not bundled, downloaded or reconstructed.
The loader checks required catalog entries and canonical column units; run
`python scripts/data_catalog.py --validate` for full catalog integrity checks.
Callers can instead construct `OpticalData` from `PchipSpectrum` objects.

## Responsibilities and historical choices

Kernel modules contain only broadcasting absorption multiplication/summation,
reduced-to-total scattering, and 1-D PCHIP. `PchipSpectrum` retains source
samples and `support_nm`. Its default policy raises outside that support;
`extrapolation="pchip"` explicitly enables endpoint-polynomial extrapolation.
No unit conversions occur in this pipeline. Wavelengths are nm, coefficients
are m^-1, molar absorption is m^2/mol, and concentration is mol/m^3.

Active phantom composition:

| Region | Absorption | Scattering and anisotropy |
| --- | --- | --- |
| Background breast tissue (`adipose`) | 0.218 water + 0.806 fat | Peters/Jacques reduced samples converted with Ghosh normal g, then PCHIP |
| Tumor (`carcinoma`) | 0.313 water + 0.663 fat | Peters/Jacques reduced samples converted with Ghosh malignant g, then PCHIP |
| Blood | Nominal venous whole blood: (1-sO2) C_tHb kappa_Hb + sO2 C_tHb kappa_HbO2 + f_w_blood mu_a_water; sO2=0.75, C_tHb=150/64.5 mol/m^3, f_w_blood=0.80 | Separately sourced Friebel mu_s directly; PCHIP g after averaging duplicate wavelengths |
| Deposition within carcinoma | Carcinoma + eta C_tHb kappa_GC_eff | Exactly carcinoma mu_s and g |

Water and lipid fractions are taken directly from Wang et al. 2010, Table 2,
Patient 1 background and tumor regions. These independently reconstructed
published fractions are used unnormalized: their sums are 1.024 and 0.976.
Absorption remains the direct weighted sum
`mu_a = water_fraction * mu_a_water + fat_fraction * mu_a_fat`, without division
by the fraction sum. Each fraction must independently be finite and in [0, 1].
The current internal label `adipose` denotes background breast tissue; Wang's
background region is not pure adipose tissue. These values define this nominal
phantom and are not universal physiological constants. Patient 2/3 sensitivity
analysis is explicitly omitted for scope and time.

The nominal venous whole-blood absorption model is

```text
mu_a_blood = (1-sO2)*C_tHb*kappa_Hb + sO2*C_tHb*kappa_HbO2 + f_w_blood*mu_a_water
```

Its three parameters retain their existing numerical values:

- `blood_water_fraction = 0.80` is a rounded physiological value consistent
  with the whole-blood water model in Bosschaart et al. 2014, Eq. (2), at
  physiological hematocrits. It is adopted as a nominal venous whole-blood
  water fraction; no hematocrit parameter is introduced.
- `oxygen_saturation = 0.75` adopts the approximately 75% venous saturation
  reported by Bosschaart. This nominal choice is not universal and does not
  describe tumor-specific physiology.
- `total_hemoglobin_mol_m3 = 2.3255813953488373` follows the Prahl/OMLC
  convention `150 kg/m^3 / 64.5 kg/mol`. This concentration is already per
  volume of whole blood and is not multiplied by hematocrit again.

Blood absorption has no fat term and is not renormalized. The supporting
[Bosschaart provenance](../../../../../data/optical_properties/sources/bosschaart_2014_whole_blood/metadata.toml)
and [Prahl/OMLC provenance](../../../../../data/optical_properties/sources/prahl_1998_hemoglobin/metadata.toml)
are already recorded in the repository. Bosschaart provides composition context;
the runtime Hb/HbO2 and water spectra remain Prahl and Hale/Querry, respectively.

Scattering and anisotropy use the separate
[Friebel provenance](../../../../../data/optical_properties/sources/friebel_2006_blood/metadata.toml).
These references do not establish that absorption composition and scattering/g
describe the exact same physical sample. Friebel-derived scattering/g remain
unchanged; no oxygenation or hematocrit adjustment is inferred from the nominal
absorption composition.

`parameters.toml` also contains the GC anchor 680 nm, eta, and extrapolation
policy. Eta defaults to zero
as a baseline control; this is a new explicit default, not a uniquely inferred
historical setting. The audited notebooks used a sweep and differing selected
values, including 0.30 and 0.90. Use `dataclasses.replace` for experiment choices.

Ghosh's source values (normal 0.88, malignant 0.96) are loaded from the catalog.
Mapping normal to adipose and malignant to carcinoma, and holding them constant
beyond the measured 632 nm, are phantom assumptions. They are not duplicated as
configurable numerical defaults. The same applies to pairing these values with
the Peters/Jacques samples; analytic Jacques Eq. 1/2 are not evaluated.

The checked-in phantom explicitly chooses `extrapolation="pchip"` for historical
behavior at 944 nm, beyond the 900 nm breast scattering support. The composition
retains each spectrum's original support and the parameter snapshot. Set the
policy to `"error"` to reject any unsupported spectral query, including the GC
anchor. Extrapolation never clips negative coefficients or invalid g; physical
validation rejects them. Ghosh's constant mapping is a separate model assumption.

GC uses `kappa_Hb(anchor) * PA(lambda) / PA(anchor)` and effective concentration
`eta * C_tHb`. The anchor PA must be positive. This is an effective phantom
model, not measured absolute nanoparticle extinction or calibrated nanoparticle
concentration. It adds absorption without displacing carcinoma components.

Vessel and tumor masks must be disjoint. Deposition must be contained in tumor.
Overlaps fail; no precedence rule silently repairs them. Background is the
complement of vessel | tumor. Assignment is homogeneous per voxel, with no
partial-volume model.

## Curated files consumed

All paths below are relative to `data/optical_properties/curated`; their
column units are checked against that directory's `catalog.json`.

| Source ID | Files |
| --- | --- |
| `prahl_1998_hemoglobin` | `hb_molar_absorption.csv`, `hbo2_molar_absorption.csv` |
| `hale_querry_1973_water` | `water_absorption.csv` |
| `van_veen_2004_fat` | `fat_absorption.csv` |
| `peters_jacques_breast_scattering` | `adipose_reduced_scattering.csv`, `carcinoma_reduced_scattering.csv` |
| `ghosh_2001_breast_anisotropy` | `normal_breast_anisotropy.csv`, `malignant_breast_anisotropy.csv` |
| `friebel_2006_blood` | `blood_scattering.csv`, `blood_anisotropy.csv` |
| `dumani_2017_gcau` | `pa_normalized.csv` |

The tissue-composition catalog preserves Wang Table 2 patient data in
`data/tissue_composition/curated/wang_2010_breast_composition/table2_patient_composition.csv`.
Patient 1 values are explicitly recorded as fractions in `parameters.toml`;
the table is not loaded at runtime. Historical MATLAB fractions 0.20/0.80 and
0.32/0.68 remain historical provenance only, with no established reproducible
conversion from Wang's measurements. Jacques Table 3
(`jacques_2013_tissue_composition/table3_tissue_composition.csv`) is not a runtime
input. Historical derived optical files are also not used as inputs.

## Scientific limits before transport integration

- Dumani workbook-to-experiment attribution and absolute PA calibration remain
  unresolved; eta has only its effective model meaning.
- Friebel digitized curve identity remains unresolved. The published conditions
  include oxygenation >99%; scattering/g are used unchanged despite phantom
  sO2=0.75. No oxygenation or hematocrit adjustment is inferred.
- Ghosh constant mappings and Peters/Jacques extrapolation must be accepted for
  the experiment; changing to analytic fits is a separate model decision.
- Recovered Hb, water and fat sources do not establish exact identity with all
  historical MATLAB input files. No bit-for-bit numerical agreement is claimed.
- Supplied wavelengths are evaluated directly from the source PCHIP curves.
  The historical 1 nm intermediate grid belonged to wavelength selection and
  is not recreated. Historical integer-nm selections sample the same curves;
  fractional-nm queries may differ from double interpolation via that grid.
- Before connecting a transport backend, explicitly reconcile its units,
  material-label interface, axes, and use of total mu_s. No Monte Carlo or
  detector code is changed here.

Tests use invented spectra and a temporary synthetic catalog; they require no
private scientific datasets. Run `python -m pytest` from the repository root.
