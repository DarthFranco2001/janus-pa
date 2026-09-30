# Optical properties of vascular_tumor_gcau_v1

The pipeline is:

```text
curated optical tables + parameters.toml
    -> load_optical_data / load_optical_parameters
    -> select_gcau_wavelength_pair(data, criterion=...)
    -> compose_optical_properties(requested wavelengths, ..., eta=...)
    -> three base materials + additive GC absorption
geometry masks + composition + wavelength index
    -> build_optical_maps -> mu_a, mu_s, g (x, y, z)
```

## Use

```python
from janus_pa.phantoms.vascular_tumor_gcau_v1.build_geometry import build_geometry
from janus_pa.phantoms.vascular_tumor_gcau_v1.optical_properties import (
    build_optical_maps,
    compose_optical_properties,
    load_optical_data,
    load_optical_parameters,
    select_gcau_wavelength_pair,
)

data = load_optical_data()
parameters = load_optical_parameters()
pair = select_gcau_wavelength_pair(data, criterion="agent_vs_background")
properties = compose_optical_properties(
    [pair.lambda_plus_nm, pair.lambda_minus_nm], data, parameters, eta=0.30
)
assert properties.eta == 0.30
geometry = build_geometry()
maps_plus = build_optical_maps(geometry, properties, wavelength_index=0)
maps_minus = build_optical_maps(geometry, properties, wavelength_index=1)
```

Composition can also consume a supplied pair. Scalar composition, e.g. at `810.0`, requires no
map index. For array composition, each call explicitly selects one element and
returns three 3-D arrays with exactly the geometry shape. Maps are writable;
composition arrays are copied and read-only. Geometry masks are never modified.

In a source checkout, data lookup is independent of the working directory.
Installed packages must pass `data_root=Path(...)` pointing to the external
`data` directory. Private data are not bundled, downloaded or reconstructed.
The loader checks required catalog entries and canonical column units; run
`python scripts/data_catalog.py --validate` for full catalog integrity checks.
Callers can instead construct `OpticalData` from `PchipSpectrum` objects and
`BreastScatteringFit` parameters for the two breast regions.

## Responsibilities and historical choices

Kernel modules contain broadcasting absorption multiplication/summation,
reduced-to-total scattering, 1-D PCHIP, tissue-agnostic power-law evaluation,
and generic dual-wavelength selection. `PchipSpectrum` retains source
samples and `support_nm`. Its default policy raises outside that support;
`extrapolation="pchip"` explicitly enables endpoint-polynomial extrapolation.
No unit conversions occur in this pipeline. Wavelengths are nm, coefficients
are m^-1, molar absorption is m^2/mol, and concentration is mol/m^3.

Active phantom composition:

| Region | Absorption | Scattering and anisotropy |
| --- | --- | --- |
| Background breast tissue (`adipose`) | 0.218 water + 0.806 fat | Jacques Eq. 1, Peters adipose fit; converted to total scattering with Ghosh normal g |
| Tumor (`carcinoma`) | 0.313 water + 0.663 fat | Jacques Eq. 1, Peters carcinoma fit; converted to total scattering with Ghosh malignant g |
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

`parameters.toml` also contains the GC anchor 680 nm. Tabulated source spectra
default to `extrapolation="error"` in `OpticalParameters`.
`eta` is an experimental input and is absent from both this table and
`OpticalParameters`. It is a required keyword-only argument of
`compose_optical_properties`, with no default: pass `eta=0.0` deliberately for
the control. It must be a finite real numeric scalar in [0, 1]; booleans are
rejected. Each returned `PhantomOpticalProperties` retains the supplied loading
factor in `properties.eta`, alongside the phantom parameter snapshot.

## Breast reduced scattering: published Jacques/Peters fit

The phantom uses [Jacques 2013 Eq. 1](https://omlc.org/news/dec14/Jacques_PMB2013/index.html):

```text
mu_s_prime(lambda) = a * (lambda / 500 nm)**(-b)
mu_s(lambda) = mu_s_prime(lambda) / (1 - g)
```

The loader selects the specific Peters-attributed Table 1 entries from
`jacques_2013_tissue_review/table1_published_scattering_fits.csv`, checking
`source_row_index`, `source_tissue_label` and `source_reference_label`:

| Phantom region | Table 1 row | Source tissue label | Source reference label | Published rounded a (cm^-1) | Published rounded b |
| --- | ---: | --- | --- | ---: | ---: |
| Background (`adipose`) | 52 | adipose breast | Peters et al 1990 | 10.6 | 0.520 |
| Carcinoma | 50 | carcinoma breast | Peters et al 1990 | 20.7 | 1.487 |

Runtime evaluation reads the full-precision curated fields `eq1_a_m_inv`,
`eq1_b`, and `reference_wavelength_nm` (500 nm). The amplitude is already in
canonical m^-1: no additional factor of 100 is applied. The rounded values
above identify the entries; they are not runtime constants. These are individual
fits preserved from the distributor's Table 1 MAT file, not the grouped breast
means of Table 2. No new fit is estimated, and Eq. 2 is not used. See the
[Jacques catalog provenance](../../../../../data/optical_properties/sources/jacques_2013_tissue_review/metadata.toml)
and the [Peters subset provenance](../../../../../data/optical_properties/sources/peters_jacques_breast_scattering/metadata.toml).

The original recovered samples at **540, 700 and 900 nm** remain in `data/`
and are no longer loaded for runtime breast composition. `BreastScatteringFit`
retains their fixed `(540, 900)` interval as `source_sample_support_nm`; the
same interval appears under each breast entry in `properties.source_support_nm`.
This metadata describes the recovered sample support, not an analytic validity
interval. In particular, evaluation at **944 nm is an extrapolated model
prediction beyond that support**. The analytic equation does not establish
unlimited spectral validity, and its evaluation is independent of the tabulated
source extrapolation policy.

### Breast anisotropy: constant Ghosh phantom assumptions

The loader reads Ghosh's source values unchanged from the curated catalog:

- Normal breast maps to internal background/adipose: `g = 0.88`.
- Malignant breast maps to carcinoma/tumor: `g = 0.96`.

Both are wavelength-independent phantom assumptions. The source estimates are
at 632 nm; they are **not measurements at the active NIR wavelengths 810/944 nm**.
The tissue mapping is also a model adaptation, not an equivalence of source
labels. The [Ghosh provenance](../../../../../data/optical_properties/sources/ghosh_2001_breast_anisotropy/metadata.toml)
is separate from the Peters/Jacques reduced-scattering provenance. The active
model combines Jacques Eq. 1 `mu_s_prime(lambda)` with these constant Ghosh
values through `mu_s(lambda) = mu_s_prime(lambda) / (1 - g)`.

[Xu 2017](../../../../../data/optical_properties/sources/xu_2017_pprm_breast/metadata.toml)
is retained only as provenance and a possible future full-scattering-model
alternative. PPRM is not implemented or used in this version, and Xu-derived
`g(lambda)` is not mixed with the Jacques/Peters reduced-scattering model.

### Tabulated source support

The local curated spectra cover both 810 and 944 nm, and Hb and GC cover the
680 nm anchor. No active tabulated source needs PCHIP extrapolation for this pair:

| Source | Sample support (nm; endpoints shown approximately) |
| --- | --- |
| Hb / HbO2 | 250–1000 |
| Water | 200–200000 |
| Fat | 428.905–1097.92 |
| Friebel total scattering | 263.282–1090.212 |
| Friebel anisotropy | 263.232–1083.828 |
| GC normalized PA | 680–970 |

The historical `extrapolation="pchip"` setting is therefore removed from
`parameters.toml`. The default `"error"` policy rejects tabulated queries or
anchors outside their source support. An explicit `OpticalParameters` override
can still permit PCHIP endpoint-polynomial extrapolation; physical validation
continues to reject negative coefficients and invalid g. The original sample
supports and parameter snapshot remain available in the composed result.

## Dual-wavelength spectral selection

`kernel.spectra.select_dual_wavelength_pair(wavelengths_nm, target, backgrounds,
criterion=...)` shares one max-min optimizer between two admissibility policies
from `criterio-optimo.pdf` (H5 / Eq. 4 and Eq. 21). Every coefficient must be
finite and strictly positive, with at least one background. For each ordered
pair `(lambda_plus, lambda_minus)`, both policies maximize the same objective:

```text
S_mn = [epsilon_m(lambda_plus) / epsilon_n(lambda_plus)]
     * [epsilon_n(lambda_minus) / epsilon_m(lambda_minus)]
J_m = min_{n != m} S_mn
```

- `relative_order` (default, H5): distinct wavelengths, with
  `epsilon_m(lambda_plus) > epsilon_m(lambda_minus)` and
  `epsilon_n(lambda_plus) < epsilon_n(lambda_minus)` for every background.
- `agent_vs_background` (Eq. 21, conference restriction):
  `epsilon_m(lambda_plus) > epsilon_n(lambda_plus)` and
  `epsilon_m(lambda_minus) < epsilon_n(lambda_minus)` for every background.

All comparisons are strict. These are different admissible sets; neither
policy adds the other policy's restrictions. All ordered admissible pairs are
evaluated. Exact ties choose the smallest plus index, then the smallest minus
index on the supplied increasing grid, rather than MATLAB column-major indexing.
An empty set raises `NoAdmissiblePairError`. The frozen result contains the pair,
indices, criterion, `score`, admissible-pair count, and individual competitor
scores in background input order.

The phantom wrappers `select_gcau_wavelength_pair(data, criterion=...)` and
`select_gcau_wavelength_pairs(data)` supply effective GC as target and Hb/HbO2
as backgrounds, in that order. The latter returns a dictionary keyed by both
criterion names and fails if either admissible set is empty. They use the
existing effective anchor `kappa_Hb(680) * P_N(lambda) / P_N(680)` and evaluate
the loaded PCHIP spectra without extrapolation. Candidate wavelengths are all
integer nm in the intersection of the Hb, HbO2 and GC supports (rounding the
lower bound up and the upper bound down): currently 680 through 970 nm with a
1 nm step. The 680 nm anchor must itself lie in Hb and GC support.

Reference verification on the current local curated catalog:

| Criterion | lambda_plus (nm) | lambda_minus (nm) | J_m | Admissible pairs |
| --- | --- | --- | --- | --- |
| `relative_order` | 810 | 931 | 1.9887827962 | 7998 |
| `agent_vs_background` | 810 | 944 | 2.1820200257 | 11470 |

Dominance reproduces the recovered MATLAB conference selection, approximately
2.182, without hardcoded outputs or a bitwise MATLAB requirement. The historical
`finalVersion.mlx` selection uses the common 1 nm grid, strict dominance masks
and the same max-min objective. The relative-order optimum differs because
810/944 does not satisfy H5: Hb absorption at 944 nm is below that at 810 nm.

Selection precedes optical composition and optical transport. Concentrations,
`eta`, blood oxygenation/composition, Wang water/fat fractions, scattering,
Ghosh anisotropy and geometry do not enter this step. The dominance admissible
set does depend on the effective spectral reference scale, so the Hb@680 rule
is preserved. As emphasized by the PDF's fixed-concentration counterexample,
maximizing `J_m` optimizes relative spectral separation under its assumptions;
it does **not** guarantee optimal detectability at fixed agent concentration.
No concentration-dependent optimization or transport is performed here.

## Effective GC loading and planned experiment

The available GC-AuNP data provide a relative PA spectral shape `P_N(lambda)`.
Hb at 680 nm defines its effective optical reference scale:

```text
kappa_GC_eff(lambda) = kappa_Hb(680 nm) * P_N(lambda) / P_N(680 nm)
C_GC_eff(eta) = eta * C_tHb,  0 <= eta <= 1
mu_a_GC(lambda; eta) = eta * C_tHb * kappa_GC_eff(lambda)
```

The anchor PA must be positive. `eta` is an **effective contrast-agent loading
factor**. The Hb anchoring is a modeling reference; it does not constitute an
absolute nanoparticle molar-extinction or concentration calibration. Dumani
workbook-to-experiment attribution and absolute PA calibration remain unresolved.
At `eta=1`, the effective concentration scale equals the nominal total-Hb
reference concentration and `mu_a_GC(680 nm) = C_tHb * kappa_Hb(680 nm)`.
This does **not** imply an actual GC-AuNP concentration of 2.32558 mol/m^3.
No physical nanoparticle molarity can be inferred from this effective scale
without an independent absolute calibration.

GC adds absorption without displacing carcinoma components. At `eta=0`, its
contribution is zero and deposition absorption equals carcinoma absorption.
Changing `eta` leaves the background, carcinoma and blood base properties,
all scattering coefficients `mu_s`, and anisotropy `g` unchanged.

The planned experiment uses this exact **17-value loading grid**, matching the
historical executable MATLAB vector described in the recovered audit:

```text
[0.0, 0.0025, 0.005, 0.01, 0.02, 0.03, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]
```

This is an experiment-level grid, not a phantom parameter. Each call to
`compose_optical_properties(...)` still requires one scalar keyword-only `eta`.
The grid defines **17 loading conditions of the same phantom realization**,
with the same geometry, masks, and tissue composition. Matching the historical
executable vector does not imply that every historical notebook executed every
value.

Changing `eta` changes `mu_a`, so optical transport must be recomputed for each
loading condition. Fluence depends on absorption; therefore `p0` cannot be
obtained by simple linear rescaling of a single transport result. The sweep is
documented here as a planned experiment; this module does not run experiments,
execute Monte Carlo loops, or create phantom files.

## Spatial assignment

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
| `jacques_2013_tissue_review` | `table1_published_scattering_fits.csv` (Peters rows 52 and 50, Eq. 1 fields) |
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
- The Jacques Eq. 1 model is selected for the specific Peters entries. Its
  applicability outside recovered sample support and the separate Ghosh
  constant-g assumption remain scientific limits of the experiment.
- Recovered Hb, water and fat sources do not establish exact identity with all
  historical MATLAB input files. No bit-for-bit numerical agreement is claimed.
- Tabulated spectra are evaluated directly from their PCHIP curves; breast
  reduced scattering is evaluated directly from the analytic fit.
  The historical 1 nm grid is recreated only for wavelength selection.
  Composition evaluates the original spectra directly. Integer-nm selections sample the same curves;
  fractional-nm queries may differ from double interpolation via that grid.
- Before connecting a transport backend, explicitly reconcile its units,
  material-label interface, axes, and use of total mu_s. No Monte Carlo or
  detector code is changed here.

Tests use invented spectra and a temporary synthetic catalog; they require no
private scientific datasets. Run `uv run pytest -q` from the repository root.
The optional local reference test is enabled with
`JANUS_PA_DATA_ROOT=/path/to/janus-pa/data uv run pytest -q
tests/test_phantom_spectral_selection.py`. An explicitly configured missing or
malformed catalog fails the test; only an unset variable skips it. Private
catalog files are neither bundled nor changed by these tests.
