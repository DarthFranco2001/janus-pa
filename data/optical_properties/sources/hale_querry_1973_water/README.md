# Hale–Querry water absorption via OMLC

An OMLC absorption table based on the Hale–Querry compilation of water optical constants; the article and recovered TXT describe different representations.

[Machine-readable provenance](metadata.toml)

## Evidence and use

- [distributor primary abstract](https://omlc.org/spectra/water/abs/hale73.html): Abstract: water at 25 degrees C; manually smoothed literature compilation and Kramers–Kronig analysis.

## Interpretation

- The publication reports dimensionless n and k; the recovered TXT reports mu_a in cm^-1.
- mu_a = 4*pi*k/lambda requires coherent units. The exact historical transformation producing OMLC rows remains unresolved.
- The full spectrum must not be classified as direct measurements made by Hale and Querry.
- A value tabulated at 810 nm in the TXT is not proof of tabulation at that wavelength in the original article.
- The recovered file already supplies absorption; multiply cm^-1 by 100 only. Do not apply 4*pi*k/lambda again.

## Remaining limitations

- Document the exact OMLC transformation and row provenance.
- Resolve redistribution permission for the TXT and extracted numerical table.

## References

- [G. M. Hale and M. R. Querry. Optical Constants of Water in the 200-nm to 200-μm Wavelength Region. Applied Optics 12(3), 555–563 (1973).](https://doi.org/10.1364/AO.12.000555) DOI: `10.1364/AO.12.000555`.
- [OMLC water absorption data, hale73.txt, attributed to Hale and Querry (1973).](https://omlc.org/spectra/water/data/hale73.txt) DOI: `unknown`.

## Local files and acquisition

Exact SHA-256 identities, byte counts, shared storage paths and file-specific rights decisions are in [metadata.toml](metadata.toml).

- `water_txt`: `hale_querry_water_absorption.txt`. [Distributor](https://omlc.org/spectra/water/data/hale73.txt). Current publication flag: false.

## Dataset mapping

| Dataset ID | Source units | Records | Source locator |
| --- | --- | ---: | --- |
| water_absorption | cm^-1 | 231 | Numeric wavelength and absorption columns in TXT |

## Publication boundary

Originals, extracted tables and numerical model artifacts stay in ignored local layers. Authored provenance can be versioned. Scientific verification does not change the earlier rights decision; uncertain permission does not mean a proven prohibition.
