# Van Veen mammalian-fat absorption

The original, unrounded OMLC spectrum for purified oil from pig lard, associated with the 2004 OSA meeting paper.

[Machine-readable provenance](metadata.toml)

## Evidence and use

- [primary publication](https://omlc.org/spectra/fat/vanveen04.pdf): Results, p.2 and Figure 1: scattering-corrected absorption of purified pig-lard oil, averaged over 37 and 60 degrees C.
- [distributor documentation](https://omlc.org/spectra/fat/): Spectrum description and original-data download link.

## Interpretation

- This is fat.orig.txt, not the rounded whole-nanometer OMLC variant.
- The material is not directly measured human breast adipose tissue; assigning it to that tissue is a model assumption.
- Do not treat all 1023 rows as belonging to a single verified temperature.
- The published Figure 1 averages 37 and 60 degrees C. The exact original TXT is not explicitly tied to that average by a file-specific temperature statement.

## Remaining limitations

- Confirm the exact measurement/temperature combination behind this unrounded downloadable TXT; the published figure average alone does not establish file identity.
- Resolve TXT rights separately from proceedings-paper rights and numerical-spectrum rights.

## References

- [R. L. P. van Veen, H. J. C. M. Sterenborg, A. Pifferi, A. Torricelli and R. Cubeddu. Determination of VIS-NIR absorption coefficients of mammalian fat, with time- and spatially resolved diffuse reflectance and transmission spectroscopy. Biomedical Topical Meeting, OSA Technical Digest, SF4 (2004).](https://doi.org/10.1364/BIO.2004.SF4) DOI: `10.1364/BIO.2004.SF4`.
- [OMLC mammalian fat absorption: methods and original data download.](https://omlc.org/spectra/fat/) DOI: `unknown`.

## Local files and acquisition

Exact SHA-256 identities, byte counts, shared storage paths and file-specific rights decisions are in [metadata.toml](metadata.toml).

- `fat_txt`: `van_veen_fat_absorption_original.txt`. [Distributor](https://omlc.org/spectra/fat/fat.orig.txt). Current publication flag: false.

## Dataset mapping

| Dataset ID | Source units | Records | Source locator |
| --- | --- | ---: | --- |
| fat_absorption | m^-1 | 1023 | Numeric wavelength and absorption columns in TXT |

## Publication boundary

Originals, extracted tables and numerical model artifacts stay in ignored local layers. Authored provenance can be versioned. Scientific verification does not change the earlier rights decision; uncertain permission does not mean a proven prohibition.
