# Third-party data notices

## Silicon PBE ultrasoft pseudopotential

- File: `molecular_lab/materials/data/pseudopotentials/Si.pbe-n-rrkjus_psl.1.0.0.UPF`
- Origin: PSlibrary 1.0.0, distributed in Debian `quantum-espresso-data-sssp 1.3.0-3`
- Generator/author: A. Dal Corso, `atomic` code v5.1
- Functional/type: PBE, scalar-relativistic ultrasoft pseudopotential (USPP)
- License: GPL-2.0-or-later; see `molecular_lab/materials/data/pseudopotentials/LICENSE.GPL-2.0-or-later.txt`
- Source: https://sources.debian.org/data/main/q/quantum-espresso-data-sssp/1.3.0-3/Si.pbe-n-rrkjus_psl.1.0.0.UPF
- Additional copy of the same file: https://github.com/UCL-DDMD/ASE-assignment/blob/main/Si.pbe-n-rrkjus_psl.1.0.0.UPF
- SHA-256: `ae3aefd0811f9499dbc4a72f1f9ae02ef4fc7f3568bf6f559b68668719c69e2b`
- Size: 1,299,382 bytes

This pseudopotential is a separately licensed third-party scientific data file. The repository's MIT license applies to Molecular Lab code and does not relicense this UPF. Preserve this notice and the accompanying GPL license when redistributing the file.

Citation: A. Dal Corso, *Pseudopotentials for density functional theory: methods, concepts, and applications*, Computational Materials Science 95 (2014), 337–350.

## Elemental crystal structures from the Crystallography Open Database

The following normalized conventional-cell JSON structures are derived from COD CIF records:

| Local file | COD record |
|---|---:|
| `fe_alpha_bcc.json` | 9008536 |
| `al_fcc.json` | 9008460 |
| `cu_fcc.json` | 9008468 |
| `mg_hcp.json` | 9008506 |
| `zn_hcp.json` | 9008522 |
| `au_fcc.json` | 9008463 |
| `ag_fcc.json` | 9008459 |
| `c_diamond_cubic.json` | 9008564 |

- Data source: https://www.crystallography.net/cod/
- Data dedication/license: CC0 1.0; see `molecular_lab/materials/data/structures/LICENSE.CC0-1.0.txt`
- Original crystallographic attribution: Wyckoff, R. W. G., *Crystal Structures*, 2nd ed., vol. 1, Interscience Publishers (1963).
- COD record URLs and original attribution are also retained in each structure's `source` field.

The COD data are public domain, but original authorship attribution is preserved. Lattice parameters in these historical records do not specify a measurement temperature; do not treat them as universal temperature-independent constants.

## Initial compound/mineral crystal structures from COD

The following normalized conventional-cell JSON records are derived from COD CIF entries:

| Local file | Material | COD record | Original attribution |
|---|---|---:|---|
| `nacl_halite.json` | Halite (NaCl) | 9008678 | Wyckoff, *Crystal Structures*, 2nd ed., vol. 1 (1963) |
| `mgo_periclase.json` | Periclase (MgO) | 9008671 | Wyckoff, *Crystal Structures*, 2nd ed., vol. 1 (1963) |
| `zns_sphalerite.json` | Sphalerite (ZnS) | 9000107 | Skinner, *American Mineralogist* 46 (1961), 1399–1411 |
| `gaas_zincblende.json` | Gallium arsenide (GaAs) | 9008845 | Wyckoff, *Crystal Structures*, 2nd ed., vol. 1 (1963) |
| `tio2_rutile.json` | Rutile (TiO2) | 9009083 | Wyckoff, *Crystal Structures*, 2nd ed., vol. 1 (1963) |

These structure records are public domain/CC0 under the COD data dedication; the common license text is supplied in `molecular_lab/materials/data/structures/LICENSE.CC0-1.0.txt`. Original citations and COD URLs remain in each structure's `source` field.
