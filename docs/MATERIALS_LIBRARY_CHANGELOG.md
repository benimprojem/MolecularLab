# Materials Library Changelog

## 2026.12.03 — Initial offline reference baseline

- Added 14 normalized crystal structures: Si-I, eight elemental COD structures, and five compound/mineral COD structures.
- Added a 14-record material catalog with structured formula, element, class, phase, structure type, space group, conditions, tags, source/license and unit-bearing lattice/cell-volume metadata.
- Added a 21-record SHA-256 library manifest and offline validator/CLI.
- Bundled the silicon PBE UPF under GPL-2.0-or-later with its license text and third-party notice.
- Added verified QE 7.6 fat-band and GPAW 26.11.0 SCF smoke recipes. GPAW's `gpaw-data` PAW setup package remains an external runtime dependency.
- Added NIST molecular-species and COD compound-crystal element facet evidence; unknown facets remain explicit and non-negative.
- Added default bundled-catalog UI loading, non-destructive project overlays, and formula/element/class/phase/tag/property/evidence/structure-availability filters.
- Validation: Python 496 passed/5 skipped with RDKit and 491 passed/10 skipped without RDKit; Qt/OpenGL 20 passed; offline manifest CLI passed; real QE 7.6 fat-band and convergence workflows plus GPAW 26.11.0 silicon smoke workflow passed.
