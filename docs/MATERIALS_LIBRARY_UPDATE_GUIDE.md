# Materials Library Update Guide

This guide is the required procedure for adding or changing bundled scientific reference data.

## 1. Source and scientific review

1. Prefer primary crystallographic records, trusted scientific databases and peer-reviewed references.
2. Record the exact source URL/record ID, original authorship, access date and the source's redistribution license.
3. Do not infer a phase, polymorph, temperature, pressure, bonding role or material property from an element starter set.
4. If a source omits measurement conditions, record them as unknown/not stated. Do not fill them with assumed room-temperature values.
5. Keep source evidence distinct from calculated/generated values and preserve units for every numeric property.

## 2. Add the data record

- Structure files belong in `molecular_lab/materials/data/structures/`.
- Use complete periodic unit cells for the declared space group and explicit fractional coordinates.
- Keep `structure_id`, space group, source citation and licensing notes in the structure record.
- Add or update the corresponding record in `molecular_lab/materials/data/material_catalog.json`: formula, elements, material class, phase, structure type, space group, conditions, tags, license, source, structure path and unit-bearing properties.
- Add source-backed element facet evidence to `chemistry/data/element_research_facets.json` only when the new record supports a specific facet. Unknown facets remain unknown.
- For pseudopotentials/PAW data, keep the asset's license separate from the repository code license and include its full license text or an explicit provisioning reference.

## 3. Update the manifest

Update `molecular_lab/materials/data/library_manifest.json` for every added, replaced or removed packaged file:
- stable unique `record_id`
- repository-relative `file` path
- SHA-256 and exact byte size
- source and redistribution license
- validation state and relevant test/solver workflow

Increment `record_count` and update the ISO-date `version` when the dataset release changes. Never reuse a record ID for a scientifically different phase or source record.

## 4. Validate before committing

Run the offline validator:

```bash
python -m molecular_lab.materials.library --validate
```

It must report `valid: true`, the expected manifest version and zero errors. Then run the Python and Qt suites. If a recipe or solver input changed, run the relevant real QE/GPAW workflow and record the solver version, setup/pseudopotential identity, convergence settings and output artifacts.

## 5. Release and changelog

Append a dated entry to `docs/MATERIALS_LIBRARY_CHANGELOG.md`, update the project status/roadmap, and preserve prior manifest versions in Git history. Do not download, substitute or silently refresh scientific data at application runtime.

## Runtime and license boundaries

- The bundled baseline must load and validate without network access.
- External source adapters are optional and must not gate access to bundled records.
- The silicon QE UPF is a separately licensed GPL-2.0-or-later data asset.
- The GPAW recipe currently references an installed `gpaw-data` PAW setup package; that package is not bundled and is not described as offline-ready.
