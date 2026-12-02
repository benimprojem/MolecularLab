# Material candidate catalog format

Version: `molecular-lab-material-catalog/v1`

The first Material Discovery increment uses a local, explicitly imported JSON
catalog at `.molecular-lab/materials.json`. It does not query external
databases or generate property values.

Each candidate has a stable `material_id`, formula text, element-symbol list,
optional project-relative structure path, evidence category, source and notes.
Recorded properties are numeric values with an exact unit, evidence category,
source reference and method. Missing properties remain unknown and are not
filled by inference.

Evidence categories:

- `generated`: a generated candidate/design or unverified structure record
- `calculated`: a result from a named calculation method
- `literature`: a value reported by a cited publication/database
- `experimentally_validated`: an experimentally measured/validated value with
  a source reference

Property filtering requires the requested property key and exact unit to be
present. Candidates missing the property do not match a numeric constraint.
The comparison UI does not treat values from different methods/settings as
equivalent.

Example record (metadata only; no property values are asserted):

```json
{
  "format": "molecular-lab-material-catalog/v1",
  "candidates": [
    {
      "material_id": "example-material-001",
      "formula": "Si",
      "elements": ["Si"],
      "structure_file": "structures/silicon.json",
      "evidence": "generated",
      "source": "user-import",
      "notes": "Example schema record; not a validated material candidate.",
      "properties": {}
    }
  ]
}
```

The desktop UI imports a catalog, applies formula/required-element filters and
optional property minimum/maximum constraints, then displays candidate details
with provenance. Catalog JSON is validated and atomically copied into the
active project's metadata directory.
