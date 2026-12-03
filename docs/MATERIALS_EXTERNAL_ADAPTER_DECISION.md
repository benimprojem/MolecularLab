# External Materials Data Adapters — Decision

**Decision date:** 2026-12-03  
**Status:** Deferred by design; the offline baseline is authoritative.

## Decision

Do not make live external data adapters a dependency of the initial materials library. The bundled catalog, structures, evidence, license notices, recipes and SHA-256 manifest must remain fully accessible without network access or API credentials.

Current external references (NIST Chemistry WebBook, Crystallography Open Database and cited crystallographic literature) are retained as source URLs and provenance. The application does not silently refresh or replace bundled records from those sources.

## Why adapters are deferred

- The current baseline already supports local discovery and reproducible source attribution.
- NIST/COD records have different access, redistribution and attribution conditions; an adapter must not assume that a web-visible record can be redistributed.
- Materials Project and similar services may require credentials, have rate limits, and return evolving datasets that need explicit snapshot/version handling.
- Live fetches must not make offline calculations or the periodic-element selector unavailable.

## Requirements before enabling any adapter

1. Explicit user opt-in and per-source configuration; credentials must never be embedded in the repository.
2. Source-specific license, attribution, API terms, rate-limit and redistribution review.
3. Versioned cache/snapshot with source record ID, retrieval date, schema version and checksum.
4. Deterministic merge policy: external records are overlays, never silent replacements for bundled records.
5. Clear UI distinction between bundled, cached external, and live external data.
6. Offline mode remains the default and all current tests/workflows pass without network access.

## Scope outcome

MATLIB-08 is considered reviewed and closed for the initial release: no adapter is required now. A future adapter can be added as an optional extension after its source-specific legal and technical review. This decision does not block the offline library or Discovery modes.
