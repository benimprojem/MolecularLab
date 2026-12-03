"""Integrity checks for the offline bundled materials library."""
from molecular_lab.materials.library import (
    MANIFEST_FORMAT,
    load_bundled_library_manifest,
    validate_bundled_library,
)


def test_bundled_library_manifest_has_unique_source_licensed_records():
    manifest = load_bundled_library_manifest()
    assert manifest["format"] == MANIFEST_FORMAT
    assert manifest["checksum_algorithm"] == "SHA-256"
    assert manifest["record_count"] == 21
    ids = [record["record_id"] for record in manifest["records"]]
    paths = [record["file"] for record in manifest["records"]]
    assert len(ids) == len(set(ids))
    assert len(paths) == len(set(paths))
    assert all(record["license"] for record in manifest["records"])
    assert all(record["source"] for record in manifest["records"])
    assert all(record["checksum"]["algorithm"] == "sha256" for record in manifest["records"])


def test_every_bundled_library_file_matches_its_sha256_and_size():
    assert validate_bundled_library() == ()
