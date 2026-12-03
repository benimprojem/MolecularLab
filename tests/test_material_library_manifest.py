"""Integrity checks for the offline bundled materials library."""
import json
import subprocess
import sys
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



def test_offline_library_validation_cli_emits_versioned_json_report():
    result = subprocess.run(
        [sys.executable, "-m", "molecular_lab.materials.library", "--validate"],
        check=False,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    report = json.loads(result.stdout)
    assert report["valid"] is True
    assert report["record_count"] == 21
    assert report["version"] == "2026.12.03"
    assert report["errors"] == []
