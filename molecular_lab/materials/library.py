"""Offline bundled materials-library manifest and integrity validation."""
from __future__ import annotations

import argparse
import hashlib
import json
import re
from importlib.resources import files

MANIFEST_RESOURCE = "materials/data/library_manifest.json"
MANIFEST_FORMAT = "molecular-lab-library-manifest/v1"
_SHA256 = re.compile(r"^[0-9a-f]{64}$")


def load_bundled_library_manifest() -> dict:
    """Read the packaged manifest; this function never accesses the network."""
    resource = files("molecular_lab").joinpath(*MANIFEST_RESOURCE.split("/"))
    data = json.loads(resource.read_text(encoding="utf-8"))
    if not isinstance(data, dict) or data.get("format") != MANIFEST_FORMAT:
        raise ValueError(f"unsupported bundled library manifest; expected {MANIFEST_FORMAT}")
    records = data.get("records")
    if not isinstance(records, list) or data.get("record_count") != len(records):
        raise ValueError("bundled library manifest record count is invalid")
    ids = [item.get("record_id") for item in records if isinstance(item, dict)]
    paths = [item.get("file") for item in records if isinstance(item, dict)]
    if len(ids) != len(records) or any(not item for item in ids):
        raise ValueError("bundled library manifest contains invalid record IDs")
    if len(ids) != len(set(ids)):
        raise ValueError("bundled library manifest record IDs must be unique")
    if len(paths) != len(set(paths)):
        raise ValueError("bundled library manifest file paths must be unique")
    for record in records:
        checksum = record.get("checksum")
        if not record.get("license") or not record.get("source"):
            raise ValueError(f"record {record['record_id']} needs source and license metadata")
        if not isinstance(record.get("file"), str) or not record["file"].startswith("molecular_lab/"):
            raise ValueError(f"record {record['record_id']} has an unsafe file path")
        if ".." in record["file"].split("/"):
            raise ValueError(f"record {record['record_id']} has an unsafe file path")
        if not isinstance(checksum, dict) or checksum.get("algorithm") != "sha256":
            raise ValueError(f"record {record['record_id']} needs a SHA-256 checksum")
        if not _SHA256.fullmatch(str(checksum.get("value", ""))):
            raise ValueError(f"record {record['record_id']} has an invalid SHA-256 value")
        if not isinstance(checksum.get("size_bytes"), int) or checksum["size_bytes"] < 0:
            raise ValueError(f"record {record['record_id']} has an invalid file size")
    return data


def validate_bundled_library() -> tuple[str, ...]:
    """Return integrity errors for bundled records; an empty tuple means valid."""
    manifest = load_bundled_library_manifest()
    package_root = files("molecular_lab")
    errors = []
    for record in manifest["records"]:
        relative_parts = record["file"].split("/")[1:]
        resource = package_root.joinpath(*relative_parts)
        label = record["record_id"]
        if not resource.is_file():
            errors.append(f"{label}: missing file {record['file']}")
            continue
        raw = resource.read_bytes()
        checksum = record["checksum"]
        if len(raw) != checksum["size_bytes"]:
            errors.append(
                f"{label}: size mismatch (expected {checksum['size_bytes']}, got {len(raw)})"
            )
        actual = hashlib.sha256(raw).hexdigest()
        if actual != checksum["value"]:
            errors.append(f"{label}: SHA-256 mismatch (expected {checksum['value']}, got {actual})")
    return tuple(errors)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Validate the bundled offline materials library.")
    parser.add_argument(
        "--validate", action="store_true",
        help="check every manifest path, byte size and SHA-256 digest",
    )
    args = parser.parse_args(argv)
    if not args.validate:
        parser.error("select --validate")
    manifest = load_bundled_library_manifest()
    errors = validate_bundled_library()
    report = {
        "format": manifest["format"],
        "version": manifest.get("version"),
        "record_count": manifest["record_count"],
        "valid": not errors,
        "errors": list(errors),
    }
    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 0 if not errors else 1


__all__ = [
    "MANIFEST_FORMAT", "MANIFEST_RESOURCE",
    "load_bundled_library_manifest", "validate_bundled_library", "main",
]


if __name__ == "__main__":
    raise SystemExit(main())
