"""Project metadata and safe structure-file discovery for the desktop UI."""
from __future__ import annotations
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

PROJECT_FILE = ".molecular-lab/project.json"
PROJECT_FORMAT = "molecular-lab-project/v1"

@dataclass(frozen=True, slots=True)
class Project:
    root: Path
    name: str
    structure_files: tuple[Path, ...]

    @classmethod
    def open(cls, root: str | Path) -> "Project":
        project_root = Path(root).expanduser().resolve()
        if not project_root.is_dir():
            raise ValueError(f"project folder does not exist: {project_root}")
        manifest = project_root / PROJECT_FILE
        if not manifest.is_file():
            raise FileNotFoundError(f"project metadata not found: {manifest}. Initialize this folder as a Molecular Lab project first.")
        try:
            data: Any = json.loads(manifest.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise ValueError(f"cannot read project metadata: {exc}") from exc
        if not isinstance(data, dict) or data.get("format") != PROJECT_FORMAT:
            raise ValueError(f"unsupported project metadata format; expected {PROJECT_FORMAT}")
        name, paths = data.get("name"), data.get("structure_files", [])
        if not isinstance(name, str) or not name.strip():
            raise ValueError("project name must be a non-empty string")
        if not isinstance(paths, list) or any(not isinstance(p, str) or not p.strip() for p in paths):
            raise ValueError("structure_files must be a list of non-empty relative paths")
        structures = []
        for relative in paths:
            candidate = Path(relative)
            if candidate.is_absolute():
                raise ValueError(f"structure path must be relative: {relative}")
            resolved = (project_root / candidate).resolve()
            try:
                resolved.relative_to(project_root)
            except ValueError as exc:
                raise ValueError(f"structure path escapes project folder: {relative}") from exc
            if not resolved.is_file():
                raise FileNotFoundError(f"structure file not found: {relative}")
            structures.append(resolved)
        if len(structures) != len(set(structures)):
            raise ValueError("structure_files contains duplicate paths")
        return cls(project_root, name.strip(), tuple(structures))

def initialize_project(root: str | Path, name: str | None = None) -> Path:
    project_root = Path(root).expanduser().resolve()
    if not project_root.is_dir():
        raise ValueError(f"project folder does not exist: {project_root}")
    manifest = project_root / PROJECT_FILE
    if manifest.exists():
        raise FileExistsError(f"project metadata already exists: {manifest}")
    project_name = (name or project_root.name).strip()
    if not project_name:
        raise ValueError("project name cannot be empty")
    manifest.parent.mkdir(parents=True, exist_ok=True)
    manifest.write_text(json.dumps({"format": PROJECT_FORMAT, "name": project_name, "structure_files": []}, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return manifest
