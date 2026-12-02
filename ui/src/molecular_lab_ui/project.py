"""Project metadata and safe structure-file discovery for the desktop UI."""
from __future__ import annotations
import json
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from molecular_lab.structures.io import read_crystal_structure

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

    def add_structure_file(self, source: str | Path) -> "Project":
        """Validate and register a crystal JSON file, copying external files into the project."""
        source_path = Path(source).expanduser().resolve()
        read_crystal_structure(source_path)
        try:
            relative = source_path.relative_to(self.root)
            destination = source_path
        except ValueError:
            destination_dir = self.root / "structures"
            destination_dir.mkdir(parents=True, exist_ok=True)
            destination = destination_dir / source_path.name
            counter = 2
            while destination.exists():
                destination = destination_dir / f"{source_path.stem}_{counter}{source_path.suffix}"
                counter += 1
            shutil.copy2(source_path, destination)
            relative = destination.relative_to(self.root)
        relative_text = relative.as_posix()
        manifest = self.root / PROJECT_FILE
        data = json.loads(manifest.read_text(encoding="utf-8"))
        existing = data.get("structure_files", [])
        if relative_text in existing:
            raise ValueError(f"structure is already in this project: {relative_text}")
        existing.append(relative_text)
        data["structure_files"] = existing
        temporary = manifest.with_suffix(manifest.suffix + ".tmp")
        temporary.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        temporary.replace(manifest)
        return Project.open(self.root)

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
