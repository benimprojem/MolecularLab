"""Interactive Qt/OpenGL-backed Fermi-surface triangle viewer.

Input JSON format: molecular-lab-fermi-surface-mesh/v1 with a non-empty
"bands" list; each band has "band_index" and "triangles" (3 vertices × 3
coordinates). Coordinates may be fractional reciprocal coordinates; an
optional reciprocal_lattice_vectors_inv_angstrom converts them to Cartesian.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from PySide6.QtCore import QPoint, Qt
from PySide6.QtGui import QColor, QPainter, QPolygonF
from PySide6.QtOpenGLWidgets import QOpenGLWidget
from PySide6.QtWidgets import QFileDialog, QHBoxLayout, QLabel, QPushButton, QVBoxLayout, QWidget


class FermiSurfaceView(QOpenGLWidget):
    """Rotatable, zoomable triangular Fermi-surface mesh viewer."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._triangles: list[tuple[np.ndarray, int]] = []
        self._center = np.zeros(3)
        self._scale = 1.0
        self._rotation = np.eye(3)
        self._last_pos = QPoint()
        self.setMinimumSize(320, 240)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

    @property
    def triangle_count(self) -> int:
        return len(self._triangles)

    def clear_mesh(self):
        self._triangles.clear()
        self._center = np.zeros(3)
        self._scale = 1.0
        self._rotation = np.eye(3)
        self.update()

    def load_mesh(self, path: str | Path) -> int:
        document = json.loads(Path(path).read_text(encoding="utf-8"))
        if not isinstance(document, dict) or document.get("format") != "molecular-lab-fermi-surface-mesh/v1":
            raise ValueError("Unsupported Fermi-surface mesh format")
        bands = document.get("bands")
        if not isinstance(bands, list) or not bands:
            raise ValueError("Mesh must contain at least one band")
        reciprocal = document.get("reciprocal_lattice_vectors_inv_angstrom")
        transform = np.asarray(reciprocal, dtype=float) if reciprocal is not None else np.eye(3)
        if transform.shape != (3, 3) or not np.isfinite(transform).all():
            raise ValueError("Reciprocal lattice matrix must be finite 3×3")
        parsed = []
        for band in bands:
            if not isinstance(band, dict) or isinstance(band.get("band_index"), bool):
                raise ValueError("Each band needs an integer band_index")
            index = band.get("band_index")
            if not isinstance(index, int) or index < 1:
                raise ValueError("band_index must be a positive integer")
            for triangle in band.get("triangles", []):
                vertices = np.asarray(triangle, dtype=float)
                if vertices.shape != (3, 3) or not np.isfinite(vertices).all():
                    raise ValueError("Each triangle must contain three finite 3D vertices")
                parsed.append((vertices @ transform, index))
        if not parsed:
            raise ValueError("No triangles were found in the mesh")
        points = np.concatenate([item[0] for item in parsed], axis=0)
        self._center = (points.min(axis=0) + points.max(axis=0)) / 2.0
        span = float(np.max(points.max(axis=0) - points.min(axis=0)))
        if span <= 1e-12:
            raise ValueError("Mesh has zero spatial extent")
        self._scale = 1.8 / span
        self._triangles = parsed
        self._rotation = np.eye(3)
        self.update()
        return len(parsed)

    def reset_view(self):
        self._rotation = np.eye(3)
        self.update()

    def paintGL(self):
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.fillRect(self.rect(), QColor("#101820"))
        if not self._triangles:
            painter.setPen(QColor("#d7e2ea"))
            painter.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter,
                            "Open a Fermi-surface mesh JSON")
            painter.end()
            return
        width, height = self.width(), self.height()
        size = min(width, height) * 0.43 * self._scale
        projected = []
        for vertices, band in self._triangles:
            rotated = (vertices - self._center) @ self._rotation.T
            screen = [(width / 2 + point[0] * size,
                       height / 2 - point[1] * size,
                       point[2]) for point in rotated]
            depth = sum(point[2] for point in screen) / 3
            projected.append((depth, band, screen))
        projected.sort(key=lambda item: item[0])
        for depth, band, screen in projected:
            shade = max(55, min(220, int(145 + depth * 35)))
            palette = ((65, 174, 240), (255, 174, 66), (124, 220, 145),
                       (220, 116, 220), (242, 220, 100))
            base = palette[(band - 1) % len(palette)]
            color = QColor(*(max(0, min(255, int(channel * shade / 160)))
                             for channel in base))
            polygon = QPolygonF()
            for x, y, _ in screen:
                from PySide6.QtCore import QPointF
                polygon.append(QPointF(x, y))
            painter.setPen(Qt.PenStyle.NoPen)
            painter.setBrush(color)
            painter.drawPolygon(polygon)
        painter.setPen(QColor("#d7e2ea"))
        painter.drawText(12, 22, f"Fermi surface · {len(projected)} triangles · drag to rotate")
        painter.end()

    def mousePressEvent(self, event):
        self._last_pos = event.position().toPoint()
        event.accept()

    def mouseMoveEvent(self, event):
        current = event.position().toPoint()
        delta = current - self._last_pos
        self._last_pos = current
        if event.buttons() & Qt.MouseButton.LeftButton:
            ax, ay = np.radians(delta.y()), np.radians(delta.x())
            rx = np.array([[1, 0, 0], [0, np.cos(ax), -np.sin(ax)],
                           [0, np.sin(ax), np.cos(ax)]])
            ry = np.array([[np.cos(ay), 0, np.sin(ay)], [0, 1, 0],
                           [-np.sin(ay), 0, np.cos(ay)]])
            self._rotation = ry @ rx @ self._rotation
            self.update()
        event.accept()

    def wheelEvent(self, event):
        factor = 1.12 if event.angleDelta().y() > 0 else 1 / 1.12
        self._scale = max(0.15, min(12.0, self._scale * factor))
        self.update()
        event.accept()


class FermiSurfacePanel(QWidget):
    """File-backed mesh panel, separate from solver execution."""

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        controls = QHBoxLayout()
        self.open_button = QPushButton("Open Mesh JSON")
        self.reset_button = QPushButton("Reset View")
        self.status = QLabel("No Fermi-surface mesh loaded.")
        self.status.setWordWrap(True)
        controls.addWidget(self.open_button)
        controls.addWidget(self.reset_button)
        layout.addLayout(controls)
        layout.addWidget(self.status)
        self.view = FermiSurfaceView()
        layout.addWidget(self.view, stretch=1)
        self.open_button.clicked.connect(self.open_mesh)
        self.reset_button.clicked.connect(self.view.reset_view)

    def open_mesh(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open Fermi-surface mesh", "", "Fermi mesh JSON (*.json)"
        )
        if not path:
            return
        try:
            count = self.view.load_mesh(path)
        except (OSError, ValueError, json.JSONDecodeError) as exc:
            self.status.setText(f"Cannot load mesh: {exc}")
            return
        self.status.setText(f"{Path(path).name} · {count} triangles · read-only visualization")
