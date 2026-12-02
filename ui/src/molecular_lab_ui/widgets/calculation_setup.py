"""Qt form for constructing validated backend-neutral DFT settings (no execution)."""
from __future__ import annotations
import importlib.util
import os
import shutil
from dataclasses import replace
from pathlib import Path
from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QCheckBox,QComboBox,QFileDialog,QFormLayout,QGridLayout,QGroupBox,QHBoxLayout,QLabel,QLineEdit,
    QMessageBox,QPlainTextEdit,QPushButton,QTableWidget,QTableWidgetItem,
    QVBoxLayout,QWidget,
)
from molecular_lab.calculations.ase_bridge import ASEBridgeError
from molecular_lab.calculations.quantum_espresso import (
    QuantumEspressoInputError, prepare_pw_input, prepare_qe_bands_postprocess_input,
    prepare_qe_dos_postprocess_input, prepare_qe_projected_dos_postprocess_input,
)
from molecular_lab.calculations.gpaw import GPAWInputError, prepare_gpaw_input
from molecular_lab.calculations.dft_settings import (
    BandPath,BandPathPoint,ConvergenceSettings,DOSSettings,DFTCalculationSettings,
    DFTOutput,DFTTask,EnergyCutoff,EnergyUnit,KPointMesh,PseudopotentialReference,
    SmearingScheme,KPointScheme,SmearingSettings,
)
from molecular_lab.structures.crystal import CrystalStructure

class CalculationSetupPanel(QWidget):
    settingsValidated=Signal(object)
    queueRequested=Signal(object)

    def __init__(self,parent=None):
        super().__init__(parent)
        self._structure: CrystalStructure | None=None
        root=QVBoxLayout(self)
        self.backend=QComboBox()
        self.backend.addItem("Quantum ESPRESSO","qe")
        self.backend.addItem("GPAW","gpaw")
        self.task=QComboBox()
        self.task.currentIndexChanged.connect(self._update_task_sections)
        self.backend.currentIndexChanged.connect(self._update_tasks)
        self._project_root: Path | None = None
        self.working_directory=QLineEdit()
        self.working_directory.setPlaceholderText("Choose or enter a calculation directory")
        self.workdir_browse=QPushButton("Browse…")
        self.workdir_browse.clicked.connect(self.browse_working_directory)
        work_row=QHBoxLayout();work_row.addWidget(self.working_directory);work_row.addWidget(self.workdir_browse)
        self.prefix=QLineEdit("molecular_lab")
        self.qe_outdir=QLineEdit("./tmp")
        self.pseudo_directory=QLineEdit("./pseudo")
        self.xc=QLineEdit()
        self.xc.setPlaceholderText("Functional identifier (e.g. PBE; no automatic selection)")
        self.cutoff=QLineEdit()
        self.cutoff.setPlaceholderText("Required")
        self.cutoff_unit=QComboBox()
        for unit in EnergyUnit:
            self.cutoff_unit.addItem(unit.value,unit)
        self.kx=QLineEdit("1");self.ky=QLineEdit("1");self.kz=QLineEdit("1")
        self.kpoint_scheme=QComboBox()
        self.kpoint_scheme.addItem("Monkhorst-Pack",KPointScheme.MONKHORST_PACK)
        self.kpoint_scheme.addItem("Gamma-centered",KPointScheme.GAMMA_CENTERED)
        grid=QGridLayout()
        grid.addWidget(QLabel("Mesh x"),0,0);grid.addWidget(self.kx,0,1)
        grid.addWidget(QLabel("y"),0,2);grid.addWidget(self.ky,0,3)
        grid.addWidget(QLabel("z"),0,4);grid.addWidget(self.kz,0,5)
        self.spin=QCheckBox("Spin polarized")
        self.soc=QCheckBox("Spin-orbit coupling")
        self.smearing=QComboBox()
        for scheme in SmearingScheme:
            self.smearing.addItem(scheme.value,scheme)
        self.smearing_width=QLineEdit()
        self.smearing_width.setPlaceholderText("Optional width in eV")
        self.energy_tol=QLineEdit("1e-6")
        self.force_tol=QLineEdit()
        self.force_tol.setPlaceholderText("Required by relaxation execution")
        self.stress_tol=QLineEdit()
        self.stress_tol.setPlaceholderText("Required by variable-cell execution")
        self.max_iter=QLineEdit("100")
        self.density_tol=QLineEdit()
        form=QFormLayout()
        form.addRow("Backend",self.backend)
        form.addRow("Task",self.task)
        form.addRow("Working directory",work_row)
        form.addRow("QE prefix",self.prefix)
        form.addRow("QE outdir",self.qe_outdir)
        form.addRow("QE pseudopotential directory",self.pseudo_directory)
        form.addRow("Exchange-correlation",self.xc)
        cutoff_row=QGridLayout();cutoff_row.addWidget(self.cutoff,0,0);cutoff_row.addWidget(self.cutoff_unit,0,1)
        form.addRow("Plane-wave cutoff",cutoff_row)
        form.addRow("K-point mesh",grid)
        form.addRow("K-point scheme",self.kpoint_scheme)
        form.addRow("Spin",self.spin);form.addRow("SOC",self.soc)
        smear_row=QGridLayout();smear_row.addWidget(self.smearing,0,0);smear_row.addWidget(self.smearing_width,0,1)
        form.addRow("Smearing",smear_row)
        conv=QFormLayout()
        conv.addRow("Energy tolerance (eV)",self.energy_tol)
        conv.addRow("Force tolerance (eV/Å)",self.force_tol)
        conv.addRow("Stress tolerance (GPa)",self.stress_tol)
        conv.addRow("Density tolerance",self.density_tol)
        conv.addRow("Maximum SCF iterations",self.max_iter)
        form.addRow("Convergence",conv)
        root.addLayout(form)

        self.pseudo_table=QTableWidget(0,4)
        self.pseudo_table.setHorizontalHeaderLabels(("Element","UPF file","Family","Source"))
        self.pseudo_table.horizontalHeader().setStretchLastSection(True)
        pseudo_box=QGroupBox("QE pseudopotential references (required for QE; not used by GPAW)")
        self.pseudo_box=pseudo_box
        pseudo_layout=QVBoxLayout(pseudo_box);pseudo_layout.addWidget(self.pseudo_table)
        root.addWidget(pseudo_box)

        self.band_path=QPlainTextEdit()
        self.band_path.setPlaceholderText("For BANDS, one vertex per line: label  kx  ky  kz  points_to_next\nExample: G 0 0 0 20")
        self.band_path.setMaximumHeight(100)
        self.dos_min=QLineEdit();self.dos_min.setPlaceholderText("Required, eV")
        self.dos_max=QLineEdit();self.dos_max.setPlaceholderText("Required, eV")
        self.dos_points=QLineEdit("2001")
        self.dos_width=QLineEdit("0.05")
        self.projected_dos=QCheckBox("Request atom/orbital PDOS (QE supported subset)")
        dos_grid=QGridLayout()
        for i,(label,widget) in enumerate((("E min",self.dos_min),("E max",self.dos_max),("Points",self.dos_points),("Broadening eV",self.dos_width))):
            dos_grid.addWidget(QLabel(label),i//2,(i%2)*2);dos_grid.addWidget(widget,i//2,(i%2)*2+1)
        self.band_group=QGroupBox("Band path")
        band_layout=QVBoxLayout(self.band_group);band_layout.addWidget(self.band_path)
        self.dos_group=QGroupBox("DOS window")
        dos_layout=QVBoxLayout(self.dos_group);dos_layout.addLayout(dos_grid);dos_layout.addWidget(self.projected_dos)
        root.addWidget(self.band_group);root.addWidget(self.dos_group)

        self.backend_status=QLabel()
        self.backend_status.setWordWrap(True)
        root.addWidget(self.backend_status)
        self.validate_button=QPushButton("Validate Settings")
        self.validate_button.clicked.connect(self.validate_and_preview)
        root.addWidget(self.validate_button)
        self.input_preview_button=QPushButton("Preview Backend Input")
        self.input_preview_button.clicked.connect(self.preview_backend_input)
        root.addWidget(self.input_preview_button)
        self.preflight_button=QPushButton("Run Basic Preflight")
        self.preflight_button.clicked.connect(self.preflight)
        root.addWidget(self.preflight_button)
        self.files_preview_button=QPushButton("Preview Working Directory & Files")
        self.files_preview_button.clicked.connect(self.preview_working_directory)
        root.addWidget(self.files_preview_button)
        self.queue_button=QPushButton("Queue Job (no worker)")
        self.queue_button.clicked.connect(self.queue_job)
        root.addWidget(self.queue_button)
        self.preview=QPlainTextEdit()
        self.preview.setReadOnly(True)
        self.preview.setMaximumHeight(150)
        root.addWidget(self.preview)
        self._update_tasks()
        self._refresh_backend_status()

    def set_project_root(self,root: str | Path | None):
        self._project_root=Path(root).expanduser().resolve() if root is not None else None
        if self._project_root is None:
            self.working_directory.clear()
            return
        target=self._project_root/"calculations"/"job-001"
        self.working_directory.setText(str(target))
        self.pseudo_directory.setText(os.path.relpath(self._project_root/"pseudo",target))

    def browse_working_directory(self):
        selected=QFileDialog.getExistingDirectory(self,"Select Calculation Directory",self.working_directory.text())
        if selected:
            self.working_directory.setText(selected)

    def set_structure(self,structure: CrystalStructure | None):
        self._structure=structure
        self.pseudo_table.setRowCount(0)
        if structure is not None:
            for element in sorted(structure.composition_by_site):
                row=self.pseudo_table.rowCount();self.pseudo_table.insertRow(row)
                self.pseudo_table.setItem(row,0,QTableWidgetItem(element))
                for col in range(1,4):
                    self.pseudo_table.setItem(row,col,QTableWidgetItem(""))
        self.preview.setPlainText("Selected structure: "+(structure.structure_id if structure else "none"))
        self._refresh_backend_status()

    def _update_tasks(self,*_):
        backend=self.backend.currentData()
        tasks=[DFTTask.SCF,DFTTask.RELAX,DFTTask.VC_RELAX]
        if backend=="qe":
            tasks.extend((DFTTask.BANDS,DFTTask.DOS))
        previous=self.task.currentData()
        self.task.blockSignals(True);self.task.clear()
        for task in tasks:self.task.addItem(task.value.upper(),task.value)
        idx=self.task.findData(previous)
        self.task.setCurrentIndex(idx if idx>=0 else 0)
        self.task.blockSignals(False)
        self._update_task_sections()
        self.pseudo_box.setVisible(backend == "qe")
        self._refresh_backend_status()

    def _update_task_sections(self,*_):
        raw_task=self.task.currentData()
        task=DFTTask(raw_task) if raw_task is not None else None
        self.band_group.setVisible(task is DFTTask.BANDS)
        self.dos_group.setVisible(task is DFTTask.DOS)

    def _refresh_backend_status(self):
        ase=importlib.util.find_spec("ase") is not None
        if self.backend.currentData()=="qe":
            exe=shutil.which("pw.x") is not None
            self.backend_status.setText(f"QE capability: SCF/RELAX/VC_RELAX/BANDS/DOS (PDOS subset). pw.x: {'found' if exe else 'not found'}; ASE: {'installed' if ase else 'not installed'}. Availability is not execution approval.")
        else:
            gpaw=importlib.util.find_spec("gpaw") is not None
            self.backend_status.setText(f"GPAW capability: SCF/RELAX/VC_RELAX only. GPAW: {'installed' if gpaw else 'not installed'}; ASE: {'installed' if ase else 'not installed'}. PAW setups and runtime preflight are not checked here.")

    @staticmethod
    def _number(text,label,*,optional=False,integer=False):
        value=text.strip()
        if not value and optional:return None
        if not value:raise ValueError(f"{label} is required")
        try:return int(value) if integer else float(value)
        except ValueError as exc:raise ValueError(f"{label} must be {'an integer' if integer else 'a number'}") from exc

    def _parse_band_path(self):
        points=[]
        for line_no,line in enumerate(self.band_path.toPlainText().splitlines(),1):
            line=line.split("#",1)[0].strip()
            if not line:continue
            fields=line.split()
            if len(fields)!=5:
                raise ValueError(f"Band path line {line_no}: expected label kx ky kz points_to_next")
            try:
                coordinates=tuple(float(x) for x in fields[1:4])
                count=int(fields[4])
            except ValueError as exc:
                raise ValueError(f"Band path line {line_no}: invalid numeric value") from exc
            points.append(BandPathPoint(coordinates,fields[0],count))
        return BandPath(tuple(points))

    def build_settings(self):
        if self._structure is None:raise ValueError("select a structure before configuring a calculation")
        task=DFTTask(self.task.currentData())
        cutoff=EnergyCutoff(self._number(self.cutoff.text(),"Plane-wave cutoff"),self.cutoff_unit.currentData())
        mesh=KPointMesh((self._number(self.kx.text(),"K-point x",integer=True),self._number(self.ky.text(),"K-point y",integer=True),self._number(self.kz.text(),"K-point z",integer=True)),scheme=self.kpoint_scheme.currentData())
        pseudo={}
        for row in range(self.pseudo_table.rowCount()):
            element=self.pseudo_table.item(row,0).text()
            values=[self.pseudo_table.item(row,col).text().strip() for col in range(1,4)]
            if not any(values):continue
            if not all(values):raise ValueError(f"pseudopotential row for {element} requires file, family and source")
            pseudo[element]=PseudopotentialReference(element,values[0],values[1],values[2])
        width=self._number(self.smearing_width.text(),"Smearing width",optional=True)
        smearing=SmearingSettings(self.smearing.currentData(),EnergyCutoff(width,EnergyUnit.EV)) if width is not None else None
        convergence=ConvergenceSettings(
            energy_tolerance_ev=self._number(self.energy_tol.text(),"Energy tolerance"),
            force_tolerance_ev_per_angstrom=self._number(self.force_tol.text(),"Force tolerance",optional=True),
            max_scf_iterations=self._number(self.max_iter.text(),"Maximum SCF iterations",integer=True),
            density_tolerance=self._number(self.density_tol.text(),"Density tolerance",optional=True),
            stress_tolerance_gpa=self._number(self.stress_tol.text(),"Stress tolerance",optional=True),
        )
        outputs={
            DFTTask.SCF:(DFTOutput.TOTAL_ENERGY,),
            DFTTask.RELAX:(DFTOutput.TOTAL_ENERGY,DFTOutput.FORCES),
            DFTTask.VC_RELAX:(DFTOutput.TOTAL_ENERGY,DFTOutput.FORCES,DFTOutput.STRESS),
            DFTTask.BANDS:(DFTOutput.BAND_STRUCTURE,),
            DFTTask.DOS:(DFTOutput.DENSITY_OF_STATES,)+( (DFTOutput.PROJECTED_DOS,) if self.projected_dos.isChecked() else () ),
        }[task]
        band_path=self._parse_band_path() if task is DFTTask.BANDS else None
        dos=None
        if task is DFTTask.DOS:
            dos=DOSSettings(self._number(self.dos_min.text(),"DOS minimum"),self._number(self.dos_max.text(),"DOS maximum"),
                self._number(self.dos_points.text(),"DOS points",integer=True),self._number(self.dos_width.text(),"DOS broadening"))
        settings=DFTCalculationSettings(
            task=task,exchange_correlation=self.xc.text().strip(),energy_cutoff=cutoff,kpoint_mesh=mesh,
            pseudopotentials=pseudo,spin_polarized=self.spin.isChecked(),spin_orbit_coupling=self.soc.isChecked(),
            smearing=smearing,convergence=convergence,requested_outputs=outputs,band_path=band_path,dos=dos,
        )
        if self.backend.currentData()=="qe":
            settings.validate_for_structure(self._structure)
        else:
            mesh.validate_for_structure(self._structure)
        return settings

    def preview_backend_input(self):
        """Prepare backend input text/parameters only; never launch a solver."""
        try:
            settings=self.build_settings()
            structure=self._structure
            prefix=self.prefix.text().strip()
            outdir=self.qe_outdir.text().strip()
            pseudo_dir=self.pseudo_directory.text().strip()
            if self.backend.currentData()=="qe":
                stages=[]
                if settings.task in (DFTTask.BANDS,DFTTask.DOS):
                    scf_settings=replace(settings,task=DFTTask.SCF,requested_outputs=(DFTOutput.TOTAL_ENERGY,),
                        band_path=None,band_path_ref="",dos=None,qe_band_overlap_tracking=False)
                    stages.append(("pw.x SCF prerequisite",prepare_pw_input(structure,scf_settings,prefix=prefix,outdir=outdir,pseudo_dir=pseudo_dir)))
                stages.append(("pw.x task input",prepare_pw_input(structure,settings,prefix=prefix,outdir=outdir,pseudo_dir=pseudo_dir)))
                rendered=[(name,prepared.input_text) for name,prepared in stages]
                warnings=[warning for _,prepared in stages for warning in prepared.warnings]
                if settings.task is DFTTask.BANDS:
                    post=prepare_qe_bands_postprocess_input(settings,prefix=prefix,outdir=outdir)
                    rendered.append(("bands.x",post.input_text))
                    warnings.extend(post.warnings)
                elif settings.task is DFTTask.DOS:
                    dos=prepare_qe_dos_postprocess_input(settings,prefix=prefix,outdir=outdir)
                    rendered.append(("dos.x",dos.input_text))
                    warnings.extend(dos.warnings)
                    if DFTOutput.PROJECTED_DOS in settings.requested_outputs:
                        pdos=prepare_qe_projected_dos_postprocess_input(settings,prefix=prefix,outdir=outdir)
                        rendered.append(("projwfc.x",pdos.input_text))
                        warnings.extend(pdos.warnings)
                text_parts=["Input preview only — no executable was launched and no output was produced."]
                for name,text in rendered:
                    text_parts.extend((f"===== {name} =====",text))
                text_parts.append("===== Adapter notes =====")
                text_parts.extend(f"- {warning}" for warning in warnings)
                text_parts.append("- Executable availability, UPF file contents, convergence and scientific suitability are not verified by this preview.")
                preview="\n".join(text_parts)
            else:
                prepared=prepare_gpaw_input(structure,settings)
                preview="GPAW input preview only — no calculator was run.\n\nCalculator parameters:\n"+repr(dict(prepared.calculator_parameters))
                preview+="\n\nAdapter notes:\n"+"\n".join("- "+warning for warning in prepared.warnings)
                preview+="\n\nPAW setup availability, GPAW runtime, convergence and scientific suitability are not verified by this preview."
        except (ASEBridgeError,QuantumEspressoInputError,GPAWInputError,TypeError,ValueError) as exc:
            self.preview.setPlainText("Backend input preview unavailable:\n"+str(exc))
            return None
        self.preview.setPlainText(preview)
        return preview

    def queue_job(self):
        """Create a queue request from settings; never starts execution."""
        try:
            settings=self.build_settings()
        except (TypeError,ValueError) as exc:
            self.preview.setPlainText("Cannot queue job; settings invalid:\\n"+str(exc))
            return None
        if not self.working_directory.text().strip():
            self.preview.setPlainText("Cannot queue job; choose a working directory first.")
            return None
        self.queueRequested.emit(settings)
        return settings


    def preview_working_directory(self):
        """Preview target directory and required input-file presence without creating anything."""
        raw_work=self.working_directory.text().strip()
        if not raw_work:
            self.preview.setPlainText("File preview blocked: choose a working directory first.")
            return None
        work=Path(raw_work).expanduser()
        if not work.is_absolute():
            work=(self._project_root or Path.cwd())/work
        work=work.resolve()
        lines=["Working-directory/file preview — read-only; no directories or files were created.",
               f"Working directory: {work}",
               f"Directory exists: {work.is_dir()}"]
        if work.exists() and work.is_dir():
            lines.append(f"Directory writable: {os.access(work,os.W_OK)}")
        else:
            parent=work.parent
            while not parent.exists() and parent!=parent.parent:
                parent=parent.parent
            lines.append(f"Nearest existing parent: {parent}")
            lines.append(f"Parent writable: {parent.is_dir() and os.access(parent,os.W_OK)}")
        if self._structure is not None:
            lines.append("Structure: loaded in setup")
            lines.append("Required elements: "+", ".join(sorted(self._structure.composition_by_site)))
        if self.backend.currentData()=="qe":
            raw_pseudo=Path(self.pseudo_directory.text().strip() or "./pseudo").expanduser()
            pseudo_root=(work/raw_pseudo).resolve() if not raw_pseudo.is_absolute() else raw_pseudo.resolve()
            lines.append(f"QE pseudopotential directory: {pseudo_root}")
            for element in sorted(self._structure.composition_by_site if self._structure else ()):
                item=next((self.pseudo_table.item(row,1).text().strip()
                           for row in range(self.pseudo_table.rowCount())
                           if self.pseudo_table.item(row,0).text()==element), "")
                if not item:
                    lines.append(f"[MISSING REFERENCE] {element}: no UPF filename configured")
                    continue
                if Path(item).name!=item:
                    lines.append(f"[INVALID PATH] {element}: use a filename only ({item})")
                    continue
                path=pseudo_root/item
                lines.append(f"[{'FOUND' if path.is_file() else 'MISSING'}] {element}: {path}")
        else:
            lines.append("GPAW: runtime PAW setup data are not inspected by this file preview.")
        self.preview.setPlainText("\\n".join(lines))
        return lines

    def preflight(self):
        """Check basic local prerequisites without creating files or launching solvers."""
        try:
            settings=self.build_settings()
            if self.preview_backend_input() is None:
                return False
        except (ASEBridgeError,QuantumEspressoInputError,GPAWInputError,TypeError,ValueError) as exc:
            self.preview.setPlainText("Preflight blocked:\n"+str(exc))
            return False
        issues=[]
        notes=[]
        raw_work=self.working_directory.text().strip()
        if not raw_work:
            issues.append("Working directory is required.")
            work=None
        else:
            candidate=Path(raw_work).expanduser()
            if not candidate.is_absolute():
                candidate=(self._project_root or Path.cwd())/candidate
            work=candidate.resolve()
            if work.exists():
                if not work.is_dir():
                    issues.append(f"Working path is not a directory: {work}")
                elif not os.access(work,os.W_OK):
                    issues.append(f"Working directory is not writable: {work}")
            else:
                ancestor=work.parent
                while not ancestor.exists() and ancestor!=ancestor.parent:
                    ancestor=ancestor.parent
                if not ancestor.is_dir() or not os.access(ancestor,os.W_OK):
                    issues.append(f"No writable existing parent for working directory: {work}")
                else:
                    notes.append("Working directory does not exist yet; preflight did not create it.")
        if not importlib.util.find_spec("ase"):
            issues.append("ASE is not installed; install the UI input-preview extra.")
        if self.backend.currentData()=="qe":
            executables=["pw.x"]
            if settings.task is DFTTask.BANDS:
                executables.append("bands.x")
            if settings.task is DFTTask.DOS:
                executables.append("dos.x")
                if DFTOutput.PROJECTED_DOS in settings.requested_outputs:
                    executables.append("projwfc.x")
            for executable in executables:
                if shutil.which(executable) is None:
                    issues.append(f"Required executable not found on PATH: {executable}")
            pseudo_raw=Path(self.pseudo_directory.text().strip()).expanduser()
            pseudo_root=(work/pseudo_raw).resolve() if work is not None and not pseudo_raw.is_absolute() else pseudo_raw.resolve()
            if not pseudo_root.is_dir():
                issues.append(f"QE pseudopotential directory does not exist: {pseudo_root}")
            else:
                for reference in settings.pseudopotentials.values():
                    if Path(reference.file_name).name!=reference.file_name:
                        issues.append(f"Pseudopotential must be a filename, not a path: {reference.file_name}")
                    elif not (pseudo_root/reference.file_name).is_file():
                        issues.append(f"Pseudopotential file not found: {pseudo_root/reference.file_name}")
        else:
            if not importlib.util.find_spec("gpaw"):
                issues.append("GPAW Python package is not installed.")
            notes.append("GPAW PAW setup availability is not checked by this basic preflight.")
        report=["Basic preflight — no calculation was launched and no directories were created.",f"Working directory: {work}"]
        if issues:
            report.append("BLOCKED:")
            report.extend("- "+item for item in issues)
        else:
            report.append("Basic local prerequisites passed; this is not a scientific or convergence approval.")
        report.extend("- "+item for item in notes)
        self.preview.setPlainText("\n".join(report)+"\n\n"+self.preview.toPlainText())
        return not issues

    def validate_and_preview(self):
        try:
            settings=self.build_settings()
        except (TypeError,ValueError) as exc:
            self.preview.setPlainText("Settings validation failed:\n"+str(exc))
            return None
        summary=[
            "Settings object validated; no calculation was submitted.",
            f"Backend: {self.backend.currentText()}",
            f"Task: {settings.task.value}",
            f"XC: {settings.exchange_correlation}",
            f"Cutoff: {settings.energy_cutoff.value:g} {settings.energy_cutoff.unit.value}",
            f"K mesh: {settings.kpoint_mesh.grid}",
            f"Outputs: {', '.join(item.value for item in settings.requested_outputs)}",
        ]
        self.preview.setPlainText("\n".join(summary))
        self.settingsValidated.emit(settings)
        return settings
