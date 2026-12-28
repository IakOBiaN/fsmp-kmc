"""Tab 3 "Potentials": manage the project's pair potential (attach a binary
v2 file, inspect its header, convert an ASCII grid) and browse its values with
a two-molecule viewer.

The potential file is referenced, not copied: forcefields are often hundreds
of megabytes, so the viewer reads values on demand from a memory map."""

from pathlib import Path

from PySide6.QtCore import QSettings, Qt, Signal
from PySide6.QtWidgets import (QComboBox, QDoubleSpinBox, QFileDialog, QGroupBox,
                               QHBoxLayout, QLabel, QMessageBox, QPushButton,
                               QVBoxLayout, QWidget)

from ..forcefield import ForcefieldError, ForcefieldGrid, read_header
from ..glyph import model_glyph
from ..project import Project
from ..potential_viewer import TwoMoleculeView
from .pack_dialog import PackDialog


class PotentialsTab(QWidget):
    statusMessage = Signal(str)
    projectPotentialChanged = Signal()

    def __init__(self, project: Project, parent=None):
        super().__init__(parent)
        self.project = project
        self._grid: ForcefieldGrid | None = None

        root = QVBoxLayout(self)
        root.setContentsMargins(16, 16, 16, 16)

        slot = QGroupBox("Project potential")
        sl = QVBoxLayout(slot)
        self.pot_label = QLabel()
        self.pot_label.setWordWrap(True)
        self.pot_label.setTextInteractionFlags(Qt.TextSelectableByMouse)
        sl.addWidget(self.pot_label)
        row = QHBoxLayout()
        attach = QPushButton("Attach file…")
        attach.clicked.connect(self._attach)
        convert = QPushButton("Convert ASCII…")
        convert.clicked.connect(self._convert)
        self.detach_btn = QPushButton("Detach")
        self.detach_btn.clicked.connect(self._detach)
        row.addWidget(attach)
        row.addWidget(convert)
        row.addWidget(self.detach_btn)
        row.addStretch(1)
        sl.addLayout(row)
        cutoff = QHBoxLayout()
        self.cutoff_mode = QComboBox()
        self.cutoff_mode.addItem("Smooth switch", "switch")
        self.cutoff_mode.addItem("Shifted force (legacy)", "shifted_force")
        self.cutoff_mode.setCurrentIndex(self.cutoff_mode.findData(project.cutoff["mode"]))
        self.switch_percent = QDoubleSpinBox()
        self.switch_percent.setRange(0.01, 100.0)
        self.switch_percent.setSuffix(" %")
        self.switch_percent.setSingleStep(2.5)
        self.switch_percent.setValue(project.cutoff["percent"])
        self.switch_percent.setKeyboardTracking(False)
        self.switch_percent.setToolTip("Percentage of the radial range over which the potential goes to zero")
        self.cutoff_range = QLabel()
        cutoff.addWidget(QLabel("Cutoff for optimization and runs"))
        cutoff.addWidget(self.cutoff_mode)
        cutoff.addWidget(self.switch_percent)
        cutoff.addWidget(self.cutoff_range)
        cutoff.addStretch(1)
        sl.addLayout(cutoff)
        self.cutoff_mode.currentIndexChanged.connect(self._save_cutoff)
        self.switch_percent.valueChanged.connect(self._save_cutoff)
        root.addWidget(slot)

        root.addWidget(self._build_viewer(), 1)
        self.refresh()

    def _build_viewer(self) -> QGroupBox:
        box = QGroupBox("Potential viewer (raw table)")
        v = QVBoxLayout(box)
        self.view = TwoMoleculeView()
        v.addWidget(self.view, 1)

        controls = QHBoxLayout()
        self.r_spin = QDoubleSpinBox()
        self.r_spin.setDecimals(2)
        self.r_spin.setSingleStep(0.1)
        self.r_spin.setSuffix(" Å")
        self.t1_spin = QDoubleSpinBox()
        self.t2_spin = QDoubleSpinBox()
        for s in (self.t1_spin, self.t2_spin):
            s.setRange(0.0, 360.0)
            s.setSingleStep(5.0)
            s.setDecimals(1)
            s.setSuffix("°")
            s.setWrapping(True)
        for lab, s in (("distance r", self.r_spin), ("angle θ₁ (A)", self.t1_spin),
                       ("angle θ₂ (B)", self.t2_spin)):
            controls.addWidget(QLabel(lab))
            controls.addWidget(s)
        controls.addStretch(1)
        self.energy_label = QLabel()
        self.energy_label.setProperty("gold", True)
        self.energy_label.setStyleSheet("font-size: 12pt; font-weight: 600; "
                                        "background: transparent;")
        controls.addWidget(self.energy_label)
        v.addLayout(controls)

        for s in (self.r_spin, self.t1_spin, self.t2_spin):
            s.valueChanged.connect(self._update_view)
        return box

    # -- state -------------------------------------------------------------

    def refresh(self) -> None:
        self._grid = None
        entry = self.project.potential
        if entry is None:
            self.pot_label.setText("No potential attached. Attach an existing "
                                   ".v2.bin, or convert an ASCII grid.")
            self.detach_btn.setEnabled(False)
        else:
            self.detach_btn.setEnabled(True)
            path = self.project.potential_path()
            if not path.is_file():
                self.pot_label.setText(f"<b>{entry['name']}</b><br>file missing: {path}")
            else:
                try:
                    header = read_header(path)
                    self.pot_label.setText(f"<b>{entry['name']}</b>   ·   {path}<br>"
                                           + header.summary().replace("\n", "<br>"))
                    self._grid = ForcefieldGrid(header)
                except (ForcefieldError, OSError, ValueError) as e:
                    self.pot_label.setText(f"<b>{entry['name']}</b>   ·   {path}<br>"
                                           f"bad file: {e}")

        self.view.set_glyph(model_glyph(self.project))
        self._update_cutoff()
        self._configure_spins()
        self._update_view()

    def _save_cutoff(self) -> None:
        self.project.set_cutoff(self.cutoff_mode.currentData(), self.switch_percent.value())
        self._update_cutoff()

    def _update_cutoff(self) -> None:
        switching = self.cutoff_mode.currentData() == "switch"
        self.switch_percent.setEnabled(switching)
        self.cutoff_range.clear()
        if switching and self._grid is not None:
            info = self._grid.info
            width = (info.r_max - info.min_dist) * self.switch_percent.value() / 100
            self.cutoff_range.setText(f"{info.r_max - width:g} – {info.r_max:g} Å")

    def _configure_spins(self) -> None:
        enabled = self._grid is not None
        for s in (self.r_spin, self.t1_spin, self.t2_spin):
            s.blockSignals(True)
            s.setEnabled(enabled)
        if enabled:
            info = self._grid.info
            self.r_spin.setRange(round(info.min_dist, 2), round(info.r_max, 2))
            self.r_spin.setValue(round(min(info.min_dist + 4.0, info.r_max), 2))
        else:
            # no potential yet: still keep the two molecules apart instead
            # of stacking A on top of B at r = 0
            self.r_spin.setRange(0.0, 200.0)
            self.r_spin.setValue(self.view.base_distance())
        self.t1_spin.setValue(0.0)
        self.t2_spin.setValue(60.0)
        for s in (self.r_spin, self.t1_spin, self.t2_spin):
            s.blockSignals(False)

    def _update_view(self) -> None:
        r = self.r_spin.value()
        t1, t2 = self.t1_spin.value(), self.t2_spin.value()
        self.view.set_config(r, t1, t2)
        if self._grid is None:
            self.energy_label.setText("attach a potential to read energies")
            return
        e = self._grid.energy_at(r, t1, t2)
        if e is None:
            self.energy_label.setText("hard core (r below the minimum)")
        else:
            self.energy_label.setText(f"U = {e:,.1f} J/mol   ({e / 1000:.3f} kJ/mol)")

    def showEvent(self, event):
        super().showEvent(event)
        self._update_view()

    # -- actions -----------------------------------------------------------

    def _attach(self) -> None:
        start = QSettings().value("potential/last_dir", "")
        path, _ = QFileDialog.getOpenFileName(
            self, "Attach potential", start,
            "FSMP forcefields (*.bin);;All files (*)")
        if not path:
            return
        QSettings().setValue("potential/last_dir", str(Path(path).parent))
        try:
            read_header(path)
        except ForcefieldError as e:
            QMessageBox.warning(self, "Not a v2 forcefield", f"{path}\n\n{e}")
            return
        name = Path(path).name.removesuffix(".v2.bin").removesuffix(".bin")
        self.project.set_potential(name, path)
        self.refresh()
        self.projectPotentialChanged.emit()
        self.statusMessage.emit(f"Potential '{name}' attached to the project")

    def _convert(self) -> None:
        dialog = PackDialog(self)
        dialog.exec()
        if dialog.success and dialog.output_path:
            answer = QMessageBox.question(
                self, "Attach converted potential",
                "Attach the converted potential to the project?")
            if answer == QMessageBox.Yes:
                name = Path(dialog.output_path).name
                name = name.removesuffix(".v2.bin").removesuffix(".bin")
                self.project.set_potential(name, dialog.output_path)
                self.refresh()
                self.projectPotentialChanged.emit()
                self.statusMessage.emit(f"Potential '{name}' attached to the project")

    def _detach(self) -> None:
        self.project.clear_potential()
        self.refresh()
        self.projectPotentialChanged.emit()
        self.statusMessage.emit("Potential detached (the file is kept)")
