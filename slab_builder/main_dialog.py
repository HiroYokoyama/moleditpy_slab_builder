"""Slab builder dialog."""

from __future__ import annotations

import html
import logging
import os
import textwrap
from dataclasses import fields, replace
from types import SimpleNamespace

from PySide6.QtCore import Qt
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from . import PLUGIN_NAME, PLUGIN_VERSION
from . import cell_preview
from . import slab as slab_module
from .cell_model import (
    cell_from_viewer_structure,
    make_supercell,
    parse_cif_file,
    primitive_cell,
    structure_warnings,
    write_cif,
)

SOURCE_CIF = "CIF file"
SOURCE_VIEWER = "CIF Viewer panel (currently loaded)"
SOURCES = (SOURCE_CIF, SOURCE_VIEWER)

#: Suffixes accepted by drag and drop.  Not .mmcif: its _cell.length_a style tags
#: are not read, so such a drop could only end in an error.
CIF_SUFFIXES = (".cif",)


def accept_drop_as_copy(event) -> bool:
    """Accept a file drag as a copy. False, and refused, if the source cannot copy.

    Never acceptProposedAction(): Shift during a drag from Explorer proposes a
    move, and accepting one tells Explorer the file now lives here, so it removes
    the original. A dropped file is only ever read.
    """
    if not event.possibleActions() & Qt.DropAction.CopyAction:
        event.ignore()
        return False
    event.setDropAction(Qt.DropAction.CopyAction)
    event.accept()
    return True


def dropped_cif_path(mime) -> str:
    """Local path of the first .cif in a drag, or "" when there is none."""
    if mime is None or not mime.hasUrls():
        return ""
    for url in mime.urls():
        path = url.toLocalFile()
        if path and os.path.splitext(path)[1].lower() in CIF_SUFFIXES:
            return path
    return ""


def cif_comment(messages) -> str:
    """CIF comment lines (plain ASCII, ignored by every reader) for the messages."""
    lines = []
    for message in messages:
        text = f"WARNING: {message}".replace("\u2014", "-")
        text = text.encode("ascii", "replace").decode("ascii")
        lines += [f"# {line}" for line in textwrap.wrap(text, 76)]
    return "".join(line + "\n" for line in lines)


def cell_key(cell) -> tuple:
    """Identifies the contents of a cell, to tell whether it changed."""
    return (
        cell.name,
        cell.lattice.tobytes(),
        tuple(
            (atom.element, atom.occupancy, atom.fract.tobytes()) for atom in cell.atoms
        ),
    )


def default_settings() -> dict:
    return {
        "source": SOURCE_CIF,
        "cif_path": "",
        "expand_symmetry": True,
        "miller": [0, 0, 1],
        "miller_four_index": False,
        "layers": 6,
        "vacuum": 15.0,
        "shift": 0.0,
        "orthogonal_c": True,
        "supercell": [1, 1, 1],
    }


class SlabBuilderDialog(QDialog):
    def __init__(
        self,
        parent=None,
        persistent_settings=None,
        get_cif_viewer=None,
        mark_modified=None,
        context=None,
    ):
        super().__init__(parent)
        self.setWindowTitle(f"{PLUGIN_NAME} v{PLUGIN_VERSION}")
        self.resize(860, 700)

        self.persistent_settings = (
            persistent_settings if persistent_settings is not None else {}
        )
        self.get_cif_viewer = get_cif_viewer
        self.mark_modified = mark_modified
        self.context = context
        self.setAcceptDrops(True)
        self._updating = False
        self._slab = None
        self._slab_error = ""
        self._incomplete = []
        # Set by a change made in this dialog.  Until then nothing is drawn unasked:
        # that would replace the molecule the user is working on.
        self._edited = False
        self._file_cache = None
        self._bulk_notes = None
        self._preview_actors = []
        self._auto_previewed_key = None

        layout = QVBoxLayout(self)
        layout.addWidget(self._build_source_box())
        layout.addWidget(self._build_slab_box())
        layout.addWidget(self._build_supercell_box())

        self.summary_label = QLabel("No structure yet.")
        self.summary_label.setWordWrap(True)
        self.summary_label.setTextFormat(Qt.TextFormat.RichText)
        layout.addWidget(self.summary_label)

        self.preview = QPlainTextEdit()
        self.preview.setReadOnly(True)
        self.preview.setFont(QFont("Courier New", 9))
        layout.addWidget(self.preview, 1)

        preview_row = QWidget()
        preview_layout = QHBoxLayout(preview_row)
        preview_layout.setContentsMargins(0, 0, 0, 0)
        self.preview_3d_button = QPushButton("Show in 3D view")
        self.preview_3d_button.setToolTip(
            "Draw the slab in MoleditPy's own 3D view, with the cell box."
        )
        self.preview_3d_button.clicked.connect(self.preview_in_3d)
        self.clear_preview_button = QPushButton("Clear box")
        self.clear_preview_button.clicked.connect(self.clear_3d_preview)
        self.bonds_check = QCheckBox("Bonds")
        self.bonds_check.setToolTip(
            "Draw bonds inferred from covalent radii.\n"
            "Off by default: a slab is cut at its surfaces and its side faces, so "
            "every bond crossing one is missing its partner."
        )
        self.auto_preview_check = QCheckBox("Show automatically")
        self.auto_preview_check.setChecked(True)
        self.auto_preview_check.setToolTip(
            "Draw the slab in the 3D view as soon as you change something here, so the "
            "surface, layer count and vacuum can be judged by eye.\n"
            "The slab then becomes MoleditPy's current molecule."
        )
        self.bonds_check.toggled.connect(self._on_edit)
        self.auto_preview_check.toggled.connect(self._on_edit)
        preview_layout.addWidget(self.preview_3d_button)
        preview_layout.addWidget(self.clear_preview_button)
        preview_layout.addWidget(self.bonds_check)
        preview_layout.addWidget(self.auto_preview_check)
        preview_layout.addStretch(1)
        layout.addWidget(preview_row)

        buttons = QDialogButtonBox()
        self.save_button = buttons.addButton(
            "Save CIF...", QDialogButtonBox.ButtonRole.AcceptRole
        )
        self.copy_button = buttons.addButton(
            "Copy CIF", QDialogButtonBox.ButtonRole.ActionRole
        )
        buttons.addButton(QDialogButtonBox.StandardButton.Close)
        self.save_button.clicked.connect(self.save_cif)
        self.copy_button.clicked.connect(self.copy_cif)
        buttons.rejected.connect(self.close)
        layout.addWidget(buttons)

        self.apply_settings(self.persistent_settings)

    # -- widgets ----------------------------------------------------------

    def _build_source_box(self) -> QGroupBox:
        box = QGroupBox("Bulk structure")
        form = QFormLayout(box)

        self.source_combo = QComboBox()
        self.source_combo.addItems(list(SOURCES))
        form.addRow("Source:", self.source_combo)

        self.cif_widget = QWidget()
        row = QHBoxLayout(self.cif_widget)
        row.setContentsMargins(0, 0, 0, 0)
        self.cif_edit = QLineEdit()
        self.cif_edit.setPlaceholderText("Path to a .cif file")
        load_button = QPushButton("Load CIF...")
        load_button.clicked.connect(self._browse_cif)
        reload_file_button = QPushButton("Reload")
        reload_file_button.setToolTip("Read the file again after it changed on disk.")
        reload_file_button.clicked.connect(self._reload)
        row.addWidget(self.cif_edit, 1)
        row.addWidget(load_button)
        row.addWidget(reload_file_button)
        form.addRow("File:", self.cif_widget)

        self.viewer_widget = QWidget()
        viewer_row = QHBoxLayout(self.viewer_widget)
        viewer_row.setContentsMargins(0, 0, 0, 0)
        self.viewer_label = QLabel(
            "Uses the structure currently open in the CIF Viewer panel."
        )
        self.viewer_label.setWordWrap(True)
        reload_button = QPushButton("Reload")
        reload_button.clicked.connect(self._reload)
        viewer_row.addWidget(self.viewer_label, 1)
        viewer_row.addWidget(reload_button)
        form.addRow("", self.viewer_widget)

        self.expand_check = QCheckBox(
            "Expand the asymmetric unit with the symmetry operations"
        )
        self.expand_check.setChecked(True)
        form.addRow("", self.expand_check)

        self.primitive_check = QCheckBox("Reduce the bulk to its primitive cell")
        self.primitive_check.setToolTip(
            "Drops the repeats of a centred lattice before the surface is cut.\n"
            "WARNING: Miller indices are defined against the cell you cut, so (h k l) "
            "will then refer to the primitive cell, not the conventional one."
        )
        form.addRow("", self.primitive_check)

        self.source_combo.currentTextChanged.connect(self._on_source_changed)
        self.cif_edit.textChanged.connect(self._on_edit)
        self.expand_check.toggled.connect(self._on_edit)
        self.primitive_check.toggled.connect(self._on_edit)
        return box

    def _build_slab_box(self) -> QGroupBox:
        box = QGroupBox("Surface")
        form = QFormLayout(box)

        miller_widget = QWidget()
        miller_layout = QHBoxLayout(miller_widget)
        miller_layout.setContentsMargins(0, 0, 0, 0)
        self.miller_spins = []
        for label in ("h", "k", "l"):
            spin = QSpinBox()
            spin.setRange(-9, 9)
            spin.setValue(1 if label == "l" else 0)
            miller_layout.addWidget(QLabel(f"{label}:"))
            miller_layout.addWidget(spin)
            self.miller_spins.append(spin)
        self.four_index_check = QCheckBox("(hkil)")
        self.four_index_check.setToolTip(
            "Hexagonal Miller-Bravais indices. i is fixed at -(h+k) and dropped, "
            "so (1 0 -1 0) is the same surface as (1 0 0).\n"
            "Only for hexagonal axes: a = b, gamma = 120 degrees."
        )
        miller_layout.addWidget(self.four_index_check)
        self.i_label = QLabel("")
        miller_layout.addWidget(self.i_label)
        miller_layout.addStretch(1)
        form.addRow("Miller indices:", miller_widget)

        self.layers_spin = QSpinBox()
        self.layers_spin.setRange(1, 100)
        self.layers_spin.setValue(6)
        self.layers_spin.setToolTip(
            "Repeats of the surface cell, not atomic planes.\n"
            "One repeat is one (h k l) spacing of the cell being cut and can hold "
            "several atomic planes; the summary below gives their number."
        )
        form.addRow("Layers:", self.layers_spin)

        self.vacuum_spin = QDoubleSpinBox()
        self.vacuum_spin.setRange(0.0, 100.0)
        self.vacuum_spin.setSingleStep(1.0)
        self.vacuum_spin.setValue(15.0)
        self.vacuum_spin.setSuffix(" A")
        form.addRow("Vacuum:", self.vacuum_spin)

        self.shift_spin = QDoubleSpinBox()
        self.shift_spin.setRange(0.0, 1.0)
        self.shift_spin.setSingleStep(0.05)
        self.shift_spin.setDecimals(3)
        self.shift_spin.setToolTip(
            "Slides the cut window through the bulk cell to expose a different termination."
        )
        form.addRow("Termination shift:", self.shift_spin)

        self.orthogonal_check = QCheckBox("Put c along the surface normal")
        self.orthogonal_check.setChecked(True)
        form.addRow("", self.orthogonal_check)

        for spin in self.miller_spins:
            spin.valueChanged.connect(self._on_miller_changed)
        self.four_index_check.toggled.connect(self._on_miller_changed)
        for widget in (self.layers_spin, self.vacuum_spin, self.shift_spin):
            widget.valueChanged.connect(self._on_edit)
        self.orthogonal_check.toggled.connect(self._on_edit)
        return box

    def _build_supercell_box(self) -> QGroupBox:
        box = QGroupBox("Supercell")
        grid = QGridLayout(box)
        self.repeat_spins = []
        for column, axis in enumerate("abc"):
            spin = QSpinBox()
            spin.setRange(1, 20)
            spin.setValue(1)
            if axis == "c":
                spin.setToolTip(
                    "Repeats the finished slab together with its vacuum.\n"
                    "For a thicker slab raise Layers instead."
                )
            grid.addWidget(QLabel(f"{axis}:"), 0, column * 2)
            grid.addWidget(spin, 0, column * 2 + 1)
            spin.valueChanged.connect(self._on_edit)
            self.repeat_spins.append(spin)
        return box

    # -- drag and drop ----------------------------------------------------

    def load_cif_path(self, path: str) -> None:
        """Point the dialog at a bulk CIF, switching the source over to match."""
        self._updating = True
        try:
            self.source_combo.setCurrentText(SOURCE_CIF)
            self.cif_edit.setText(str(path))
        finally:
            self._updating = False
        # Also when the path is the one already shown: the file may be a new one.
        self._reload()

    def dragEnterEvent(self, event) -> None:  # noqa: N802 - Qt naming
        """Accept a CIF dropped anywhere on this dialog (never on the host)."""
        if dropped_cif_path(event.mimeData()):
            accept_drop_as_copy(event)
        else:
            event.ignore()

    def dragMoveEvent(self, event) -> None:  # noqa: N802 - Qt naming
        self.dragEnterEvent(event)

    def dropEvent(self, event) -> None:  # noqa: N802 - Qt naming
        path = dropped_cif_path(event.mimeData())
        if not path:
            event.ignore()
            return
        if accept_drop_as_copy(event):
            self.load_cif_path(path)

    # -- settings ---------------------------------------------------------

    def apply_settings(self, settings) -> None:
        settings = {**default_settings(), **(settings or {})}
        self._updating = True
        try:
            if settings.get("source") in SOURCES:
                self.source_combo.setCurrentText(settings["source"])
            self.cif_edit.setText(str(settings.get("cif_path", "") or ""))
            self.expand_check.setChecked(bool(settings.get("expand_symmetry", True)))
            self.primitive_check.setChecked(bool(settings.get("primitive_cell", False)))
            self.auto_preview_check.setChecked(
                bool(settings.get("auto_preview_3d", True))
            )
            self.bonds_check.setChecked(bool(settings.get("preview_bonds", False)))
            for spin, value in zip(
                self.miller_spins, settings.get("miller") or [0, 0, 1]
            ):
                spin.setValue(int(value))
            self.four_index_check.setChecked(
                bool(settings.get("miller_four_index", False))
            )
            self.layers_spin.setValue(max(1, int(settings.get("layers", 6))))
            self.vacuum_spin.setValue(float(settings.get("vacuum", 15.0)))
            self.shift_spin.setValue(float(settings.get("shift", 0.0)))
            self.orthogonal_check.setChecked(bool(settings.get("orthogonal_c", True)))
            for spin, value in zip(
                self.repeat_spins, settings.get("supercell") or [1, 1, 1]
            ):
                spin.setValue(max(1, int(value)))
        finally:
            self._updating = False
        self._show_source_widgets()
        self._show_i_index()
        # The user changed nothing yet, so the 3D view stays as it is.
        self._edited = False
        self._auto_previewed_key = None
        self.update_preview()

    def read_settings(self) -> dict:
        return {
            "source": self.source_combo.currentText(),
            "cif_path": self.cif_edit.text(),
            "expand_symmetry": self.expand_check.isChecked(),
            "primitive_cell": self.primitive_check.isChecked(),
            "auto_preview_3d": self.auto_preview_check.isChecked(),
            "preview_bonds": self.bonds_check.isChecked(),
            "miller": [spin.value() for spin in self.miller_spins],
            "miller_four_index": self.four_index_check.isChecked(),
            "layers": self.layers_spin.value(),
            "vacuum": self.vacuum_spin.value(),
            "shift": self.shift_spin.value(),
            "orthogonal_c": self.orthogonal_check.isChecked(),
            "supercell": [spin.value() for spin in self.repeat_spins],
        }

    def miller(self):
        """The (hkl) triple, folding a hexagonal (hkil) entry down to three indices."""
        h, k, l = (spin.value() for spin in self.miller_spins)
        if self.four_index_check.isChecked():
            return slab_module.normalize_miller([h, k, -(h + k), l])
        return slab_module.normalize_miller([h, k, l])

    # -- building ---------------------------------------------------------

    def load_bulk(self):
        """The bulk cell for the current source. Raises ValueError on failure."""
        expand = self.expand_check.isChecked()
        if self.source_combo.currentText() == SOURCE_VIEWER:
            dock = self.get_cif_viewer() if self.get_cif_viewer is not None else None
            if dock is None:
                raise ValueError(
                    "The CIF Viewer panel is not open. Open it from View > CIF Viewer "
                    "Panel, or choose the CIF file source."
                )
            structure = getattr(dock, "structure", None)
            bulk = cell_from_viewer_structure(structure, expand_asymmetric=expand)
            if not getattr(structure, "is_asymmetric_unit_only", False):
                # The viewer expanded it already.  Left at 1 ("no operations found")
                # a complete cell would be reported as its asymmetric unit.
                bulk = replace(bulk, symmetry_operations=2)
            return bulk

        path = self.cif_edit.text().strip()
        if not path:
            raise ValueError("Choose a CIF file first.")
        if not os.path.isfile(path):
            raise ValueError(f"CIF file not found:\n{path}")
        # Reading a large CIF takes seconds; do it once, not at every spin step.
        status = os.stat(path)
        key = (path, status.st_mtime_ns, status.st_size, expand)
        if self._file_cache is None or self._file_cache[0] != key:
            self._file_cache = (key, parse_cif_file(path, expand=expand))
        return self._file_cache[1]

    def _notes_on(self, bulk):
        """Warnings about a bulk cell, kept until the bulk changes (they are slow)."""
        key = cell_key(bulk) + tuple(
            getattr(bulk, field.name)
            for field in fields(bulk)
            if field.name not in ("lattice", "atoms")
        )
        if self._bulk_notes is None or self._bulk_notes.key != key:
            warnings = structure_warnings(bulk)
            # Older shared modules have no Cell.incomplete; there only the text tells.
            flag = getattr(bulk, "incomplete", None)
            incomplete = [text for text in warnings if "asymmetric unit" in text]
            if flag is False:
                incomplete = []
            elif flag and not incomplete:
                incomplete = ["Only the asymmetric unit of the bulk could be read."]
            if not incomplete:
                incomplete = self._missing_sites(bulk)
                warnings = incomplete + warnings
            self._bulk_notes = SimpleNamespace(
                key=key,
                warnings=warnings,
                incomplete=incomplete,
                primitive=None,
                reduced=False,
            )
        return self._bulk_notes

    def _missing_sites(self, bulk):
        """The warning for expansion switched off in a CIF that names no space group."""
        if self.expand_check.isChecked():
            return []
        if self.source_combo.currentText() == SOURCE_VIEWER:
            missing = bulk.symmetry_operations == 0
        else:
            try:
                full = parse_cif_file(self.cif_edit.text().strip(), expand=True)
            except (ValueError, OSError):
                return []
            missing = len(full.atoms) > len(bulk.atoms)
        if not missing:
            return []
        return [
            "Symmetry expansion is switched off, so only the asymmetric unit of the "
            "bulk is used. That is not the full crystal."
        ]

    def _build(self):
        """The slab for the current settings, with what the summary says about it."""
        bulk = self.load_bulk()
        notes = self._notes_on(bulk)
        cut_from, reduced = bulk, False
        if self.primitive_check.isChecked():
            if notes.primitive is None:
                notes.primitive = primitive_cell(bulk)
                notes.reduced = notes.primitive is not bulk
            cut_from, reduced = notes.primitive, notes.reduced
        miller = self.miller()
        if self.four_index_check.isChecked() and not slab_module.is_hexagonal(cut_from):
            a, b, _ = cut_from.lengths
            raise ValueError(
                "(hkil) needs hexagonal axes (a = b, alpha = beta = 90, gamma = 120), but "
                f"the cell being cut has a={a:.4f} b={b:.4f} A, "
                "alpha={:.2f} beta={:.2f} gamma={:.2f}. ".format(*cut_from.angles)
                + (
                    "Untick 'Reduce the bulk to its primitive cell' or (hkil)."
                    if reduced
                    else "Untick (hkil) and give (h k l) for this cell."
                )
            )
        single = slab_module.build_slab(
            cut_from,
            miller=miller,
            layers=self.layers_spin.value(),
            vacuum=self.vacuum_spin.value(),
            shift=self.shift_spin.value(),
            orthogonal_c=self.orthogonal_check.isChecked(),
        )
        repeats = [spin.value() for spin in self.repeat_spins]
        return SimpleNamespace(
            cell=make_supercell(single, repeats),
            single=single,
            cut_from=cut_from,
            reduced=reduced,
            miller=miller,
            notes=notes,
        )

    def build_slab(self):
        return self._build().cell

    def update_preview(self, *_args) -> None:
        """Rebuild the slab and its summary; draw it if the user edited something."""
        if self._updating:
            return
        self.persistent_settings.update(self.read_settings())
        try:
            built = self._build()
            summary = self._describe(built)
        except (ValueError, OSError) as exc:
            self._slab = None
            self._slab_error = str(exc)
            self._incomplete = []
            self.clear_3d_preview()
            self.summary_label.setText(f"<b>{html.escape(str(exc), quote=False)}</b>")
            self.preview.setPlainText(f"# {exc}")
            self.save_button.setEnabled(False)
            self.copy_button.setEnabled(False)
            return

        self._slab = built.cell
        self._slab_error = ""
        self._incomplete = built.notes.incomplete
        self.summary_label.setText(summary)
        self.preview.setPlainText(self._cif_text())
        self.save_button.setEnabled(True)
        self.copy_button.setEnabled(True)
        if self._edited:
            self.auto_preview(self._slab)

    def _cif_text(self) -> str:
        """The slab as CIF, with a comment on what the bulk was missing."""
        # write_cif puts its own warning into a cell marked incomplete.
        marked = getattr(self._slab, "incomplete", False)
        notes = [] if marked else list(self._incomplete)
        vacancies = getattr(self._slab, "vacancies_dropped", 0)
        if vacancies:
            notes.append(
                f"{vacancies} vacancy site(s) of the bulk hold no atom and were left out."
            )
        return cif_comment(notes) + write_cif(self._slab)

    def _refresh(self) -> None:
        """Rebuild before the slab is used: the file or the viewer may have changed."""
        before = None if self._slab is None else cell_key(self._slab)
        edited, self._edited = self._edited, False
        # Some drives keep times to 2 s only, so a rewritten file can look the same.
        self._file_cache = None
        try:
            self.update_preview()
        finally:
            self._edited = edited
        # Unchanged means already drawn, or cleared by the user: leave the 3D view.
        if edited and self._slab is not None and cell_key(self._slab) != before:
            self.auto_preview(self._slab)

    def _describe(self, built) -> str:
        cell, single = built.cell, built.single
        layers, vacuum = self.layers_spin.value(), self.vacuum_spin.value()
        shift = self.shift_spin.value()
        a, b, c = cell.lengths
        alpha, beta, gamma = cell.angles
        area = slab_module.surface_area(cell)
        cut = slab_module.cut_info(built.cut_from, single, built.miller, layers, shift)
        lines = [
            f"{len(cell.atoms)} atoms",
            f"a={a:.4f} b={b:.4f} c={c:.4f} A, "
            f"alpha={alpha:.2f} beta={beta:.2f} gamma={gamma:.2f} deg",
            f"surface area = {area:.4f} A<sup>2</sup>, "
            f"slab thickness = {slab_module.slab_thickness(single):.4f} A",
            f"{cut.planes} atomic plane(s) in {layers} layer(s); bottom face "
            f"{html.escape(cut.bottom)}, top face {html.escape(cut.top)} (atoms within "
            f"{slab_module.PLANE_TOLERANCE:g} A in height count as one plane)",
        ]
        if built.reduced:
            cut_from = built.cut_from
            lines.append(
                "(h k l) refers to the primitive cell: "
                "a={:.4f} b={:.4f} c={:.4f} A, ".format(*cut_from.lengths)
                + "alpha={:.2f} beta={:.2f} gamma={:.2f} deg".format(*cut_from.angles)
            )
        slabs = self.repeat_spins[2].value()
        if slabs > 1 and vacuum > 0:
            lines.append(
                f"The cell holds {slabs} separate slabs with vacuum between them; "
                "raise Layers for a thicker slab."
            )

        warnings = list(built.notes.warnings)
        if cut.better_shift is not None:
            warnings.append(
                f"The cut runs through a gap of only {cut.cut_gap:.2f} A, while the widest "
                f"gap between planes is {cut.widest_gap:.2f} A. A layer may be "
                "split between the two faces. Termination shift "
                f"{cut.better_shift:.3f} cuts the next wide gap."
            )
        if vacuum < 3.0 and self.orthogonal_check.isChecked():
            here, in_bulk = slab_module.boundary_contacts(
                built.cut_from, single, built.miller, layers
            )
            if here < in_bulk - 0.05:
                warnings.append(
                    f"With {vacuum:g} A of vacuum, atoms come within {here:.2f} A of the "
                    f"next slab along c ({in_bulk:.2f} A in the bulk), because c along "
                    "the surface normal breaks the stacking. Add vacuum, or untick "
                    "'Put c along the surface normal' to keep the bulk."
                )
        lines += [
            f'<span style="color:#d32f2f">{html.escape(text, quote=False)}</span>'
            for text in warnings
        ]
        return "<br>".join(lines)

    # -- output -----------------------------------------------------------

    def auto_preview(self, cell) -> None:
        """Show a newly built slab without being asked.

        Keyed on the structure, so re-rendering the CIF text or reopening the
        dialog does not repaint the 3D view, while a different surface, layer
        count or vacuum does.  Failures stay silent: nothing was clicked.
        """
        if cell is None or not self.auto_preview_check.isChecked():
            return
        key = (cell_key(cell), self.bonds_check.isChecked())
        if key == self._auto_previewed_key:
            return
        try:
            self._preview_actors = cell_preview.show_cell(
                self.context,
                cell,
                self._preview_actors,
                show_bonds=self.bonds_check.isChecked(),
            )
            self._auto_previewed_key = key
        except (ValueError, OSError, AttributeError, ImportError, RuntimeError) as exc:
            logging.debug("Automatic 3D preview skipped: %s", exc)

    def preview_in_3d(self) -> None:
        """Draw the current slab, box included, in MoleditPy's 3D view."""
        self._refresh()
        if self._slab is None:
            QMessageBox.warning(self, "3D preview", self._slab_error)
            return
        bonds = self.bonds_check.isChecked()
        try:
            self._preview_actors = cell_preview.show_cell(
                self.context, self._slab, self._preview_actors, show_bonds=bonds
            )
            self._auto_previewed_key = (cell_key(self._slab), bonds)
        except (ValueError, OSError, AttributeError, ImportError, RuntimeError) as exc:
            QMessageBox.warning(self, "3D preview", str(exc))

    def clear_3d_preview(self) -> None:
        """Remove the cell box.  Safe to call when nothing was drawn."""
        self._preview_actors = cell_preview.clear_cell_box(
            self.context, self._preview_actors
        )
        self._auto_previewed_key = None

    def _browse_cif(self) -> None:  # pragma: no cover - file dialog
        path, _ = QFileDialog.getOpenFileName(
            self, "Open CIF", self.cif_edit.text(), "CIF files (*.cif);;All files (*)"
        )
        if path:
            self.load_cif_path(path)

    def copy_cif(self) -> None:
        from PySide6.QtWidgets import QApplication

        self._refresh()
        if self._slab is None:
            return
        clipboard = QApplication.clipboard()
        if clipboard is not None:
            clipboard.setText(self.preview.toPlainText())

    def save_cif(self) -> None:
        self._refresh()
        if self._slab is None:
            QMessageBox.warning(
                self,
                "Slab Builder",
                f"There is no valid slab to write.\n{self._slab_error}".strip(),
            )
            return
        if self._incomplete:
            # The slab is written as P 1, so most later programs cannot notice this.
            answer = QMessageBox.question(
                self,
                "Slab Builder",
                "\n".join(self._incomplete)
                + "\n\nAtoms of the crystal are missing from this slab, and "
                "the saved file is P 1, so most programs reading it cannot tell. "
                "Save it anyway?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            )
            if answer != QMessageBox.StandardButton.Yes:
                return
        suggested = f"{self._slab.name}.cif"
        path, _ = QFileDialog.getSaveFileName(
            self, "Save the slab as CIF", suggested, "CIF files (*.cif);;All files (*)"
        )
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8", newline="\n") as handle:
                handle.write(self._cif_text())
        except OSError as exc:
            QMessageBox.critical(
                self, "Slab Builder", f"Could not write the file:\n{exc}"
            )
            return
        QMessageBox.information(self, "Slab Builder", f"Wrote\n{os.path.abspath(path)}")

    # -- internals --------------------------------------------------------

    def _on_edit(self, *_args) -> None:
        """A change made in this dialog: record it, rebuild and draw."""
        if self._updating:
            return
        settings = {**self.persistent_settings, **self.read_settings()}
        if settings != self.persistent_settings and self.mark_modified is not None:
            try:
                self.mark_modified()
            except Exception:  # pragma: no cover - host API guard
                pass
        self._edited = True
        self.update_preview()

    def _reload(self, *_args) -> None:
        self._file_cache = None
        self._on_edit()

    def _show_source_widgets(self) -> None:
        text = self.source_combo.currentText()
        self.cif_widget.setVisible(text == SOURCE_CIF)
        self.viewer_widget.setVisible(text == SOURCE_VIEWER)

    def _on_source_changed(self, *_args) -> None:
        self._show_source_widgets()
        self._on_edit()

    def _show_i_index(self) -> None:
        h, k = self.miller_spins[0].value(), self.miller_spins[1].value()
        four_index = self.four_index_check.isChecked()
        self.i_label.setText(f"i: {-(h + k)}" if four_index else "")
        self.i_label.setVisible(four_index)

    def _on_miller_changed(self, *_args) -> None:
        self._show_i_index()
        self._on_edit()
