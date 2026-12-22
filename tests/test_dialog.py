import os
import sys
import types

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from slab_builder import cell_model as cm  # noqa: E402
from slab_builder import slab as sl  # noqa: E402
from slab_builder.main_dialog import (  # noqa: E402
    SOURCE_CIF,
    SOURCE_VIEWER,
    SlabBuilderDialog,
    default_settings,
)

from shared_fixtures import CUBIC_CIF  # noqa: E402


def _viewer_structure():
    lengths, angles = (4.0, 4.0, 4.0), (90.0, 90.0, 90.0)
    lattice = cm.cell_vectors(lengths, angles)
    atoms = [
        types.SimpleNamespace(
            label="Fe1", element="Fe", fract=np.zeros(3), occupancy=1.0
        )
    ]
    return types.SimpleNamespace(
        name="bulk",
        cell_lengths=lengths,
        cell_angles=angles,
        lattice=lattice,
        atoms=atoms,
        space_group="P 1",
        is_asymmetric_unit_only=False,
    )


@pytest.fixture
def dialog(qapp, tmp_path):
    cif = tmp_path / "bulk.cif"
    cif.write_text(CUBIC_CIF, encoding="utf-8")
    viewer = types.SimpleNamespace(structure=_viewer_structure())
    dlg = SlabBuilderDialog(
        persistent_settings=default_settings(), get_cif_viewer=lambda: viewer
    )
    dlg.cif_edit.setText(str(cif))
    yield dlg
    dlg.deleteLater()


def test_dialog_builds_a_slab_from_a_cif(dialog):
    assert dialog._slab is not None
    assert dialog._slab.source == "slab"
    assert dialog.save_button.isEnabled()
    assert "data_" in dialog.preview.toPlainText()


def test_preview_is_valid_cif(dialog):
    reparsed = cm.parse_cif(dialog.preview.toPlainText(), expand=False)
    assert len(reparsed.atoms) == len(dialog._slab.atoms)


def test_summary_reports_area_and_thickness(dialog):
    text = dialog.summary_label.text()
    assert "surface area" in text
    assert "slab thickness" in text


def test_layers_change_the_atom_count(dialog):
    before = len(dialog._slab.atoms)
    dialog.layers_spin.setValue(dialog.layers_spin.value() + 2)
    assert len(dialog._slab.atoms) > before


def test_vacuum_changes_the_c_axis(dialog):
    before = dialog._slab.lengths[2]
    dialog.vacuum_spin.setValue(dialog.vacuum_spin.value() + 10.0)
    assert dialog._slab.lengths[2] == pytest.approx(before + 10.0)


def test_supercell_multiplies_the_slab(dialog):
    before = len(dialog._slab.atoms)
    dialog.repeat_spins[0].setValue(2)
    assert len(dialog._slab.atoms) == 2 * before


def _set_spins_blocked(dialog, layers, repeats):
    spins = [dialog.layers_spin, *dialog.repeat_spins]
    for spin, value in zip(spins, [layers, *repeats]):
        spin.blockSignals(True)
        spin.setValue(value)
        spin.blockSignals(False)


def test_supercell_over_the_atom_limit_is_refused(dialog):
    _set_spins_blocked(dialog, 20, (20, 20, 20))
    dialog.update_preview()
    assert dialog._slab is None
    assert not dialog.save_button.isEnabled()
    assert "100,000" in dialog.summary_label.text()


def test_build_slab_raises_over_the_atom_limit(dialog):
    _set_spins_blocked(dialog, 20, (20, 20, 20))
    with pytest.raises(ValueError, match="100,000"):
        dialog.build_slab()


def test_miller_indices_change_the_surface(dialog):
    area_001 = sl.surface_area(dialog._slab)
    dialog.miller_spins[0].setValue(1)  # (1 0 1)
    assert sl.surface_area(dialog._slab) != pytest.approx(area_001)


def test_four_index_mode_shows_i_and_folds_to_three(dialog):
    dialog.four_index_check.setChecked(True)
    dialog.miller_spins[0].setValue(1)
    dialog.miller_spins[1].setValue(0)
    assert dialog.i_label.text() == "i: -1"
    assert dialog.miller() == (1, 0, 1)


def test_three_index_mode_ignores_i(dialog):
    dialog.four_index_check.setChecked(False)
    dialog.miller_spins[0].setValue(1)
    assert dialog.miller() == (1, 0, 1)


def test_viewer_source(dialog):
    dialog.source_combo.setCurrentText(SOURCE_VIEWER)
    assert dialog._slab is not None
    assert dialog._slab.source == "slab"


def test_viewer_source_without_a_panel(qapp):
    dlg = SlabBuilderDialog(persistent_settings={}, get_cif_viewer=lambda: None)
    dlg.source_combo.setCurrentText(SOURCE_VIEWER)
    assert dlg._slab is None
    assert "not open" in dlg.preview.toPlainText()
    assert not dlg.save_button.isEnabled()
    dlg.deleteLater()


def test_missing_cif_path_is_reported(qapp):
    dlg = SlabBuilderDialog(persistent_settings={})
    assert "Choose a CIF file" in dlg.preview.toPlainText()
    dlg.deleteLater()


def test_missing_cif_file_is_reported(dialog, tmp_path):
    dialog.cif_edit.setText(str(tmp_path / "nope.cif"))
    assert "not found" in dialog.preview.toPlainText()
    assert dialog._slab is None


def test_settings_roundtrip(dialog, tmp_path):
    settings = {
        "source": SOURCE_CIF,
        "cif_path": dialog.cif_edit.text(),
        "expand_symmetry": False,
        "primitive_cell": True,
        "preview_bonds": True,
        "auto_preview_3d": False,
        "miller": [1, 1, 0],
        "miller_four_index": False,
        "layers": 4,
        "vacuum": 12.5,
        "shift": 0.25,
        "orthogonal_c": False,
        "supercell": [2, 1, 1],
    }
    dialog.apply_settings(settings)
    assert dialog.read_settings() == settings


def test_settings_reach_the_persistent_dict(dialog):
    dialog.layers_spin.setValue(3)
    assert dialog.persistent_settings["layers"] == 3


def test_marks_the_project_modified(qapp, tmp_path):
    cif = tmp_path / "bulk.cif"
    cif.write_text(CUBIC_CIF, encoding="utf-8")
    seen = []
    dlg = SlabBuilderDialog(persistent_settings={}, mark_modified=lambda: seen.append(1))
    dlg.cif_edit.setText(str(cif))
    assert seen
    dlg.deleteLater()


def test_save_writes_a_cif(dialog, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    target = tmp_path / "slab.cif"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), ""))
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: None)
    dialog.save_cif()
    text = target.read_text(encoding="utf-8")
    assert text.startswith("data_")
    assert "\r" not in text
    assert len(cm.parse_cif(text, expand=False).atoms) == len(dialog._slab.atoms)


def test_save_is_cancellable(dialog, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QFileDialog

    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: ("", ""))
    before = sorted(path.name for path in tmp_path.iterdir())
    dialog.save_cif()
    assert sorted(path.name for path in tmp_path.iterdir()) == before


def test_save_without_a_slab_warns(qapp, monkeypatch):
    from PySide6.QtWidgets import QMessageBox

    seen = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: seen.append(a))
    dlg = SlabBuilderDialog(persistent_settings={})
    dlg.save_cif()
    assert seen
    dlg.deleteLater()


def test_copy_cif(dialog, qapp):
    dialog.copy_cif()
    assert "data_" in qapp.clipboard().text()


def test_source_switch_toggles_the_widgets(dialog):
    dialog.source_combo.setCurrentText(SOURCE_VIEWER)
    assert dialog.viewer_widget.isVisibleTo(dialog)
    assert not dialog.cif_widget.isVisibleTo(dialog)
    dialog.source_combo.setCurrentText(SOURCE_CIF)
    assert dialog.cif_widget.isVisibleTo(dialog)


# -- drag and drop ----------------------------------------------------------


class _FakeUrl:
    def __init__(self, path):
        self._path = path

    def toLocalFile(self):
        return self._path


class _FakeMime:
    def __init__(self, paths):
        self._urls = [_FakeUrl(p) for p in paths]

    def hasUrls(self):
        return bool(self._urls)

    def urls(self):
        return self._urls


from PySide6.QtCore import Qt  # noqa: E402


class _FakeDropEvent:
    def __init__(self, mime):
        self._mime = mime
        self.accepted = False
        self.ignored = False

    def mimeData(self):
        return self._mime

    def possibleActions(self):
        return Qt.DropAction.CopyAction | Qt.DropAction.MoveAction

    def setDropAction(self, action):
        self.action = action

    def accept(self):
        self.accepted = True

    def ignore(self):
        self.ignored = True


def test_dropped_cif_path_picks_the_cif():
    from slab_builder.main_dialog import dropped_cif_path

    assert dropped_cif_path(_FakeMime(["/tmp/a.txt", "/tmp/b.CIF"])) == "/tmp/b.CIF"
    # mmCIF tags (_cell.length_a) are not read, so the file is not offered as one.
    assert dropped_cif_path(_FakeMime(["/tmp/c.mmcif"])) == ""
    assert dropped_cif_path(_FakeMime(["/tmp/a.xyz"])) == ""
    assert dropped_cif_path(None) == ""


def test_dropping_a_cif_switches_the_source_over(dialog, tmp_path):
    path = tmp_path / "dropped.cif"
    path.write_text(CUBIC_CIF, encoding="utf-8")
    dialog.source_combo.setCurrentText(SOURCE_VIEWER)
    event = _FakeDropEvent(_FakeMime([str(path)]))
    dialog.dropEvent(event)
    assert event.accepted
    assert dialog.source_combo.currentText() == SOURCE_CIF
    assert dialog.cif_edit.text() == str(path)


def test_a_drag_without_a_cif_is_refused(dialog):
    event = _FakeDropEvent(_FakeMime(["/tmp/notes.txt"]))
    dialog.dragEnterEvent(event)
    assert event.ignored and not event.accepted


def test_the_dialog_accepts_drops(dialog):
    assert dialog.acceptDrops()


# -- drag and drop, save and copy -------------------------------------------


def test_a_drag_move_follows_the_same_rule(dialog):
    event = _FakeDropEvent(_FakeMime(["/tmp/x.cif"]))
    dialog.dragMoveEvent(event)
    assert event.accepted


def test_saving_to_an_unwritable_path_reports_the_error(dialog, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    monkeypatch.setattr(
        QFileDialog, "getSaveFileName", lambda *a, **k: (str(tmp_path / "missing" / "s.cif"), "")
    )
    seen = []
    monkeypatch.setattr(QMessageBox, "critical", lambda *a, **k: seen.append(a))
    dialog.save_cif()
    assert seen


def test_saving_writes_the_cif(dialog, tmp_path, monkeypatch):
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    target = tmp_path / "slab.cif"
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), ""))
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: None)
    dialog.save_cif()
    assert "data_" in target.read_text(encoding="utf-8")


def test_cancelling_the_save_writes_nothing(dialog, monkeypatch):
    from PySide6.QtWidgets import QFileDialog

    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **k: ("", ""))
    dialog.save_cif()


def test_copying_the_cif_reaches_the_clipboard(dialog, qapp):
    dialog.copy_cif()
    assert "data_" in qapp.clipboard().text()


from PySide6.QtCore import Qt  # noqa: E402


COPY_OR_MOVE = Qt.DropAction.CopyAction | Qt.DropAction.MoveAction


def _shift_event(kind, path, actions=COPY_OR_MOVE):
    """A real Qt event with Shift held, the way Explorer asks for a move."""
    from PySide6.QtCore import QMimeData, QPoint, QPointF, QUrl
    from PySide6.QtGui import QDragEnterEvent, QDragMoveEvent, QDropEvent

    mime = QMimeData()
    mime.setUrls([QUrl.fromLocalFile(str(path))])
    left, shift = Qt.MouseButton.LeftButton, Qt.KeyboardModifier.ShiftModifier
    if kind == "drop":
        event = QDropEvent(QPointF(1, 1), actions, mime, left, shift)
    elif kind == "move":
        event = QDragMoveEvent(QPoint(1, 1), actions, mime, left, shift)
    else:
        event = QDragEnterEvent(QPoint(1, 1), actions, mime, left, shift)
    # The event does not own its mime data, which has to outlive it.
    event.keepalive = mime
    return event


def test_a_shift_drop_on_the_dialog_is_a_copy(dialog, tmp_path):
    path = tmp_path / "x.cif"
    enter = _shift_event("enter", path)
    assert enter.proposedAction() == Qt.DropAction.MoveAction
    dialog.dragEnterEvent(enter)
    assert enter.dropAction() == Qt.DropAction.CopyAction
    event = _shift_event("drop", path)
    dialog.dropEvent(event)
    assert event.isAccepted()
    assert event.dropAction() == Qt.DropAction.CopyAction
    assert dialog.cif_edit.text() == path.as_posix()


def test_a_source_that_can_only_move_is_refused_by_the_dialog(dialog, tmp_path):
    before = dialog.cif_edit.text()
    event = _shift_event("drop", tmp_path / "x.cif", actions=Qt.DropAction.MoveAction)
    dialog.dropEvent(event)
    assert not event.isAccepted()
    assert dialog.cif_edit.text() == before
