"""Dialog and project state; the faults reported for 0.10.4."""

import os
import sys
import types
from dataclasses import dataclass, fields, replace

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import slab_builder as plugin  # noqa: E402
from slab_builder import cell_model as cm  # noqa: E402
from slab_builder import main_dialog  # noqa: E402
from slab_builder.main_dialog import SOURCE_VIEWER, SlabBuilderDialog  # noqa: E402

from shared_fixtures import CUBIC_CIF  # noqa: E402
from test_plugin import FakeContext  # noqa: E402

NO_OPERATIONS = CUBIC_CIF.replace(
    "loop_\n_symmetry_equiv_pos_as_xyz\n'x, y, z'\n'x+1/2, y+1/2, z+1/2'\n", ""
)
NO_SYMBOL = CUBIC_CIF.replace("_symmetry_space_group_name_H-M 'I m -3 m'\n", "")


def p1_cif(element="Fe", lengths=(4.0, 4.0, 4.0), angles=(90.0, 90.0, 90.0), sites=None):
    """CIF text of a complete P1 cell."""
    lattice = cm.cell_vectors(lengths, angles)
    atoms = tuple(
        cm.CellAtom(name, name, np.array(fract), np.array(fract) @ lattice, 1.0)
        for name, fract in (sites or [(element, (0.0, 0.0, 0.0))])
    )
    return cm.write_cif(cm.Cell("bulk", lengths, angles, lattice, atoms))


@pytest.fixture
def write(tmp_path):
    def _write(text, name="bulk.cif"):
        path = tmp_path / name
        path.write_text(text, encoding="utf-8")
        # Some file systems keep coarse times; make every rewrite a new one.
        _write.time += 10
        os.utime(path, (_write.time, _write.time))
        return str(path)

    _write.time = 1_700_000_000
    return _write


@pytest.fixture
def drawn(monkeypatch):
    """Slabs handed to MoleditPy's 3D view, as (cell, bonds)."""
    calls = []

    def show_cell(context, cell, actors=(), show_bonds=False, **kwargs):
        calls.append((cell, show_bonds))
        return ["box"]

    monkeypatch.setattr(main_dialog.cell_preview, "show_cell", show_cell)
    monkeypatch.setattr(main_dialog.cell_preview, "clear_cell_box", lambda *a, **k: [])
    return calls


@pytest.fixture
def open_dialog(qapp, drawn):
    dialogs = []

    def _open(path="", get_cif_viewer=None, mark_modified=None, **settings):
        dialog = SlabBuilderDialog(
            persistent_settings={"cif_path": path, "layers": 2, **settings},
            get_cif_viewer=get_cif_viewer,
            mark_modified=mark_modified,
        )
        dialogs.append(dialog)
        return dialog

    yield _open
    for dialog in dialogs:
        dialog.close()
        dialog.deleteLater()


@pytest.fixture
def save_to(tmp_path, monkeypatch):
    """Answer the save dialogs; returns (target path, questions asked, answer box)."""
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    target = tmp_path / "slab.cif"
    questions = []
    answer = {"button": QMessageBox.StandardButton.Yes}

    def question(parent, title, text, buttons, default):
        questions.append((text, default))
        return answer["button"]

    monkeypatch.setattr(
        QFileDialog, "getSaveFileName", lambda *a, **k: (str(target), "")
    )
    monkeypatch.setattr(QMessageBox, "information", lambda *a, **k: None)
    monkeypatch.setattr(QMessageBox, "question", question)
    return target, questions, answer


def viewer(element="Fe", a=4.0, space_group="P 1", asymmetric=False):
    lattice = cm.cell_vectors((a, a, a), (90.0, 90.0, 90.0))
    atom = types.SimpleNamespace(
        label=element, element=element, fract=np.zeros(3), occupancy=1.0
    )
    return types.SimpleNamespace(
        name="bulk",
        cell_lengths=(a, a, a),
        cell_angles=(90.0, 90.0, 90.0),
        lattice=lattice,
        atoms=[atom],
        space_group=space_group,
        is_asymmetric_unit_only=asymmetric,
    )


# -- an incomplete bulk -----------------------------------------------------


@pytest.mark.parametrize(
    "text,expand",
    [(NO_OPERATIONS, True), (CUBIC_CIF, False), (NO_SYMBOL, False)],
    ids=["no operations", "expand off", "expand off, no symbol"],
)
def test_a_slab_of_the_asymmetric_unit_is_flagged(
    open_dialog, write, save_to, monkeypatch, text, expand
):
    from PySide6.QtWidgets import QMessageBox

    # pymatgen, where installed, expands the symbol: then nothing is missing.
    monkeypatch.setattr(cm, "_spacegroup_operations", lambda symbol: [])
    target, questions, answer = save_to
    dialog = open_dialog(write(text), expand_symmetry=expand)
    assert "asymmetric unit" in dialog.summary_label.text()
    assert "color:" in dialog.summary_label.text()

    answer["button"] = QMessageBox.StandardButton.No
    dialog.save_cif()
    assert not target.exists()
    assert "asymmetric unit" in questions[0][0]
    assert questions[0][1] == QMessageBox.StandardButton.No

    answer["button"] = QMessageBox.StandardButton.Yes
    dialog.save_cif()
    saved = target.read_text(encoding="utf-8")
    assert saved == dialog.preview.toPlainText()
    # Once: newer shared modules write a warning of their own.
    assert saved.count("# WARNING") == 1
    assert "asymmetric" in saved
    assert saved.isascii()
    # The comment does not disturb a reader.
    again = cm.parse_cif(saved)
    assert again.elements == dialog._slab.elements
    assert again.lengths == pytest.approx(dialog._slab.lengths)
    assert again.name == dialog._slab.name


def test_a_complete_bulk_is_saved_without_a_question(open_dialog, write, save_to):
    target, questions, _ = save_to
    dialog = open_dialog(write(CUBIC_CIF))
    assert "color:" not in dialog.summary_label.text()
    dialog.save_cif()
    assert questions == []
    assert target.read_text(encoding="utf-8").startswith("data_")


def test_a_complete_viewer_structure_is_not_called_incomplete(open_dialog):
    holder = types.SimpleNamespace(structure=viewer(space_group="P m -3 m"))
    dialog = open_dialog(get_cif_viewer=lambda: holder, source=SOURCE_VIEWER)
    assert dialog._slab is not None
    assert "asymmetric unit" not in dialog.summary_label.text()

    holder.structure = viewer(space_group=None, asymmetric=True)
    dialog.expand_check.setChecked(False)
    assert "asymmetric unit" in dialog.summary_label.text()


def test_other_structure_warnings_are_shown_too(open_dialog, write):
    text = p1_cif(sites=[("Fe", (0.0, 0.0, 0.0)), ("Ni", (0.0, 0.0, 0.05))])
    dialog = open_dialog(write(text))
    assert "closer than 0.6 A" in dialog.summary_label.text()
    assert dialog.preview.toPlainText().startswith("data_")


@dataclass(frozen=True)
class MarkedCell(cm.Cell):
    """A cell as newer shared modules give it; the present ones lack the fields."""

    vacancies_dropped: int = 0
    incomplete: bool = False


@pytest.mark.parametrize("incomplete", [True, False])
def test_a_cell_marked_by_the_shared_reader_is_believed(
    open_dialog, write, monkeypatch, incomplete
):
    original = main_dialog.parse_cif_file

    def parse(path, expand=True):
        cell = original(path, expand=expand)
        values = {field.name: getattr(cell, field.name) for field in fields(cm.Cell)}
        values.update(vacancies_dropped=3, incomplete=incomplete)
        return MarkedCell(**values)

    monkeypatch.setattr(main_dialog, "parse_cif_file", parse)
    monkeypatch.setattr(main_dialog, "structure_warnings", lambda cell: [])
    dialog = open_dialog(write(CUBIC_CIF), supercell=[2, 1, 1])
    assert dialog._slab.incomplete is incomplete
    assert dialog._slab.vacancies_dropped == 3
    assert bool(dialog._incomplete) is incomplete
    # The mark itself is written by the shared write_cif, not by the dialog.
    comments = [
        line for line in dialog.preview.toPlainText().splitlines() if line.startswith("#")
    ]
    assert sum("vacancy" in line for line in comments) == 1
    assert sum("asymmetric unit of the bulk" in line for line in comments) == 0


# -- Miller indices ---------------------------------------------------------


@pytest.mark.parametrize("gamma,accepted", [(120.0, True), (60.0, False)])
def test_four_indices_need_hexagonal_axes(open_dialog, write, gamma, accepted):
    path = write(p1_cif("Ti", (2.95, 2.95, 4.69), (90.0, 90.0, gamma)))
    dialog = open_dialog(path, miller=[1, 1, 0], miller_four_index=True)
    assert (dialog._slab is not None) is accepted
    assert ("needs hexagonal axes" in dialog.summary_label.text()) is not accepted
    dialog.four_index_check.setChecked(False)
    assert dialog._slab is not None
    assert dialog.i_label.text() == ""


def test_the_summary_names_the_primitive_cell_the_indices_refer_to(open_dialog, write):
    dialog = open_dialog(write(CUBIC_CIF))
    assert "primitive cell" not in dialog.summary_label.text()
    dialog.primitive_check.setChecked(True)
    text = dialog.summary_label.text()
    assert "(h k l) refers to the primitive cell: a=3.4641 b=3.4641" in text
    dialog.four_index_check.setChecked(True)
    assert "Reduce the bulk to its primitive cell" in dialog.summary_label.text()


def test_i_is_blank_until_four_indices_are_asked_for(open_dialog):
    dialog = open_dialog()
    assert dialog.i_label.text() == ""
    dialog.four_index_check.setChecked(True)
    assert dialog.i_label.text() == "i: 0"


# -- summary ----------------------------------------------------------------


def test_the_summary_describes_the_faces(open_dialog, write):
    dialog = open_dialog(write(CUBIC_CIF), layers=6)
    text = dialog.summary_label.text()
    assert "12 atomic plane(s) in 6 layer(s)" in text
    assert "bottom face Fe, top face Fe" in text
    assert "not atomic planes" in dialog.layers_spin.toolTip()


def test_a_buckled_layer_cut_in_two_is_warned_about(open_dialog, write):
    sites = [
        ("Ba", (0.0, 0.0, 0.0)),
        ("Ti", (0.5, 0.5, 0.5224)),
        ("O", (0.5, 0.5, 0.9756)),
        ("O", (0.5, 0.0, 0.4895)),
        ("O", (0.0, 0.5, 0.4895)),
    ]
    dialog = open_dialog(write(p1_cif(lengths=(4.0, 4.0, 4.018), sites=sites)))
    assert "bottom face Ba, top face O" in dialog.summary_label.text()
    assert "Termination shift 0.749" in dialog.summary_label.text()
    dialog.shift_spin.setValue(0.749)
    assert "bottom face BaO, top face TiO2" in dialog.summary_label.text()
    assert "Termination shift" not in dialog.summary_label.text()


def test_c_repeats_are_separate_slabs_of_unchanged_thickness(open_dialog, write):
    dialog = open_dialog(write(p1_cif()), layers=3)
    assert "slab thickness = 8.0000 A" in dialog.summary_label.text()
    assert "separate slabs" not in dialog.summary_label.text()
    dialog.repeat_spins[2].setValue(2)
    assert "slab thickness = 8.0000 A" in dialog.summary_label.text()
    assert "2 separate slabs" in dialog.summary_label.text()


def test_no_vacuum_with_a_straightened_c_is_warned_about(open_dialog, write):
    dialog = open_dialog(write(CUBIC_CIF), miller=[1, 1, 1], vacuum=0.0)
    assert "breaks the stacking" in dialog.summary_label.text()
    dialog.orthogonal_check.setChecked(False)
    assert "breaks the stacking" not in dialog.summary_label.text()
    dialog.orthogonal_check.setChecked(True)
    dialog.vacuum_spin.setValue(15.0)
    assert "breaks the stacking" not in dialog.summary_label.text()


# -- the bulk changes behind the dialog -------------------------------------


def test_save_copy_and_show_use_the_file_as_it_is_now(
    open_dialog, write, save_to, drawn, qapp
):
    target, _, _ = save_to
    dialog = open_dialog(write(p1_cif("Fe")))
    write(p1_cif("Co"))
    dialog.save_cif()
    assert set(cm.parse_cif(target.read_text(encoding="utf-8")).elements) == {"Co"}
    write(p1_cif("Ni"))
    dialog.copy_cif()
    assert set(cm.parse_cif(qapp.clipboard().text()).elements) == {"Ni"}
    write(p1_cif("Cu"))
    dialog.preview_in_3d()
    assert set(drawn[-1][0].elements) == {"Cu"}


def test_saving_reads_the_file_even_if_its_time_did_not_change(
    open_dialog, write, save_to
):
    target, _, _ = save_to
    path = write(p1_cif("Fe"))
    stamp = os.stat(path)
    dialog = open_dialog(path)
    write(p1_cif("Co"))
    os.utime(path, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
    dialog.save_cif()
    assert set(cm.parse_cif(target.read_text(encoding="utf-8")).elements) == {"Co"}


def test_save_uses_the_structure_the_viewer_shows_now(open_dialog, save_to):
    target, _, _ = save_to
    holder = types.SimpleNamespace(structure=viewer("Fe"))
    dialog = open_dialog(get_cif_viewer=lambda: holder, source=SOURCE_VIEWER)
    holder.structure = viewer("Co", 4.2)
    dialog.save_cif()
    saved = cm.parse_cif(target.read_text(encoding="utf-8"))
    assert set(saved.elements) == {"Co"}
    assert saved.lengths[0] == pytest.approx(4.2)


def test_a_file_that_is_gone_is_not_saved_from_memory(
    open_dialog, write, save_to, monkeypatch
):
    from PySide6.QtWidgets import QMessageBox

    target, _, _ = save_to
    seen = []
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **k: seen.append(a[-1]))
    path = write(p1_cif())
    dialog = open_dialog(path)
    os.remove(path)
    dialog.save_cif()
    assert not target.exists()
    assert "not found" in seen[0]
    assert not dialog.copy_button.isEnabled()


def test_loading_the_same_path_again_reads_it_again(open_dialog, write):
    path = write(p1_cif("Fe"))
    stamp = os.stat(path)
    dialog = open_dialog(path)
    write(p1_cif("Co"))
    # Even when size and time cannot tell the two files apart.
    os.utime(path, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
    dialog.load_cif_path(path)
    assert set(dialog._slab.elements) == {"Co"}


def test_the_cif_source_has_a_reload_button(open_dialog, write):
    from PySide6.QtWidgets import QPushButton

    path = write(p1_cif("Fe"))
    dialog = open_dialog(path)
    write(p1_cif("Co"))
    buttons = dialog.cif_widget.findChildren(QPushButton)
    next(button for button in buttons if button.text() == "Reload").click()
    assert set(dialog._slab.elements) == {"Co"}


def test_spin_steps_do_not_read_the_file_again(open_dialog, write, monkeypatch):
    dialog = open_dialog(write(p1_cif("Fe")))
    reads = []
    original = main_dialog.parse_cif_file

    def parse(path, expand=True):
        reads.append(path)
        return original(path, expand=expand)

    monkeypatch.setattr(main_dialog, "parse_cif_file", parse)
    dialog.layers_spin.setValue(5)
    dialog.shift_spin.setValue(0.3)
    assert reads == []
    dialog._reload()
    assert len(reads) == 1


# -- the 3D view ------------------------------------------------------------


def test_opening_builds_once_and_leaves_the_3d_view_and_project_alone(
    open_dialog, write, drawn, monkeypatch
):
    built = []
    original = main_dialog.slab_module.build_slab
    monkeypatch.setattr(
        main_dialog.slab_module,
        "build_slab",
        lambda *a, **k: built.append(1) or original(*a, **k),
    )
    modified = []
    dialog = open_dialog(write(p1_cif()), mark_modified=lambda: modified.append(1))
    assert dialog._slab is not None
    assert (len(built), drawn, modified) == (1, [], [])
    dialog.copy_cif()
    assert (drawn, modified) == ([], [])

    dialog.layers_spin.setValue(4)
    assert len(drawn) == 1
    assert modified


def test_show_in_3d_works_without_an_edit(open_dialog, write, drawn):
    dialog = open_dialog(write(p1_cif()), auto_preview_3d=False)
    dialog.preview_in_3d()
    assert len(drawn) == 1


def test_saving_does_not_bring_back_a_box_the_user_cleared(
    open_dialog, write, save_to, drawn
):
    dialog = open_dialog(write(p1_cif()))
    dialog.layers_spin.setValue(3)
    dialog.clear_3d_preview()
    dialog.save_cif()
    assert len(drawn) == 1


def test_the_drawing_options_act_and_are_remembered(open_dialog, write, drawn):
    dialog = open_dialog(write(p1_cif()))
    dialog.bonds_check.setChecked(True)
    assert [bonds for _, bonds in drawn] == [True]
    dialog.auto_preview_check.setChecked(False)
    dialog.layers_spin.setValue(4)
    assert len(drawn) == 1
    assert dialog.persistent_settings["preview_bonds"] is True
    assert dialog.persistent_settings["auto_preview_3d"] is False
    dialog.auto_preview_check.setChecked(True)
    assert len(drawn) == 2


# -- project files ----------------------------------------------------------


@pytest.fixture
def host(qapp, drawn):
    before = (plugin._context, plugin._dialog_opened, dict(plugin.current_settings))
    context = FakeContext()
    plugin.initialize(context)
    context.reset_handlers[0]()
    yield context
    dialog = context.windows.get(plugin.WINDOW_ID)
    if dialog is not None:
        dialog.close()
        dialog.deleteLater()
    plugin._context, plugin._dialog_opened = before[0], before[1]
    plugin.current_settings.clear()
    plugin.current_settings.update(before[2])


def test_settings_survive_open_and_save_without_the_dialog(host):
    saved = {**plugin.get_default_settings(), "miller": [1, 1, 1], "layers": 9}
    host.load_handlers[0]({"settings": dict(saved)})
    assert host.save_handlers[0]() == {"settings": saved}


def test_loading_starts_from_the_defaults(host):
    host.load_handlers[0]({"settings": {"layers": 9, "primitive_cell": True}})
    host.load_handlers[0]({"settings": {"vacuum": 20.0}})
    assert plugin.current_settings == {**plugin.get_default_settings(), "vacuum": 20.0}


def test_loading_a_project_leaves_a_closed_dialog_and_the_3d_view_alone(
    host, write, drawn
):
    path = write(p1_cif())
    plugin._open_dialog(None)
    dialog = host.windows[plugin.WINDOW_ID]
    dialog.layers_spin.setValue(3)
    dialog.close()
    host.modified = 0
    host.load_handlers[0]({"settings": {"cif_path": path, "layers": 9}})
    assert dialog.layers_spin.value() == 3
    assert drawn == []
    assert host.modified == 0


def test_loading_into_an_open_dialog_shows_the_slab_but_does_not_draw_it(
    host, write, drawn
):
    path = write(p1_cif())
    plugin._open_dialog(None)
    dialog = host.windows[plugin.WINDOW_ID]
    dialog.layers_spin.setValue(3)
    host.modified = 0
    host.load_handlers[0]({"settings": {"cif_path": path, "layers": 4}})
    assert len(dialog._slab.atoms) == 4
    assert drawn == []
    assert host.modified == 0
    dialog.layers_spin.setValue(5)
    assert len(drawn) == 1
    assert host.save_handlers[0]()["settings"]["layers"] == 5


def test_the_cif_comment_is_plain_ascii_and_wrapped():
    text = main_dialog.cif_comment(["only this \u2014 and \u00c5 " + "word " * 40])
    assert text.isascii()
    assert all(line.startswith("# ") and len(line) <= 80 for line in text.splitlines())
    cell = cm.parse_cif(CUBIC_CIF)
    again = cm.parse_cif(text + cm.write_cif(replace(cell, space_group=None)))
    assert len(again.atoms) == len(cell.atoms)
