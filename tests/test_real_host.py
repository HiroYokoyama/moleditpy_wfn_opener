"""The opener in a real MoleditPy main window; only the 3D widget is a stand-in.

Needs PySide6, PyVista and the source of MoleditPy, beside this repository or at the
path in MOLEDITPY_APP.
"""

from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path
from unittest import mock

import pytest

ROOT = Path(__file__).resolve().parent.parent
APP = Path(os.environ.get("MOLEDITPY_APP") or ROOT.parent / "python_molecular_editor")
SOURCE = APP / "moleditpy" / "src"
SAMPLES = ROOT / "tests" / "sample_outputs"

if not SOURCE.is_dir():
    pytest.skip("MoleditPy source not found", allow_module_level=True)
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["QT_API"] = "pyside6"
pytest.importorskip("PySide6.QtWidgets")
pytest.importorskip("pyvistaqt")
sys.path.insert(0, str(SOURCE))

from PySide6.QtCore import QEvent, QMimeData, QPointF, Qt, QUrl
from PySide6.QtGui import QDropEvent
from PySide6.QtWidgets import (
    QApplication,
    QFileDialog,
    QMessageBox,
    QWidget,
)

WATER = SAMPLES / "water_dimer.wfn"
BENZENE = SAMPLES / "benzene.wfn"


class _Plotter(QWidget):
    """A widget in place of the VTK one, which needs a display."""

    def __init__(self, parent=None, *_args, **_kwargs):
        super().__init__(parent)
        self.camera_position = [(0, 0, 5), (0, 0, 0), (0, 1, 0)]
        self._mocks = mock.MagicMock()
        self.render = self._mocks.render  # not that of QWidget

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        return getattr(self._mocks, name)


class _Host:
    """The main window with a drawing, constraints and a 3D molecule of project A."""

    def __init__(self, window, asked, warned, answer):
        self.window = window
        self.asked = asked
        self.warned = warned
        self.answer = answer
        self.resets = []
        window.plugin_manager.register_document_reset_handler(
            "Test", lambda: self.resets.append(1)
        )

    def __getattr__(self, name):
        return getattr(self.window, name)

    def draw_project_a(self, unsaved=True):
        from rdkit import Chem

        w = self.window
        w.init_manager.scene.create_atom("N", QPointF(0, 0))
        mol = Chem.MolFromMolBlock(
            "\n\n\n  2  1  0  0  0  0  0  0  0  0999 V2000\n"
            "    0.0000    0.0000    0.0000 C   0  0\n"
            "    1.2000    0.0000    0.0000 O   0  0\n"
            "  1  2  2  0\nM  END\n",
            removeHs=False,
        )
        w.set_current_molecule(mol)
        w.set_constraints_3d([("Distance", (0, 1), 1.2, 1.0e5)])
        w.set_atom_id_to_rdkit_idx_map({0: 0})
        w.init_manager.current_file_path = "A.pmeprj"
        w.edit_actions_manager.push_undo_state()
        w.set_has_unsaved_changes(unsaved)
        w.state_manager.update_window_title()

    def snapshot(self):
        w = self.window
        return (
            w.state_manager.get_current_state(),
            list(w.edit_actions_manager.undo_stack),
            w.state_manager.has_unsaved_changes,
            w.init_manager.current_file_path,
            w.windowTitle(),
            w.is_xyz_derived,
        )

    def open_from_menu(self, path):
        (action,) = [
            a
            for a in self.window.init_manager.import_menu.actions()
            if "WFN/WFX Opener" in a.text()
        ]
        with mock.patch.object(
            QFileDialog, "getOpenFileName", lambda *_a, **_k: (str(path), "")
        ):
            action.trigger()
        QApplication.processEvents()

    def open_from_command_line(self, path):
        self.window.init_manager.load_command_line_file(str(path))
        QApplication.processEvents()

    def drop(self, path):
        data = QMimeData()
        data.setUrls([QUrl.fromLocalFile(str(path))])
        event = QDropEvent(
            QPointF(5, 5),
            Qt.DropAction.CopyAction,
            data,
            Qt.MouseButton.LeftButton,
            Qt.KeyboardModifier.NoModifier,
            QEvent.Type.Drop,
        )
        self.window.ui_manager.handle_drop_event(event)
        QApplication.processEvents()

    def open(self, how, path):
        getattr(self, how)(path)


WAYS = ["open_from_menu", "open_from_command_line", "drop"]


@pytest.fixture
def host(monkeypatch, tmp_path):
    home = tmp_path / "home"
    plugins = home / ".moleditpy" / "plugins"
    plugins.mkdir(parents=True)
    shutil.copy(ROOT / "wfn_opener.py", plugins)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("USERPROFILE", str(home))
    monkeypatch.delenv("MOLEDITPY_HEADLESS", raising=False)

    from moleditpy.ui import main_window_init
    from moleditpy.ui.main_window import MainWindow

    monkeypatch.setattr(main_window_init, "CustomQtInteractor", _Plotter)
    monkeypatch.setattr(
        main_window_init.MainInitManager, "init_worker_thread", lambda self: None
    )
    monkeypatch.setattr(
        main_window_init.MainInitManager, "apply_initial_settings", lambda self: None
    )
    asked, warned = [], []
    answer = {"button": QMessageBox.StandardButton.No}

    def question(*args, **_kwargs):
        asked.append(args[2])
        return answer["button"]

    monkeypatch.setattr(QMessageBox, "question", question)
    monkeypatch.setattr(QMessageBox, "warning", lambda *a, **_k: warned.append(a[2]))

    app = QApplication.instance() or QApplication([])
    window = MainWindow()
    window.initialization_complete = True
    names = [p["name"] for p in window.plugin_manager.plugins]
    assert "WFN/WFX Opener" in names
    yield _Host(window, asked, warned, answer)
    window.set_has_unsaved_changes(False)
    window.init_manager.settings_dirty = False
    window.closeEvent = lambda event: event.accept()
    window.close()
    window.deleteLater()
    app.sendPostedEvents(None, QEvent.Type.DeferredDelete)


@pytest.mark.parametrize("how", WAYS)
def test_open_replaces_the_whole_document(host, how):
    host.draw_project_a()
    host.compute_manager.active_worker_ids.add(7)  # a running 3D conversion
    host.open(how, WATER)
    assert len(host.asked) == 1
    assert not host.warned
    assert host.current_mol.GetNumAtoms() == 6
    assert not host.state_manager.data.atoms
    assert host.edit_3d_manager.constraints_3d == []
    assert host.atom_id_to_rdkit_idx_map == {}
    assert 7 in host.compute_manager.halt_ids
    assert not host.compute_manager.active_worker_ids
    assert host.is_xyz_derived is True
    assert not host.ui_manager.is_2d_editable
    assert host.resets == [1]  # analyzers close their windows, colours are dropped
    assert not host.state_manager.has_unsaved_changes
    assert Path(host.init_manager.current_file_path) == WATER
    assert host.windowTitle().startswith("water_dimer.wfn - ")
    # The next file finds a saved document.
    host.open(how, BENZENE)
    assert len(host.asked) == 1
    assert host.current_mol.GetNumAtoms() == 12


@pytest.mark.parametrize("how", WAYS)
def test_cancel_leaves_everything(host, how):
    host.draw_project_a()
    before = host.snapshot()
    host.answer["button"] = QMessageBox.StandardButton.Cancel
    host.open(how, WATER)
    assert len(host.asked) == 1
    assert not host.warned
    assert host.snapshot() == before
    assert host.resets == []


@pytest.mark.parametrize("how", WAYS)
@pytest.mark.parametrize("unsaved", [True, False])
def test_unreadable_file_changes_nothing(host, how, unsaved, tmp_path):
    bad = tmp_path / "bad.wfn"
    bad.write_text("nothing\n", encoding="utf-8")
    host.draw_project_a(unsaved)
    before = host.snapshot()
    host.open(how, bad)
    assert host.asked == []
    assert len(host.warned) == 1
    assert "bad.wfn" in host.warned[0]
    assert host.snapshot() == before


def test_undo_returns_to_the_opened_molecule(host):
    host.draw_project_a()
    host.open_from_menu(WATER)
    original = host.current_mol.GetConformer().GetPositions().copy()
    assert len(host.edit_actions_manager.undo_stack) == 1
    host.current_mol.GetConformer().SetAtomPosition(0, (9.0, 9.0, 9.0))
    host.edit_actions_manager.push_undo_state()
    assert host.state_manager.has_unsaved_changes
    host.edit_actions_manager.undo()
    assert host.current_mol.GetNumAtoms() == 6
    assert host.current_mol.GetConformer().GetPositions() == pytest.approx(original)
    assert not host.ui_manager.is_2d_editable
    host.edit_actions_manager.undo()  # nothing before the file
    assert host.current_mol.GetNumAtoms() == 6


def test_xyz_export_has_the_charge(host, tmp_path):
    text = BENZENE.read_text(encoding="utf-8")
    head, _, _ = text.rpartition("OCC NO =   2.00000000")
    tail = text[len(head) :].replace("2.00000000", "1.00000000", 1)
    cation = tmp_path / "cation.wfn"
    cation.write_text(head + tail, encoding="utf-8")
    host.open_from_menu(cation)
    out = tmp_path / "out.xyz"
    with mock.patch.object(
        QFileDialog, "getSaveFileName", lambda *_a, **_k: (str(out), "")
    ):
        host.io_manager.save_as_xyz()
    assert out.read_text(encoding="utf-8").splitlines()[1].startswith("chrg = 1 ")
