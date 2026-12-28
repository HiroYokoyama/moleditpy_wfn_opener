"""Tests for the WFN/WFX Opener plugin."""

from __future__ import annotations

import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import wfn_opener

SAMPLES = os.path.join(os.path.dirname(__file__), "sample_outputs")


class _FakeContext:
    def __init__(self):
        self.file_openers = {}
        self.drop_handlers = []
        self.entered_3d = False
        self.current_mol = None
        self.camera_reset = False
        self.current_file = None
        self.status_messages = []

    def register_file_opener(self, ext, callback, priority=0):
        self.file_openers[ext] = (callback, priority)

    def register_drop_handler(self, callback, priority=0):
        self.drop_handlers.append((callback, priority))

    def enter_3d_viewer_mode(self):
        self.entered_3d = True

    def reset_3d_camera(self):
        self.camera_reset = True

    def set_current_file(self, path):
        self.current_file = path

    def show_status_message(self, msg, timeout=3000):
        self.status_messages.append(msg)


def test_parse_wfn_water_dimer_and_benzene():
    atoms = wfn_opener.read_geometry(os.path.join(SAMPLES, "water_dimer.wfn"))
    assert len(atoms) == 6
    assert [a[0] for a in atoms].count(8) == 2
    assert [a[0] for a in atoms].count(1) == 4

    bz = wfn_opener.read_geometry(os.path.join(SAMPLES, "benzene.wfn"))
    assert len(bz) == 12
    assert [a[0] for a in bz].count(6) == 6
    assert [a[0] for a in bz].count(1) == 6

    mol = wfn_opener.build_rdkit_mol(bz)
    assert mol.GetNumAtoms() == 12
    assert mol.GetNumBonds() == 12


def test_parse_wfx_heavy_atom():
    atoms = wfn_opener.read_geometry(os.path.join(SAMPLES, "gaussian_hi_lanl2dz.wfx"))
    assert len(atoms) == 2
    assert sorted(a[0] for a in atoms) == [1, 53]
    mol = wfn_opener.build_rdkit_mol(atoms)
    assert mol.GetNumAtoms() == 2
    assert mol.GetNumBonds() == 1


def test_initialize_and_open_and_drop_handler():
    ctx = _FakeContext()
    wfn_opener.initialize(ctx)
    assert ".wfn" in ctx.file_openers
    assert ".wfx" in ctx.file_openers
    assert len(ctx.drop_handlers) == 1

    handler = ctx.drop_handlers[0][0]
    # Non-WFN files must be declined (False)
    assert handler("molecule.xyz") is False
    assert handler("project.pmeprj") is False
    assert ctx.current_file is None

    # Valid .wfn file opens 3D view and sets current_file
    path = os.path.join(SAMPLES, "water_dimer.wfn")
    assert handler(path) is True
    assert ctx.entered_3d is True
    assert ctx.camera_reset is True
    assert ctx.current_mol is not None
    assert ctx.current_mol.GetNumAtoms() == 6
    assert ctx.current_file == os.path.abspath(path)
    assert any("water_dimer.wfn" in m for m in ctx.status_messages)


def test_invalid_and_missing_files(tmp_path):
    ctx = _FakeContext()
    assert wfn_opener.open_wfn_file(ctx, str(tmp_path / "missing.wfn")) is True
    assert any("not found" in m for m in ctx.status_messages)

    bad = tmp_path / "broken.wfn"
    bad.write_text("not a wavefunction file\n", encoding="utf-8")
    with pytest.raises(wfn_opener.WfnGeometryError):
        wfn_opener.read_geometry(str(bad))

    bad_wfx = tmp_path / "broken.wfx"
    bad_wfx.write_text("<Title>empty</Title>\n", encoding="utf-8")
    with pytest.raises(wfn_opener.WfnGeometryError):
        wfn_opener.read_geometry(str(bad_wfx))
