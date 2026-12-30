"""Tests for the WFN/WFX Opener plugin."""

from __future__ import annotations

import os
import sys
from unittest import mock

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import wfn_opener

SAMPLES = os.path.join(os.path.dirname(__file__), "sample_outputs")


class _FakeContext:
    def __init__(self):
        self.file_openers = {}
        self.drop_handlers = []
        self.entered_3d = False
        self.warnings = []
        self.main_window = mock.MagicMock(is_xyz_derived=False)
        self.main_window.warning_message_box = lambda _t, text: self.warnings.append(
            text
        )
        self.xyz_derived_on_entry = None
        self.current_mol = None
        self.camera_reset = False
        self.current_file = None
        self.status_messages = []

    def register_file_opener(self, ext, callback, priority=0):
        self.file_openers[ext] = (callback, priority)

    def register_drop_handler(self, callback, priority=0):
        self.drop_handlers.append((callback, priority))

    def get_main_window(self):
        return self.main_window

    def enter_3d_viewer_mode(self):
        if self.main_window is not None:
            self.xyz_derived_on_entry = self.main_window.is_xyz_derived
        self.entered_3d = True

    def reset_3d_camera(self):
        self.camera_reset = True

    moleditpy_version = "5.2.0"

    def get_current_file(self):
        return self.current_file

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


def test_invalid_and_missing_files(tmp_path, monkeypatch):
    monkeypatch.delenv("MOLEDITPY_HEADLESS", raising=False)
    ctx = _FakeContext()
    assert wfn_opener.open_wfn_file(ctx, str(tmp_path / "missing.wfn")) is False
    assert any("not found" in m for m in ctx.status_messages)
    assert len(ctx.warnings) == 1

    bad = tmp_path / "broken.wfn"
    bad.write_text("not a wavefunction file\n", encoding="utf-8")
    with pytest.raises(wfn_opener.WfnGeometryError):
        wfn_opener.read_geometry(str(bad))

    bad_wfx = tmp_path / "broken.wfx"
    bad_wfx.write_text("<Title>empty</Title>\n", encoding="utf-8")
    with pytest.raises(wfn_opener.WfnGeometryError):
        wfn_opener.read_geometry(str(bad_wfx))


def test_wfn_pdb_labels_ecp_and_full_element_names():
    """Charge-consistent disambiguation fixes PDB labels while keeping ECP heavy atoms."""
    wfn_text = (
        "Title\n"
        "GAUSSIAN 1 MOL ORBITALS 1 PRIMITIVES 4 NUCLEI\n"
        "  CA1   1    (CENTRE  1)  0.00000000  0.00000000  0.00000000  CHARGE =  6.0\n"
        "  HG2   2    (CENTRE  2)  2.00000000  0.00000000  0.00000000  CHARGE =  1.0\n"
        "  I     3    (CENTRE  3)  0.00000000  5.00000000  0.00000000  CHARGE =  7.0\n"
        "  CARBON 4   (CENTER  4)  0.00000000  0.00000000  3.00000000  CHARGE =  6.0\n"
    )
    atoms = wfn_opener.parse_wfn_geometry(wfn_text)
    assert [a[0] for a in atoms] == [6, 1, 53, 6]


def test_wfn_fused_coordinates_and_strict_count():
    """Fused negative Fortran coordinates parse cleanly; truncated files raise."""
    wfn_fused = (
        "Title\n"
        "GAUSSIAN 1 MOL ORBITALS 1 PRIMITIVES 2 NUCLEI\n"
        "  O     1    (CENTRE1000)  0.00000000-100.12345678  .50000000  CHARGE =  8.0\n"
        "  H     2    (CENTRE1001)  2.00000000  0.00000000  0.00000000  CHARGE =  1.0\n"
    )
    atoms = wfn_opener.parse_wfn_geometry(wfn_fused)
    assert len(atoms) == 2
    assert atoms[0][0] == 8
    assert atoms[0][2] == pytest.approx(-100.12345678 * wfn_opener.BOHR_TO_ANGSTROM)
    assert atoms[0][3] == pytest.approx(0.5 * wfn_opener.BOHR_TO_ANGSTROM)

    wfn_short = (
        "Title\n"
        "GAUSSIAN 1 MOL ORBITALS 1 PRIMITIVES 2 NUCLEI\n"
        "  O     1    (CENTRE  1)  0.00000000  0.00000000  0.00000000  CHARGE =  8.0\n"
        "CENTRE ASSIGNMENTS  1\n"
    )
    with pytest.raises(wfn_opener.WfnGeometryError, match="Expected 2 nuclei"):
        wfn_opener.parse_wfn_geometry(wfn_short)


def test_wfx_nuclear_names_with_spaces_isotopes_and_fused_coords():
    """Standard ' O 1' <Nuclear Names>, D/T isotopes, and fused coords parse cleanly."""
    wfx = (
        "<Nuclear Names>\n"
        " O 1\n"
        " D 2\n"
        " T 3\n"
        "</Nuclear Names>\n"
        "<Nuclear Charges>\n"
        " 8.0\n 1.0\n 1.0\n"
        "</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n"
        " 0.00000000E+00-1.00000000E+00 0.00000000E+00\n"
        " 1.80000000E+00 0.00000000E+00 0.00000000E+00\n"
        "-1.80000000E+00 0.00000000E+00 0.00000000E+00\n"
        "</Nuclear Cartesian Coordinates>\n"
    )
    atoms = wfn_opener.parse_wfx_geometry(wfx)
    assert [a[0] for a in atoms] == [8, 1, 1]
    assert atoms[0][2] == pytest.approx(-1.0 * wfn_opener.BOHR_TO_ANGSTROM)


def test_no_implicit_hydrogens_and_ghost_atoms_kept_unbonded():
    """Benzene gets zero bogus implicit Hs; ghost Bq atoms stay Z=0 with no bonds."""
    bz = wfn_opener.read_geometry(os.path.join(SAMPLES, "benzene.wfn"))
    mol = wfn_opener.build_rdkit_mol(bz)
    assert sum(a.GetNumImplicitHs() for a in mol.GetAtoms()) == 0

    wfn_bq = (
        "Title\n"
        "GAUSSIAN 1 MOL ORBITALS 1 PRIMITIVES 3 NUCLEI\n"
        "  H     1    (CENTRE  1)  0.00000000  0.00000000  0.00000000  CHARGE =  1.0\n"
        "  H     2    (CENTRE  2)  1.40000000  0.00000000  0.00000000  CHARGE =  1.0\n"
        "  Bq    3    (CENTRE  3)  0.70000000  0.00000000  0.00000000  CHARGE =  0.0\n"
    )
    atoms = wfn_opener.parse_wfn_geometry(wfn_bq)
    assert [a[0] for a in atoms] == [1, 1, 0]
    mol_bq = wfn_opener.build_rdkit_mol(atoms)
    assert mol_bq.GetNumAtoms() == 3
    assert mol_bq.GetNumBonds() == 1
    assert mol_bq.GetAtomWithIdx(2).GetDegree() == 0


def _wfn(*atoms):
    """A .wfn header with the columns Gaussian and ORCA write (3F12.8)."""
    lines = [
        f"  {s:<4}{i:4d}    (CENTRE{i:3d}) {x:12.8f}{y:12.8f}{z:12.8f}  CHARGE ={q:5.1f}"
        for i, (s, x, y, z, q) in enumerate(atoms, 1)
    ]
    head = f"Title\nGAUSSIAN 1 MOL ORBITALS 1 PRIMITIVES {len(atoms)} NUCLEI\n"
    return head + "\n".join(lines) + "\nCENTRE ASSIGNMENTS  1\n"


@pytest.mark.parametrize(
    "xyz",
    [
        (1.5, 100.5, 2.0),
        (150.25, 100.5, 120.0),
        (-10.5, -100.25, 999.125),
        (0.0, -0.5, 100.0),
        (1.0, 2.0, 3.0),
    ],
)
def test_wfn_coordinates_that_touch(xyz):
    ((z, *found),) = wfn_opener.parse_wfn_geometry(_wfn(("O", *xyz, 8.0)))
    assert z == 8
    assert found == pytest.approx([c * wfn_opener.BOHR_TO_ANGSTROM for c in xyz])


def test_wfn_line_without_three_coordinates():
    text = _wfn(("O", 1.0, 2.0, 3.0, 8.0)).replace("  2.00000000", " ***********")
    with pytest.raises(wfn_opener.WfnGeometryError, match="three nuclear"):
        wfn_opener.parse_wfn_geometry(text)


@pytest.mark.parametrize(
    ("label", "charge", "z"),
    [
        ("Bi", 5, 83), ("BI", 5, 83), ("Os", 8, 76), ("Os", 16, 76), ("Hg", 12, 80),
        ("Pb", 4, 82), ("Br", 7, 35), ("Cs", 9, 55), ("Cl", 17, 17), ("CA1", 6, 6),
        ("CD1", 6, 6), ("CR1", 6, 6), ("HG2", 1, 1), ("NE1", 7, 7), ("OS1", 8, 8),
    ],
)  # fmt: skip
def test_labels_and_charges_with_effective_core_potentials(label, charge, z):
    ((found, *_),) = wfn_opener.parse_wfn_geometry(_wfn((label, 0, 0, 0, charge)))
    assert found == z


def test_rings_can_be_asked_for():
    bz = wfn_opener.read_geometry(os.path.join(SAMPLES, "benzene.wfn"))
    assert wfn_opener.build_rdkit_mol(bz).GetRingInfo().NumRings() == 1


@pytest.mark.parametrize("name", ["benzene.wfn", "gaussian_hi_lanl2dz.wfx"])
def test_molecule_is_marked_as_xyz_derived(name):
    """Bonds from distances only: the host must not optimize or sanitize them."""
    ctx = _FakeContext()
    assert wfn_opener.open_wfn_file(ctx, os.path.join(SAMPLES, name)) is True
    assert ctx.xyz_derived_on_entry is True
    assert ctx.main_window.is_xyz_derived is True
    assert ctx.current_mol.GetIntProp("_xyz_skip_checks") == 1


def test_failed_open_keeps_the_mark(tmp_path):
    ctx = _FakeContext()
    bad = tmp_path / "bad.wfn"
    bad.write_text("nothing\n", encoding="utf-8")
    assert wfn_opener.open_wfn_file(ctx, str(bad)) is False
    assert ctx.main_window.is_xyz_derived is False


def test_opener_declines_and_drop_handler_keeps_a_failed_file(tmp_path):
    """False: "not opened" from an opener, "try the next handler" from a drop."""
    ctx = _FakeContext()
    wfn_opener.initialize(ctx)
    bad = tmp_path / "bad.wfn"
    bad.write_text("nothing\n", encoding="utf-8")
    assert ctx.file_openers[".wfn"][0](str(bad)) is False
    assert ctx.drop_handlers[0][0](str(bad)) is True
    ctx.main_window.state_manager.check_unsaved_changes.return_value = False
    good = os.path.join(SAMPLES, "benzene.wfn")
    assert ctx.file_openers[".wfn"][0](good) is False
    assert ctx.drop_handlers[0][0](good) is True
    assert ctx.current_mol is None
    ctx.main_window.edit_actions_manager.clear_all.assert_not_called()


def test_opens_without_a_main_window():
    ctx = _FakeContext()
    ctx.main_window = None
    path = os.path.join(SAMPLES, "benzene.wfn")
    assert wfn_opener.open_wfn_file(ctx, path) is True
    assert ctx.current_file == os.path.abspath(path)
    assert ctx.current_mol.GetIntProp("_xyz_charge") == 0


def _with_exponent(text, exponent):
    return (
        text
        + "TYPE ASSIGNMENTS      1\n"
        + f"EXPONENTS  {exponent:.7E}\n".replace("E+", "D+")
        + "MO  1                     OCC NO =   2.00000000 ORB. ENERGY =  -1.0\n"
        + "  0.10000000E+01\nEND DATA\n"
    )


@pytest.mark.parametrize(
    ("label", "charge", "exponent", "z"),
    [
        ("CR", 6, 0.8, 24), ("CR", 6, 71.6, 6), ("OS", 8, 1.2, 76), ("OS", 8, 130.7, 8),
        ("BI", 5, 1.0, 83), ("BI", 5, 48.8, 5), ("SE", 16, 2.0, 34), ("SE", 16, 533.1, 16),
        ("Cr", 6, 0.8, 24), ("CR1", 6, 71.6, 6),
    ],
)  # fmt: skip
def test_labels_in_capitals_are_decided_by_the_basis(label, charge, exponent, z):
    """The exponents of carbon to sulfur are those of STO-3G."""
    text = _with_exponent(
        _wfn((label, 0, 0, 0, charge)).replace(
            "CENTRE ASSIGNMENTS  1", "CENTRE ASSIGNMENTS    1"
        ),
        exponent,
    )
    ((found, *_),) = wfn_opener.parse_wfn_geometry(text)
    assert found == z


@pytest.mark.parametrize(
    ("label", "charge", "z"),
    [
        ("GHOST-O", 0, 0), ("X-O", 0, 0), ("H-Bq", 0, 0), ("C1'", 6, 6), ("1H", 1, 1),
        ("H5''", 1, 1), ("O*", 8, 8), ("Cr", 6, 24), ("Os", 8, 76),
        ("Hg", 1, 1), ("He", 2, 2),
    ],
)  # fmt: skip
def test_unusual_labels(label, charge, z):
    ((found, *_),) = wfn_opener.parse_wfn_geometry(_wfn((label, 0, 0, 0, charge)))
    assert found == z


def test_centre_stars_bare_charge_and_title():
    text = _wfn(("O", 0, 0, 0, 8), ("H", 1.8, 0, 0, 1))
    stars = text.replace("(CENTRE  2)", "(CENTRE***)")
    bare = text.replace("CHARGE =", "")
    title = text.replace("Title", "Li2, 6 NUCLEI BENCHMARK")
    expected = wfn_opener.parse_wfn_geometry(text)
    for variant in (stars, bare, title):
        assert wfn_opener.parse_wfn_geometry(variant) == expected


def test_wfx_ghost_atom_with_the_number_of_its_element():
    path = os.path.join(SAMPLES, "gaussian_hi_lanl2dz.wfx")
    with open(path, encoding="utf-8") as fh:
        text = fh.read()
    head, _, rest = text.partition("<Nuclear Charges>")
    body, end, rest = rest.partition("</Nuclear Charges>")
    charges = [0.0 if float(c) == 1 else float(c) for c in body.split()]
    ghost = f"{head}<Nuclear Charges>\n{charges[0]}\n{charges[1]}\n{end}{rest}"
    atoms = wfn_opener.parse_wfx_geometry(ghost)
    assert sorted(a[0] for a in atoms) == [0, 53]
    assert wfn_opener.build_rdkit_mol(atoms).GetNumBonds() == 0


def test_charge_of_the_molecule(tmp_path):
    def charge_of(text, name="x.wfn"):
        path = tmp_path / name
        path.write_text(text, encoding="utf-8")
        ctx = _FakeContext()
        assert wfn_opener.open_wfn_file(ctx, str(path)) is True
        mol = ctx.current_mol
        return mol.GetIntProp("_xyz_charge") if mol.HasProp("_xyz_charge") else None

    with open(os.path.join(SAMPLES, "benzene.wfn"), encoding="utf-8") as fh:
        benzene = fh.read()
    assert charge_of(benzene) == 0
    assert charge_of(benzene.replace("OCC NO =   2.0", "OCC NO =   1.0", 1)) == 1
    assert charge_of(benzene.replace("OCC NO =   2.0", "OCC NO =   1.5", 1)) is None
    assert charge_of(benzene.replace("END DATA", "")) is None
    # Full nuclear charges, but the 1s electrons are missing
    assert charge_of(benzene.replace("OCC NO =   2.0", "OCC NO =   0.0", 6)) is None

    with open(os.path.join(SAMPLES, "gaussian_hi_lanl2dz.wfx"), encoding="utf-8") as fh:
        hi = fh.read()
    assert charge_of(hi, "x.wfx") == 0
    section = wfn_opener._wfx_section(hi, "Net Charge")
    assert section is not None
    cation = hi.replace(f"<Net Charge>\n{section}", "<Net Charge>\n1")
    cation = cation.replace(f"<Net Charge>\n {section}", "<Net Charge>\n1")
    assert charge_of(cation, "x.wfx") == 1
