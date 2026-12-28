"""Open AIM wavefunction files (.wfn, .wfx) in MoleditPy to display their 3D geometry.

Parses only the nuclear symbols and 3D Cartesian coordinates (in bohr, converted to
Angstrom), perceives covalent connectivity, shows the structure in the 3D viewer, and
records the file as MoleditPy's current file via ``context.set_current_file(path)``.

Analysis plugins (QTAIM, NCI, ESP, ELF, Fukui, IGMH) can then read
``context.get_current_file()`` and automatically load the open wavefunction file.
"""

from __future__ import annotations

import logging
import math
import os
import re

PLUGIN_NAME = "WFN/WFX Opener"
PLUGIN_VERSION = "0.1.1"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = (
    "Open AIM wavefunction files (.wfn, .wfx) via File > Open or drag-and-drop to "
    "display their 3D molecular geometry immediately and share the open file path "
    "with wavefunction analysis plugins (QTAIM, NCI, ESP, ELF, Fukui, IGMH)."
)
PLUGIN_CATEGORY = "Import"
PLUGIN_TAGS = ["File", "DFT", "Wavefunction"]
PLUGIN_DEPENDENCIES = []
PLUGIN_OPTIONAL_DEPENDENCIES = []
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_SUPPORTED_PYTHON_VERSION = ">=3.9"
PLUGIN_LICENSE = "LGPL-3.0-or-later"

EXTENSIONS = (".wfn", ".wfx")
BOHR_TO_ANGSTROM = 0.529177210903
BOND_SCALE = 1.25
MIN_BOND_ANGSTROM = 0.4

_LOG = logging.getLogger(__name__)

_ELEMENTS = (
    "",
    "H",
    "He",
    "Li",
    "Be",
    "B",
    "C",
    "N",
    "O",
    "F",
    "Ne",
    "Na",
    "Mg",
    "Al",
    "Si",
    "P",
    "S",
    "Cl",
    "Ar",
    "K",
    "Ca",
    "Sc",
    "Ti",
    "V",
    "Cr",
    "Mn",
    "Fe",
    "Co",
    "Ni",
    "Cu",
    "Zn",
    "Ga",
    "Ge",
    "As",
    "Se",
    "Br",
    "Kr",
    "Rb",
    "Sr",
    "Y",
    "Zr",
    "Nb",
    "Mo",
    "Tc",
    "Ru",
    "Rh",
    "Pd",
    "Ag",
    "Cd",
    "In",
    "Sn",
    "Sb",
    "Te",
    "I",
    "Xe",
    "Cs",
    "Ba",
    "La",
    "Ce",
    "Pr",
    "Nd",
    "Pm",
    "Sm",
    "Eu",
    "Gd",
    "Tb",
    "Dy",
    "Ho",
    "Er",
    "Tm",
    "Yb",
    "Lu",
    "Hf",
    "Ta",
    "W",
    "Re",
    "Os",
    "Ir",
    "Pt",
    "Au",
    "Hg",
    "Tl",
    "Pb",
    "Bi",
    "Po",
    "At",
    "Rn",
    "Fr",
    "Ra",
    "Ac",
    "Th",
    "Pa",
    "U",
    "Np",
    "Pu",
    "Am",
    "Cm",
    "Bk",
    "Cf",
    "Es",
    "Fm",
    "Md",
    "No",
    "Lr",
    "Rf",
    "Db",
    "Sg",
    "Bh",
    "Hs",
    "Mt",
    "Ds",
    "Rg",
    "Cn",
    "Nh",
    "Fl",
    "Mc",
    "Lv",
    "Ts",
    "Og",
)
_SYMBOL_TO_Z = {sym.upper(): z for z, sym in enumerate(_ELEMENTS) if sym}

_WFN_HEADER_RE = re.compile(r"(\d+)\s+NUCLEI", re.IGNORECASE)
_WFN_ATOM_RE = re.compile(
    r"^\s*([A-Za-z]{1,3})\d*\s+\d*\s*\(CENTRE\s+\d+\)\s+"
    r"([+-]?\d+\.\d*(?:[EeDd][+-]?\d+)?)\s+"
    r"([+-]?\d+\.\d*(?:[EeDd][+-]?\d+)?)\s+"
    r"([+-]?\d+\.\d*(?:[EeDd][+-]?\d+)?)\s+"
    r"CHARGE\s*=\s*([+-]?\d+(?:\.\d*)?(?:[EeDd][+-]?\d+)?)",
    re.IGNORECASE,
)


class WfnGeometryError(ValueError):
    """Raised when a .wfn or .wfx file does not contain valid nuclear geometry."""


def _parse_float(token: str) -> float:
    return float(token.replace("D", "E").replace("d", "e"))


def _symbol_to_z(raw_symbol: str, charge: float | None = None) -> int:
    clean = re.sub(r"[^A-Za-z]", "", raw_symbol).upper()
    if clean in _SYMBOL_TO_Z:
        return _SYMBOL_TO_Z[clean]
    if charge is not None and charge >= 1.0:
        z = round(charge)
        if 1 <= z < len(_ELEMENTS):
            return z
    return 0


def parse_wfn_geometry(text: str) -> list[tuple[int, float, float, float]]:
    """Return list of ``(atomic_number, x_ang, y_ang, z_ang)`` from .wfn text."""
    lines = text.splitlines()
    n_nuclei = None
    start_idx = 0
    for idx, line in enumerate(lines[:10]):
        m = _WFN_HEADER_RE.search(line)
        if m:
            n_nuclei = int(m.group(1))
            start_idx = idx + 1
            break
    if not n_nuclei or n_nuclei <= 0:
        raise WfnGeometryError("Could not find NUCLEI count in .wfn header.")

    atoms: list[tuple[int, float, float, float]] = []
    for line in lines[start_idx : start_idx + n_nuclei + 5]:
        if len(atoms) >= n_nuclei:
            break
        m = _WFN_ATOM_RE.match(line)
        if not m:
            continue
        sym, xs, ys, zs, q_str = m.groups()
        x = _parse_float(xs) * BOHR_TO_ANGSTROM
        y = _parse_float(ys) * BOHR_TO_ANGSTROM
        z = _parse_float(zs) * BOHR_TO_ANGSTROM
        q = _parse_float(q_str)
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
            raise WfnGeometryError("Non-finite atomic coordinates in .wfn file.")
        atomic_num = _symbol_to_z(sym, q)
        if atomic_num > 0:
            atoms.append((atomic_num, x, y, z))

    if not atoms:
        raise WfnGeometryError("No valid atoms found in .wfn file.")
    return atoms


def _wfx_section(text: str, tag: str) -> str | None:
    pattern = re.compile(
        rf"<{re.escape(tag)}>\s*(.*?)\s*</{re.escape(tag)}>",
        re.IGNORECASE | re.DOTALL,
    )
    m = pattern.search(text)
    return m.group(1) if m else None


def parse_wfx_geometry(text: str) -> list[tuple[int, float, float, float]]:
    """Return list of ``(atomic_number, x_ang, y_ang, z_ang)`` from .wfx text."""
    coords_block = _wfx_section(text, "Nuclear Cartesian Coordinates")
    if not coords_block:
        raise WfnGeometryError("Missing <Nuclear Cartesian Coordinates> in .wfx file.")
    coord_tokens = coords_block.split()
    if len(coord_tokens) % 3 != 0 or not coord_tokens:
        raise WfnGeometryError("Invalid coordinate count in .wfx file.")
    n_atoms = len(coord_tokens) // 3

    atomic_nums: list[int] = []
    z_block = _wfx_section(text, "Atomic Numbers")
    if z_block:
        atomic_nums = [int(t) for t in z_block.split()]
    else:
        names_block = _wfx_section(text, "Nuclear Names")
        if not names_block:
            raise WfnGeometryError(
                "Missing <Atomic Numbers> and <Nuclear Names> in .wfx file."
            )
        atomic_nums = [_symbol_to_z(t) for t in names_block.split()]

    if len(atomic_nums) != n_atoms:
        raise WfnGeometryError("Atom count mismatch in .wfx file.")

    atoms: list[tuple[int, float, float, float]] = []
    for i in range(n_atoms):
        z_num = atomic_nums[i]
        x = _parse_float(coord_tokens[3 * i]) * BOHR_TO_ANGSTROM
        y = _parse_float(coord_tokens[3 * i + 1]) * BOHR_TO_ANGSTROM
        z = _parse_float(coord_tokens[3 * i + 2]) * BOHR_TO_ANGSTROM
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
            raise WfnGeometryError("Non-finite atomic coordinates in .wfx file.")
        if 1 <= z_num < len(_ELEMENTS):
            atoms.append((z_num, x, y, z))

    if not atoms:
        raise WfnGeometryError("No valid atoms found in .wfx file.")
    return atoms


def read_geometry(file_path: str) -> list[tuple[int, float, float, float]]:
    """Read nuclear geometry from a .wfn or .wfx file (only the header/geometry)."""
    ext = os.path.splitext(file_path)[1].lower()
    if ext not in EXTENSIONS:
        raise WfnGeometryError(f"Unsupported extension: {ext}")
    with open(file_path, "r", encoding="utf-8", errors="replace") as fh:
        # Geometry lives near the top of .wfn/.wfx; reading up to 4 MB avoids
        # scanning huge MO coefficient tables while covering large systems.
        head = fh.read(4 * 1024 * 1024)
        if ext == ".wfx" and "</Nuclear Cartesian Coordinates>" not in head:
            head += fh.read()
    if ext == ".wfx":
        return parse_wfx_geometry(head)
    return parse_wfn_geometry(head)


def build_rdkit_mol(atoms: list[tuple[int, float, float, float]]):
    """Build an RDKit 3D Mol with covalent-radius bond perception."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    rw = Chem.RWMol()
    conf = Chem.Conformer(len(atoms))
    pt = Chem.GetPeriodicTable()
    radii: list[float] = []

    for idx, (z_num, x, y, z) in enumerate(atoms):
        atom = Chem.Atom(int(z_num))
        rw.AddAtom(atom)
        conf.SetAtomPosition(idx, Point3D(float(x), float(y), float(z)))
        try:
            r = float(pt.GetRcovalent(int(z_num)))
            radii.append(r if r > 0.1 else 0.77)
        except (RuntimeError, ValueError):
            radii.append(0.77)

    n = len(atoms)
    for i in range(n):
        _, xi, yi, zi = atoms[i]
        ri = radii[i]
        for j in range(i + 1, n):
            _, xj, yj, zj = atoms[j]
            dx = xi - xj
            dy = yi - yj
            dz = zi - zj
            dist = math.sqrt(dx * dx + dy * dy + dz * dz)
            if MIN_BOND_ANGSTROM <= dist <= BOND_SCALE * (ri + radii[j]):
                rw.AddBond(i, j, Chem.BondType.SINGLE)

    mol = rw.GetMol()
    mol.AddConformer(conf, assignId=True)
    try:
        mol.UpdatePropertyCache(strict=False)
    except (RuntimeError, ValueError) as exc:
        _LOG.debug("WFN/WFX Opener: UpdatePropertyCache skipped: %s", exc)
    return mol


def open_wfn_file(context, file_path: str) -> bool:
    """Open *file_path* in MoleditPy's 3D viewer and set it as the current file."""
    if not file_path or os.path.splitext(file_path)[1].lower() not in EXTENSIONS:
        return False
    abs_path = os.path.abspath(file_path)
    if not os.path.isfile(abs_path):
        context.show_status_message(
            f"WFN/WFX Opener: file not found: {os.path.basename(file_path)}"
        )
        return True
    try:
        atoms = read_geometry(abs_path)
        mol = build_rdkit_mol(atoms)
    except (WfnGeometryError, OSError, RuntimeError, ValueError) as exc:
        _LOG.warning("WFN/WFX Opener: failed to read %s: %s", abs_path, exc)
        context.show_status_message(f"WFN/WFX Opener: failed to open ({exc})")
        return True

    context.enter_3d_viewer_mode()
    context.current_mol = mol
    context.reset_3d_camera()
    context.set_current_file(abs_path)
    context.show_status_message(
        f"Opened {os.path.basename(abs_path)} ({len(atoms)} atoms)"
    )
    return True


def initialize(context) -> None:
    """Register .wfn and .wfx file openers and drag-and-drop handler."""

    def handle_open(file_path: str) -> bool:
        return open_wfn_file(context, file_path)

    for ext in EXTENSIONS:
        context.register_file_opener(ext, handle_open, priority=0)
    context.register_drop_handler(handle_open, priority=0)
