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
PLUGIN_VERSION = "0.1.3"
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
_SYMBOL_TO_Z["D"] = 1
_SYMBOL_TO_Z["T"] = 1
_ELEMENT_NAMES = {
    "hydrogen": 1, "deuterium": 1, "tritium": 1, "helium": 2,
    "lithium": 3, "beryllium": 4, "boron": 5, "carbon": 6,
    "nitrogen": 7, "oxygen": 8, "fluorine": 9, "neon": 10,
    "sodium": 11, "magnesium": 12, "aluminium": 13, "aluminum": 13,
    "silicon": 14, "phosphorus": 15, "sulfur": 16, "sulphur": 16,
    "chlorine": 17, "argon": 18, "potassium": 19, "calcium": 20,
    "scandium": 21, "titanium": 22, "vanadium": 23, "chromium": 24,
    "manganese": 25, "iron": 26, "cobalt": 27, "nickel": 28,
    "copper": 29, "zinc": 30, "gallium": 31, "germanium": 32,
    "arsenic": 33, "selenium": 34, "bromine": 35, "krypton": 36,
    "rubidium": 37, "strontium": 38, "yttrium": 39, "zirconium": 40,
    "niobium": 41, "molybdenum": 42, "technetium": 43, "ruthenium": 44,
    "rhodium": 45, "palladium": 46, "silver": 47, "cadmium": 48,
    "indium": 49, "tin": 50, "antimony": 51, "tellurium": 52,
    "iodine": 53, "xenon": 54, "cesium": 55, "caesium": 55,
    "barium": 56, "lanthanum": 57, "cerium": 58, "praseodymium": 59,
    "neodymium": 60, "promethium": 61, "samarium": 62, "europium": 63,
    "gadolinium": 64, "terbium": 65, "dysprosium": 66, "holmium": 67,
    "erbium": 68, "thulium": 69, "ytterbium": 70, "lutetium": 71,
    "hafnium": 72, "tantalum": 73, "tungsten": 74, "rhenium": 75,
    "osmium": 76, "iridium": 77, "platinum": 78, "gold": 79,
    "mercury": 80, "thallium": 81, "lead": 82, "bismuth": 83,
    "polonium": 84, "astatine": 85, "radon": 86, "francium": 87,
    "radium": 88, "actinium": 89, "thorium": 90, "protactinium": 91,
    "uranium": 92, "neptunium": 93, "plutonium": 94, "americium": 95,
    "curium": 96, "berkelium": 97, "californium": 98, "einsteinium": 99,
    "fermium": 100, "mendelevium": 101, "nobelium": 102, "lawrencium": 103,
    "rutherfordium": 104, "dubnium": 105, "seaborgium": 106, "bohrium": 107,
    "hassium": 108, "meitnerium": 109, "darmstadtium": 110, "roentgenium": 111,
    "copernicium": 112, "nihonium": 113, "flerovium": 114, "moscovium": 115,
    "livermorium": 116, "tennessine": 117, "oganesson": 118,
}  # fmt: skip
_GHOST_LABELS = frozenset({"BQ", "GH", "GHOST", "X"})

_WFN_HEADER_RE = re.compile(r"(\d+)\s+NUCLEI", re.IGNORECASE)
_FLOAT_RE = re.compile(r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][+-]?\d+)?")
_NO_LETTER_EXP = re.compile(r"(?<=\d)(?=[+-]\d)")
_WFN_ATOM_LINE_RE = re.compile(
    r"^\s*([A-Za-z][A-Za-z0-9_]*)\s*(?:\d+\s*)?\(\s*CENT(?:RE|ER)\s*\d+\s*\)\s*(.*)$",
    re.IGNORECASE,
)
_WFN_CHARGE_RE = re.compile(
    r"CHARGE\s*=\s*([+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][+-]?\d+)?)",
    re.IGNORECASE,
)
_WFN_SECTION_STOP_RE = re.compile(
    r"^\s*(?:CENT(?:RE|ER)\s+ASSIGNMENTS|TYPE\s+ASSIGNMENTS|EXPONENTS|MO\s+\d)",
    re.IGNORECASE,
)


class WfnGeometryError(ValueError):
    """Raised when a .wfn or .wfx file does not contain valid nuclear geometry."""


def _parse_float(token: str) -> float:
    return float(_NO_LETTER_EXP.sub("E", token.replace("D", "E").replace("d", "e")))


def _split_columns(text: str) -> list[str]:
    """The numbers of an atom line of a .wfn file.

    From 100 bohr on, a coordinate fills its F12.8 column and touches the one before,
    so the numbers are told apart by their decimals, as many as the last one has.
    """
    last = re.search(r"\.(\d+)\s*$", text)
    if last:
        numbers = re.findall(rf"[+-]?\d*\.\d{{{len(last.group(1))}}}", text)
        if "".join(numbers) == "".join(text.split()):
            return numbers
    return _FLOAT_RE.findall(text)


def _has_ecp(label: str, z: int, charge: int) -> bool:
    """Whether *charge* is what an effective core potential leaves of element *z*.

    Bi with 5 or Os with 8 electrons are no boron or oxygen with a longer label.
    """
    core = z - charge
    return core == 78 or (label == _ELEMENTS[z] and core in (10, 28, 46, 60, 68))


def _symbol_to_z(raw_symbol: str, charge: float | None = None) -> int:
    match = re.search(r"[A-Za-z]+", raw_symbol)
    word = match.group(0) if match else ""
    upper = word.upper()
    if upper in _GHOST_LABELS:
        return 0
    if charge is not None and charge <= 0.0:
        return 0

    full = _ELEMENT_NAMES.get(word.lower())
    if full is not None:
        return full

    two = upper[:2]
    one = upper[:1]
    z_from_charge = 0
    if charge is not None and charge >= 1.0:
        z_cand = round(charge)
        if 1 <= z_cand < len(_ELEMENTS) and abs(charge - z_cand) < 1e-3:
            z_from_charge = z_cand

    if z_from_charge:
        if _SYMBOL_TO_Z.get(two) == z_from_charge:
            return z_from_charge
        z_two = _SYMBOL_TO_Z.get(two, 0)
        if z_two and _has_ecp(word, z_two, z_from_charge):
            return z_two
        if _SYMBOL_TO_Z.get(one) == z_from_charge:
            return z_from_charge

    if two in _SYMBOL_TO_Z:
        return _SYMBOL_TO_Z[two]
    if one in _SYMBOL_TO_Z:
        return _SYMBOL_TO_Z[one]
    return z_from_charge


def parse_wfn_geometry(text: str) -> list[tuple[int, float, float, float]]:
    """Return list of ``(atomic_number, x_ang, y_ang, z_ang)`` from .wfn text."""
    lines = text.splitlines()
    n_nuclei = None
    start_idx = 0
    for idx, line in enumerate(lines[:50]):
        m = _WFN_HEADER_RE.search(line)
        if m:
            n_nuclei = int(m.group(1))
            start_idx = idx + 1
            break
    if not n_nuclei or n_nuclei <= 0:
        raise WfnGeometryError("Could not find NUCLEI count in .wfn header.")

    atoms: list[tuple[int, float, float, float]] = []
    for line in lines[start_idx:]:
        if len(atoms) >= n_nuclei:
            break
        if not line.strip():
            continue
        if _WFN_SECTION_STOP_RE.match(line):
            break
        m = _WFN_ATOM_LINE_RE.match(line)
        if not m:
            raise WfnGeometryError(
                f"Could not parse nuclear line in .wfn file: {line!r}"
            )
        sym, rest = m.groups()
        charge_m = _WFN_CHARGE_RE.search(rest)
        if charge_m:
            coord_part = rest[: charge_m.start()]
            q = _parse_float(charge_m.group(1))
        else:
            coord_part = rest
            q = None
        nums = _split_columns(coord_part)
        if len(nums) != 3:
            raise WfnGeometryError(
                f"Could not read three nuclear coordinates in .wfn line: {line!r}"
            )
        x = _parse_float(nums[0]) * BOHR_TO_ANGSTROM
        y = _parse_float(nums[1]) * BOHR_TO_ANGSTROM
        z = _parse_float(nums[2]) * BOHR_TO_ANGSTROM
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
            raise WfnGeometryError("Non-finite atomic coordinates in .wfn file.")
        atomic_num = _symbol_to_z(sym, q)
        if 0 <= atomic_num < len(_ELEMENTS):
            atoms.append((atomic_num, x, y, z))

    if len(atoms) != n_nuclei:
        raise WfnGeometryError(
            f"Expected {n_nuclei} nuclei in .wfn file, found {len(atoms)}."
        )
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
    coord_tokens = _FLOAT_RE.findall(coords_block)
    if len(coord_tokens) % 3 != 0 or not coord_tokens:
        raise WfnGeometryError("Invalid coordinate count in .wfx file.")
    n_atoms = len(coord_tokens) // 3

    charges_block = _wfx_section(text, "Nuclear Charges")
    charges: list[float] | None = None
    if charges_block:
        raw_charges = _FLOAT_RE.findall(charges_block)
        if len(raw_charges) == n_atoms:
            charges = [_parse_float(t) for t in raw_charges]

    atomic_nums: list[int] = []
    z_block = _wfx_section(text, "Atomic Numbers")
    if z_block:
        try:
            atomic_nums = [int(t) for t in z_block.split()]
        except ValueError as exc:
            raise WfnGeometryError("Invalid <Atomic Numbers> in .wfx file.") from exc
    else:
        names_block = _wfx_section(text, "Nuclear Names")
        if not names_block:
            raise WfnGeometryError(
                "Missing <Atomic Numbers> and <Nuclear Names> in .wfx file."
            )
        name_lines = [line.strip() for line in names_block.splitlines() if line.strip()]
        if len(name_lines) == n_atoms:
            name_tokens = name_lines
        else:
            name_tokens = names_block.split()
        atomic_nums = [
            _symbol_to_z(
                tok, charges[i] if charges is not None and i < len(charges) else None
            )
            for i, tok in enumerate(name_tokens)
        ]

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
        if not (0 <= z_num < len(_ELEMENTS)):
            raise WfnGeometryError(f"Unsupported atomic number {z_num} in .wfx file.")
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
        if ext == ".wfx":
            low_head = head.lower()
            has_coords = "</nuclear cartesian coordinates>" in low_head
            has_ids = "</atomic numbers>" in low_head or "</nuclear names>" in low_head
            if not (has_coords and has_ids):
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
        atom.SetNoImplicit(True)
        rw.AddAtom(atom)
        conf.SetAtomPosition(idx, Point3D(float(x), float(y), float(z)))
        if int(z_num) <= 0:
            radii.append(0.0)
            continue
        try:
            r = float(pt.GetRcovalent(int(z_num)))
            radii.append(r if r > 0.1 else 0.77)
        except (RuntimeError, ValueError):
            radii.append(0.77)

    n = len(atoms)
    for i in range(n):
        zi_num, xi, yi, zi = atoms[i]
        if zi_num <= 0:
            continue
        ri = radii[i]
        for j in range(i + 1, n):
            zj_num, xj, yj, zj = atoms[j]
            if zj_num <= 0:
                continue
            dx = xi - xj
            dy = yi - yj
            dz = zi - zj
            dist = math.sqrt(dx * dx + dy * dy + dz * dz)
            if MIN_BOND_ANGSTROM <= dist <= BOND_SCALE * (ri + radii[j]):
                rw.AddBond(i, j, Chem.BondType.SINGLE)

    mol = rw.GetMol()
    mol.AddConformer(conf, assignId=True)
    # As MoleditPy marks an XYZ file whose bonds come from the distances alone
    mol.SetIntProp("_xyz_skip_checks", 1)
    try:
        mol.UpdatePropertyCache(strict=False)
    except (RuntimeError, ValueError) as exc:
        _LOG.debug("WFN/WFX Opener: UpdatePropertyCache skipped: %s", exc)
    Chem.FastFindRings(mol)  # RDKit raises an error if rings are asked for without it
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

    # The bond orders are unknown: MoleditPy then offers no 3D optimization and takes
    # the properties from the atoms. Entering the 3D mode reads it, so it comes first.
    main_window = context.get_main_window()
    if main_window is not None:
        main_window.is_xyz_derived = True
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
