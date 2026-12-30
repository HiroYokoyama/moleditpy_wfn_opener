"""Open AIM wavefunction files (.wfn, .wfx) in MoleditPy to display their 3D geometry.

Reads the nuclear symbols, the 3D Cartesian coordinates (in bohr, converted to Angstrom)
and the charge of the molecule, perceives covalent connectivity, shows the structure in
the 3D viewer as a new document, and records the file as MoleditPy's current file via
``context.set_current_file(path)``.

Analysis plugins (QTAIM, NCI, ESP, ELF, Fukui, IGMH) can then read
``context.get_current_file()`` and automatically load the open wavefunction file.
"""

from __future__ import annotations

import itertools
import logging
import math
import os
import re

PLUGIN_NAME = "WFN/WFX Opener"
PLUGIN_VERSION = "0.1.3"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = (
    "Open AIM wavefunction files (.wfn, .wfx) via File > Import or drag-and-drop "
    "to display their 3D molecular geometry immediately and share the open file path "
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

_WFN_HEADER_RE = re.compile(
    r"(\d+)\s+MOL(?:ECULAR)?\s+ORBITALS?\s+(\d+)\s+PRIMITIVES?\s+(\d+)\s+NUCLEI",
    re.IGNORECASE,
)
_FLOAT_RE = re.compile(r"[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][+-]?\d+)?")
_NO_LETTER_EXP = re.compile(r"(?<=\d)(?=[+-]\d)")
_WFN_ATOM_LINE_RE = re.compile(
    r"^\s*([^\s(]+(?:\s+\d+)?)\s*\(\s*CENT(?:RE|ER)\s*(?:\d+|\*+)\s*\)\s*(.*)$",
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


_WFN_OCCUPATION_RE = re.compile(r"OCC\.?\s*NO\.?\s*=\s*(\S+)", re.IGNORECASE)

#: Numbers of electrons that effective core potentials usually replace.
_ECP_CORES = (10, 18, 28, 36, 46, 54, 60, 68, 78)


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


def _symbol_to_z(raw_symbol: str, charge: float | None = None) -> int:
    """Atomic number for an atom label, read as the analysis plugins read it."""
    match = re.search(r"[A-Za-z]+", raw_symbol)
    word = match.group(0) if match else ""
    if word.upper() in _GHOST_LABELS:
        return 0
    if charge is not None and charge <= 0.0:
        return 0

    full = _ELEMENT_NAMES.get(word.lower())
    if full is not None:
        return full

    two, one = word[:2].capitalize(), word[:1].upper()
    z_two = _SYMBOL_TO_Z.get(two.upper(), 0) if len(word) > 1 else 0
    z_one = _SYMBOL_TO_Z.get(one, 0)
    z_charge = 0
    if charge is not None and abs(charge - round(charge)) < 1e-3:
        z_charge = round(charge) if 1 <= round(charge) < len(_ELEMENTS) else 0
    # "Cr" with charge 6 is chromium without 18 core electrons, "CR1" a carbon atom.
    # No usual potential leaves a charge of 1, so "Hg" with it is hydrogen.
    named = z_two and word == two and (z_charge != 1 or two == "He")
    if z_charge and z_one == z_charge != z_two and not named:
        return z_one
    return z_two or z_one or z_charge


def _ecp_element(label: str, charge: float | None) -> int:
    """The element of a two-letter label if a usual core potential leaves *charge*."""
    match = re.search(r"[A-Za-z]+", label)
    word = match.group(0) if match else ""
    z = _SYMBOL_TO_Z.get(word.upper(), 0) if len(word) == 2 else 0
    return z if z and charge and z - charge in _ECP_CORES else 0


def _steepest_exponents(text: str) -> dict[int, float]:
    """The largest exponent on each nucleus of a .wfn file, by number from 1 on.

    The 1s electrons need exponents above Z^2 (2 Z^2 in STO-3G already). A nucleus
    without such a function has its core electrons in a potential.
    """
    centers: list[str] = []
    exponents: list[float] = []
    try:
        for line in text.splitlines():
            word = line.split(None, 1)[0].upper() if line.strip() else ""
            if word in ("CENTRE", "CENTER"):
                if exponents:  # the core density Gaussian adds
                    break
                body = line.rstrip()[20:]
                # From 100 on, the numbers fill their I3 columns and touch.
                centers += [body[k : k + 3] for k in range(0, len(body), 3)]
            elif word == "EXPONENTS":
                exponents += map(_parse_float, _FLOAT_RE.findall(line[9:]))
        numbers = [int(c) for c in centers]
    except ValueError:
        return {}
    if len(numbers) != len(exponents):
        return {}
    steepest: dict[int, float] = {}
    for number, exponent in zip(numbers, exponents):
        steepest[number] = max(exponent, steepest.get(number, 0.0))
    return steepest


def _wfn_nuclei(text: str) -> list[tuple[str, float | None, float, float, float]]:
    """``(label, charge, x_ang, y_ang, z_ang)`` of each nucleus of a .wfn file."""
    lines = text.splitlines()
    n_nuclei = 0
    start_idx = 0
    for idx, line in enumerate(lines[:50]):
        m = _WFN_HEADER_RE.search(line)
        if m:
            n_nuclei = int(m.group(3))
            start_idx = idx + 1
            break
    if n_nuclei <= 0:
        raise WfnGeometryError("Could not find NUCLEI count in .wfn header.")

    nuclei: list[tuple[str, float | None, float, float, float]] = []
    for line in lines[start_idx:]:
        if len(nuclei) >= n_nuclei:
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
        label, rest = m.groups()
        charge_m = _WFN_CHARGE_RE.search(rest)
        q = None
        if charge_m:
            nums = _split_columns(rest[: charge_m.start()])
            q = _parse_float(charge_m.group(1))
        else:
            # Some programs write the charge as a bare fourth number.
            nums = _split_columns(rest)
            place, _, last = rest.rstrip().rpartition(" ")
            if len(nums) != 3 and _FLOAT_RE.fullmatch(last):
                nums = _split_columns(place)
                q = _parse_float(last)
        if len(nums) != 3:
            raise WfnGeometryError(
                f"Could not read three nuclear coordinates in .wfn line: {line!r}"
            )
        x, y, z = (_parse_float(num) * BOHR_TO_ANGSTROM for num in nums)
        if not (math.isfinite(x) and math.isfinite(y) and math.isfinite(z)):
            raise WfnGeometryError("Non-finite atomic coordinates in .wfn file.")
        nuclei.append((label, q, x, y, z))

    if len(nuclei) != n_nuclei:
        raise WfnGeometryError(
            f"Expected {n_nuclei} nuclei in .wfn file, found {len(nuclei)}."
        )
    return nuclei


def _wfn_elements(text: str, nuclei) -> list[int]:
    """The atomic numbers of the *nuclei* of a .wfn file.

    GAMESS writes labels in capitals: CR with charge 6 may be a carbon atom or chromium
    without 18 electrons, BI with 5 boron or bismuth. The basis functions tell.
    """
    numbers = [_symbol_to_z(label, q) for label, q, *_ in nuclei]
    heavy = [_ecp_element(label, q) for label, q, *_ in nuclei]
    if any(two and two != one for two, one in zip(heavy, numbers)):
        steepest = _steepest_exponents(text)
        for k, (label, q, *_) in enumerate(nuclei):
            if not heavy[k] or heavy[k] == numbers[k]:
                continue
            # Without basis functions only a core of 78 electrons is clear enough.
            if steepest[k + 1] < q * q if k + 1 in steepest else heavy[k] - q == 78:
                numbers[k] = heavy[k]
    return numbers


def parse_wfn_geometry(text: str) -> list[tuple[int, float, float, float]]:
    """Return list of ``(atomic_number, x_ang, y_ang, z_ang)`` from .wfn text."""
    nuclei = _wfn_nuclei(text)
    return [
        (number, x, y, z)
        for number, (_, _, x, y, z) in zip(_wfn_elements(text, nuclei), nuclei)
    ]


def _whole_charge(charge: float) -> int | None:
    """*charge* as an integer, or None if it is none, or that of missing electrons."""
    whole = round(charge) if math.isfinite(charge) else 0
    return whole if abs(charge - whole) < 0.01 and abs(whole) < 10 else None


def _wfn_charge(text: str, orbital_lines) -> int | None:
    """The charge of the molecule from the occupations in *orbital_lines*, or None.

    None if the file is incomplete, or if core electrons are missing although the
    nuclei have their full charge.
    """
    header = _WFN_HEADER_RE.search(text)
    nuclei = _wfn_nuclei(text)
    if header is None or any(q is None for _, q, *_ in nuclei):
        return None
    electrons = 0.0
    orbitals = 0
    ended = False
    try:
        for line in orbital_lines:
            m = _WFN_OCCUPATION_RE.search(line) if "=" in line else None
            if m:
                electrons += _parse_float(m.group(1))
                orbitals += 1
            elif line.lstrip()[:3].upper() == "END":
                ended = True
                break
    except ValueError:
        return None
    if not ended or orbitals != int(header.group(1)):
        return None
    charge = _whole_charge(sum(q for _, q, *_ in nuclei) - electrons)
    if charge is not None and charge >= 2:
        steepest = _steepest_exponents(text)
        numbers = _wfn_elements(text, nuclei)
        for k, (_, q, *_) in enumerate(nuclei, 1):
            if q == numbers[k - 1] >= 3 and steepest.get(k, 0.0) < q * q:
                return None
    return charge


def _wfx_charge(text: str) -> int | None:
    """The charge of the molecule in a .wfx file, or None."""

    def total(tag: str) -> float | None:
        words = (_wfx_section(text, tag) or "").split()
        try:
            return sum(map(_parse_float, words)) if words else None
        except ValueError:
            return None

    charge = total("Net Charge")
    if charge is None:
        nuclear, electrons = total("Nuclear Charges"), total("Number of Electrons")
        if nuclear is None or electrons is None:
            return None
        charge = nuclear - electrons
    return _whole_charge(charge)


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
        # The format gives a ghost atom the number 0, but some files name its element.
        ghost = charges is not None and charges[i] <= 0.0
        z_num = 0 if ghost else atomic_nums[i]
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


def read_file(
    file_path: str,
) -> tuple[list[tuple[int, float, float, float]], int | None]:
    """Nuclear geometry and charge of the molecule (None if unknown) of a file."""
    ext = os.path.splitext(file_path)[1].lower()
    if ext not in EXTENSIONS:
        raise WfnGeometryError(f"Unsupported extension: {ext}")
    with open(file_path, "r", encoding="utf-8", errors="replace") as fh:
        if ext == ".wfx":
            # The geometry lives near the top; reading up to 4 MB avoids scanning huge
            # MO coefficient tables while covering large systems.
            head = fh.read(4 * 1024 * 1024)
            low_head = head.lower()
            has_coords = "</nuclear cartesian coordinates>" in low_head
            has_ids = "</atomic numbers>" in low_head or "</nuclear names>" in low_head
            has_charge = "</net charge>" in low_head
            if not (has_coords and has_ids and has_charge):
                head += fh.read()
            return parse_wfx_geometry(head), _wfx_charge(head)
        # Of the orbitals, only the occupations are read, line by line.
        lines = []
        first = []
        for line in fh:
            if _WFN_OCCUPATION_RE.search(line):
                first = [line]
                break
            lines.append(line)
        head = "".join(lines)
        atoms = parse_wfn_geometry(head)
        return atoms, _wfn_charge(head, itertools.chain(first, fh))


def read_geometry(file_path: str) -> list[tuple[int, float, float, float]]:
    """Read nuclear geometry from a .wfn or .wfx file."""
    return read_file(file_path)[0]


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


def _report_failure(context, message: str) -> None:
    """Say in a message box why nothing was opened, as MoleditPy's own loaders do."""
    context.show_status_message(f"WFN/WFX Opener: {message}")
    host = context.get_main_window()
    if host is not None and not os.environ.get("MOLEDITPY_HEADLESS"):
        host.warning_message_box(PLUGIN_NAME, message)


def open_wfn_file(context, file_path: str) -> bool:
    """Open *file_path* as a new document; False if it was not opened.

    The document that is open stays as it is if the file cannot be read, or if the
    user cancels the question about unsaved changes.
    """
    if not file_path or os.path.splitext(file_path)[1].lower() not in EXTENSIONS:
        return False
    abs_path = os.path.abspath(file_path)
    name = os.path.basename(abs_path)
    if not os.path.isfile(abs_path):
        _report_failure(context, f"File not found: {name}")
        return False
    try:
        atoms, charge = read_file(abs_path)
        mol = build_rdkit_mol(atoms)
    except (WfnGeometryError, OSError, RuntimeError, ValueError) as exc:
        _LOG.warning("WFN/WFX Opener: failed to read %s: %s", abs_path, exc)
        _report_failure(context, f"Could not open {name}: {exc}")
        return False
    if charge is not None:
        mol.SetIntProp("_xyz_charge", charge)  # for MoleditPy's XYZ export

    # From here on as MoleditPy's own loaders for 3D files (load_xyz_for_3d_viewing)
    host = context.get_main_window()
    if host is not None:
        if not host.state_manager.check_unsaved_changes():
            context.show_status_message("Open cancelled.")
            return False
        host.edit_actions_manager.clear_all(skip_check=True)
        host.set_atom_id_to_rdkit_idx_map({})
        # The bond orders are unknown: MoleditPy then offers no 3D optimization and
        # takes the properties from the atoms. Entering the 3D mode reads it.
        host.is_xyz_derived = True
    context.enter_3d_viewer_mode()
    context.current_mol = mol
    context.reset_3d_camera()
    if host is not None:
        host.view_3d_manager.update_atom_id_menu_text()
        host.view_3d_manager.update_atom_id_menu_state()
        # The molecule of the file is the state that Undo returns to.
        host.edit_actions_manager.reset_history()
        host.set_has_unsaved_changes(False)
    context.set_current_file(abs_path)
    context.show_status_message(f"Opened {name} ({len(atoms)} atoms)")
    return True


def _keep_current_file(context, file_path: str, previous) -> None:
    """Undo that MoleditPy before 5.2 names a file that was not opened.

    It ignores the answer of a file opener and makes *file_path* the current file as
    soon as the opener returns.
    """
    if hasattr(context, "moleditpy_version"):  # 5.2.0 and later
        return
    from PySide6.QtCore import QTimer

    def restore() -> None:
        if context.get_current_file() == file_path:
            context.set_current_file(previous)

    QTimer.singleShot(0, restore)


def initialize(context) -> None:
    """Register .wfn and .wfx file openers and drag-and-drop handler."""

    def handle_open(file_path: str) -> bool:
        """False: not opened, the current file stays."""
        previous = context.get_current_file()
        if open_wfn_file(context, file_path):
            return True
        _keep_current_file(context, file_path, previous)
        return False

    def handle_drop(file_path: str) -> bool:
        """False: not a file for this plugin, MoleditPy tries the next handler."""
        if os.path.splitext(file_path)[1].lower() not in EXTENSIONS:
            return False
        open_wfn_file(context, file_path)
        return True

    for ext in EXTENSIONS:
        context.register_file_opener(ext, handle_open, priority=0)
    context.register_drop_handler(handle_drop, priority=0)
