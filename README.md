# WFN/WFX Opener

[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![CI](https://github.com/HiroYokoyama/moleditpy_wfn_opener/actions/workflows/test.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_wfn_opener/actions/workflows/test.yml)
[![GitHub Release](https://img.shields.io/github/v/release/HiroYokoyama/moleditpy_wfn_opener)](https://github.com/HiroYokoyama/moleditpy_wfn_opener/releases)
[![GitHub Downloads](https://img.shields.io/github/downloads/HiroYokoyama/moleditpy_wfn_opener/total)](https://github.com/HiroYokoyama/moleditpy_wfn_opener/releases)
[![Python](https://img.shields.io/badge/python->=3.9-blue)](https://www.python.org/)
![License](https://img.shields.io/badge/license-LGPL--3.0--or--later-blue)

Lightweight `.wfn` and `.wfx` file opener and drag-and-drop handler for [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor).

## Features

- Opens AIM wavefunction files (`.wfn`, `.wfx`) via **File ▸ Import ▸ Import .wfn/.wfx (WFN/WFX Opener)...** or **drag-and-drop** into MoleditPy.
- Reads only the nuclear geometry and the charge of the molecule (skipping the MO coefficients for instant loading), builds covalent connectivity, and displays the 3D molecular structure.
- Records the opened path via `context.set_current_file(path)` so wavefunction analysis plugins (**QTAIM**, **NCI**, **ESP**, **ELF**, **Fukui**, **IGMH**) automatically pick up the active `.wfn`/`.wfx` file when opened.

## License

LGPL-3.0-or-later. See [LICENSE](LICENSE) and [LICENSING.md](LICENSING.md).
