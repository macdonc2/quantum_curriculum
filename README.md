# Quantum mechanics: from wave mechanics to the frontier

A 31-module self-study curriculum that takes a scientist fluent in wave physics from the Schrödinger equation to quantum field theory, the Standard Model, entanglement in many-body systems and field theory, quantum information and sensing, black holes and holography, and the open problems of 2026.

It is written for a PhD-level geophysicist. It assumes the wave equation, Fourier analysis, Green's functions, ray theory, normal modes, spherical harmonics and Born scattering, and uses them wherever the correspondence with quantum mechanics is exact: the paraxial wave equation, propagator matrices for layered media, WKB and ray theory, degenerate perturbation theory and normal-mode splitting, the Born series, Marchenko inverse scattering, Backus averaging and the renormalisation group, topological equatorial waves. It also says where each analogy stops working.

## Start here

- **[Syllabus](modules/index.md)**: the 31 modules, what each covers, what it depends on, and suggested routes through them.
- **[Notation and conventions](modules/notation.md)**: units, signs, Fourier conventions, metric signature.

## What every module contains

| File | Contents |
|---|---|
| `README.md` | Lecture notes. Every displayed equation that introduces a symbol is followed by a table defining each symbol and its units |
| `problems.md` | 10–14 problems graded ★ to ★★★. Several use real systems and real numbers; at least two are computational |
| `solutions.md` | Complete worked solutions |
| `code/` | Python scripts that run as scripts or as notebooks, and assert their results against analytic values |
| `figures/` | Figures the scripts produce |

## Using it

```bash
make setup      # create .venv and install numpy, scipy, matplotlib, sympy, qutip, jupyter, mkdocs
make serve      # read the notes with rendered mathematics at http://127.0.0.1:8000
make test       # run every script in every module
make notebooks  # convert the scripts to .ipynb
```

The notes are Markdown with LaTeX mathematics. They render on GitHub, in VS Code's Markdown preview, and best through `make serve`.

To run one script:

```bash
.venv/bin/python modules/03-one-dimensional-systems/code/01_transfer_matrix.py
```

Scripts are in percent format (`# %%` cells), so VS Code and JupyterLab (with jupytext) open them as notebooks directly.

## The parts

| Part | Modules | Subject |
|---|---|---|
| I | 00–06 | Wave mechanics and the formalism |
| II | 07–12 | Methods: approximation, time dependence, scattering, symmetry, many particles, path integrals |
| III | 13–17 | Entanglement, open systems, quantum information, computation, metrology and sensing |
| IV | 18–24 | Relativistic quantum mechanics, quantum field theory, the Standard Model |
| V | 25–27 | Quantum matter: many-body physics, topological phases, entanglement in field theory |
| VI | 28–30 | Black holes and holography, foundations, the frontier in 2026 |

## How it was written and checked

Each module was drafted against the brief in [AUTHORING.md](AUTHORING.md), then refereed twice independently: one pass re-derived the theory and recomputed every number in the notes; the other solved every problem from scratch before reading the given solution, and ran and audited the code. Statements about recent results carry the year they refer to. Errors will remain; the scripts' built-in assertions and the worked solutions are there so you can check anything you doubt.
