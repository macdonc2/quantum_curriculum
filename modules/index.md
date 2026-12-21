# Quantum mechanics: from wave mechanics to the frontier

A self-study curriculum for a working scientist who already knows wave physics. It starts from the Schrödinger equation treated as a dispersive wave equation and ends at the open problems of 2026: quantum field theory and the Standard Model, entanglement in many-body systems and field theory, quantum information and sensing, black holes and holography, and the foundations of the theory.

## How each module is organised

Every module directory contains:

| File | Contents |
|---|---|
| `README.md` | Lecture notes: overview, bridge from wave physics, theory with every symbol defined, worked examples, applications, computational lab, pitfalls, summary, further reading |
| `problems.md` | 10–14 problems graded ★ to ★★★, several set in real systems with real numbers |
| `solutions.md` | Complete worked solutions |
| `code/` | Python scripts in percent format (run as scripts or open as notebooks). Each one checks its numerical results against analytic values |
| `figures/` | Figures produced by the scripts |

Conventions for units, signs and symbols are on the [notation page](notation.md). Read it once before starting and again before Module 18, where the unit system changes.

## Syllabus

Hours are a rough guide for reading the notes, working the examples, running the code and attempting most of the problems.

### Part I — Wave mechanics and the formalism

| # | Module | Scope | Needs | Hours |
|---|---|---|---|---|
| 00 | [Orientation and mathematical toolkit](00-orientation/README.md) | Hilbert space for someone who already uses function spaces; Dirac notation; operators, commutators, tensor products; scales at which things become quantum; the geophysics-to-quantum dictionary | — | 8 |
| 01 | [Origins and the Schrödinger equation](01-origins-and-wave-mechanics/README.md) | The experiments that forced the theory; Schrödinger's equation as a dispersive wave equation and as the paraxial wave equation; Born rule; probability current; wave packets | 00 | 12 |
| 02 | [The formalism](02-formalism/README.md) | Postulates; observables and measurement; uncertainty relations; pictures of time evolution; the two-level system | 00–01 | 14 |
| 03 | [One-dimensional systems](03-one-dimensional-systems/README.md) | Bound states, tunnelling, transfer and scattering matrices, resonances, periodic potentials and bands | 01–02 | 14 |
| 04 | [The harmonic oscillator](04-harmonic-oscillator/README.md) | Ladder operators, coherent and squeezed states, phase space and Wigner functions, coupled oscillators and phonons | 02–03 | 14 |
| 05 | [Angular momentum and spin](05-angular-momentum-and-spin/README.md) | Rotations, SU(2), spherical harmonics, spin-½, addition of angular momentum, Wigner D-matrices, magnetic resonance | 02, 04 | 16 |
| 06 | [Central potentials and hydrogen](06-central-potentials-hydrogen/README.md) | Radial equation, hydrogen and its hidden symmetry, fine and hyperfine structure, particles in electromagnetic fields, Landau levels | 05 | 16 |

### Part II — Methods

| # | Module | Scope | Needs | Hours |
|---|---|---|---|---|
| 07 | [Approximation methods](07-approximation-methods/README.md) | Perturbation theory, variational method, WKB and its relation to ray theory, Born–Oppenheimer, divergence of perturbation series | 03–06 | 16 |
| 08 | [Time-dependent dynamics](08-time-dependent-dynamics/README.md) | Interaction picture, golden rule, Rabi and Ramsey, adiabatic theorem, Berry phase, Landau–Zener, light–matter interaction, Floquet theory | 02, 07 | 16 |
| 09 | [Scattering theory](09-scattering-theory/README.md) | Lippmann–Schwinger, Born series, partial waves, resonances, analytic S-matrix, inverse scattering and Marchenko | 03, 05, 07 | 18 |
| 10 | [Symmetries](10-symmetries/README.md) | Wigner's theorem, generators and conservation laws, parity and time reversal, representation theory, Wigner–Eckart, selection rules | 05–06 | 16 |
| 11 | [Identical particles and second quantisation](11-identical-particles/README.md) | Exchange symmetry, Fock space, creation and annihilation operators, Hartree–Fock, quantum gases, density functional theory | 04, 10 | 18 |
| 12 | [Path integrals](12-path-integrals/README.md) | The propagator as a sum over paths, stationary phase and the classical limit, Aharonov–Bohm, Euclidean time and statistical mechanics, instantons | 04, 07, 09 | 16 |

### Part III — Entanglement, information and open systems

| # | Module | Scope | Needs | Hours |
|---|---|---|---|---|
| 13 | [Density matrices and entanglement](13-density-matrices-entanglement/README.md) | Mixed states, composite systems, Schmidt decomposition, entanglement entropy, Bell's theorem and its experimental tests, teleportation | 02, 05 | 16 |
| 14 | [Open systems and decoherence](14-open-systems-decoherence/README.md) | Quantum channels, Lindblad equation, generalised and continuous measurement, decoherence and the emergence of classicality | 08, 13 | 16 |
| 15 | [Entanglement theory and quantum information](15-entanglement-theory/README.md) | Entanglement as a resource, measures and monotones, entropic inequalities, monogamy, multipartite entanglement, nonlocality and contextuality, quantum cryptography | 13–14 | 18 |
| 16 | [Quantum computation and error correction](16-quantum-computation/README.md) | Circuit model, the main algorithms, Hamiltonian simulation, stabiliser codes, surface code and threshold theorem, state of the hardware | 13–15 | 18 |
| 17 | [Quantum metrology and sensing](17-quantum-metrology-sensing/README.md) | Fisher information, standard quantum limit and Heisenberg limit, squeezing, atom-interferometer gravimetry, magnetometry, clocks and chronometric geodesy | 08, 13–14 | 18 |

### Part IV — Relativistic quantum mechanics and quantum field theory

| # | Module | Scope | Needs | Hours |
|---|---|---|---|---|
| 18 | [Relativistic quantum mechanics](18-relativistic-qm/README.md) | Lorentz and Poincaré groups, Klein–Gordon and Dirac equations, spin, antiparticles, why single-particle theory fails | 06, 10 | 18 |
| 19 | [Free quantum fields](19-free-quantum-fields/README.md) | Classical field theory from the elastic continuum, canonical quantisation of scalar, Dirac and electromagnetic fields, vacuum energy and Casimir effect, propagators | 04, 11, 18 | 20 |
| 20 | [Interacting fields](20-interacting-fields/README.md) | Dyson series, Wick's theorem, Feynman diagrams, LSZ reduction, cross sections and decay rates, first look at loops | 09, 19 | 20 |
| 21 | [Quantum electrodynamics](21-qed/README.md) | Gauge principle, tree-level processes, radiative corrections, anomalous magnetic moment, Lamb shift, precision tests | 20 | 20 |
| 22 | [Renormalisation and effective field theory](22-renormalization-eft/README.md) | Wilsonian renormalisation group, fixed points and universality, running couplings, effective field theories and naturalness | 20–21 | 20 |
| 23 | [Functional methods and non-abelian gauge theory](23-gauge-theories/README.md) | Path integrals for fields, Faddeev–Popov and BRST, Yang–Mills theory, QCD, asymptotic freedom, confinement and the lattice, anomalies | 12, 21–22 | 22 |
| 24 | [The Standard Model](24-standard-model/README.md) | Spontaneous symmetry breaking, Higgs mechanism, electroweak theory, flavour and CP violation, neutrino masses and oscillations, what the model leaves unexplained | 23 | 20 |

### Part V — Quantum matter

| # | Module | Scope | Needs | Hours |
|---|---|---|---|---|
| 25 | [Quantum many-body physics](25-many-body/README.md) | Superfluids and Bogoliubov theory, BCS superconductivity and Josephson effect, Hubbard model and magnetism, quantum phase transitions, tensor networks, thermalisation and localisation | 11, 14, 22 | 22 |
| 26 | [Topological phases](26-topological-phases/README.md) | Berry curvature and Chern numbers, quantum Hall effects, topological insulators and semimetals, anyons and topological order, topological waves in classical media | 08, 25 | 20 |
| 27 | [Entanglement in field theory and many-body systems](27-entanglement-in-field-theory/README.md) | Area laws, replica trick, conformal field theory results, modular Hamiltonians and the Unruh effect, topological entanglement entropy, entanglement dynamics and scrambling | 15, 19, 25 | 20 |

### Part VI — Frontiers

| # | Module | Scope | Needs | Hours |
|---|---|---|---|---|
| 28 | [Quantum fields in curved spacetime, black holes and holography](28-curved-spacetime-holography/README.md) | Unruh and Hawking effects, black-hole thermodynamics, the information problem, AdS/CFT, Ryu–Takayanagi, islands and the Page curve, approaches to quantum gravity | 22, 27 | 20 |
| 29 | [Foundations and interpretations](29-foundations-interpretations/README.md) | The measurement problem stated precisely, the main interpretations, no-go theorems from Bell to local friendliness, collapse models and their experimental bounds, macroscopic superpositions | 13–15 | 16 |
| 30 | [The frontier in 2026 and where to go next](30-frontiers/README.md) | What is established and how well; open problems in particle physics, cosmology, quantum gravity, quantum matter, quantum computing and quantum sensing for geoscience; research on-ramps and capstone projects | all | 16 |

## Suggested routes

- **Everything, in order.** About 520 hours; a year at ten hours a week.
- **Fastest route to field theory.** 00–07, 09–12, then 18–24. Modules 13–17 can be read afterwards.
- **Fastest route to entanglement.** 00–02, 04–05, then 13–15, with 27 after 19 and 25.
- **Quantum sensing for geoscience.** 00–05, 08, 12–14, 17, then the sensing sections of 30.

## Running the code

```bash
make setup      # once: create .venv and install dependencies
make test       # run every script; each asserts its results against analytic values
make notebooks  # convert the scripts to Jupyter notebooks
make serve      # browse these notes with rendered mathematics at http://127.0.0.1:8000
```
