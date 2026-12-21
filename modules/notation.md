# Notation and conventions

Every module follows the conventions on this page. Where a module departs from them (for example to match a standard reference), it says so at the point of departure.

## Units

| Modules | Unit system | What is kept explicit |
|---|---|---|
| 00–17 | SI | $\hbar$, $c$, $k_B$, $\varepsilon_0$, $e$ all explicit |
| 18–30 | Natural units, $\hbar = c = 1$ (and $k_B = 1$ where temperature appears) | Mass, energy, momentum, inverse length and inverse time all carry units of energy (usually GeV or eV). Electromagnetism uses Heaviside–Lorentz units, so $\alpha = e^2/4\pi \approx 1/137.036$ |

Module 18 contains the conversion table between the two systems. Useful anchors: $\hbar c \approx 197.327\ \text{MeV fm}$, $\hbar \approx 1.0546\times10^{-34}\ \text{J s} \approx 6.582\times10^{-16}\ \text{eV s}$.

## Symbols used throughout

| Symbol | Meaning | SI unit |
|---|---|---|
| $\hbar$ | reduced Planck constant, $h/2\pi$ | J s |
| $m$ | particle mass ($m_e$ electron, $m_p$ proton) | kg |
| $\psi(\mathbf{x},t)$ | position-space wavefunction of a single particle in $d$ dimensions | $\text{m}^{-d/2}$ |
| $\lvert\psi\rangle$ | state vector (ket) in Hilbert space $\mathcal{H}$ | dimensionless, normalised $\langle\psi\vert\psi\rangle = 1$ |
| $\hat{A}$ | operator on $\mathcal{H}$. Hats are used in modules 00–12 and dropped afterwards unless needed to avoid ambiguity | units of the observable |
| $\hat{H}$ | Hamiltonian | J |
| $\hat{\rho}$ or $\rho$ | density operator | dimensionless |
| $\omega$ | angular frequency | rad/s |
| $\mathbf{k}$, $k$ | wavevector, wavenumber | rad/m |
| $\mathbf{p} = \hbar\mathbf{k}$ | momentum | kg m/s |
| $E = \hbar\omega$ | energy | J (often quoted in eV) |
| $[\hat A,\hat B]$ | commutator $\hat A\hat B-\hat B\hat A$ | |
| $\{\hat A,\hat B\}$ | anticommutator $\hat A\hat B+\hat B\hat A$ | |
| $\sigma_x,\sigma_y,\sigma_z$ | Pauli matrices; also written $X, Y, Z$ in modules 13–17 | dimensionless |
| $\mathbb{1}$ | identity operator | |
| $\operatorname{Tr}$, $\operatorname{Tr}_B$ | trace, partial trace over subsystem $B$ | |
| $S(\rho) = -\operatorname{Tr}\rho\ln\rho$ | von Neumann entropy (natural log unless a module states bits, in which case $\log_2$) | nats or bits |

## Sign and phase conventions

- **Time dependence.** A stationary state evolves as $e^{-iEt/\hbar}$. A plane wave travelling in the $+\mathbf{k}$ direction is $e^{i(\mathbf{k}\cdot\mathbf{x}-\omega t)}$. This is the physics convention; much of the seismology literature uses $e^{+i\omega t}$ or $e^{-i\omega t}$ depending on the author, so check signs when carrying results across.
- **Fourier transform (modules 00–17).** Symmetric in $\hbar$:

$$
\tilde\psi(p) = \frac{1}{\sqrt{2\pi\hbar}}\int_{-\infty}^{\infty} \psi(x)\,e^{-ipx/\hbar}\,dx,
\qquad
\psi(x) = \frac{1}{\sqrt{2\pi\hbar}}\int_{-\infty}^{\infty} \tilde\psi(p)\,e^{+ipx/\hbar}\,dp .
$$

- **Fourier transform (modules 18–30).** All factors of $2\pi$ go with the momentum measure:

$$
\tilde f(k) = \int d^4x\, e^{ik\cdot x} f(x), \qquad f(x) = \int \frac{d^4k}{(2\pi)^4}\, e^{-ik\cdot x}\,\tilde f(k).
$$

- **Canonical commutator.** $[\hat x,\hat p] = i\hbar$, so $\hat p = -i\hbar\,\partial_x$ in the position representation.
- **Angular momentum.** $[\hat J_i,\hat J_j] = i\hbar\,\epsilon_{ijk}\hat J_k$. Spherical harmonics $Y_\ell^m(\theta,\phi)$ use the Condon–Shortley phase and are orthonormal on the unit sphere. Geodesy normally uses real, differently normalised harmonics; module 05 gives the conversion.
- **Spacetime metric (modules 18–30).** Mostly-minus signature, $\eta_{\mu\nu} = \operatorname{diag}(+1,-1,-1,-1)$, following Peskin and Schroeder. So $p^2 = p^\mu p_\mu = E^2 - \lvert\mathbf{p}\rvert^2 = m^2$ on shell. Greek indices run over 0–3, Latin indices over 1–3, and repeated indices are summed.
- **Gamma matrices.** $\{\gamma^\mu,\gamma^\nu\} = 2\eta^{\mu\nu}$, $\gamma^5 = i\gamma^0\gamma^1\gamma^2\gamma^3$, $\bar\psi = \psi^\dagger\gamma^0$, Feynman slash $\not{p} = \gamma^\mu p_\mu$.
- **Covariant derivative.** $D_\mu = \partial_\mu + i e Q A_\mu$ for a field of charge $Q$ in units of $e>0$ (electron: $Q=-1$). For non-abelian fields $D_\mu = \partial_\mu - i g A_\mu^a T^a$, with generators normalised as $\operatorname{Tr}(T^aT^b) = \tfrac12\delta^{ab}$. Modules 21 and 23 restate these where used.
- **Relativistic state normalisation.** $\langle \mathbf{p}\vert\mathbf{q}\rangle = 2E_{\mathbf p}\,(2\pi)^3\,\delta^{3}(\mathbf{p}-\mathbf{q})$.
- **Qubits (modules 13–17).** Computational basis $\lvert 0\rangle, \lvert 1\rangle$ with $Z\lvert 0\rangle = +\lvert 0\rangle$. Multi-qubit kets are written with the first qubit leftmost: $\lvert 01\rangle = \lvert 0\rangle_A\otimes\lvert 1\rangle_B$.

## How equations are annotated

Every numbered or displayed equation that introduces new symbols is followed by a **Symbols** list or table giving, for each symbol: its meaning, its units (or "dimensionless"), and, where it matters, its domain or typical magnitude. Symbols already defined earlier in the same module are not repeated unless their meaning changes.

## Problem difficulty

| Mark | Meaning |
|---|---|
| ★ | Direct application of the module; about 15–30 minutes |
| ★★ | Multi-step, requires combining ideas; about 1 hour |
| ★★★ | Research-flavoured or computational; several hours, sometimes open-ended |
