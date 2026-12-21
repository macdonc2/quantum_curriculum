# Module 25 solutions: Quantum many-body physics

Equation numbers refer to the [Module 25 README](README.md). Constants are CODATA 2018 values from `scipy.constants`; every number below was computed in Python with the repository's `.venv`.

---

### Problem 1 ★ A sodium condensate

**(a)** With $a_s=52a_0=2.752$ nm and $m=22.990$ u $=3.818\times10^{-26}$ kg,

$$
g=\frac{4\pi\hbar^2a_s}{m}=1.007\times10^{-50}\ \text{J m}^3,\qquad \mu=gn=1.007\times10^{-30}\ \text{J}.
$$

| Quantity | Sodium | Rubidium (Example 1) |
|---|---|---|
| $\mu/k_B$ | 73.0 nK | 37 nK |
| $\mu/h$ | 1.52 kHz | 777 Hz |
| $c=\sqrt{gn/m}$ | 5.14 mm/s | 1.89 mm/s |
| $\xi=\hbar/\sqrt{2mgn}$ | 0.380 μm | 0.27 μm |
| $na_s^3$ | $2.08\times10^{-6}$ | $1.5\times10^{-5}$ |
| depletion $(8/3\sqrt\pi)\sqrt{na_s^3}$ | 0.22 % | 0.58 % |
| $T_c$ (ideal gas) | 1.51 μK | 398 nK |
| $\mu/k_BT_c$ | 0.048 | 0.09 |

**(b)** $k_BT_c=(2\pi\hbar^2/m)(n/2.612)^{2/3}$ gives $T_c=1.51\ \mu$K. Since $c=\sqrt{4\pi\hbar^2a_sn}/m$, at equal density $c_{\rm Na}/c_{\rm Rb}=\sqrt{a_{\rm Na}/a_{\rm Rb}}\,(m_{\rm Rb}/m_{\rm Na})=0.720\times3.78=2.72$: sodium's smaller scattering length lowers $c$ by the square root, but its mass is 3.8 times smaller, and $c$ scales as $1/m$ at fixed $a_s$ and $n$ (both the coupling $g\propto1/m$ and the inertia $m$ enter). Sodium is also more dilute in the sense of $na_s^3$, so its depletion is smaller.

**(c)** $t=50\ \mu\text{m}/5.14\ \text{mm/s}=9.7$ ms. (In a real trap the density, and hence $c$, falls towards the edge, so the pulse slows; in an elongated condensate the axial sound speed is also reduced by averaging over the radial profile.) Sound in a sodium condensate was first observed this way by Andrews et al., PRL 79, 553 (1997).

---

### Problem 2 ★ The Landau critical velocity of superfluid ⁴He

**(a)** Minimise $f(p)=E(p)/p$. Setting $f'(p)=0$ gives $pE'(p)=E(p)$:

$$
\frac{p(p-p_0)}{\mu_r}=\Delta_r+\frac{(p-p_0)^2}{2\mu_r}\ \Longrightarrow\ \frac{p^2-p_0^2}{2\mu_r}=\Delta_r\ \Longrightarrow\ p^*=\sqrt{p_0^2+2\mu_r\Delta_r}.
$$

At the minimum $E(p^*)/p^*=E'(p^*)=(p^*-p_0)/\mu_r$, the group velocity, as it must be (the tangent from the origin touches the curve). Numerically, $\mu_r=0.16\times4.0026\ \text{u}=1.063\times10^{-27}$ kg and $\Delta_r=1.187\times10^{-22}$ J, so

$$
p^*/\hbar=1.959\ \text{Å}^{-1},\qquad v_c=\frac{p^*-p_0}{\mu_r}=58.4\ \text{m/s}.
$$

The crude estimate $\Delta_r/p_0=59.3$ m/s is 1.5 % high, because the tangent touches slightly beyond the minimum.

**(b)** Phonons give $E/p=c=238$ m/s; rotons give 58 m/s. Rotons set the Landau limit. Negative ions drawn through pressurised helium accelerate until they reach a drift velocity close to this, where roton emission sets in (Allum, McClintock, Phillips and Bowley, 1977): the cleanest confirmation of the criterion.

**(c)** The Landau argument considers only creating *elementary* excitations of the uniform fluid. In channels and around obstacles the flow can instead nucleate quantised vortex rings or lines, macroscopic topological excitations with large momentum and modest energy, which the argument leaves out. Their critical velocity depends on the geometry; Feynman's estimate for a channel of width $d$ is $v_c\sim(\hbar/m_{\rm He}d)\ln(d/a)$, with $a\approx1$ Å the core size, which is 1.8 cm/s for $d=10\ \mu$m and decreases with $d$. Pre-existing ("remanent") vortices pinned to the walls lower it further.

---

### Problem 3 ★★ Energy and inertia of a dark soliton

Write $\beta=v/c$, $s=\sqrt{1-\beta^2}$, $z=s(x-vt)/\sqrt2\xi$ and $T=\tanh z$, and recall $\mu=gn_0=mc^2$ and $\hbar^2/2m\xi^2=gn_0$, so that $\hbar/\sqrt2\xi=mc$.

**(a)** With $\psi=\sqrt{n_0}(i\beta+sT)e^{-i\mu t/\hbar}$:

- $\lvert\psi\rvert^2=n_0(\beta^2+s^2T^2)=n_0(1-s^2\,\mathrm{sech}^2z)$;
- $i\hbar\partial_t\psi-\mu\psi=\sqrt{n_0}\,e^{-i\mu t/\hbar}\,i\hbar s\,\partial_tT=\sqrt{n_0}\,e^{-i\mu t/\hbar}\,\big(-i\hbar vs^2/\sqrt2\xi\big)\mathrm{sech}^2z=-i\sqrt{n_0}\,e^{-i\mu t/\hbar}\,mcv\,s^2\mathrm{sech}^2z$;
- $\partial_x^2T=(s/\sqrt2\xi)^2(-2T\,\mathrm{sech}^2z)$, so $-\frac{\hbar^2}{2m}\partial_x^2\psi=\sqrt{n_0}e^{-i\mu t/\hbar}\,gn_0\,s^3T\,\mathrm{sech}^2z$;
- $(g\lvert\psi\rvert^2-\mu)\psi=-\sqrt{n_0}e^{-i\mu t/\hbar}\,gn_0s^2\mathrm{sech}^2z\,(i\beta+sT)$.

The right-hand side of (1.11) minus $\mu\psi$ is therefore $\sqrt{n_0}e^{-i\mu t/\hbar}\,gn_0s^2\mathrm{sech}^2z\,(sT-i\beta-sT)=-i\sqrt{n_0}e^{-i\mu t/\hbar}\,gn_0\beta s^2\mathrm{sech}^2z$, which equals the left-hand side because $mcv=mc^2\beta=gn_0\beta$. $\square$

The minimum density, at $z=0$, is $n_0\beta^2=n_0v^2/c^2$. Far to the left $\psi\propto i\beta-s$, far to the right $i\beta+s$; the phase changes by $\pi-2\arcsin\beta=2\arccos(v/c)$, which is $\pi$ for the black soliton and goes to 0 as $v\to c$.

**(b)** $E_s$ is the grand-canonical energy $\int[\frac{\hbar^2}{2m}\lvert\psi'\rvert^2+\frac g2\lvert\psi\rvert^4-\mu\lvert\psi\rvert^2]dx$ minus its value for the uniform state, which is the given integrand because $\frac g2n^2-gn_0n+\frac g2n_0^2=\frac g2(n-n_0)^2$. Now $\lvert\psi'\rvert^2=n_0s^4\,\mathrm{sech}^4z/2\xi^2$, so the kinetic density is $\frac{\hbar^2}{2m}\frac{n_0s^4}{2\xi^2}\mathrm{sech}^4z=\tfrac12gn_0^2s^4\mathrm{sech}^4z$, and the interaction density is $\frac g2(n_0s^2\mathrm{sech}^2z)^2$, the same (a virial identity). With $\int\mathrm{sech}^4z\,dz=4/3$ and $dx=\sqrt2\xi\,dz/s$,

$$
E_s=gn_0^2s^4\cdot\frac{\sqrt2\xi}{s}\cdot\frac43=\frac43\,(gn_0\sqrt2\xi)\,n_0s^3=\frac43\hbar c\,n_0\Big(1-\frac{v^2}{c^2}\Big)^{3/2},
$$

using $gn_0\sqrt2\xi=mc^2\cdot\hbar/mc=\hbar c$. A direct numerical quadrature (units $\hbar=m=g=n_0=1$) gives $E_s=1.33333,\ 1.15745,\ 0.86603,\ 0.28800$ at $v/c=0,0.3,0.5,0.8$, equal to $\tfrac43(1-v^2)^{3/2}$ to $10^{-8}$.

**(c)** From $dE_s=v\,dP$,

$$
m_s=\frac{dP}{dv}=\frac1v\frac{dE_s}{dv}=-\frac{4\hbar n_0}{c}\Big(1-\frac{v^2}{c^2}\Big)^{1/2}\ \xrightarrow{v\to0}\ -\frac{4\hbar n_0}{c}=-4\sqrt2\,mn_0\xi=-5.66\,mn_0\xi .
$$

The number of atoms missing from a black soliton is $N_d=\int n_0\,\mathrm{sech}^2(x/\sqrt2\xi)dx=2\sqrt2n_0\xi$, so $m_s=-2mN_d$: the soliton moves like a hole with twice the mass of the atoms it lacks, and with negative sign.

Friction removes energy. Because $E_s$ *decreases* as $\lvert v\rvert$ increases, losing energy makes the soliton faster and shallower; it accelerates to $c$ and dissolves into sound. In a harmonic trap the soliton's energy is largest where the background density is largest, at the centre, so the centre is a maximum of its effective potential; for a negative mass a maximum is a stable point, and the soliton oscillates about the centre (at $\omega_{\rm trap}/\sqrt2$ in a one-dimensional Thomas–Fermi condensate; Busch and Anglin, PRL 84, 2298, 2000) instead of rolling away.

---

### Problem 4 ★★ The BCS critical temperature and the universal ratio

**(a)** At $T=T_c$, $\Delta=0$ and $E=\xi$, so (3.12) reads $1/\lambda=\int_0^{\hbar\omega_D}\frac{d\xi}{\xi}\tanh\frac{\xi}{2k_BT_c}$. With $x=\xi/2k_BT_c$ the measure $d\xi/\xi=dx/x$ is unchanged and the upper limit is $A=\hbar\omega_D/2k_BT_c\gg1$:

$$
\frac1\lambda=\int_0^A\frac{\tanh x}{x}dx\simeq\ln\frac{4e^{\gamma_E}A}{\pi}=\ln\frac{2e^{\gamma_E}\hbar\omega_D}{\pi k_BT_c}
\ \Longrightarrow\ k_BT_c=\frac{2e^{\gamma_E}}{\pi}\hbar\omega_De^{-1/\lambda}=1.1339\,\hbar\omega_De^{-1/\lambda}.
$$

(The asymptotic form follows by integrating by parts, $\int_0^A\frac{\tanh x}{x}dx=\tanh A\ln A-\int_0^A\ln x\,\mathrm{sech}^2x\,dx$, and $\int_0^\infty\ln x\,\mathrm{sech}^2x\,dx=\ln(\pi/4)-\gamma_E$.) Dividing (3.10), $\Delta_0=2\hbar\omega_De^{-1/\lambda}$, by this:

$$
\frac{2\Delta_0}{k_BT_c}=\frac{4}{2e^{\gamma_E}/\pi}=\frac{2\pi}{e^{\gamma_E}}=3.5278 .
$$

**(b)** For $A=200$, `scipy.integrate.quad` gives $\int_0^{200}\tanh x/x\,dx=6.117098$, and $\ln(4e^{\gamma_E}\cdot200/\pi)=6.117098$; the neglected terms are of order $e^{-2A}$.

**(c)** Lead: $2\times1.36\ \text{meV}/(k_B\times7.19\ \text{K})=4.39$. Niobium: $2\times1.55/(k_B\times9.25)=3.89$. Both exceed 3.53. BCS assumes a weak, instantaneous attraction ($k_BT_c\ll\hbar\omega_D$); in lead the important phonons have energies only a few times $k_BT_c$, the electron–phonon coupling is strong (Eliashberg $\lambda_{\rm ep}\approx1.5$), and retardation and quasiparticle damping raise the ratio. Eliashberg theory, which keeps the full phonon spectrum, reproduces 4.4; the departure from 3.53 is a measure of coupling strength, not a failure of the phonon mechanism. Aluminium (Example 2) is close to the weak-coupling limit.

---

### Problem 5 ★ Niobium Josephson junctions and a SQUID magnetometer

**(a)** $I_cR_n=\pi\Delta_0/2e=\pi\times1.55\ \text{mV}/2=2.43$ mV; with $R_n=10\ \Omega$, $I_c=0.243$ mA. (Real Nb/AlO$_x$/Nb junctions reach about 1.8–1.9 mV at 4.2 K, because $\Delta$ is smaller at the interface and at finite temperature.)

**(b)** $K_J=2e/h=483\,597.8$ GHz/V, so $V_n=nf/K_J$: $V_1=144.7\ \mu$V, $V_2=289.5\ \mu$V, $V_3=434.2\ \mu$V at 70 GHz. The first step at 1 mV needs $f=K_J\times1\ \text{mV}=483.6$ GHz. (Note that $2\Delta_0/h=750$ GHz for niobium: above this, photons break pairs, which limits the useful frequency range of niobium junctions.)

**(c)** One period corresponds to one flux quantum through the loop: $\Delta B=\Phi_0/A=2.068\times10^{-15}\ \text{Wb}/10^{-6}\ \text{m}^2=2.07$ nT. A flux noise of $10^{-6}\Phi_0/\sqrt{\text{Hz}}$ is a field noise of $2.07\times10^{-15}\ \text{T}/\sqrt{\text{Hz}}=2.1$ fT/$\sqrt{\text{Hz}}$. A magnetotelluric signal of 0.1–1 nT is 50–500 flux quanta and the Earth's field ($\approx50\ \mu$T) is $2.4\times10^4$ quanta, so the SQUID is run in a flux-locked loop (feedback holds the flux at a fixed working point, and the feedback current is the output) and usually as a gradiometer; its period gives it an essentially unlimited dynamic range in that mode, while its noise floor is six orders of magnitude below the geophysical signal.

---

### Problem 6 ★★ Niobium is type II, aluminium is type I

**(a)** $\xi_{\rm GL}(0)=\sqrt{\Phi_0/2\pi B_{c2}}=\sqrt{2.068\times10^{-15}/(2\pi\times0.40)}=28.7$ nm, so $\kappa=39/28.7=1.36>1/\sqrt2$: niobium is type II (barely; pure niobium is one of very few elemental type-II superconductors). For aluminium $\kappa\approx\lambda_L/\xi_0=16\ \text{nm}/1.6\ \mu\text{m}=0.010\ll1/\sqrt2$: strongly type I.

**(b)** $B_c=B_{c2}/\sqrt2\kappa=0.40/(1.414\times1.36)=0.208$ T, against the measured 0.20 T. The 4 % agreement is better than one should expect: GL theory is strictly valid only near $T_c$, and the values used here are extrapolated to $T=0$.

**(c)** A triangular lattice with one quantum per cell has cell area $(\sqrt3/2)a_v^2=\Phi_0/B$, so $a_v=\sqrt{2\Phi_0/\sqrt3B}=109$ nm at 0.2 T, about four coherence lengths.

**(d)** $\xi_{\rm GL}=\sqrt{\Phi_0/2\pi\times14\ \text{T}}=4.8$ nm. Such a short coherence length is impossible in a clean metal with $\xi_0=\hbar v_F/\pi\Delta_0$ of tens of nanometres or more; it arises in the dirty limit, $\xi\approx\sqrt{\xi_0\ell}$, where the electron mean free path $\ell$ is of order a nanometre. Disorder (and, in NbTi, nanoscale $\alpha$-Ti precipitates) also pins vortices, which is what allows a large current to flow in the mixed state without the vortices moving and dissipating energy.

---

### Problem 7 ★★ Bloch's $T^{3/2}$ law in iron

**(a)** Magnons are bosons with zero chemical potential (their number is not conserved). With $\beta=1/k_BT$,

$$
n_{\rm mag}=\int\frac{d^3k}{(2\pi)^3}\frac{1}{e^{\beta Dk^2}-1}=\frac{1}{2\pi^2}\int_0^\infty\frac{k^2dk}{e^{\beta Dk^2}-1}.
$$

Substitute $y=\beta Dk^2$: $k^2dk=\tfrac12(\beta D)^{-3/2}y^{1/2}dy$, and $\int_0^\infty y^{1/2}(e^y-1)^{-1}dy=\Gamma(\tfrac32)\zeta(\tfrac32)=\tfrac{\sqrt\pi}{2}\zeta(\tfrac32)$. Hence

$$
n_{\rm mag}=\frac{\sqrt\pi}{8\pi^2}\zeta(\tfrac32)\Big(\frac{k_BT}{D}\Big)^{3/2}=\zeta(\tfrac32)\Big(\frac{k_BT}{4\pi D}\Big)^{3/2}.
$$

The upper limit is extended to infinity because $e^{-\beta Dk^2}$ is negligible at the zone boundary at low $T$.

**(b)** $D=280\ \text{meV Å}^2=4.49\times10^{-41}$ J m². $\Delta M/M_0=2n_{\rm mag}/(2.2\,n_{\rm Fe})$:

| $T$ | $n_{\rm mag}$ ($\text{m}^{-3}$) | $\Delta M/M_0$ |
|---|---|---|
| 77 K | $2.1\times10^{26}$ | 0.23 % |
| 300 K | $1.65\times10^{27}$ | 1.76 % |
| 600 K | $4.65\times10^{27}$ | 4.98 % |

**(c)** The measured room-temperature ratio of about 0.98 corresponds to a reduction of about 2 %, in good agreement with 1.8 %. At 300 K, $k_T=\sqrt{k_BT/D}=0.30\ \text{Å}^{-1}$, a small fraction of the zone ($\approx2\ \text{Å}^{-1}$), so the thermally excited magnons are in the quadratic part of the spectrum and the calculation is consistent. At higher temperature the $k^4$ term of the dispersion, magnon–magnon interactions and the softening of $D$ itself add corrections (Dyson's $T^{5/2}$ term and beyond); the law fails well before the Curie point (1043 K), and in iron it is reliable up to roughly a third of $T_C$. Iron is an itinerant ferromagnet, and Stoner (single-particle) excitations add further corrections at high temperature.

---

### Problem 8 ★★ Solving the transverse-field Ising chain

**(a)** Collect the terms of (6.2) with momenta $k$ and $-k$ ($0<k<\pi$). Since $\sin(-k)=-\sin k$ and $c_{-k}^\dagger c_k^\dagger=-c_k^\dagger c_{-k}^\dagger$, the two anomalous terms are equal, and

$$
H_k=2(h-J\cos k)\big(c_k^\dagger c_k+c_{-k}^\dagger c_{-k}\big)-2iJ\sin k\big(c_k^\dagger c_{-k}^\dagger+c_kc_{-k}\big).
$$

$H_k$ conserves the parity of the pair occupation. The singly occupied states $c_{\pm k}^\dagger\lvert0\rangle$ have energy $a_k\equiv2(h-J\cos k)$. In the even subspace $\{\lvert0\rangle,\lvert k,-k\rangle=c_k^\dagger c_{-k}^\dagger\lvert0\rangle\}$, using $c_kc_{-k}c_k^\dagger c_{-k}^\dagger\lvert0\rangle=-\lvert0\rangle$,

$$
H_k=\begin{pmatrix}0&2iJ\sin k\\-2iJ\sin k&2a_k\end{pmatrix},\qquad E_\pm=a_k\pm\sqrt{a_k^2+4J^2\sin^2k}=a_k\pm2\sqrt{J^2+h^2-2Jh\cos k}=a_k\pm\varepsilon_k .
$$

The four levels are $a_k-\varepsilon_k$ (ground), $a_k$ (twice) and $a_k+\varepsilon_k$, which is $a_k+\varepsilon_k(\gamma_k^\dagger\gamma_k+\gamma_{-k}^\dagger\gamma_{-k}-1)$: two independent fermion modes of energy $\varepsilon_k$. Summing $a_k$ over the pairs gives $\sum_{\rm all\ k}(h-J\cos k)=hL$, which cancels the constant $-hL$ in (6.2), and $-\varepsilon_k$ per pair is $-\tfrac12\varepsilon_k$ per momentum. This is (6.3). (The modes $k=0,\pi$ are unpaired and are handled in §6, *Boundary conditions*.)

**(b)** In the ground state every $\gamma_k$ is empty, so $E_0=-\tfrac12\sum_k\varepsilon_k\to-\frac{L}{2\pi}\int_0^{2\pi}\tfrac12\varepsilon_kdk$, and $e_0=-\frac1{2\pi}\int_0^{2\pi}\sqrt{J^2+h^2-2Jh\cos k}\,dk$. The integrand is symmetric under $J\leftrightarrow h$, as duality requires. At $h=J$, $\sqrt{2J^2(1-\cos k)}=2J\sin(k/2)$ on $[0,2\pi]$, and $\int_0^{2\pi}2J\sin(k/2)dk=8J$, so $e_0=-8J/2\pi=-4J/\pi=-1.27324J$.

**(c)** Numerically $e_0(h=0.5J)=-1.06354J$ and $e_0(h=2J)=-2.12709J$. By the symmetry, $e_0(J,h=2J)=e_0(J'=2J,h'=J)=2\,e_0(J,h=0.5J)=-2.12709J$, as found.

**(d)** At $h=J$, $\varepsilon_k=4J\lvert\sin(k/2)\rvert\simeq2J\lvert k\rvert$. With $k=qa$ for physical wavenumber $q$, $\hbar\omega=2Ja\,q$, so the velocity is $v=2Ja/\hbar$. In the ordered and disordered phases the dispersion is instead $\varepsilon\simeq\sqrt{\Delta^2+(\hbar vq)^2}$ with the gap (6.4): a relativistic particle of mass $\Delta/v^2$.

---

### Problem 9 ★★★ Computational: level statistics and the onset of many-body localisation

**(a)** In the $S^z$ basis a state is a bit string with $L/2=6$ up spins ($\binom{12}{6}=924$ states). The diagonal part is $\sum_i(JS^z_iS^z_{i+1}+h_iS^z_i)$; the flip-flop term $\tfrac J2(S_i^+S_{i+1}^-+{\rm h.c.})$ connects strings differing by an exchange of antiparallel neighbours, with amplitude $J/2$. A minimal implementation:

```python
import numpy as np
def heis_sz0(L, hfield, J=1.0):
    states = np.array([s for s in range(2**L) if bin(s).count("1") == L // 2])
    idx = {s: i for i, s in enumerate(states)}
    H = np.zeros((len(states), len(states)))
    for a, s in enumerate(states):
        sz = np.array([(s >> i) & 1 for i in range(L)]) - 0.5
        H[a, a] += hfield @ sz
        for i in range(L):                       # periodic boundary
            j = (i + 1) % L
            H[a, a] += J * sz[i] * sz[j]
            if sz[i] != sz[j]:
                H[idx[s ^ ((1 << i) | (1 << j))], a] += 0.5 * J
    return H

rng = np.random.default_rng(9)
def mean_r(W, nreal=40, L=12):
    out = []
    for _ in range(nreal):
        E = np.linalg.eigvalsh(heis_sz0(L, rng.uniform(-W, W, L)))
        E = E[len(E) // 3: 2 * len(E) // 3]
        s = np.diff(E)
        out.append((np.minimum(s[1:], s[:-1]) / np.maximum(s[1:], s[:-1])).mean())
    return np.mean(out), np.std(out) / np.sqrt(nreal)
```

The full sweep takes about 10 s.

**(b)** Results (seed 9, 40 realisations each, standard errors in brackets):

| $W/J$ | 0.5 | 1 | 2 | 3 | 4 | 6 | 8 |
|---|---|---|---|---|---|---|---|
| $\langle r\rangle$ | 0.531(3) | 0.531(3) | 0.500(6) | 0.439(5) | 0.409(5) | 0.392(3) | 0.397(3) |

**(c)** $\langle r\rangle$ falls from the GOE value 0.531 to the Poisson value 0.386, passing the midpoint (0.459) near $W\approx2.7J$ and approaching Poisson by $W\approx4$–$6J$, consistent with the $W_c\approx3.5J$ quoted for these sizes in §8.2. Different $S^z_{\rm tot}$ sectors are independent blocks: their levels do not repel, so mixing them superimposes uncorrelated spectra and makes even a chaotic system look Poissonian. The same applies to any other symmetry, which is why one must work in a single sector. At $W=0$ the periodic Heisenberg chain is integrable by Bethe ansatz and has extra symmetries (translation, reflection, SU(2)), so its levels are Poisson-like; a small $W$ breaks both integrability and symmetry and drives the system to GOE. Away from the band edges at $W\to0$ one would therefore see Poisson statistics for the wrong reason.

**(d)** At fixed $L$ any crossover is smooth. Šuntajs et al. (2020) found that the disorder at which $\langle r\rangle$ crosses a fixed value increases roughly linearly with $L$ over the accessible range, which is equally consistent with a transition at a large but finite $W_c$ and with no transition at all (localisation always destroyed for large enough $L$). Avalanche arguments predict that rare weakly disordered regions, absent from small samples, thermalise their surroundings. Twelve spins cannot distinguish these possibilities; the scaling with $L$, not the curve at one $L$, is the question.

---

### Problem 10 ★★ Mean-field theory of the Bose–Hubbard model

**(a)** For $\phi=0$ the site Hamiltonian is diagonal with $E_n=\tfrac U2n(n-1)-\mu n$, and the state with $n$ atoms is the ground state for $U(n-1)<\mu<Un$. The perturbation $V=-zJ(\phi^*b+\phi b^\dagger)$ connects $\lvert n\rangle$ to $\lvert n\pm1\rangle$, with $\lvert\langle n+1\rvert b^\dagger\lvert n\rangle\rvert^2=n+1$ and $\lvert\langle n-1\rvert b\lvert n\rangle\rvert^2=n$. The excitation energies are $E_{n+1}-E_n=Un-\mu$ and $E_{n-1}-E_n=\mu-U(n-1)$, both positive inside the lobe. To second order,

$$
E(\phi)=E_n+zJ\lvert\phi\rvert^2-(zJ)^2\lvert\phi\rvert^2\Big[\frac{n+1}{Un-\mu}+\frac{n}{\mu-U(n-1)}\Big]+O(\lvert\phi\rvert^4).
$$

This is a Landau expansion in $\phi$. The Mott state ($\phi=0$) is stable while the coefficient of $\lvert\phi\rvert^2$ is positive, and becomes unstable to a superfluid ($\phi\ne0$) when it changes sign, at

$$
\frac{1}{zJ}=\frac{n+1}{Un-\mu}+\frac{n}{\mu-U(n-1)}. \qquad\square
$$

**(b)** For $n=1$ and $x=\mu/U\in(0,1)$, $U/zJ=\frac{2}{1-x}+\frac1x=\frac{1+x}{x(1-x)}$, i.e. the boundary is $zJ/U=x(1-x)/(1+x)$. The tip of the lobe is the largest $zJ/U$ on the boundary: $\frac{d}{dx}\frac{x-x^2}{1+x}=0$ gives $x^2+2x-1=0$, $x=\sqrt2-1=0.4142$, where $zJ/U=3-2\sqrt2=0.1716$, so $(U/zJ)_c=3+2\sqrt2=5.828$.

**(c)** For $z=6$: $(U/J)_c^{\rm MF}=35.0$, against the quantum Monte Carlo value 29.34 ($U/zJ=4.89$). Mean-field theory overestimates the critical interaction by 19 %, because it neglects the quantum fluctuations (virtual particle–hole pairs on neighbouring sites) that destroy coherence. At $s=13$, $U/J=34.5$: mean-field theory places Greiner et al.'s lattice just on the superfluid side, while QMC places it well inside the Mott phase, consistent with the experiment; the QMC transition is at $s=12.4$. Mean-field theory is exact in infinite dimensions and improves as $z$ grows. In one dimension ($z=2$) it predicts $(U/J)_c=11.7$, whereas DMRG gives about 3.4 (a Kosterlitz–Thouless transition), so it is far worse there.

---

### Problem 11 ★ Coherent backscattering in seismology and weak localisation in metals

**(a)** Write the coda field at receiver $\mathbf r$ from a source at $\mathbf 0$ as a sum over scattering paths, $u=\sum_PA_P$. The mean intensity $\langle\lvert u\rvert^2\rangle=\sum_P\lvert A_P\rvert^2+\sum_{P\neq P'}\langle A_PA_{P'}^*\rangle$; for random media the cross terms average to zero except between a path and its time reverse $P^{\rm rev}$, which visits the same scatterers in the opposite order. By reciprocity $A_{P^{\rm rev}}=A_P$ exactly when source and receiver coincide, so the pair contributes $\lvert A_P+A_{P^{\rm rev}}\rvert^2=4\lvert A_P\rvert^2$ instead of $2\lvert A_P\rvert^2$: an enhancement factor of 2. When the receiver is displaced by $\mathbf r$, the two paths acquire a relative phase $\mathbf k_{\rm in}\cdot\mathbf r+\mathbf k_{\rm out}\cdot\mathbf r$ from their first and last legs, with directions distributed isotropically in a diffuse field. Averaging the phase factor over the two independent directions gives the product of two averages of $e^{i\mathbf k\cdot\mathbf r}$ over the circle, each equal to $J_0(kr)$, so the interference term is $J_0(kr)^2$ times the incoherent intensity: $I(r)/I_{\rm inc}=1+J_0(kr)^2$.

**(b)** $J_0(kr)^2=\tfrac12$ at $kr=1.126$, so the full width at half maximum of the excess is $2\times1.126/2\pi=0.359\lambda$. The first zero of $J_0$ is at $kr=2.405$, a radius of $0.383\lambda$. For $c=1.0$ km/s and $f=20$ Hz, $\lambda=50$ m: FWHM 17.9 m, first zero 19.1 m. The enhancement exists only in the *ensemble-averaged* intensity; any single seismogram is a speckle pattern with order-one fluctuations. Averaging requires many records with source and receivers fixed to a small fraction of the spot size (metres) and a source whose wavefield is reproducible, so that the averaging over shots, time windows and frequency bands reduces speckle without washing out the spot.

**(c)** $\delta\sigma=-(e^2/\pi^2\hbar)\ln(L_\phi/\ell)=-2.466\times10^{-5}\ \text{S}\times\ln100=-1.14\times10^{-4}$ S, which is 1.1 % of 0.01 S. The field scale is $B_\phi=\hbar/4eL_\phi^2=0.16$ mT; fitting the magnetoresistance to the theory of Hikami, Larkin and Nagaoka is the standard way of measuring $L_\phi$ and its temperature dependence.

**(d)** Both effects rest on reciprocity: the Green's function from A to B equals that from B to A, path by path. In ambient-noise interferometry, for a diffuse field the cross-correlation of the records at A and B averages to a sum over pairs of paths from each noise source that share all their scattering except the final leg; the shared parts cancel in phase, and what survives is the time-symmetric Green's function between A and B. Coherent backscattering is the special case $A=B$, where a path and its reverse interfere constructively. In both cases equipartition (an isotropic, diffuse field) is what makes the average converge to something deterministic.

---

### Problem 12 ★★★ Computational: DMRG for the Heisenberg chain

**(a)** With the convention of `tfim_mpo` (the left boundary takes the last row, the right boundary the first column, and a term $O_iO'_{i+1}$ arises from $W_i[\text{last},a]\,W_{i+1}[a,0]$),

$$
W=\begin{pmatrix}
I&0&0&0&0\\
S^+&0&0&0&0\\
S^-&0&0&0&0\\
S^z&0&0&0&0\\
0&\tfrac12S^-&\tfrac12S^+&S^z&I
\end{pmatrix}.
$$

Three channels are needed for the three two-site products, plus the two identity "carry" states: bond dimension 5.

```python
Sp = np.array([[0., 1.], [0., 0.]]); Sm = Sp.T; Sz = np.diag([0.5, -0.5])
def heis_mpo(L, h=None):
    W = np.zeros((5, 5, 2, 2))
    W[0, 0] = I2; W[1, 0] = Sp; W[2, 0] = Sm; W[3, 0] = Sz
    W[4, 1] = 0.5 * Sm; W[4, 2] = 0.5 * Sp; W[4, 3] = Sz; W[4, 4] = I2
    Ws = [W.copy() for _ in range(L)]
    Ws[0] = W[4:5]; Ws[-1] = W[:, 0:1]
    return Ws
```

Replace the call `tfim_mpo(L, h)` in `dmrg` by `heis_mpo(L)`. Nothing else in the code depends on the model.

**(b)** For $L=12$, sparse exact diagonalisation gives $E_0=-5.1420906328$ and DMRG ($\chi=64$, four sweeps) agrees to $4\times10^{-15}$.

**(c)** At $\chi=64$, four sweeps:

| $L$ | $E_0(L)$ | $E_0/(L-1)$ |
|---|---|---|
| 20 | −8.682473 | −0.456972 |
| 40 | −17.541473 | −0.449781 |
| 60 | −26.403015 | −0.447509 |
| 80 | −35.265237 | −0.446395 |
| 100 | −44.127739 | −0.445735 |

A least-squares fit of $E_0=e_\infty L+b+c/L$ to $L=40$–100 gives $e_\infty=-0.443146$, $b=0.188$, $c=-0.16$. The Bethe-ansatz value is $\tfrac14-\ln2=-0.443147$, a difference of $1.6\times10^{-6}$. The simple difference $(E_{100}-E_{60})/40=-0.443118$ is less accurate because it ignores the $1/L$ term. The energy per bond converges slowly ($E_0/(L-1)$ is still 0.6 % off at $L=100$) because of the boundary energy $b$; a fit, or differences, removes it. Convergence in $\chi$ at $L=100$: $E_0=-44.125820$ ($\chi=16$), $-44.127675$ (32), $-44.127739$ (64), $-44.127740$ (96). The change from 64 to 96 is $6\times10^{-7}$, so the truncation error in $e_\infty$ is of order $10^{-8}$ per site, well below the fitting uncertainty. Compare the transverse-field Ising chain, which reached machine precision at $\chi=40$: the Heisenberg chain has $c=1$ and so twice the entanglement at a given $L$ (7.4), and it needs larger $\chi$. The run takes about 2–3 minutes.

**(d)** Fitting $S_\ell$ for $10<\ell<90$ against $\tfrac16\ln[(2L/\pi)\sin(\pi\ell/L)]$ gives $c=1.03$ from bonds with even $\ell$, $c=0.75$ from odd $\ell$, and $c=0.89$ from the average of neighbouring bonds. The open boundaries induce an alternating bond strength (strong and weak bonds, a "dimerisation" that decays into the bulk as a power of distance), so the entanglement oscillates between even and odd cuts. These oscillations, together with logarithmic corrections from a marginally irrelevant operator present in the Heisenberg chain, make the central charge converge slowly. The even- and odd-bond estimates bracket $c=1$, and fits that include the oscillating term (Laflorencie et al., PRL 96, 100603, 2006) recover it more precisely.

---

### Problem 13 ★★★ Computational: localisation in a correlated layered medium

**(a)** The medium is $\eta(x)=\sum_j\eta_j\,\Pi(x-jd)$, with $\Pi$ the indicator of one layer and $\langle\eta_j\eta_{j+m}\rangle=\sigma^2\rho^{\lvert m\rvert}$ (the stationary AR(1) autocovariance). Its power spectrum per unit length is

$$
S_\eta(q)=\frac1d\lvert\hat\Pi(q)\rvert^2\sum_{m=-\infty}^{\infty}\sigma^2\rho^{\lvert m\rvert}e^{iqmd},\qquad \hat\Pi(q)=d\,\mathrm{sinc}\frac{qd}{2},
$$

and the geometric sum is $\sum_m\rho^{\lvert m\rvert}e^{iqmd}=\frac{1-\rho^2}{1-2\rho\cos qd+\rho^2}$, giving the stated result. For $\rho=0$ it reduces to the independent-layer spectrum of script 04.

**(b)** Modify `layered_lyapunov` so that each step draws `eta = rho*eta + sqrt(1-rho**2)*sigma*rng.standard_normal(samples)` (starting from `eta = sigma*rng.standard_normal(samples)`, the stationary distribution) and uses `kap = k0*np.sqrt(1 + eta)`; keep the burn-in of 10 000 layers, 80 000 measured layers and 2000 realisations. With seed 13 (2–3 s per frequency):

| $f$ (Hz) | $k_0a$ | $\gamma$ (1/m) | theory (9.7) | ratio | $\xi_{\rm loc}$ (km) | apparent $Q=k_0/2\gamma$ |
|---|---|---|---|---|---|---|
| 10 | 0.105 | $5.42\times10^{-6}$ | $5.27\times10^{-6}$ | 1.03 | 184 | 1930 |
| 30 | 0.314 | $3.59\times10^{-5}$ | $3.55\times10^{-5}$ | 1.01 | 27.8 | 874 |
| 60 | 0.628 | $7.71\times10^{-5}$ | $7.68\times10^{-5}$ | 1.005 | 13.0 | 814 |
| 100 | 1.047 | $1.029\times10^{-4}$ | $1.021\times10^{-4}$ | 1.007 | 9.72 | 1018 |
| 200 | 2.094 | $1.208\times10^{-4}$ | $1.186\times10^{-4}$ | 1.02 | 8.28 | 1733 |
| 400 | 4.189 | $1.279\times10^{-4}$ | $1.236\times10^{-4}$ | 1.035 | 7.82 | 3275 |

Agreement is within 3.5 %; the statistical error is 0.7–3 % and the residual excess at high frequency is the next order in $\sigma^2$.

**(c)** As $q\to0$, $\frac{1-\rho^2}{(1-\rho)^2}=\frac{1+\rho}{1-\rho}=10.03$ for $\rho=e^{-0.2}$, and $\approx2a/d=10$ when $a\gg d$: at long wavelengths the wave sees blocks of correlated layers of effective thickness $2a$ instead of $d$, and the backscattering strength scales with the block thickness. The theory column above shows the enhancement over independent layers falling from 9.6 at 10 Hz to 0.18 at 400 Hz.

For $k_0d\ll1$ but $k_0a\gg1$, expand $1-2\rho\cos qd+\rho^2\simeq(1-\rho)^2+\rho q^2d^2$ with $1-\rho\simeq d/a$: $S_\eta(q)\to2\sigma^2a/(1+q^2a^2)$, the continuum exponential spectrum, and for $qa\gg1$, $S_\eta\to2\sigma^2/aq^2$. Then $\gamma=k_0^2S_\eta(2k_0)/8\to\sigma^2/16a=1.25\times10^{-4}$ /m, independent of frequency, as the table shows by 400 Hz.

Amplitude decays as $e^{-\gamma x}=e^{-\omega x/2cQ}$, so $Q^{-1}=2\gamma/k_0$. A frequency-independent $\gamma$ means $Q\propto f$, while at low frequency $\gamma\propto f^2$ gives $Q\propto1/f$: the stratigraphic filter has a minimum $Q$ (here about 800) near $k_0a\approx0.5$. Within a narrow band it is indistinguishable from intrinsic attenuation, and it is often of the same order as intrinsic $Q$ in sediments. It can be separated because (i) its frequency dependence differs from the nearly constant intrinsic $Q$ of most rocks, (ii) the energy it removes is not lost but reappears as multiples in the coda, and (iii) it can be predicted from well logs through (9.7). Attributing it to intrinsic $Q$ biases estimates of fluid content and permeability from attenuation.

---

### Problem 14 ★★ Criticise: a claim of room-temperature superconductivity

*Referee report (model answer).*

**Summary of the claim.** The authors report superconductivity near 380 K at ambient pressure on the basis of a resistance drop, partial levitation and zero-field-cooled diamagnetism in one sample.

**Assessment against the signatures of §3.3.**

1. *Zero resistance.* A factor-of-ten drop to an instrument floor is not zero resistance. Without the floor (in Ω and as a resistivity) and current–voltage curves, a drop of this size is consistent with a structural or metal–insulator transition in a minority phase, a percolating conducting impurity, or a contact effect. The LK-99 resistance drop near 104 °C was traced to a structural transition of Cu₂S, an impurity plausible in any copper-substituted compound. The authors should show the critical current, the suppression of the transition by a magnetic field, and $R(T)$ on several samples with phase analysis by diffraction.
2. *Levitation.* A flake tilted with one edge on the magnet is what a ferromagnetic or strongly diamagnetic fragment does; a superconductor shows flux pinning and stable levitation or suspension in any orientation. The video is not evidence.
3. *Diamagnetism.* Zero-field-cooled diamagnetism shows only flux *exclusion*, which a perfect conductor or a diamagnetic impurity can also produce. The Meissner effect requires *expulsion* on field cooling. The authors must report field-cooled and zero-field-cooled $M(T)$, the shielding fraction in SI volume susceptibility (a bulk superconductor gives $\chi=-1$), and $M(H)$ loops; susceptibility of $-10^{-5}$ is ordinary diamagnetism.
4. *Thermodynamics and spectroscopy.* No specific-heat anomaly, tunnelling gap or optical gap is reported. At least one is needed to show a bulk transition.

**Reproducibility.** One sample from one group, with no raw data deposited, is insufficient. The retractions of 2020–23 (§11) show how far processing choices can carry a result. Raw data and samples should be shared.

**Mechanism.** Equation (3.13) gives $T_c=1.13\,\hbar\omega_D\,e^{-1/\lambda}/k_B$. Even with a large effective $\lambda=1$, $T_c=380$ K needs $\hbar\omega_D/k_B\approx900$ K. Phonons this stiff occur in hydrogen-rich solids under megabar pressure, not in a heavy-element oxide at ambient pressure, whose Debye temperatures are a few hundred kelvin. Strong coupling (Eliashberg theory) does not rescue it: at large $\lambda$, $T_c$ grows only as $\sqrt\lambda$ times the phonon energy (Allen and Dynes, 1975), and couplings large enough to matter tend to make the lattice unstable. Invoking BCS theory therefore makes the claim *less* plausible.

**Recommendation.** Reject in present form. The claim could be reconsidered with field-cooled Meissner data on phase-pure samples, zero resistance with critical-current and field dependence, a thermodynamic signature, and independent replication.
