# Module 28 solutions

All numbers were computed with the repository's Python environment (numpy, scipy, sympy). Equation numbers refer to the [README](README.md).

## Problem 1

**(a)** For a static observer $u^\mu=(f^{-1/2},0,0,0)$, so $u^\mu u_\mu=f\,(u^t)^2=1$. Its 4-acceleration $a^\mu=u^\nu\nabla_\nu u^\mu$ has only a radial part, $a^r=\Gamma^r_{tt}(u^t)^2$. From (1.2) with $g_{tt}=f$, $g_{rr}=-1/f$: $\Gamma^r_{tt}=-\tfrac12g^{rr}\partial_rg_{tt}=\tfrac12ff'$. So $a^r=\tfrac12ff'\cdot f^{-1}=\tfrac12f'=GM/r^2$. The proper magnitude is $\sqrt{-g_{rr}}\,\lvert a^r\rvert=f^{-1/2}GM/r^2$:

$$
a(r)=\frac{GM}{r^2\sqrt{f(r)}} .
$$

It diverges at the horizon, while $\sqrt f\,a\to GM/r_s^2=1/4GM=\kappa$: the surface gravity is the redshifted acceleration, as stated under (1.7).

**(b)** $T_U=a/2\pi=GM/(2\pi r^2\sqrt f)$ and $T_{\rm loc}=1/(8\pi GM\sqrt f)$. Then

$$
\frac{T_U}{T_{\rm loc}}=\frac{GM\cdot8\pi GM}{2\pi r^2}=\frac{4G^2M^2}{r^2}=\Big(\frac{r_s}{r}\Big)^2 ,
$$

which tends to 1 at the horizon. Near the horizon the Hartle–Hawking state looks like the Minkowski vacuum seen by Rindler observers, as (1.7) says.

**(c)** For $M_\odot$: $r_s=2.954$ km and $T_H=6.17\times10^{-8}$ K.

| $r/r_s$ | $\sqrt f$ | $a$ (m s$^{-2}$) | $T_{\rm loc}$ (K) | $T_U$ (K) | $T_U/T_{\rm loc}$ |
|---|---|---|---|---|---|
| 1.01 | 0.0995 | $1.50\times10^{14}$ | $6.20\times10^{-7}$ | $6.08\times10^{-7}$ | 0.980 |
| 3 | 0.816 | $2.07\times10^{12}$ | $7.56\times10^{-8}$ | $8.39\times10^{-9}$ | 0.111 |

**(d)** Far from the hole the observer is nearly inertial, $a\to0$, but still receives the Hawking flux produced near the horizon, redshifted only by $\sqrt f\to1$. The Unruh formula describes the vacuum fluctuations seen by an accelerated observer in a locally Minkowski vacuum; it applies only within a distance $\ll r_s$ of the horizon, where curvature is negligible on the scale of $1/a$. Far away the temperature is set by the global state, not by the local acceleration.

## Problem 2

Using $r_s=2GM/c^2$, $T_H=\hbar c^3/8\pi GMk_B$, $S_{BH}=4\pi GM^2/\hbar c$ and $\tau=5120\pi G^2M^3/\hbar c^4$:

| | $M=10^{12}$ kg | $M=5.972\times10^{24}$ kg (Earth) |
|---|---|---|
| $r_s$ | $1.49\times10^{-15}$ m (a proton radius) | 8.87 mm |
| $T_H$ | $1.23\times10^{11}$ K $=10.6$ MeV | 0.0205 K |
| $S_{BH}$ | $2.65\times10^{40}$ | $9.46\times10^{65}$ |
| $\tau$ (photons only) | $8.4\times10^{19}$ s $=2.7\times10^{12}$ yr | $5.7\times10^{50}$ yr |

**(a)** On photons alone a $10^{12}$ kg hole would last 190 times the age of the universe. At 10.6 MeV, however, it also emits neutrinos, electrons and positrons, and gravitons, so the true lifetime is much shorter. This is why the mass that evaporates today, $\approx5\times10^{11}$ kg (Carr et al. 2010), is close to it.

**(b)** The Earth-mass hole is colder than the CMB, so it grows by absorption. Its lifetime is formal.

**(c)** $M=\hbar c^3/(8\pi Gk_B\times2.7255\ \text{K})=4.50\times10^{22}$ kg, 0.61 lunar masses. Any heavier black hole currently absorbs more than it emits.

**(d)** Photons only is poor for (a). Every species with mass below $\sim T_H$ adds an emission channel, raising $\lvert dM/dt\rvert$ and shortening the lifetime; $\tau\propto M^3$ divided by an effective number of species that grows as the hole heats. For (b) only photons and gravitons matter, plus neutrinos if their masses are below $\sim10^{-6}$ eV, so the formula is good to a factor of order one (Page 1976).

## Problem 3

**(a)** For $t<0$ the in-mode is $e^{-i\omega_{\rm in}t}/\sqrt{2\omega_{\rm in}}$. Continuity of the function and its derivative at $t=0$:

$$
\frac{\alpha+\beta}{\sqrt{2\omega_{\rm out}}}=\frac{1}{\sqrt{2\omega_{\rm in}}},\qquad \frac{-i\omega_{\rm out}(\alpha-\beta)}{\sqrt{2\omega_{\rm out}}}=\frac{-i\omega_{\rm in}}{\sqrt{2\omega_{\rm in}}} .
$$

So $\alpha+\beta=\sqrt{\omega_{\rm out}/\omega_{\rm in}}$ and $\alpha-\beta=\sqrt{\omega_{\rm in}/\omega_{\rm out}}$, giving the stated $\alpha$, $\beta$. Then $\alpha^2-\beta^2=(\alpha+\beta)(\alpha-\beta)=1$.

**(b)** $\tanh r=\beta/\alpha=(R-1)/(R+1)$ with $R=\omega_{\rm out}/\omega_{\rm in}$. Since $\tanh r=(e^{2r}-1)/(e^{2r}+1)$, $e^{2r}=R$ and $r=\tfrac12\ln R$. In (2.9), as $\rho\to\infty$, $\sinh x\to x$, so $\lvert\beta\rvert^2\to\omega_-^2/(\omega_{\rm in}\omega_{\rm out})=(\omega_{\rm out}-\omega_{\rm in})^2/4\omega_{\rm in}\omega_{\rm out}$, equal to $\beta^2$ from (a).

**(c)** With $\cosh^2r=1+\lvert\beta\rvert^2$, the entropy is $S=\cosh^2r\ln\cosh^2r-\sinh^2r\ln\sinh^2r$:

| $R$ | $\lvert\beta\rvert^2$ | $r$ | $S$ (nats) |
|---|---|---|---|
| 4 | 0.5625 | $\ln2=0.693$ | 1.021 |
| 1.01 | $2.48\times10^{-5}$ | 0.00498 | $2.9\times10^{-4}$ |

A fourfold frequency jump creates more than half a quantum per mode and about one nat of entanglement per pair. A 1% jump creates almost nothing, but the effect is quadratic, not exponentially small as for smooth changes.

## Problem 4

**(a)** $T_U=\hbar a/2\pi ck_B=4.06\times10^{-21}$ K per m s$^{-2}$. For $a=9.81$ m s$^{-2}$, $T_U=3.98\times10^{-20}$ K; for $10^{20}$ m s$^{-2}$, $T_U=0.406$ K. One kelvin needs $a=2.47\times10^{20}$ m s$^{-2}$.

**(b)** By (3.7), excitation/de-excitation $=e^{-2\pi\Omega/a}=e^{-\Omega/k_BT_U}$. With $\Omega/k_B=1.16\times10^{-2}$ K and $T_U=0.406$ K, the exponent is $0.0286$ and the ratio $0.972$. The detector is almost equally likely to be excited as de-excited: deep in the high-temperature regime.

**(c)** Formula (3.7) is a stationary golden-rule rate. It needs the detector to stay on the trajectory for times long compared with $1/\Omega$, to resolve the gap, and with $1/a$, the correlation time of (3.6). For $\Omega=1$ µeV, $\hbar/\Omega=0.66$ ns, $10^5$ times longer than a femtosecond pulse. Transient switching then dominates: a detector switched on and off within $\Delta t$ is excited even in inertial motion, with probability set by the Fourier transform of the switching function. Moreover, an electron in a laser field moves on an oscillating trajectory, not a hyperbola, and its "Unruh" emission is in standard QED a feature of nonlinear Compton scattering. Separating the Unruh interpretation from conventional radiation is the hard part, not reaching the temperature.

## Problem 5

**(a)** $f=0$ gives $r^2-2GMr+GQ^2=0$, so $r_\pm=GM\pm\sqrt{G^2M^2-GQ^2}$. Near $r_+$, $f\simeq f'(r_+)(r-r_+)$, the same form as near a Schwarzschild horizon with $f'(r_s)=1/r_s=2\kappa$. Repeating Section 4.5, the Euclidean section is smooth if $\tau_E$ has period $4\pi/f'(r_+)$, so $T=f'(r_+)/4\pi$. Writing $f=(r-r_+)(r-r_-)/r^2$, $f'(r_+)=(r_+-r_-)/r_+^2$.

**(b)** Symbolic differentiation (sympy) of $S=\pi r_+^2/G$ with $r_+(M,Q)$ above gives

$$
T\frac{\partial S}{\partial M}\Big\vert_Q=1,\qquad T\frac{\partial S}{\partial Q}\Big\vert_M=-\frac{Q}{r_+},
$$

which is $dM=T\,dS+\Phi_H\,dQ$ with $\Phi_H=Q/r_+$. By hand: $\partial r_+/\partial M=G r_+/\sqrt{G^2M^2-GQ^2}=2Gr_+/(r_+-r_-)$, so $T\,\partial_MS=\frac{r_+-r_-}{4\pi r_+^2}\cdot\frac{2\pi r_+}{G}\cdot\frac{2Gr_+}{r_+-r_-}=1$.

**(c)** At $Q^2=GM^2$, $r_+=r_-=GM$ and $T=0$, but $S_{\rm ext}=\pi G M^2$. A Schwarzschild hole of the same mass has $4\pi GM^2$, so $S_{\rm ext}/S_{\rm Schw}=1/4$.

**(d)** Semiclassical gravity assigns an extremal hole a huge entropy at zero temperature, $S_0$ in (10.4), as SYK has $Ns_0$ in the large-$N$ limit taken before $T\to0$. In both cases this is not an exactly degenerate ground state. The near-horizon AdS$_2$ region has a Schwarzian mode whose quantum fluctuations become strong at very low temperature, just as finite-$N$ SYK has a dense but non-degenerate spectrum with level spacing $\sim e^{-Ns_0}$. For non-supersymmetric black holes the Schwarzian corrections remove the apparent degeneracy (Iliesiu and Turiaci 2021); $s_0$ measures the density of states near the ground state.

## Problem 6

**(a)** With $w=p''/p'$, the Schwarzian is $\{p,u\}=w'-\tfrac12w^2$, so by (4.7)

$$
E=\int du\,\langle T_{uu}\rangle=-\frac{1}{24\pi}\int du\,\Big(w'-\frac12w^2\Big)=\frac{1}{48\pi}\int du\,w^2 ,
$$

because $w\to0$ at both ends (the mirror is inertial in the far past and future). The integrand is non-negative, so $E>0$.

For this trajectory the integral is elementary. With $y=p'$, which falls monotonically from 1 to $q$, $p''=-(y-q)(1-y)/(1-q)$ and $w^2du=p''\,dy/y^2$, so

$$
E=\frac{\kappa}{48\pi}\,\frac{(1+q)\ln(1/q)-2(1-q)}{1-q}.
$$

**(b)** Code: replace the mirror functions in script 02 by

```python
from scipy.special import expit
def p_prime(u, q, kap=1.0):
    return q + (1 - q) * expit(-kap * u)
def w(u, q, kap=1.0):            # p''/p'
    s = expit(-kap * u)
    return -(1 - q) * kap * s * (1 - s) / p_prime(u, q, kap)
u = np.linspace(-40, 40, 400001)
F = -(np.gradient(w(u, q), u) - 0.5 * w(u, q)**2) / (24 * np.pi)
```

Results ($\kappa=1$; numerical integrals agree with the closed form to $10^{-14}$):

| $q$ | $E/\kappa$ | max flux (at $\kappa u$) | min flux (at $\kappa u$) | negative energy |
|---|---|---|---|---|
| 0.2 | 0.002746 | $+0.00234$ ($-0.35$) | $-0.00150$ (2.52) | $-0.00390$ |
| 0.5 | 0.000527 | $+0.00096$ ($-0.88$) | $-0.00079$ (1.80) | $-0.00203$ |

Flux in units of $\kappa^2$, energies in units of $\kappa$. A positive pulse as the mirror accelerates is followed by a negative-energy pulse as its acceleration ends. The positive part is larger, so $E>0$.

**(c)** In the far future $p\simeq qu+\text{const}$, a Möbius map with vanishing Schwarzian, so the flux returns to zero. Since $\{p,u\}=w'-\tfrac12w^2$ and $\int w'du=0$, a transient positive flux must be compensated by a region where $w'$ dominates with the opposite sign: the change in acceleration ends with a negative-energy flux. Quantum inequalities (Ford and Roman) limit how much negative energy can appear, and for how long, but do not forbid it. The spectrum is not thermal because the Hawking mechanism needs the exponential map $p\simeq v_0-\kappa^{-1}e^{-\kappa u}$ to persist. Here the redshift saturates at a constant Doppler factor $q$ once acceleration stops, so the late outgoing state is the in-vacuum mapped by a linear function: the vacuum again. As $q\to0$, $E$ grows like $\ln(1/q)$ (0.0179 for $q=0.01$, 0.0478 for $q=10^{-4}$): the longer the black-hole-like phase, the more energy, at the steady rate $\kappa^2/48\pi$ for a time $\sim\kappa^{-1}\ln(1/q)$.

## Problem 7

**(a)**

| Model | $N$ | $n_s$ | $r$ | Verdict |
|---|---|---|---|---|
| $\tfrac12m^2\phi^2$ | 50 | 0.960 | 0.160 | excluded by $r$ |
| $\tfrac12m^2\phi^2$ | 60 | 0.967 | 0.133 | excluded by $r$ |
| Starobinsky | 50 | 0.960 | 0.0048 | allowed ($1.2\sigma$ low in $n_s$) |
| Starobinsky | 60 | 0.967 | 0.0033 | allowed |

Both models fit $n_s$, but the quadratic potential predicts $r$ four times above the BICEP/Keck bound.

**(b)** $V=\tfrac12m^2\phi^2$ with $\phi^2=4N\bar M_P^2$ gives $V=2Nm^2\bar M_P^2$ and $H^2=V/3\bar M_P^2=2Nm^2/3$. Then (6.3) gives

$$
A_s=\frac{H^2}{8\pi^2\epsilon\bar M_P^2}=\frac{(2Nm^2/3)\cdot2N}{8\pi^2\bar M_P^2}=\frac{N^2m^2}{6\pi^2\bar M_P^2},\qquad m=\frac{\pi\bar M_P\sqrt{6A_s}}{N}.
$$

For $A_s=2.10\times10^{-9}$: $m=1.72\times10^{13}$ GeV ($N=50$) and $1.43\times10^{13}$ GeV ($N=60$).

**(c)** Starobinsky's $r\approx0.003$–0.005 needs $\sigma(r)\lesssim10^{-3}$ to be detected at several $\sigma$. This is the goal of the Simons Observatory, CMB-S4-class experiments and LiteBIRD, and requires removing the B-mode "lensing" foreground (delensing) and Galactic dust.

## Problem 8

**(a)** The fine-grained entropy follows the smaller of $S_{\rm rad}=\gamma(S_0-S_{BH})$ and $S_{BH}$. They are equal when $S_{BH}(1+\gamma)=\gamma S_0$, so $S_{BH}/S_0=\gamma/(1+\gamma)$. Since $S\propto M^2$, $M/M_0=\sqrt{S_{BH}/S_0}$, and $t/\tau=1-(S_{BH}/S_0)^{3/2}$:

| $\gamma$ | $S_{BH}/S_0$ | $M/M_0$ | $t/\tau$ |
|---|---|---|---|
| 1 | 0.500 | 0.707 | 0.646 |
| 4/3 | 0.571 | 0.756 | 0.568 |
| 1.5 | 0.600 | 0.775 | 0.535 |

The Page time always falls in the first two-thirds of the lifetime, while the hole still has most of its mass.

**(b)** $10\,M_\odot$: $S_{BH}=1.05\times10^{79}$, $\ln S=182$, $4GM/c^3=1.97\times10^{-4}$ s, so $t_*=36$ ms. Sgr A*: $S=1.94\times10^{90}$, $\ln S=208$, $4GM/c^3=84.7$ s, $t_*=1.76\times10^4$ s $\approx4.9$ hours.

**(c)** After roughly one scrambling time, 36 ms plus the time to emit a few more quanta than the diary's qubits (each Hawking quantum takes $\sim r_s/c$), the diary's information is in the radiation. The essential assumption is that the decoder holds essentially all the earlier radiation, which for an old hole is maximally entangled with it, and can apply arbitrary quantum operations to it. Without it, the information returns only after the Page-time-like delay of a young hole. Harlow and Hayden argued that the decoding itself would take exponentially long in $S_{BH}$.

## Problem 9

Code (fragment): in script 03 the emission loop calls `scramble(psi, k, N-1, depth)` with `depth = N - k`; replace it by a constant. For (b), prepare Bell pairs explicitly and apply one Haar unitary of dimension $2^{n+1}$. Full code used:

```python
def run(depth_rule, N=14, runs=6):
    S = np.zeros((runs, N + 1))
    for r in range(runs):
        psi = np.zeros((2,) * N, complex); psi[(0,) * N] = 1
        for k in range(N + 1):
            S[r, k] = S_sub(psi, list(range(k))) if 0 < k < N else 0
            if k < N - 1:
                psi = scramble(psi, k, N - 1, depth_rule(k))
    return S.mean(0)
```

**(a)** Mean entropies $S(R_k)$ in nats ($N=14$, 20 runs, seed 9):

| $k$ | 1 | 3 | 5 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|---|---|
| Page (7.1) | 0.693 | 2.078 | 3.435 | 4.352 | 4.034 | 3.435 | 2.765 | 2.078 | 1.386 | 0.693 |
| depth $N-k$ | 0.686 | 2.070 | 3.427 | 4.348 | 4.032 | 3.434 | 2.765 | 2.077 | 1.386 | 0.693 |
| depth 2 | 0.325 | 0.916 | 1.432 | 1.987 | 2.207 | 2.332 | 2.250 | 1.903 | 1.343 | 0.683 |
| depth 1 | 0.224 | 0.809 | 1.410 | 1.942 | 2.209 | 2.379 | 2.278 | 1.907 | 1.335 | 0.682 |
| none | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

With shallow scrambling the curve peaks at about 2.4 nats instead of 4.35, and late, at $k\approx9$ instead of 7. An emitted qubit is entangled only with qubits within the light cone of the few gates applied since it was last touched. Entanglement grows by at most a constant per emission, so the curve rises at less than half the Page slope until it meets the descending branch, which is fixed by purity ($S(R)=S(B)\le(N-k)\ln2$). Without scrambling the qubits stay in a product state and nothing is entangled.

**(b)** Mutual information $I(R:E\cup\text{emitted})$ in bits, $n=6$, averaged over 10 Haar unitaries; 2 bits means the diary is fully recoverable:

| emitted $k$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|---|---|
| old hole | 0 | 1.405 | 1.862 | 1.966 | 1.991 | 1.998 | 2.000 | 2.000 |
| young hole | 0 | 0.030 | 0.137 | 0.560 | 1.465 | 1.861 | 1.977 | 2.000 |

For the old hole a few qubits beyond the diary's one qubit suffice: the deficit falls by about a factor of 4 per extra qubit, as Hayden and Preskill predicted. The young hole returns the diary only after about half its qubits have been emitted, i.e. after its Page time.

**(c)** A Page curve needs dynamics that spread information over the whole black hole on a time short compared with the emission time: fast scrambling. Locally scrambling dynamics gives too little entanglement, and the Page time is delayed and the curve distorted. Once scrambling holds, unitarity alone fixes the curve, and an old hole behaves like an information mirror. None of this involves gravity; what is surprising is that semiclassical gravity, via islands, knows the answer.

## Problem 10

With $m=86.909$ u $=1.443\times10^{-25}$ kg and $a_s=100a_0=5.29$ nm, $g=4\pi\hbar^2a_s/m=5.13\times10^{-51}$ J m$^3$. The flow speed rises by $c_s$ over 8 µm, so $\kappa=c_s/(8\ \mu\text{m})$.

| $n$ (m$^{-3}$) | $c_s$ (mm s$^{-1}$) | $\xi$ (µm) | $\kappa$ (s$^{-1}$) | $T_H$ (nK) | $k_BT_H/h$ (Hz) | $\kappa\xi/c_s$ |
|---|---|---|---|---|---|---|
| $2\times10^{19}$ | 0.843 | 0.613 | 105 | 0.128 | 2.67 | 0.077 |
| $5\times10^{19}$ | 1.33 | 0.388 | 167 | 0.202 | 4.22 | 0.048 |

**(a)** See the table.

**(b)** $\kappa\xi/c_s\approx0.05$–0.08: the horizon is ten to twenty healing lengths wide, so the relevant phonons, with $k\xi\sim\kappa\xi/c_s\ll1$, are in the linear (sonic) part of the Bogoliubov dispersion, and the Hawking spectrum should be close to thermal. In Worked example 2, $\kappa\approx0.6\,c_s/\xi$: the Technion horizon is much steeper, with dispersion near the cutoff, giving a larger temperature but stronger dispersive corrections. A gentler horizon is cleaner theoretically but colder and harder to detect.

**(c)** The Hawking signal is identified by its correlations, not its intensity: a phonon emitted outside the horizon is correlated with a partner inside, at specific pairs of wavenumbers. Thermal phonons in the condensate are not correlated across the horizon in this way. The density–density correlation function at points on opposite sides of the horizon shows a characteristic band whose position is set by the flow, and whose Fourier transform gives the spectrum. Averaging over thousands of runs extracts it.

## Problem 11

With $\phi_0\equiv Gm^2\tau/\hbar=1.58\times10^{-4}$ m.

**(a)** In the parallel configuration both masses move the same way in each branch, so $LL$ and $RR$ are at separation $d=450$ µm and $LR$ and $RL$ at $\sqrt{d^2+\Delta x^2}=515$ µm. Then

$$
\Delta\phi=2\phi_0\Big(\frac{1}{515\ \mu\text{m}}-\frac{1}{450\ \mu\text{m}}\Big)=-0.0885\ \text{rad}.
$$

In the linear configuration of Worked example 4, $\Delta\phi=\phi_0(1/700+1/200-2/450)\ \mu\text{m}^{-1}=0.314$ rad, matching $\theta_1+\theta_2=-0.126+0.440$.

**(b)** Parallel: concurrence $\lvert\sin(\Delta\phi/2)\rvert=0.044$. Entanglement entropy, from $p=\tfrac12(1+\sqrt{1-C^2})$ and $S=-p\ln p-(1-p)\ln(1-p)$, is $0.0042$ nats. Linear: 0.156 and 0.037 nats. The linear geometry wins by bringing two branches to 200 µm.

**(c)** $\Delta\phi\propto\tau$, so $\lvert\Delta\phi\rvert=\pi$ takes $\tau\times\pi/\lvert\Delta\phi\rvert=89$ s (parallel) or 25 s (linear). But the linear geometry's 200 µm approach makes the Casimir–Polder force between the closest branches a serious competitor; the parallel geometry (Chevalier, Paige and Kim 2020) keeps the masses farther apart and reduces it at the price of weaker entanglement. Either way the superposition must survive seconds to tens of seconds without decoherence: collisions with residual gas, blackbody photons and vibrations must each cause fewer than one decoherence event, requiring roughly $10^{-15}$ Pa vacuum and cryogenic internal temperatures. This requirement, more than the gravitational phase, is the obstacle.

## Problem 12

Code: build the $q=2$ Hamiltonian in one parity sector with the same Jordan–Wigner tables,

```python
for i, j in combinations(range(N), 2):
    Jij = rng.normal(0, np.sqrt(1.0 / N))
    mid = tgt[j][st]; out = tgt[i][mid]
    H[pos[out], pos[st]] += 1j * Jij * ph[j][st] * ph[i][mid]
```

**(a)** Hermiticity: $(i\chi_i\chi_j)^\dagger=-i\chi_j\chi_i=i\chi_i\chi_j$ for $i\ne j$, and the assembled matrix passes `np.allclose(H, H.conj().T)`. Results (seed 12): $\langle r\rangle=0.379$ ($N=16$, 100 realisations, 6200 ratios), 0.378 ($N=18$, 40), 0.398 ($N=20$, 10). Poisson gives 0.386; the statistical error is about $\pm0.004$ for $N=16$ and $\pm0.01$ for $N=20$. The $q=4$ values were 0.53–0.67.

**(b)** A quadratic Majorana Hamiltonian is diagonalised by an orthogonal rotation of the Majoranas into $N/2$ complex fermion modes: $H=\sum_{a=1}^{N/2}\epsilon_a(c_a^\dagger c_a-\tfrac12)$, with $\pm\epsilon_a$ the eigenvalues of the antisymmetric matrix $iJ_{ij}$. Many-body levels are sums $\sum_a\pm\epsilon_a/2$ over $2^{N/2}$ sign patterns. These are $N/2$ conserved occupation numbers, an integrable system. Levels from different occupation patterns do not repel, so nearby levels are effectively independent: Poisson statistics (Berry–Tabor).

**(c)** For $N=18$ the $q=2$ spectral form factor shows no linear ramp. After the initial decay it fluctuates around the plateau with large oscillations from the single-particle frequencies (sampled values $2.5\times10^{-4}$, $5.7\times10^{-3}$, $1.6\times10^{-3}$, $2.3\times10^{-3}$ at $t=10$, $10^2$, $10^3$, $10^4$, against $1/256=3.9\times10^{-3}$). There is no correlation hole: the ramp, the signature of random-matrix level rigidity and, in JT gravity, of the double-trumpet wormhole, is absent. Chaos, and with it the holographic interpretation, needs interactions ($q\ge4$).

## Problem 13

**(a) Wormhole on a quantum computer.** Done: Jafferis et al. (2022) learned a sparse Hamiltonian with a handful of terms on a few Majorana fermions per side, meant to mimic SYK teleportation behaviour, ran a 9-qubit circuit on Google's Sycamore processor, and observed a signal transmitted between two halves with a time dependence and sign dependence (it worked for one sign of the coupling) matching the gravitational picture of a traversable wormhole (Gao–Jafferis–Wall). Supported: the protocol is the dual description of traversable-wormhole teleportation in the large-$N$ limit. Overstated: (i) a bulk geometry exists only at large $N$ and strong coupling, not for 7 fermions; (ii) Kobrin, Schuster and Yao (2023) argued that the learned Hamiltonian lacks the thermalising, chaotic behaviour of SYK and that the wormhole-like features follow from the training; the authors disputed parts of this. At most, it was a small teleportation protocol inspired by holography; "created a wormhole" confuses a dual description with an object.

**(b) Information paradox solved.** Shown: the semiclassical gravitational path integral, with replica wormholes, gives the Page curve for the fine-grained entropy of the radiation (9.5), consistent with unitarity, and places the interior in the radiation's entanglement wedge after the Page time. This is strong evidence that gravity encodes unitarity, and that Hawking's computation answered a different question. Overstated: (i) it computes entropies, not the mechanism or the S-matrix; (ii) explicit models are two-dimensional or use a non-gravitating bath, and in higher dimensions islands seem to require a massive graviton (Geng and Karch); (iii) the wormholes suggest ensemble averaging, at odds with a single unitary theory (factorisation puzzle); (iv) it says nothing definite about firewalls. A fair headline: "Gravity calculation reproduces the Page curve."

**(c) Lab Hawking radiation.** Shown: in flowing $^{87}$Rb condensates, phonon pairs straddling a sonic horizon have the correlations predicted for spontaneous Hawking emission, with a thermal spectrum at the temperature set by the surface gravity (Muñoz de Nova et al. 2019), stationary over long times (Kolobov et al. 2021), with evidence of entanglement (Steinhauer 2016). This confirms the kinematic part of Hawking's argument: horizons in an effective metric plus vacuum fluctuations produce thermal, entangled pairs, robust against modified short-wavelength dispersion. Overstated: the condensate obeys fluid dynamics, not Einstein's equations, so the experiment cannot test gravitational backreaction, black-hole entropy or evaporation, and the existence of astrophysical Hawking radiation is unaffected (it was never in doubt within semiclassical theory, and is unobservable). "Analogue Hawking radiation observed" is accurate.

## Problem 14

**(a)** For $l\gg\beta$, $\sinh(\pi l/\beta)\simeq\tfrac12e^{\pi l/\beta}$, so

$$
S\simeq\frac c3\Big[\frac{\pi l}{\beta}+\ln\frac{\beta}{2\pi\epsilon}\Big].
$$

**(b)** (i) The coefficient of $l$ is $\pi c/3\beta=\pi cT/3$, the Cardy entropy density of a two-dimensional CFT at temperature $T$ (left plus right movers, each $\pi cT/6$). (ii) The planar BTZ metric is $ds^2=(L^2/z^2)[h\,dt^2-dx^2-dz^2/h]$ with $h=1-z^2/z_h^2$; its horizon at $z=z_h$ has proper length $L\,dx/z_h$ per $dx$, and smoothness of the Euclidean section gives $\beta=2\pi z_h$. So the entropy density is $L/(4Gz_h)=2\pi L/(4G\beta)=\pi L/(2G\beta)$. With $c=3L/2G$, $\pi c/3\beta=\pi L/(2G\beta)$: identical. The extensive term in the entanglement entropy is the thermal entropy of the interval, which in the bulk is the portion of the horizon that the geodesic hugs.

**(c)** $\Delta S=S_\beta(l)-S_{\rm vac}(l)=\frac c3\ln\Big[\frac{\beta\sinh(\pi l/\beta)}{\pi l}\Big]$, independent of $\epsilon$. For $c=300$ and $l=10\beta$: $\Delta S=100\,\ln[\sinh(10\pi)/10\pi]=2727.5$ nats, the leading term $100\times10\pi=3142$ reduced by $100\ln(20\pi)=414$.

**(d)** A geodesic anchored at two distant points dips into the bulk to depth $\sim l$, but in the black-hole geometry it cannot go beyond $z_h$ (the metric factor blows up there). The cheapest path goes down to just outside the horizon, runs along it, and comes back up, so its length is $\simeq(L/z_h)l$ plus two endpoint pieces: the extensive thermal term plus the $\ln(\beta/\epsilon)$ terms. On a circle of finite size, for intervals beyond the switching point (at $l/L_c=0.913$ for the parameters of script 03) the homology condition is satisfied more cheaply by the geodesic for the complement plus the whole horizon, so $S(A)=S(A^c)+S_{BH}$: the entanglement plateau. The state on the whole circle is mixed (thermal), so $S(A)\ne S(A^c)$ and the Araki–Lieb inequality $S(A)\ge S(A\cup A^c)-S(A^c)$ is saturated.
