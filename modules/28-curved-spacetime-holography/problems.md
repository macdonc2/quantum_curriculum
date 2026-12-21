# Module 28 problems

Units: $\hbar=c=k_B=1$ with $G$ explicit unless a problem gives SI data, in which case answer in SI units. Signature $(+,-,-,-)$. Equation numbers refer to the [README](README.md). Difficulty: ★ routine, ★★ standard, ★★★ hard. Constants: $G=6.674\times10^{-11}$ m$^3$ kg$^{-1}$ s$^{-2}$, $\hbar=1.0546\times10^{-34}$ J s, $k_B=1.3806\times10^{-23}$ J K$^{-1}$, $c=2.9979\times10^8$ m s$^{-1}$, $M_\odot=1.989\times10^{30}$ kg.

## Problem 1 ★ Tolman temperature and the Unruh limit

A static observer hovers at areal radius $r$ outside a Schwarzschild black hole (1.6) of mass $M$.

(a) Show that the observer's proper acceleration is $a(r)=GM/(r^2\sqrt{f(r)})$, $f=1-r_s/r$. (Hint: the 4-velocity is $u^\mu=(f^{-1/2},0,0,0)$ and $a^r=\Gamma^r_{tt}(u^t)^2$ with $\Gamma^r_{tt}=\tfrac12 f f'$; the magnitude is $\sqrt{-g_{rr}}\,\lvert a^r\rvert$.)

(b) In the Hartle–Hawking state the local temperature measured by this observer is $T_{\rm loc}=T_H/\sqrt{f(r)}$ (Tolman's law). Show that $T_U(r)/T_{\rm loc}=(r_s/r)^2$, where $T_U=a/2\pi$.

(c) For $M=M_\odot$ evaluate $\sqrt f$, $a$, $T_{\rm loc}$ and $T_U$ (SI units) at $r=1.01\,r_s$ and $r=3\,r_s$.

(d) In one or two sentences: why is the local temperature far from the hole not given by the Unruh formula?

*Answer form:* two formulas, four numbers at each radius, a short explanation.

## Problem 2 ★ Primordial and planetary black holes

(a) For $M=10^{12}$ kg find $r_s$, $T_H$ (in K and MeV), $S_{BH}$ and the photon-only lifetime (5.4) in years. Compare the lifetime with the age of the universe, 13.8 Gyr.

(b) Repeat for a black hole of one Earth mass, $5.972\times10^{24}$ kg.

(c) Find the mass whose Hawking temperature equals the CMB temperature $2.7255$ K, and compare it with the Moon's mass $7.342\times10^{22}$ kg.

(d) For which of (a)–(b) is "photons only" a poor approximation, and in which direction does including other species change the lifetime?

*Answer form:* a table of numbers; a sentence for (d).

## Problem 3 ★★ A sudden change of frequency

A single field mode has frequency $\omega_{\rm in}$ for $t<0$ and $\omega_{\rm out}$ for $t>0$; the mode function and its derivative are continuous at $t=0$.

(a) Writing the in-mode as $\alpha e^{-i\omega_{\rm out}t}/\sqrt{2\omega_{\rm out}}+\beta e^{i\omega_{\rm out}t}/\sqrt{2\omega_{\rm out}}$ for $t>0$, show
$$
\alpha=\frac{\omega_{\rm out}+\omega_{\rm in}}{2\sqrt{\omega_{\rm in}\omega_{\rm out}}},\qquad \beta=\frac{\omega_{\rm out}-\omega_{\rm in}}{2\sqrt{\omega_{\rm in}\omega_{\rm out}}},
$$
and check $\lvert\alpha\rvert^2-\lvert\beta\rvert^2=1$.

(b) Show that the squeezing parameter is $r=\tfrac12\ln(\omega_{\rm out}/\omega_{\rm in})$ and that this is the $\rho\to\infty$ limit of (2.9).

(c) For the $(\mathbf k,-\mathbf k)$ pair state (2.7), evaluate $\lvert\beta\rvert^2$ and the entanglement entropy between the two partners for $\omega_{\rm out}/\omega_{\rm in}=4$ and $1.01$.

*Answer form:* derivation; two pairs of numbers.

## Problem 4 ★ How hot is acceleration?

(a) Find the Unruh temperature for $a=9.81$ m s$^{-2}$ and for $a=10^{20}$ m s$^{-2}$, and the acceleration needed for 1 K.

(b) A detector with gap $\Omega=1$ µeV is accelerated at $10^{20}$ m s$^{-2}$. Using (3.7), find the ratio of its excitation and de-excitation rates.

(c) An electron in a strong laser field can reach $a\sim10^{20}$ m s$^{-2}$ only for femtoseconds. Explain why this makes a clean test of (3.7) hard (consider the time a detector needs to resolve the gap and to reach a stationary rate).

*Answer form:* three temperatures or accelerations, one ratio, a short paragraph.

## Problem 5 ★★ Charged black holes and extremality

The Reissner–Nordström metric has the form (1.6) with $f(r)=1-2GM/r+GQ^2/r^2$ (Gaussian units with $G$ explicit).

(a) Find the horizons $r_\pm$. Using the Euclidean argument of Section 4.5 for a general $f$, show that $T=f'(r_+)/4\pi=(r_+-r_-)/4\pi r_+^2$.

(b) With $S=\pi r_+^2/G$ and $\Phi_H=Q/r_+$, verify the first law $dM=T\,dS+\Phi_H\,dQ$.

(c) Show that $T\to0$ at extremality $Q^2=GM^2$ while $S$ stays finite, and give $S_{\rm ext}/S_{\rm Schw}$ at the same mass.

(d) Relate the finite zero-temperature entropy to the SYK quantity $s_0$ in (10.3) in two or three sentences.

*Answer form:* formulas; one ratio; a short explanation.

## Problem 6 ★★ A mirror that stops accelerating (computational)

Modify `code/02_moving_mirror_hawking.py` to use the trajectory
$$
p(u)=q\,u-\frac{1-q}{\kappa}\ln\big(1+e^{-\kappa u}\big),\qquad 0<q<1,
$$
so $p'\to1$ in the past (at rest) and $p'\to q$ in the future (receding at constant speed).

(a) Show that the total radiated energy is $E=\frac{1}{48\pi}\int du\,(p''/p')^2>0$. (Integrate (4.7) by parts.)

(b) Compute the flux $\langle T_{uu}\rangle(u)$ for $\kappa=1$ and $q=0.2$, $0.5$. Report $E$, the minimum flux and where it occurs, and the total negative energy.

(c) Explain why the flux must be negative somewhere, and why the spectrum is not thermal at late times.

*Answer form:* numbers for two values of $q$, a plot, a short explanation.

## Problem 7 ★★ Testing inflation models against data

Slow-roll inflation with $N$ e-folds between horizon exit of the CMB scales and the end of inflation predicts, to leading order in $1/N$: for $V=\tfrac12m^2\phi^2$, $n_s=1-2/N$ and $r=8/N$; for the Starobinsky model, $n_s=1-2/N$ and $r=12/N^2$.

(a) Evaluate both for $N=50$ and $60$ and compare with $n_s=0.9649\pm0.0042$ and $r<0.036$. Which model is excluded?

(b) For $\tfrac12m^2\phi^2$, use $\epsilon=1/2N$ and $\phi^2=4N\bar M_P^2$ in (6.3) with $H^2=V/3\bar M_P^2$ to show $m=\pi\bar M_P\sqrt{6A_s}/N$, and evaluate $m$ for $A_s=2.10\times10^{-9}$, $\bar M_P=2.435\times10^{18}$ GeV.

(c) What value of $r$ would a future experiment need to reach to test Starobinsky inflation?

*Answer form:* a four-row table, a mass in GeV, a target sensitivity.

## Problem 8 ★★ Page time and scrambling time

(a) Assume the radiation's coarse-grained entropy grows $\gamma$ times as fast as $S_{BH}$ falls, with $S_{BH}=S_0(1-t/\tau)^{2/3}$. Show that the Page time is reached when $S_{BH}=\gamma S_0/(1+\gamma)$, and give $t/\tau$ and $M/M_0$ for $\gamma=1$, $4/3$ and $1.5$.

(b) Compute the scrambling time $t_*=(4GM/c^3)\ln S_{BH}$ for $M=10\,M_\odot$ and for Sgr A* ($4.3\times10^6M_\odot$).

(c) A diary is thrown into a $10\,M_\odot$ black hole older than its Page time. According to Hayden and Preskill, roughly when can its contents be recovered from the radiation, and what assumption about the radiation already emitted is essential?

*Answer form:* a three-row table, two times, a short answer.

## Problem 9 ★★★ How much scrambling does a Page curve need? (computational)

Use `code/03_page_curve_and_ryu_takayanagi.py`.

(a) Replace the scrambling depth $N-k$ before each emission by depth 1 and by depth 2 (brickwork layers acting only on the remaining black-hole qubits) and average over at least 6 runs with $N=14$. Compare the peak entropy and its position with Page's formula (7.1). Also run with no scrambling.

(b) Hayden–Preskill: build a black hole of $n=6$ qubits $B$ that is maximally entangled with earlier radiation $E$ (an "old" hole), add one diary qubit $D$ maximally entangled with a reference $R$, apply a Haar-random unitary to $DB$, and emit $k$ qubits. Compute the mutual information $I(R:E\cup\text{emitted})$ in bits as a function of $k$. Repeat for a "young" hole ($B$ in a pure product state, no $E$).

(c) What do (a) and (b) say about the physics needed for black holes to release information?

*Answer form:* tables of entropies and mutual informations; a paragraph.

## Problem 10 ★★ Designing a sonic horizon

A $^{87}$Rb condensate (atomic mass $86.909$ u, scattering length $a_s=100\,a_0$) has density $n$, so $c_s=\sqrt{gn/m}$ with $g=4\pi\hbar^2a_s/m$ and healing length $\xi=\hbar/(\sqrt2mc_s)$. The flow speed rises linearly through $c_s$, increasing by $c_s$ over 8 µm, with $c_s$ taken as constant.

(a) For $n=2\times10^{19}$ and $5\times10^{19}$ m$^{-3}$, find $c_s$, $\xi$, $\kappa$, $T_H=\hbar\kappa/2\pi k_B$ and the typical phonon frequency $k_BT_H/h$.

(b) Evaluate $\kappa\xi/c_s$ and say whether the dispersion of Bogoliubov phonons should change the spectrum. Compare with Worked example 2.

(c) The condensate itself is at about 10–20 nK, two orders of magnitude hotter than $T_H$. Why can the Hawking signal still be identified?

*Answer form:* a table; a ratio; a short explanation.

## Problem 11 ★★ Geometry of the gravitational-entanglement proposal

Two masses $m=10^{-14}$ kg each, with centre separation $d=450$ µm, are put in superpositions of two positions separated by $\Delta x=250$ µm for $\tau=2.5$ s.

(a) For the *parallel* configuration (both superpositions perpendicular to the line joining the masses), compute the branch separations and the entangling phase $\Delta\phi=(\phi_{LR}-\phi_{LL})+(\phi_{RL}-\phi_{RR})$ using (12.2).

(b) Compare the concurrence $\lvert\sin(\Delta\phi/2)\rvert$ and the entanglement entropy with the linear configuration of Worked example 4.

(c) How long would each configuration take to reach maximal entanglement ($\lvert\Delta\phi\rvert=\pi$)? Comment on the decoherence requirement.

*Answer form:* separations, two phases, two concurrences, two times, a comment.

## Problem 12 ★★ Integrable versus chaotic SYK (computational)

Modify `code/04_syk_spectrum_and_chaos.py` to use two-body couplings, $H=i\sum_{i<j}J_{ij}\chi_i\chi_j$ with $\overline{J_{ij}^2}=J^2/N$.

(a) Verify that $H$ is Hermitian. Compute $\langle r\rangle$ in one parity sector for $N=16$, 18 and 20 and compare with the Poisson value $2\ln2-1=0.386$ and with the $q=4$ results.

(b) Explain why: what is the structure of the many-body spectrum of a quadratic Majorana Hamiltonian?

(c) Compute the spectral form factor for $N=18$ and describe how it differs from the $q=4$ case.

*Answer form:* three numbers, an explanation, a qualitative description of a plot.

## Problem 13 ★★★ Critique: three headlines

Assess each claim in about 150 words: what was actually done or shown, what supports the claim, and what is overstated.

(a) "Physicists created a wormhole on a quantum computer" (2022).

(b) "The black-hole information paradox has been solved" (after the 2019 island and replica-wormhole papers).

(c) "Hawking radiation has been observed in the lab, confirming that black holes evaporate" (after the 2016–2021 condensate experiments).

*Answer form:* three short assessments.

## Problem 14 ★★ Holographic thermal entropy

(a) The BTZ result of Section 9.1, $S(l)=\frac c3\ln\big[\frac{\beta}{\pi\epsilon}\sinh\frac{\pi l}{\beta}\big]$, can be obtained from the vacuum result $S=\frac c3\ln(l/\epsilon)$ by the conformal map $w\mapsto e^{2\pi w/\beta}$ from the plane to the cylinder. Show that for $l\gg\beta$, $S\simeq\frac{\pi c}{3\beta}l+\frac c3\ln\frac{\beta}{2\pi\epsilon}$.

(b) Show that the extensive term equals (i) the Cardy thermal entropy density $s=\pi cT/3$ of a two-dimensional CFT and (ii) the horizon length per unit $x$ of the planar BTZ black hole, $L/z_h$ with $\beta=2\pi z_h$, divided by $4G$, using $c=3L/2G$.

(c) For a CFT with $c=300$ at temperature $T$, the entropy of an interval of length $l=10\beta$ exceeds its vacuum value by how much (to leading order in $l/\beta$ and $l/\epsilon$)? Give the answer for $\beta=1$ and $\epsilon=10^{-3}$.

(d) Explain why the minimal geodesic for $l\gg\beta$ runs along the horizon, and what replaces it on a circle when $A$ is more than about half the system (Section 9.1).

*Answer form:* derivations; one number; a short explanation.
