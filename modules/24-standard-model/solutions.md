# Module 24: Solutions

All numbers below were computed with the repository's Python environment (`.venv/bin/python`); where a script from `code/` is used, the solution says so. Equation numbers refer to the [README](README.md).

### Problem 1

**(a)** $O(4)$ has $\tfrac12\cdot4\cdot3=6$ generators and the stabiliser $O(3)$ of $(0,0,0,v)$ has 3, so 3 are broken: three Goldstone bosons with $\omega=k$. This is the Higgs doublet's potential written in real components (script 01 finds exactly these three zero modes).

**(b)** $\dim G-\dim H=16-8=8$: the pseudoscalar octet $\pi^\pm,\pi^0,K^\pm,K^0,\bar K^0,\eta$, all with linear dispersion. They are not massless because quark masses break the chiral symmetry explicitly, giving $m_\pi^2\propto(m_u+m_d)$ (Gell-Mann–Oakes–Renner). The kaons and $\eta$ are heavier because $m_s\gg m_{u,d}$.

**(c)** A real triplet with $Y=0$ and its vacuum value along $T^3$ is invariant under $T^3$ and under $Y$, so it breaks only $T^1$ and $T^2$: two Goldstones. Alone, it would make $W^\pm$ massive and leave both $W^3$ and $B$ massless. Together with the doublet, the unbroken group is still $U(1)_Q$ (three Goldstones, all eaten), but the triplet adds to $m_W$ and not to $m_Z$, so $\rho>1$. This is why $\rho=1.000$ to a few $\times10^{-4}$ limits triplet vacuum values to a few GeV.

**(d)** Both magnets break $SU(2)\to U(1)$, two broken generators. In the ferromagnet the ground state has $\langle Q^3\rangle=N S\neq0$, so $\langle[Q^1,Q^2]\rangle=i\langle Q^3\rangle\neq0$: the two broken generators are canonically conjugate, like $x$ and $p$, and together make one mode, the magnon with $\omega\propto k^2$ (a "type-B" Goldstone, Watanabe–Murayama). In the antiferromagnet $\langle Q^3\rangle=0$, the two broken generators are independent, and there are two linear spin waves. Lorentz invariance forbids a non-zero charge density in the vacuum, which is why (1.5) always holds in relativistic theories.

**(e)** Three acoustic branches (one longitudinal, two transverse), not six. A rotation applied with a position-dependent angle is locally a position-dependent translation, so the would-be rotational Goldstones are not independent fields. Counting (1.5) assumes that each broken generator gives an independent local fluctuation; for spacetime symmetries that fails (the "inverse Higgs" relation).

### Problem 2

**(a)** With $\psi=\lvert\psi\rvert e^{i\theta}$, $\lvert\psi\rvert$ fixed and $\theta$ removed by a gauge transformation, the gradient term is $\frac{1}{2m^*}q^{*2}\lvert\psi\rvert^2\mathbf A^2$. Varying the total free energy $\int[f]\,d^3x$ with respect to $\mathbf A$, using $\delta\int B^2/2\mu_0=\int(\nabla\times\mathbf B)\cdot\delta\mathbf A/\mu_0$, gives

$$
\frac{1}{\mu_0}\nabla\times\mathbf B=-\frac{q^{*2}\lvert\psi\rvert^2}{m^*}\mathbf A\equiv\mathbf j .
$$

Taking the curl and using $\nabla\cdot\mathbf B=0$, $\nabla\times\nabla\times\mathbf B=-\nabla^2\mathbf B$:

$$
\nabla^2\mathbf B=\frac{\mu_0q^{*2}\lvert\psi\rvert^2}{m^*}\mathbf B=\frac{\mathbf B}{\lambda_L^2},
\qquad
\lambda_L^2=\frac{m^*}{\mu_0q^{*2}\lvert\psi\rvert^2}=\frac{2m_e}{\mu_0\,4e^2\,n_s/2}=\frac{m_e}{\mu_0n_se^2}.
$$

In a half-space $x>0$ the bounded solution is $B(x)=B(0)e^{-x/\lambda_L}$. The Cooper-pair mass and charge cancel against the pair density, so (2.4) involves only electron quantities.

**(b)** $m_\gamma c^2=\hbar c/\lambda_L$: $197.33/37=5.33$ eV for Pb and $197.33/150=1.32$ eV for YBCO.

**(c)** $n_s=m_e/(\mu_0e^2\lambda_L^2)$: $2.06\times10^{28}$ m$^{-3}$ for Pb, $1.26\times10^{27}$ m$^{-3}$ for YBCO. Lead's valence-electron density is $4\times(11340/0.2072)\times6.022\times10^{23}=1.32\times10^{29}$ m$^{-3}$, so the "superfluid fraction" would be 0.16. The discrepancy is not a depletion of the condensate. Lead has a coherence length (about 80 nm) longer than $\lambda_L$, so the local London relation fails and Pippard's nonlocal response makes the measured depth longer; band effective masses also enter. In YBCO the small $n_s$ reflects a genuinely low carrier density in the copper-oxide planes.

**(d)** $\hbar c/(10^{-18}\ \text{eV})=1.97\times10^{11}$ m $=1.3$ AU. The $Z$ range is $\hbar c/m_Zc^2=197.33\ \text{MeV fm}/91188\ \text{MeV}=2.16\times10^{-3}$ fm. A free photon is massless to better than one part in $10^{29}$ of the $Z$ mass.

### Problem 3

**(a)** $v=(\sqrt2G_F)^{-1/2}=246.22$ GeV; $g=2m_W/v=0.6528$; $\sin^2\theta_W=1-m_W^2/m_Z^2=0.22333$, so $g'=g\tan\theta_W=0.3500$; $\lambda=m_h^2/2v^2=0.1293$; $y_t=\sqrt2m_t/v=0.9914$. The top Yukawa is 1 to within 1 %, an unexplained coincidence.

**(b)** From (8.1), $1-\Delta r=\pi\alpha(0)/(\sqrt2G_Fm_W^2\sin^2\theta_W)$ gives $\Delta r=0.0364$. With $\Delta\rho_t=3G_Fm_t^2/(8\sqrt2\pi^2)=0.00934$ and $\cos^2\theta_W/\sin^2\theta_W=3.478$,

$$
\Delta\alpha-\frac{c^2}{s^2}\Delta\rho_t=0.0592-0.0325=0.0267 .
$$

The remaining 0.0097 is everything else at one loop and beyond: vertex and box corrections to muon decay, the logarithmic Higgs-mass dependence, the subleading $m_t$ terms and higher orders. The large top term, enhanced by $c^2/s^2\approx3.5$, is why precision data could predict $m_t$.

**(c)** $\Delta\rho_t\propto m_t^2$, so $\delta(\Delta\rho)=0.00934\,[(182.6/172.6)^2-1]=0.00111$. Then $\delta m_W\approx80.36\ \text{GeV}\times0.702\times0.00111=+63$ MeV. A heavier top raises the predicted $m_W$; this sensitivity, about 6 MeV per GeV of $m_t$, is why the $W$ mass and top mass are always discussed together.

**(d)** $(8\pi\sqrt2/3G_F)^{1/2}=1008$ GeV. Without a light Higgs, the amplitude for longitudinal $WW$ scattering grows as $s/v^2$, because $\epsilon_L^\mu\sim p^\mu/m_W$; the $J=0$ partial wave would exceed the unitarity limit near 1 TeV. Higgs exchange cancels the growth only if $m_h$ is below that scale, so either a Higgs-like scalar or new strong dynamics had to appear at the LHC.

### Problem 4

**(a)** With $\Gamma_0=G_Fm_Z^3/(6\sqrt2\pi)=331.8$ MeV and $g_V=T^3-2Qs^2$, $g_A=T^3$:

| Channel | $g_V$ | $\Gamma$ (MeV) |
|---|---|---|
| $\nu\bar\nu$ (each) | 0.5 | 165.9 |
| $\ell^+\ell^-$ (each) | $-0.0369$ | 83.39 |
| $u\bar u$, $c\bar c$ | 0.1913 | 296.0 |
| $d\bar d$, $s\bar s$, $b\bar b$ | $-0.3456$ | 381.5 |

$\Gamma_{\text{had}}=2(296.0)+3(381.5)=1737$ MeV; $\Gamma_Z=3(165.9)+3(83.39)+1737=2484$ MeV, 0.45 % below the measured 2495.5 MeV; $R_\ell=20.82$ against 20.77. The residual differences come from electroweak vertex corrections (notably the $Zb\bar b$ vertex with top loops), higher-order QCD and fermion masses.

**(b)** $\frac{12\pi}{m_Z^2}=4.533\times10^{-3}$ GeV$^{-2}=1765$ nb. With $\Gamma_{ee}\Gamma_{\text{had}}/\Gamma_Z^2$:

| $N_\nu$ | $\Gamma_Z$ (MeV) | $\sigma^0_{\text{had}}$ (nb) |
|---|---|---|
| 2 | 2318 | 47.6 |
| 3 | 2484 | 41.4 |
| 4 | 2650 | 36.4 |

The measured value, about 41.5 nb, picks $N_\nu=3$ decisively.

**(c)** Each extra neutrino adds 6.7 % to $\Gamma_Z$ but enters $\sigma^0_{\text{had}}$ squared in the denominator, a 13 % change. The peak cross-section depends on the absolute luminosity, measured with small-angle Bhabha scattering; the luminosity calculation is the dominant systematic, which is why the 2020 re-evaluation of that calculation moved $N_\nu$ from 2.984 to 2.996.

### Problem 5

**(a)** Writing $Y_Q$ etc. for the left-handed doublets and $y_u=-Y(u_R)$, $y_d=-Y(d_R)$, $y_e=-Y(e_R)$ for the conjugate singlets, invariance of $\bar Q\Phi d_R$, $\bar Q\tilde\Phi u_R$, $\bar L\Phi e_R$ requires

$$
y_d=-Y_Q+y_H,\qquad y_u=-Y_Q-y_H,\qquad y_e=-Y_L+y_H .
$$

**(b)** $SU(3)^2U(1)$: $2Y_Q+y_u+y_d=2Y_Q-2Y_Q=0$, automatic. $SU(2)^2U(1)$: $3Y_Q+Y_L=0$. Gravitational: $6Y_Q+3y_u+3y_d+2Y_L+y_e=0+2Y_L-Y_L+y_H=Y_L+y_H=0$. Hence

$$
Y_L=-y_H,\qquad Y_Q=\tfrac13y_H,\qquad y_u=-\tfrac43y_H,\qquad y_d=\tfrac23y_H,\qquad y_e=2y_H .
$$

With $y_H=\tfrac12$: $Y_Q=\tfrac16$, $Y_L=-\tfrac12$, $Y(u_R)=\tfrac23$, $Y(d_R)=-\tfrac13$, $Y(e_R)=-1$, the table of section 4.2. The cubic anomaly, in units of $y_H^3$:

$$
6\big(\tfrac13\big)^3+3\big(-\tfrac43\big)^3+3\big(\tfrac23\big)^3+2(-1)^3+2^3=\tfrac{6-192+24}{27}+6=-6+6=0 .
$$

It cancels with no further condition: given the Yukawas, the linear anomalies already fix the charges, and the cubic one is a consistency check.

**(c)** With $N_c$ colours, $SU(2)^2U(1)$ gives $N_cY_Q+Y_L=0$ and the gravitational condition still gives $Y_L=-y_H$, so $Y_Q=1/(2N_c)$ for $y_H=\tfrac12$. Then

$$
Q_u=\tfrac12+\frac{1}{2N_c}=\frac{N_c+1}{2N_c},\qquad Q_d=-\tfrac12+\frac{1}{2N_c}=-\frac{N_c-1}{2N_c},
$$

giving $\tfrac23$ and $-\tfrac13$ for $N_c=3$. The cubic anomaly again cancels identically: $N_c[(-Y_Q-y)^3+(-Y_Q+y)^3]=-2N_cY_Q^3-6y^3$ and the remaining terms supply $+2N_cY_Q^3-2y^3+8y^3$. Electric charge is quantised in units tied to the number of colours, one reason the Standard Model looks like part of a larger structure.

**(d)** $B-L$ charges: $Q:\tfrac13$, $u^c,d^c:-\tfrac13$, $L:-1$, $e^c,\nu^c:+1$. Then
$SU(3)^2(B-L)$: $2\cdot\tfrac13-\tfrac13-\tfrac13=0$;
$SU(2)^2(B-L)$: $3\cdot\tfrac13-1=0$;
grav$^2(B-L)$: $6\cdot\tfrac13-3\cdot\tfrac13-3\cdot\tfrac13-2+1+1=0$, which needs $\nu^c$;
$(B-L)^3$: $\tfrac{6-3-3}{27}-2+1+1=0$;
$(B-L)^2Y$: $\tfrac19-\tfrac29+\tfrac19-1+1+0=0$;
$(B-L)Y^2$: $\tfrac1{18}-\tfrac49-\tfrac19-\tfrac12+1=0$.
With $\nu_R$, $B-L$ is anomaly-free and could be a gauge symmetry, as in $SO(10)$ and left–right models; a Majorana mass for $\nu_R$ would then require breaking it.

### Problem 6

**(a)** $(n-1)^2=9$ parameters: $\tfrac12n(n-1)=6$ angles and $\tfrac12(n-1)(n-2)=3$ phases.

**(b)** $A^2\lambda^6\bar\eta=0.826^2\times0.22517^6\times0.3556=3.162\times10^{-5}$; the exact unitary matrix (script 01) gives $3.158\times10^{-5}$, both matching $3.16\times10^{-5}$. Relative to $1/(6\sqrt3)=0.0962$ this is $3.3\times10^{-4}$: CP violation in the quark sector is small because the mixing angles are small, not because $\delta$ is ($\delta=66^\circ$).

**(c)** The triangle has vertices $(0,0)$, $(1,0)$ and $(\bar\rho,\bar\eta)$, so $\gamma=\arctan(\bar\eta/\bar\rho)=66.1^\circ$ and $\beta=\arctan[\bar\eta/(1-\bar\rho)]=22.9^\circ$, leaving $\alpha=91.0^\circ$. Then $\sin2\beta=0.717$, within one standard deviation of $0.710\pm0.011$ (the fit includes the measurement, so this is a consistency check rather than a test).

**(d)**

$$
\Delta m_K\approx\frac{G_F^2}{6\pi^2}f_K^2B_Km_Km_c^2\lvert V_{cd}V_{cs}\rvert^2\eta_{cc}=2.29\times10^{-15}\ \text{GeV},
$$

0.66 of the measured value; the rest is attributed to long-distance contributions. If $m_c=m_u$ the $u$ and $c$ loops would have equal loop functions, and unitarity ($V_{us}^*V_{ud}+V_{cs}^*V_{cd}\approx0$ for two generations) would cancel them exactly.

### Problem 7

**(a)** The minimum is at $1.267\,\Delta m^2_{21}L/E=\pi/2$: $E=1.267\times7.49\times10^{-5}\times52.5/(\pi/2)$ GeV $=3.17$ MeV. Averaging the fast terms,

$$
P_{ee}\approx1-\cos^4\theta_{13}\sin^22\theta_{12}-\tfrac12\sin^22\theta_{13}=0.141 .
$$

The full three-flavour value at 3.17 MeV (script 02) is 0.144, and the lowest value in the range is 0.125 at 3.22 MeV, where a fast oscillation dips.

**(b)** The fast phase is $\Delta_{31}=1.267\,\Delta m^2_{31}L/E$; a change of $\pi$ requires $\delta E=\pi E^2/(1.267\,\Delta m^2_{31}L)=0.30$ MeV at 4 MeV. A resolution of $3\%/\sqrt{E/\text{MeV}}$ gives $\sigma_E=0.06$ MeV at 4 MeV, a fifth of the period, which keeps the wiggles visible; a resolution several times worse would wash them out. The mass ordering is encoded in the slightly different frequencies of the $\Delta m^2_{31}$ and $\Delta m^2_{32}$ components; with each ordering's best fit, $P_{ee}$ differs by up to 0.064 between orderings in this energy range.

**(c)** From `prob_constant(E, L, anti=True)[..., 0, 0]`, which agrees with (6.3) to $10^{-10}$ (asserted in the script):

| Site | $L$ (km) | $P_{ee}$(3 MeV) | $P_{ee}$(4 MeV) |
|---|---|---|---|
| Daya Bay | 1.6 | 0.91 | 0.92 |
| JUNO | 52.5 | 0.15 | 0.23 |
| KamLAND | 180 | 0.73 | 0.27 |

Daya Bay sits near the first $\Delta m^2_{31}$ maximum (3.2 MeV at 1.6 km), where the deficit is $\sin^22\theta_{13}=0.087$ and the slow term has not developed: it measures $\theta_{13}$. KamLAND's baseline gives several $\Delta m^2_{21}$ phases across the spectrum ($\Delta_{21}=4.3$ rad at 4 MeV), so the spectral distortion fixes $\Delta m^2_{21}$; with many reactors at different distances, $\theta_{12}$ is less sharply determined. JUNO, at the first slow minimum, measures $\theta_{12}$ and $\Delta m^2_{21}$ precisely while resolving the fast oscillation.

### Problem 8

**(a)** $N_e=150\times0.67\times6.022\times10^{23}=6.05\times10^{25}$ cm$^{-3}$; $V=7.63\times10^{-14}\times0.67\times150=7.67\times10^{-12}$ eV.

**(b)** $E_{\text{res}}=\Delta m^2\cos2\theta_{12}/(2V)=7.49\times10^{-5}\times0.384/(2\times7.67\times10^{-12})$ eV $=1.87$ MeV. $A=2EV/\Delta m^2=0.061$ (0.3 MeV), 0.205 (1 MeV), 2.05 (10 MeV). pp neutrinos are far below resonance and barely feel matter; $^8$B neutrinos are well above it.

**(c)** $r_0=6.60\times10^7$ m $=3.35\times10^{14}$ eV$^{-1}$. With $\sin^22\theta_{12}=0.852$, $\cos2\theta_{12}=0.384$: $\gamma=\frac{7.49\times10^{-5}\times0.852}{2\times10^7\times0.384}\times3.35\times10^{14}=2.8\times10^3$. The jump probability $e^{-\pi\gamma/2}$ is zero to any precision: fully adiabatic. A 10 MeV neutrino meets its resonance at $r=0.16\,R_\odot$, where the density scale height is still $R_\odot/10.5$.

**(d)** At production $\cos2\theta_m^{(0)}=(\cos2\theta-A)/\sqrt{(\cos2\theta-A)^2+\sin^22\theta}=-0.874$, not $-1$. Adiabatic evolution keeps the state in the heavier eigenstate, which exits as $\nu_2$ with probability $\tfrac12(1-\cos2\theta_m^{(0)})$, giving

$$
P_{ee}=0.9562\times\big(0.5+0.5\times(-0.874)\times0.384\big)+0.0005=0.318 .
$$

(The pure-$\nu_2$ limit is 0.295.) Low-energy pp neutrinos have $P_{ee}=0.549$ (vacuum averaged). The measured $^8$B value of about 0.3 and the pp value of about 0.55 bracket the MSW transition.

### Problem 9

**(a)** $\Gamma(h\to\tau\tau)=0.259$ MeV (6.3 %); $\Gamma(h\to\mu\mu)=0.917$ keV (0.022 %); for quarks the QCD factor is $1.250$, so $\Gamma(b\bar b)=1.913\times1.250=2.39$ MeV (58 %) and $\Gamma(c\bar c)=0.0947\times1.250=0.118$ MeV (2.9 %). $\Gamma(\mu\mu)/\Gamma(\tau\tau)=(m_\mu/m_\tau)^2=0.0035$: the LHC observation of $h\to\mu\mu$ at about this rate tests mass-proportional coupling for a second-generation fermion.

**(b)** With 4.78 GeV, $\Gamma(b\bar b)=6.98$ MeV, more than the total width. The Yukawa coupling runs like the $\overline{\text{MS}}$ mass; using the running mass at $\mu=m_h$ resums the large logarithms $\alpha_s\ln(m_h^2/m_b^2)$ that would otherwise appear in the QCD corrections. The running mass is right.

**(c)** The $h^3$ term in (7.1) is $-(m_h^2/2v)h^3$, coefficient $31.8$ GeV; $\lambda=0.129$. $\kappa_\lambda$ scales the cubic term. The allowed range includes zero and negative values: the curvature at the minimum ($m_h$) is measured, but the third derivative, which distinguishes the Standard Model potential from, say, one with a different barrier or a first-order transition, is still almost unconstrained.

**(d)** $W$ loops (dominant) and top loops (opposite sign, destructive). For a fermion whose mass comes from the Higgs, the coupling grows as $m_f$ and the loop's mass suppression goes as $1/m_f$; the product tends to a constant, so a heavy chiral fermion leaves a mass-independent contribution. A fourth generation would have changed $gg\to h$ by a factor of about 9 and is excluded by Higgs data alone.

### Problem 10

```python
import importlib.util, numpy as np
spec = importlib.util.spec_from_file_location("osc", "modules/24-standard-model/code/02_neutrino_oscillations.py")
osc = importlib.util.module_from_spec(spec); spec.loader.exec_module(osc)
shells0 = list(osc.SHELLS)
def core_ye(ye):
    osc.SHELLS = [(r0, r1, rho, ye if r1 <= 3480.0 else y) for r0, r1, rho, y in shells0]
E = np.linspace(2, 10, 801)
for cz in [-0.85, -0.9, -0.95, -1.0]:
    P = {}
    for ye in [0.466, 0.48, 0.50]:
        core_ye(ye); P[ye] = osc.prob_earth(E, cz)[:, 0, 1]   # P(nu_mu -> nu_e)
    print(cz, np.abs(P[0.48] - P[0.466]).max(), np.abs(P[0.50] - P[0.466]).max())
```

**(a, b)** Largest changes over 2–10 GeV:

| $\cos\theta_z$ | max $\lvert\Delta P\rvert$, $Y_e$ 0.466→0.48 | at $E$ (GeV) | max $\lvert\Delta P\rvert$, 0.466→0.50 |
|---|---|---|---|
| $-0.85$ | 0.025 | 6.1 | 0.060 |
| $-0.90$ | 0.047 | 3.6 | 0.111 |
| $-0.95$ | 0.067 | 5.3 | 0.163 |
| $-1.00$ | 0.103 | 4.4 | 0.237 |

Averaged over 1 GeV bins from 2 to 10 GeV the changes for $Y_e$ 0.466→0.48 are, at $\cos\theta_z=-0.9$: $+0.020,+0.035,-0.026,0.000,+0.041,+0.032,+0.011,-0.002$; at $\cos\theta_z=-1$: $+0.018,-0.016,+0.076,-0.048,-0.049,+0.009,+0.030,+0.025$. For $\cos\theta_z=-0.8$ (mantle only) the change is exactly zero, as it must be. The effect is largest for paths through the centre, where the core segment is longest, and changes sign from bin to bin.

**(c)** Replacing the core density by $\rho\times0.48/0.466$ with $Y_e=0.466$ reproduces the $Y_e=0.48$ probabilities to $10^{-15}$: oscillations see only $N_e\propto Y_e\rho$. Neutrinos alone cannot separate composition from density; $Y_e$ follows only by dividing by a density from seismology, mass and moment of inertia. A per-cent $Y_e$ constraint therefore needs the core density at the per-cent level too, which is about as well as seismology and normal modes now constrain it.

**(d)** The signal is a few-per-cent change in probability, with alternating sign across 1 GeV bins and across zenith angle. Energy resolution of 20–30 % at 4 GeV (about 1 GeV) and angular smearing of 10° (the core subtends a cone of half-angle 33° about the nadir, $\cos\theta_z<-0.84$) average much of the alternating pattern away. Only a small fraction of atmospheric neutrinos cross the core, and $\nu_e$ appearance competes with the intrinsic $\nu_e$ flux and with $\nu_\mu/\bar\nu_\mu$ separation. Detecting $\Delta P\sim0.01$ after smearing requires of order $10^4$ core-crossing events of the right flavour, hence megatonne-year exposures.

### Problem 11

```python
spec = importlib.util.spec_from_file_location("geo", "modules/24-standard-model/code/03_geoneutrinos.py")
geo = importlib.util.module_from_spec(spec); spec.loader.exec_module(geo)
def site(h, rho_c, crust):
    out = {}
    for el, cv in [("U", geo.CONV_U), ("Th", geo.CONV_TH)]:
        a_m = geo.mantle[el] * geo.rho_mantle * geo.LUM[el]
        a_c = crust[el] * rho_c * geo.LUM[el]
        phi_m = geo.shell_flux(a_m, geo.R_CMB, geo.R_E - h) * 1e-4 * geo.Pee   # cm^-2 s^-1
        phi_c = geo.shell_flux(a_c, geo.R_E - h) * 1e-4 * geo.Pee
        out[el] = (cv * phi_c / 1e6, cv * phi_m / 1e6)                       # TNU
    return out
ocean = site(7e3, 2900, {"U": 0.07e-6, "Th": 0.21e-6})
```

**(a)**

| Site | crust U | crust Th | mantle U | mantle Th | total (TNU) | mantle fraction |
|---|---|---|---|---|---|---|
| Ocean | 0.31 | 0.07 | 8.56 | 2.27 | 11.2 | 0.97 |
| Continent (Example 4) | 22.8 | 6.8 | 8.3 | 2.2 | 40.1 | 0.26 |

The mantle signal is almost the same at both sites (10.8 against 10.5 TNU; the ocean site sits 28 km closer to the mantle). The crustal signal differs by a factor of 80, because oceanic crust is thinner by a factor of 5 and poorer in U and Th by a factor of about 20.

**(b)** The mantle in this model produces 10.7 TW of U+Th heat, so the ocean-site mantle signal is $10.83/10.66=1.02$ TNU per TW.

**(c)** For a 20 % measurement of a signal that is 97 % mantle, the total must be measured to $0.2\times10.83/11.21=19.3$ %: $N=1/0.193^2=27$ events. At 11.2 TNU this is $2.4\times10^{32}$ proton-years, or $2.4\times10^{32}/8.6\times10^{31}=2.8$ kt yr. Real exposures are larger, because of backgrounds (reactor antineutrinos, cosmogenic $^9$Li, $(\alpha,n)$ reactions) and efficiencies below one, but an ocean-bottom detector of a few kilotonnes running several years would do it.

**(d)** The crust uncertainty alone is $0.15\times29.6=4.4$ TNU, larger than the 2.1 TNU target. No exposure reduces it, because it is a systematic in the subtraction. Mantle geoneutrinos are best measured far from continental crust (ocean floor), or by combining several continental detectors with different crustal contributions, and by improving local crustal models around each detector, as Borexino and SNO+ do.

### Problem 12

**(a)** Right for the $W$, $Z$, charged leptons and quarks' current masses, which come from $v$ through (3.5) and (4.2). Wrong as a statement about "all mass": about 99 % of the proton's and hence of ordinary matter's mass is QCD binding energy (section 4.3, Module 23), the photon and gluon are massless, the Higgs's own mass comes from its self-coupling, and neutrino masses may come from a Majorana term not tied to $v$ (section 6.1). Correct statement: the Higgs vacuum value gives mass to the weak gauge bosons and the elementary charged fermions.

**(b)** As a description of perturbation theory in a fixed gauge, it is the standard language. Strictly, a gauge symmetry is a redundancy and cannot be spontaneously broken (Elitzur, section 2.3); $\langle\Phi\rangle\neq0$ is a gauge-dependent statement. What is physical is that three vector bosons are massive and no massless Goldstone particle exists. The global part of the symmetry (custodial $SU(2)$, and the global $U(1)$ subgroup) is what the counting refers to.

**(c)** Wrong. The mass eigenstates have fixed masses; a flavour state is a superposition of them with different phase velocities, and the flavour content oscillates because the phases drift apart (section 6.3). What changes along the path is which flavour a measurement finds, not any mass. In matter the effective eigenstates change, but that is a refractive effect, not a change of mass.

**(d)** Partly. They measure the $\bar\nu_e$ flux from the $^{238}$U and $^{232}$Th chains above 1.8 MeV, which is proportional to radiogenic heat from those chains, weighted by $1/r^2$ to the detector (section 11.2). They do not see $^{40}$K (about a sixth of radiogenic heat) or $^{235}$U, they cannot see secular cooling or latent heat (the rest of the 46 TW, more than half of it in medium-Q models), and their mantle inference depends on a crustal model (problem 11). Correct statement: they constrain U and Th abundances, and hence part of the radiogenic heat.

**(e)** Not established. The CDF measurement disagrees with the Standard Model prediction by about 7$\sigma$, but it also disagrees with the ATLAS, CMS and LHCb measurements, which agree with the Standard Model (section 8.2). Without CDF the world average matches the prediction to within 1$\sigma$. An unexplained disagreement among measurements is not evidence for new physics.

### Problem 13

**(a)** With $\alpha_1=\tfrac53\alpha_Y$, i.e. $g_1^2=\tfrac53g'^2$, equality $g_1=g_2$ means $g'^2=\tfrac35g^2$, so $\sin^2\theta_W=g'^2/(g^2+g'^2)=\tfrac{3/5}{8/5}=\tfrac38$. The factor $\tfrac53$ is fixed by requiring hypercharge to be normalised like the other $SU(5)$ generators, $\operatorname{Tr}(T^aT^b)=\tfrac12\delta^{ab}$ over a $\bar{\mathbf 5}$.

**(b)** Below $M_{\text{SUSY}}$ the inverse couplings run with $b^{\text{SM}}$, above with $b^{\text{MSSM}}$. With $t_S=\ln(M_{\text{SUSY}}/m_Z)$ and $L=\ln(M_X/m_Z)$ the conditions

$$
\alpha_i^{-1}(m_Z)-\frac{b_i^{\text{SM}}t_S}{2\pi}-\frac{b_i^{\text{MSSM}}(L-t_S)}{2\pi}=\alpha_G^{-1},\qquad i=1,2,3,
$$

with $\alpha_1^{-1}=\tfrac35(1-s^2)/\alpha$ and $\alpha_2^{-1}=s^2/\alpha$, are linear in $(s^2,L,\alpha_G^{-1})$:

```python
spec = importlib.util.spec_from_file_location("gut", "modules/24-standard-model/code/04_gauge_coupling_running.py")
gut = importlib.util.module_from_spec(spec); spec.loader.exec_module(gut)
def predict(MS):
    ai, bS, bM = gut.ALPHA_INV_MZ, gut.b_SM_f, gut.b_MSSM_f
    tS = np.log(MS / gut.M_Z)
    M = np.array([[-(3/5)*ai, -bM[0]/(2*np.pi), -1], [ai, -bM[1]/(2*np.pi), -1], [0, -bM[2]/(2*np.pi), -1]])
    rhs = np.array([-(3/5)*ai, 0, -1/gut.ALPHA_S_MZ]) + (bS - bM) * tS / (2*np.pi)
    s2, L, aG = np.linalg.solve(M, rhs)
    return s2, gut.M_Z * np.exp(L), aG
```

For $M_{\text{SUSY}}=m_Z$ this reproduces script 04's MSSM result.

| $M_{\text{SUSY}}$ | $\sin^2\theta_W(m_Z)$ | $M_X$ (GeV) | $\alpha_G^{-1}$ | $\tau_p$ by (10.2) (yr) |
|---|---|---|---|---|
| $m_Z$ | 0.2309 | $2.2\times10^{16}$ | 24.3 | $4\times10^{36}$ |
| 0.5 TeV | 0.2296 | $1.8\times10^{16}$ | 25.3 | $2\times10^{36}$ |
| 1 TeV | 0.2290 | $1.6\times10^{16}$ | 25.7 | $1\times10^{36}$ |
| 3 TeV | 0.2282 | $1.4\times10^{16}$ | 26.3 | $8\times10^{35}$ |
| 10 TeV | 0.2272 | $1.3\times10^{16}$ | 27.0 | $5\times10^{35}$ |
| 100 TeV | 0.2254 | $9.5\times10^{15}$ | 28.3 | $2\times10^{35}$ |

**(c)** The prediction falls by $1.8\times10^{-3}$ per decade of $M_{\text{SUSY}}$. At one loop it lies below the measured 0.23122 for every $M_{\text{SUSY}}>m_Z$. Corrections of a few $\times10^{-3}$ from two-loop running and unknown GUT-scale thresholds are as large as the shift from one to a hundred TeV, so the data do not determine $M_{\text{SUSY}}$. They say only that superpartners within a few orders of magnitude of the TeV scale are compatible with unification, while the Standard Model alone (0.2076) is off by 0.024, about ten times the uncertainties.

**(d)** Without supersymmetry, unification needs $M_X=6.8\times10^{14}$ GeV and $\alpha_G^{-1}=41.5$, giving $\tau_p\sim10^{31}$ yr (script 04), three orders of magnitude below Super-Kamiokande's bound: minimal $SU(5)$ is excluded. The MSSM values above exceed the bound, although dimension-five operators from colour-triplet Higgsinos give faster decays such as $p\to K^+\bar\nu$ in minimal supersymmetric $SU(5)$, which constrain it separately. (10.2) omits the hadronic matrix element (from lattice QCD), the number of contributing gauge bosons, flavour mixing at the GUT scale, renormalisation of the operator from $M_X$ to 1 GeV (a factor of a few), and phase space. Each is order one to ten, and $M_X^4$ magnifies any uncertainty in $M_X$: a factor of 2 in $M_X$ is a factor of 16 in $\tau_p$.
