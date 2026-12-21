# Module 30 solutions

All numbers were computed in Python (numpy, scipy) and rounded for presentation. The code for Problems 10 and 11 is given in full and runs from the repository root with `.venv/bin/python`.

### Problem 1

(a) $K=\ln(10)/0.10=23.0$. From (1.1), $p_{\rm loc}=\tfrac12\operatorname{erfc}(3.9/\sqrt2)=4.81\times10^{-5}$. From (1.3), $p_{\rm glob}=1-(1-p_{\rm loc})^{23}=1.11\times10^{-3}$, so $Z_{\rm glob}=3.06$.

(b) With $K=115$, $p_{\rm glob}=5.5\times10^{-3}$ and $Z_{\rm glob}=2.54$. ATLAS's own estimate for the 2015 excess was about $2\sigma$ global; its scan covered a wider mass range and widths, so the trials factor was larger still.

(c) Each search has probability $1-(1-p_3)^{23}\approx23\times1.35\times10^{-3}=0.031$ of a local $3\sigma$ excess. Over 100 searches the expected number is $3.1$ a year. A single local $3\sigma$ bump is therefore what a large collaboration produces several times a year from noise; it is interesting only if it survives more data, appears in an independent experiment, or was predicted in advance.

### Problem 2

(a) By (1.4):

| Comparison | Difference | Combined $\sigma$ | $T$ |
|---|---|---|---|
| 2021 experiment vs 2020 theory | 251 | 59.4 | $4.2\sigma$ |
| Final experiment vs 2020 theory | 261.5 | 45.4 | $5.8\sigma$ |
| Final experiment vs 2025 theory | 38.5 | 63.7 | $0.60\sigma$ |

(b) $\sigma_{\rm CCHP}=\sqrt{1.22^2+1.33^2+0.70^2}=1.94$. Against Planck: $3.03/\sqrt{1.94^2+0.54^2}=1.5\sigma$. Against SH0ES: $2.65/\sqrt{1.94^2+1.04^2}=1.2\sigma$. (SH0ES against Planck is $4.8\sigma$.)

(c) The measurement improved by a factor of three and stayed put; the prediction moved by $223\times10^{-11}$, five of its own 2020 standard deviations, when the hadronic vacuum polarisation was taken from lattice QCD instead of $e^+e^-$ data. The anomaly lived in the theory's error budget, which turned out to be incomplete: the $e^+e^-$ data sets disagree with each other. Tensions are not transitive. A measurement with an uncertainty three times larger than the others can be consistent with both ends of a tension without saying which end is wrong; CCHP's value lies between them and its error bar spans the gap. The tension is resolved only if the precise local measurements are shown to share a systematic, or if a precise independent local method agrees with the CMB.

### Problem 3

(a)

| $E$ (MeV) | $\Delta_{31}$ (rad) | Fringe period $\pi/\Delta_{31}$ | Resolution $\sigma_E/E$ |
|---|---|---|---|
| 2 | 84.1 | 3.7 % | 2.1 % |
| 4 | 42.1 | 7.5 % | 1.5 % |
| 8 | 21.0 | 14.9 % | 1.1 % |

The resolution smears the phase $\Delta_{31}$ by $\sigma_\phi=\Delta_{31}\,\sigma_E/E$, which damps the $\cos2\Delta_{31}$ term of $\sin^2\Delta_{31}$ by $e^{-2\sigma_\phi^2}$: $\sigma_\phi=1.78$, 0.63, 0.22 rad and damping 0.002, 0.45, 0.91 at 2, 4 and 8 MeV. Below about 3 MeV the fringes are washed out; the information comes from 3 to 6 MeV where the flux is also largest.

(b) $(\Delta_{31}(2)-\Delta_{31}(8))/\pi=(84.1-21.0)/\pi=20$ fringes.

(c) $\Delta_{21}$ changes by $1.267\times7.5\times10^{-5}\times52\,500\times(1/2-1/8)=1.87$ rad from 2 to 8 MeV; the ordering signal is a drift of this order in the relative phase of the two fast components, and its observable part is reduced by the weights ($c_{12}^2-s_{12}^2\approx0.39$). A 1 per cent error in the energy scale shifts $\Delta_{31}$ at 4 MeV by 0.42 rad. A uniform scale error is absorbed by the fitted $\Delta m^2_{31}$, but an energy-dependent (nonlinear) one changes the phase differently across the spectrum and can mimic or cancel the ordering drift. The detector's energy nonlinearity must therefore be known to well below 1 per cent over 1–8 MeV, which is why JUNO calibrates with many sources and a secondary small-PMT system.

### Problem 4

(a) With $N_A a\epsilon/m_A=4.99\times10^{24}$ kg$^{-1}$ and $T_{1/2}=\ln2\times4.99\times10^{24}\,Mt/S$:

| $B$ | $Mt$ (kg yr) | $b$ | $S$ | $T_{1/2}$ (yr) | $m_{\beta\beta}$ (meV), $\lvert M\rvert=6.0$ to 2.5 |
|---|---|---|---|---|---|
| $5\times10^{-4}$ | 10 | 0.015 | 2.30 | $1.5\times10^{25}$ | 280–670 |
| | 100 | 0.15 | 2.30 | $1.5\times10^{26}$ | 89–212 |
| | 1000 | 1.5 | 2.30 | $1.5\times10^{27}$ | 28–67 |
| | $10^4$ | 15 | 6.35 | $5.4\times10^{27}$ | 15–35 |
| $10^{-5}$ | 10 | $3\times10^{-4}$ | 2.30 | $1.5\times10^{25}$ | 280–670 |
| | 100 | 0.003 | 2.30 | $1.5\times10^{26}$ | 89–212 |
| | 1000 | 0.03 | 2.30 | $1.5\times10^{27}$ | 28–67 |
| | $10^4$ | 0.3 | 2.30 | $1.5\times10^{28}$ | 9–21 |

Here $m_{\beta\beta}=m_e/\sqrt{G^{0\nu}g_A^4\lvert M\rvert^2T_{1/2}}$ from (3.3).

(b) The sensitivity formula switches when $1.64\sqrt b=2.3$, $b=1.97$, so at $Mt=1.97/(B\Delta E)$: 1300 kg yr for $B=5\times10^{-4}$ and 66 000 kg yr for $B=10^{-5}$. Before: $T_{1/2}\propto Mt$, $m_{\beta\beta}\propto(Mt)^{-1/2}$. After: $T_{1/2}\propto\sqrt{Mt/(B\Delta E)}$, $m_{\beta\beta}\propto(Mt)^{-1/4}$, so halving $m_{\beta\beta}$ costs a factor of 16 in exposure.

(c) Reaching 18 meV with $\lvert M\rvert=2.5$ needs $T_{1/2}=2.1\times10^{28}$ yr. At $B=5\times10^{-4}$ this requires about $1.5\times10^5$ kg yr (150 tonne-years): no. At $B=10^{-5}$ it requires $1.4\times10^4$ kg yr, slightly more than 10 tonne-years: close, and yes for all but the smallest matrix elements. The background index is the decisive design parameter.

### Problem 5

(a) $N_{hh}=36\times3000=1.08\times10^5$. Either Higgs can be the one that decays to $b\bar b$, so $\mathrm{BR}=2\times0.582\times0.00227=2.64\times10^{-3}$ and $N_{bb\gamma\gamma}=285$; $s=28.5$.

(b) $Z_A=\sqrt{2[(58.5)\ln(1.951)-28.5]}=4.6$; $s/\sqrt b=5.2$ (overestimates because $s$ is not small compared with $b$). Two identical experiments: $4.6\sqrt2=6.5$.

(c) Effects left out: systematic uncertainty on the background shape and normalisation, which caps significance when $b$ is not tiny; realistic efficiency (photon identification and $b$-tagging together are typically below 10 per cent at the required purity); and the fact that a $\kappa_\lambda$ measurement needs the signal's $m_{hh}$ shape, not only its rate, because box and triangle interfere. The published projections reach about $7\sigma$ only by combining $b\bar b\gamma\gamma$, $b\bar b\tau\tau$ and $b\bar bb\bar b$ across two experiments.

### Problem 6

(a) $\mu_A=40\times122.3/162.3=30.1$ GeV; $\mu_n=40\times0.9396/40.94=0.918$ GeV; $\sigma_A=2.2\times10^{-48}\times131^2\times(30.1/0.918)^2=4.07\times10^{-41}$ cm$^2$.

(b) $N_T=10^6/131.3\times6.022\times10^{23}=4.59\times10^{27}$ nuclei per tonne; $n_\chi=0.3/40=7.5\times10^{-3}$ cm$^{-3}$; $R=4.59\times10^{27}\times7.5\times10^{-3}\times4.07\times10^{-41}\times3\times10^7$ s$^{-1}=4.2\times10^{-8}$ s$^{-1}=1.3$ events per tonne-year.

(c) The nuclear form factor suppresses large momentum transfer, and the threshold removes recoils below a few keV, where most of the exponential recoil spectrum lies; together with the fiducial and selection efficiencies they reduce the rate by a factor of a few. A 90 % limit in a nearly background-free search is set by about 2–3 expected signal events, which is what $4.2$ tonne-years of exposure gives at this cross-section after efficiencies. While backgrounds are negligible, the limit falls as $1/\text{exposure}$; once coherent neutrino scattering (solar $^8$B at low mass, atmospheric neutrinos at high mass) contributes events with the same recoil spectrum, the improvement slows to $1/\sqrt{\text{exposure}}$ and then stalls, the neutrino fog.

### Problem 7

(a) From (4.4), $V=\tfrac{3\pi^2}{2}A_sr\,M_{\rm Pl}^4$. For $r=0.036$: $V^{1/4}=1.41\times10^{16}$ GeV, $H=4.7\times10^{13}$ GeV. For $r=10^{-3}$: $V^{1/4}=5.7\times10^{15}$ GeV, $H=7.8\times10^{12}$ GeV.

(b) $f=m_ac^2/h=20\times10^{-6}\,\text{eV}/4.136\times10^{-15}\,\text{eV s}=4.84$ GHz; $\lambda/2=3.1$ cm. The cavity's size is tied to the frequency, so its volume falls as $f^{-3}$, and the conversion power is proportional to the volume (and to $B^2$ and the quality factor, which also degrades at high frequency); scanning higher masses with one cavity also takes longer because each step covers a narrower absolute bandwidth. Hence multi-cavity, dielectric and plasma haloscope designs.

(c) $(10^{11}\ \text{eV})^4/(2.24\times10^{-3}\ \text{eV})^4=4.0\times10^{54}$, about $10^{55}$.

### Problem 8

(a) $\Delta\phi=Gm^2\tau/(\hbar d)=6.674\times10^{-11}\times10^{-28}\times2.5/(1.055\times10^{-34}\times2\times10^{-4})=0.79$ rad. Radius $R=(3m/4\pi\rho)^{1/3}=0.88\ \mu$m.

(b) $e^2/(4\pi\epsilon_0Gm^2)=3.5\times10^{10}$. One stray electron makes the electrostatic interaction $10^{10}$ times stronger than gravity; Casimir and dipole forces must be reduced by a conducting shield between the spheres, and charge neutralised exactly. The proposals include a shield; it adds its own Casimir coupling.

(c) Helium at 1 K: $\bar v=\sqrt{8k_BT/\pi m_{\rm He}}=73$ m s$^{-1}$; $\sigma_{\rm geo}=\pi R^2=2.4\times10^{-12}$ m$^2$. $\Gamma\tau<1$ requires $n<1/(\sigma_{\rm geo}\bar v\tau)=2.3\times10^9$ m$^{-3}$, a pressure $nk_BT<3\times10^{-14}$ Pa ($3\times10^{-16}$ mbar), about the best cryogenic vacuum achieved. Blackbody emission and absorption add a separate requirement on the internal temperature of the diamond.

(d) Entanglement generated by an interaction alone shows that the mediator cannot be described as a classical channel between the masses (local operations and classical communication cannot create entanglement). If gravity is the only interaction, the gravitational field must carry quantum information, for example be in a superposition of configurations sourced by the two branches. What it would not show: the existence of gravitons as propagating quanta, since the experiment is static and non-radiative and the entangling phase follows from the Newtonian potential, which in quantum field theory is the instantaneous (constraint) part of the field. Critics argue that a theory in which the Newtonian potential is an operator but radiation is classical would produce the same result. It would also not test anything at the Planck scale. It would still be the first experiment in which gravity acts on a quantum superposition as a quantum interaction, and it would exclude classical-gravity models that are consistent with everything else.

### Problem 9

(a) $\Delta h=c^2(\Delta\nu/\nu)/g$: $10^{-18}$ is 9.2 mm; $10^{-16}$ is 0.92 m.

(b) By (9.6), $L^*=(\sigma_c/\sigma_{\rm lev})^2$: 1 cm gives $(10)^2=100$ km; 2 mm gives 4 km.

(c) Shorter: levelling accumulates systematic errors (refraction, rod scale) that grow faster than $\sqrt L$; levelling cannot cross seas, and clocks measure the geopotential directly, without needing gravity along the line for conversion. Longer: a clock comparison needs a fibre link with its own noise and cost, the clocks must be transported or the link established for each site, and tidal and loading corrections at the $10^{-18}$ level must be modelled for both clocks.

### Problem 10

The script (extends script 04 by adding the drifting meter and base loops):

```python
"""Problem 10: spring gravimeter with drift and base loops vs atom gravimeter (extends script 04)."""
import numpy as np
from scipy.optimize import least_squares

G, uGal = 6.674e-11, 1e-8
rng = np.random.default_rng(10)

# Cavity and grid of script 04
M_true = 4 / 3 * np.pi * 10**3 * (-2400)
truth = np.array([12.0, -7.0, 40.0, M_true / 1e6])
xs = np.arange(-100, 100.1, 10)
X, Y = np.meshgrid(xs, xs)           # x varies fastest along a row
x, y = X.ravel(), Y.ravel()
N = x.size

def dg(x, y, x0, y0, z0, M):
    return G * M * z0 / ((x - x0) ** 2 + (y - y0) ** 2 + z0**2) ** 1.5

d_true = dg(x, y, *truth[:3], truth[3] * 1e6)

# Schedule: base, 12 stations, base, ... at 300 s per occupation
loop = np.arange(N) // 12
t_st = (np.arange(N) + loop + 1) * 300.0
t_base = np.arange(loop.max() + 2) * 13 * 300.0

def spring(rng, s_r=5 * uGal, drift=100 * uGal / 86400, q=3 * uGal / np.sqrt(3600)):
    tg = np.arange(0, t_base.max() + 600, 60.0)
    walk = np.cumsum(q * np.sqrt(60.0) * rng.standard_normal(tg.size))
    D = lambda t: drift * t + np.interp(t, tg, walk)
    obs = d_true + D(t_st) + s_r * rng.standard_normal(N)
    base = D(t_base) + s_r * rng.standard_normal(t_base.size)
    return obs - np.interp(t_st, t_base, base)

def atom(rng, s=3.07 * uGal):
    return d_true + s * rng.standard_normal(N)

def fit(d, s):
    r = lambda p: (dg(x, y, p[0], p[1], p[2], p[3] * 1e6) - d) / s
    return least_squares(r, [10, -5, 38, -9.5], x_scale=[10, 10, 10, 1]).x

E = np.array([spring(rng) - d_true for _ in range(300)])
s_sp = E.std()
c_in = np.corrcoef(E[:, 1], E[:, 5])[0, 1]     # same loop
c_out = np.corrcoef(E[:, 1], E[:, 40])[0, 1]   # different loops
print(f"spring station error {s_sp/uGal:.2f} uGal; corr same loop {c_in:.2f}, other loop {c_out:.2f}")

P_sp = np.array([fit(spring(rng), s_sp) for _ in range(200)])
P_at = np.array([fit(atom(rng), 3.07 * uGal) for _ in range(200)])
for name, P in (("spring", P_sp), ("atom", P_at)):
    print(name, "sd (x0,y0,z0 m; M 1e6 kg):", np.round(P.std(0, ddof=1), 2),
          "bias:", np.round(P.mean(0) - truth, 2))
assert s_sp > 3.07 * uGal and P_sp[:, 2].std() > P_at[:, 2].std()

dM = 4 / 3 * np.pi * (10.5**3 - 10**3) * (-2400)
print(f"growth: dM = {dM:.3g} kg, peak change {G*dM/40**2/uGal:.2f} uGal")
```

Output (seed 10):

```
spring station error 6.55 uGal; corr same loop 0.28, other loop -0.07
spring sd (x0,y0,z0 m; M 1e6 kg): [1.46 3.4  3.77 1.49] bias: [ 0.2   0.03  0.12 -0.1 ]
atom sd (x0,y0,z0 m; M 1e6 kg): [0.66 0.6  0.89 0.28] bias: [-0.13  0.12 -0.04  0.01]
growth: dM = -1.58e+06 kg, peak change -6.61 uGal
```

(a) After drift correction the spring station error is 6.5 $\mu$Gal, twice the atom gravimeter's 3.1 $\mu$Gal, and errors are positively correlated within a loop (0.28; same base readings and drift path) and uncorrelated between loops. Biases are within about two Monte Carlo standard errors of zero (the standard error of a mean of 200 fits is the sd divided by 14).

(b)

| Parameter | Spring sd | Atom sd |
|---|---|---|
| $x_0$ (m) | 1.5 | 0.66 |
| $y_0$ (m) | 3.4 | 0.60 |
| $z_0$ (m) | 3.8 | 0.89 |
| $M$ ($10^6$ kg) | 1.5 | 0.28 |

The spring survey is worse by a factor of 2 to 5, more than the factor 2 in station noise, because the drift residuals are correlated.

(c) Loops run along rows of constant $y$ (12 consecutive stations in $x$). The interpolated drift error is nearly common to a loop, so each row is shifted by a random offset. Row offsets look like a gradient in $y$, which trades off against $y_0$ and, through the anomaly's width, against $z_0$ and $M$. Within a row the offset is common to all stations and does not move $x_0$. A survey designer would interleave loops in both directions or repeat stations between loops.

(d) $\Delta M=-1.58\times10^6$ kg changes the peak by $-6.6\ \mu$Gal. A repeat atom survey has 3.1 $\mu$Gal per station, $\sqrt2\times3.1=4.3\ \mu$Gal per difference, and the change is spread over tens of stations, so it is detectable (a fit of the difference map has a signal-to-noise of several). With the spring meter the station difference noise is 9 $\mu$Gal and correlated, and in practice the meter's calibration factor and tares between campaigns add further uncertainty; it detects the growth only marginally. This is the case for absolute instruments in time-lapse work.

### Problem 11

The script (reproduces script 02's flux, cross-section and smearing, and adds the fit):

```python
"""Problem 11: Asimov Delta chi^2 between orderings for a JUNO-like spectrum (extends script 02)."""
import numpy as np
from scipy.special import erf

k, L = 1.26693, 52.5e3
s12, s13, dm21, dm31_NO = 0.307, 0.0220, 7.50e-5, 2.530e-3
c12 = 1 - s12
dmee = c12 * dm31_NO + s12 * (dm31_NO - dm21)          # |Delta m^2_ee|
dm31_IO_eq = -(dmee - s12 * dm21)                       # IO value with equal |Delta m^2_ee|

def p_ee(E, dm31):
    dm32 = dm31 - dm21
    D21, D31, D32 = (k * dm * L / E for dm in (dm21, dm31, dm32))
    return (1 - (1 - s13) ** 2 * 4 * s12 * c12 * np.sin(D21) ** 2
            - 4 * s13 * (1 - s13) * (c12 * np.sin(D31) ** 2 + s12 * np.sin(D32) ** 2))

E = np.linspace(1.85, 9.5, 4000)                         # neutrino energy, MeV
Ee = E - 1.293
w = np.exp(0.870 - 0.160 * E - 0.0910 * E**2) * Ee * np.sqrt(np.clip(Ee**2 - 0.511**2, 0, None))
Evis = Ee + 0.511
edges = np.arange(1.0, 8.0 + 1e-9, 0.02)

def spectrum(dm31, a):
    raw = w * p_ee(E, dm31)
    sig = a * np.sqrt(Evis)
    cdf = 0.5 * (1 + erf((edges[None, :] - Evis[:, None]) / (np.sqrt(2) * sig[:, None])))
    out = (raw[:, None] * np.diff(cdf, axis=1)).sum(0)
    return out / out.sum()

def dchi2(N, a, half=1.5e-4, n=301):
    d = N * spectrum(dm31_NO, a)
    grid = np.linspace(dm31_IO_eq - half, dm31_IO_eq + half, n)
    c = []
    for dm in grid:
        m = spectrum(dm, a)
        norm = m.sum() / np.sum(m**2 / d)                  # analytic best normalisation
        c.append(np.sum((d - norm * m) ** 2 / d))
    c = np.array(c)
    i = c.argmin()
    assert 0 < i < n - 1, "minimum at scan edge"
    return c[i], grid[i]

for N in (1e4, 3e4, 1e5):
    c, dm = dchi2(N, 0.03)
    print(f"a=3%  N={N:.0e}: dchi2={c:.2f}, best IO dm31={dm:.5e} (equal-dmee value {dm31_IO_eq:.5e})")
for a in (0.02, 0.04, 0.05):
    print(f"a={a:.0%} N=1e5: dchi2={dchi2(1e5, a)[0]:.2f}")
c3 = dchi2(1e5, 0.03)[0]
N9 = 9 / c3 * 1e5
print(f"N for dchi2=9: {N9:.3g} events = {N9/47/365.25:.1f} yr at 47/day")
assert abs(dchi2(3e4, 0.03)[0] / (0.3 * c3) - 1) < 1e-6    # Asimov dchi2 is linear in N
```

Output:

```
a=3%  N=1e+04: dchi2=1.20, best IO dm31=-2.50195e-03 (equal-dmee value -2.48395e-03)
a=3%  N=3e+04: dchi2=3.59, best IO dm31=-2.50195e-03 (equal-dmee value -2.48395e-03)
a=3%  N=1e+05: dchi2=11.95, best IO dm31=-2.50195e-03 (equal-dmee value -2.48395e-03)
a=2% N=1e5: dchi2=41.33
a=4% N=1e5: dchi2=3.01
a=5% N=1e5: dchi2=0.76
N for dchi2=9: 7.53e+04 events = 4.4 yr at 47/day
```

(a) $\Delta\chi^2=1.2$, 3.6 and 12.0 for $N=10^4$, $3\times10^4$, $10^5$: for Asimov data $\Delta\chi^2\propto N$ exactly. The best IO fit is at $\lvert\Delta m^2_{31}\rvert=2.502\times10^{-3}$ eV$^2$, inside the scan and $1.8\times10^{-5}$ eV$^2$ above the equal-$\Delta m^2_{ee}$ value: the fit uses the freedom in $\Delta m^2_{31}$ to match the fringes where the statistics are largest, near 4 MeV, not on average.

(b) At $N=10^5$: 41 (2 %), 12 (3 %), 3.0 (4 %), 0.8 (5 %). Each per-cent of resolution costs roughly a factor of 3 to 4 in $\Delta\chi^2$, because the smearing suppresses the fast term as $e^{-2\sigma_\phi^2}$ with $\sigma_\phi\propto a$ (Problem 3). This is why the 3 per cent specification is the central design requirement of JUNO.

(c) $\Delta\chi^2=9$ needs $7.5\times10^4$ events, 4.4 years at 47 per day. Effects ignored that slow the real experiment: reactor cores at several different baselines (the Taishan and Yangjiang cores differ by a few hundred metres, which partially washes out the fringes); energy-scale nonlinearity with its uncertainty (Problem 3); backgrounds (cosmogenic $^9$Li/$^8$He, geoneutrinos, accidentals); uncertainty in the reactor spectrum's fine structure; and the $\sqrt{\Delta\chi^2}\neq Z$ subtleties of testing two discrete hypotheses. JUNO's own projections are about $3\sigma$ in six years alone; combination with $\Delta m^2_{\mu\mu}$ from accelerator experiments, which differs between orderings, speeds this up.

### Problem 12

(a) $3\sigma$ on 2 $\mu$Gal needs $\sigma=0.67\ \mu$Gal: $\tau=(50/0.67)^2=5.6\times10^3$ s, about 1.6 hours. Statistical noise is not the limitation; systematics are.

(b) Infinite slab: $2\pi G\times40\times20=33.5\ \mu$Gal. Disc at 3 km depth: 1.7 $\mu$Gal for $R=1$ km, 5.6 $\mu$Gal for $R=2$ km; 2 $\mu$Gal needs $R\approx1.1$ km. A laterally extensive aquifer with the stated loss would give 34 $\mu$Gal regardless of its depth (the Bouguer slab is depth independent), so the claimed 2 $\mu$Gal is inconsistent with the stated depletion unless the aquifer is a lens about 1 km across directly below the station. More fundamentally, a single-station series has no depth resolution: 2 $\mu$Gal is also 4.8 cm of water anywhere in a laterally extensive near-surface layer ($41.9\ \mu$Gal per metre of water), or a 0.5 m water-table drop at a specific yield of 0.1. "3 km down" cannot come from these data.

(c) Effects of a few $\mu$Gal per year: (1) soil moisture and shallow groundwater, $41.9\ \mu$Gal per metre of water equivalent, so a few cm between wet and dry years; (2) vertical land motion, $-3.1\ \mu$Gal per cm (free air) or about $-2\ \mu$Gal per cm with the Bouguer term, and pumping-induced subsidence of centimetres per year is common and has the opposite sign; (3) atmospheric mass, about $-0.3\ \mu$Gal per hPa, with interannual mean-pressure changes of a few hPa and a global-atmosphere part not captured by local admittance; (4) polar motion, up to about 10 $\mu$Gal peak-to-peak at mid-latitudes on annual and Chandler periods, plus ocean and hydrological loading; (5) instrument systematics: the absolute accuracy of field atom gravimeters is a few $\mu$Gal, and a year-to-year change in alignment, Coriolis compensation or laser wavefront can produce 1–2 $\mu$Gal.

(d) It fails the reproduction question (one instrument, one station, no independent method) and, implicitly, the systematics question: no vertical-motion, hydrological or loading model is mentioned. Credible versions: GNSS at the station for vertical motion; repeated readings with a second absolute instrument; a network or profile of stations to see the spatial pattern expected from the aquifer's geometry; well observations of head and a hydrological model of the near surface; and a joint interpretation in which depth comes from the spatial wavelength of the signal, not from a single time series.

### Problem 13

(a) $V=\tfrac\pi6(2\ \mu\text{m})^3=4.19\times10^{-18}$ m$^3$, $m=2.09\times10^{-13}$ A m$^2$. By (9.7), $B_{\rm peak}=\mu_0m/(2\pi d^3)=4.19\times10^{-5}$ T $=42\ \mu$T at 10 $\mu$m. Pixel noise $20/2=10\ \mu$T$/\sqrt{\text{Hz}}$, so the single-pixel signal-to-noise in 1 s is 4.2 (and much higher using the several pixels the peak covers).

(b) In 100 s the noise is 1 $\mu$T; $5\sigma$ is 5 $\mu$T; $m_{\rm min}=2\pi d^3B/\mu_0=2.5\times10^{-14}$ A m$^2$, an eighth of this grain's moment.

(c) $d=10\ \mu\text{m}\times(42/5)^{1/3}=20\ \mu$m. Since $B\propto d^{-3}$ and the required time $\propto B^{-2}$, doubling the standoff costs a factor of 64 in integration time, while doubling the time gains only $\sqrt2$. Grains deeper in a 30 $\mu$m thin section, a rough polish or a thick NV layer cost far more than any feasible integration buys; QDM sample preparation is about getting the grains within a few micrometres of the diamond.

### Problem 14

(a) $\gamma\,\delta X/X=0.12$, so $Z^2/(0.12)^2=625$ muons are needed. The rate is $\Phi A\Delta\Omega\epsilon=0.05\times10\times5\times10^{-3}\times0.9=2.25\times10^{-3}$ s$^{-1}$, so by (9.9) $t=2.8\times10^5$ s $=3.2$ days. (This assumes the reference flux without the change is known much better, for example from a long baseline before the change.)

(b) In 7 days ($1.36\times10^3$ muons), $\delta X/X=3/(4\sqrt{1361})=0.020$ at $3\sigma$.

(c) $M=\pi\times25^2\times200\times(-250)=-9.8\times10^7$ kg; $\Delta g=GM/(300\ \text{m})^2=-7.3\ \mu$Gal. A continuously recording atom or superconducting gravimeter measures this to $\sim1\ \mu$Gal in an hour at a quiet site, so gravity gives the better time resolution, although volcanic tremor, tilts and summit weather degrade it in practice. But gravity integrates over all directions with a $1/r^2$ weight and cannot tell a shallow small change from a deep large one, while muography sees direction but not position along the line of sight. Their kernels are complementary: muography's line integrals constrain the lateral structure and gravity constrains depth and total mass, so a joint inversion is better conditioned than either (Capstone F).
