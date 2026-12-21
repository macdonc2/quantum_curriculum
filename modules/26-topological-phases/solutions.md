# Module 26: Solutions

Numerical values were computed with `scipy.constants` (CODATA 2018 values, exact $h$ and $e$) and, for Problems 10–12, with extensions of the module's scripts; the code used is described in each solution.

---

### Problem 1. The massive Dirac fermion and half-integer Chern numbers

**(a)** Here $\mathbf{d} = (\hbar vk_x,\ \hbar vk_y,\ m)$, so $\partial_{k_x}\mathbf{d} = (\hbar v,0,0)$, $\partial_{k_y}\mathbf{d} = (0,\hbar v,0)$ and $\partial_{k_x}\mathbf{d}\times\partial_{k_y}\mathbf{d} = (0,0,\hbar^2v^2)$. Since $\hat{\mathbf{d}}\cdot(\partial_x\hat{\mathbf{d}}\times\partial_y\hat{\mathbf{d}}) = \mathbf{d}\cdot(\partial_x\mathbf{d}\times\partial_y\mathbf{d})/\lvert\mathbf{d}\rvert^3$ (the terms from differentiating $1/\lvert\mathbf{d}\rvert$ are parallel to $\mathbf{d}$ and drop out of the triple product), (1.4) gives

$$
\Omega_-(k) = \frac{1}{2}\,\frac{m\,\hbar^2v^2}{\bigl(\hbar^2v^2k^2+m^2\bigr)^{3/2}} .
$$

It has units of $\text{m}^2$ (J·J² m²/J³). At $k=0$, $\Omega_-(0) = \hbar^2v^2/(2m\lvert m\rvert)$: the curvature is concentrated within $k\lesssim\lvert m\rvert/\hbar v$ of the band minimum, and becomes a delta function as $m\to0$.

**(b)** With $u = \hbar^2v^2k^2$, $d^2k = 2\pi k\,dk = \pi\,du/(\hbar^2v^2)$:

$$
C_- = \frac{1}{2\pi}\int_0^\infty\frac{m\hbar^2v^2}{2(\hbar^2v^2k^2+m^2)^{3/2}}\,2\pi k\,dk
= \frac{m}{4}\int_0^\infty\frac{du}{(u+m^2)^{3/2}} = \frac{m}{4}\cdot\frac{2}{\lvert m\rvert} = \frac12\operatorname{sgn}(m).
$$

**(c)** The integer theorem of Section 1.2 applies to a closed (compact) parameter space such as the Brillouin torus. The plane is not closed: $\hat{\mathbf{d}}$ tends to the equator of the sphere as $k\to\infty$ and covers only a hemisphere, solid angle $2\pi$, giving $\tfrac12$. In a lattice model the Dirac cone is only the low-energy part of a band; the rest of the band contributes the remaining curvature, and lattice Dirac points come in pairs (fermion doubling). In the Haldane model the two Dirac points $K$, $K'$ have opposite chirality, so each contributes $\tfrac12 s\operatorname{sgn}(\text{mass})$ with $s = \mp1$; the sum is an integer, 0 when the masses have the same sign and $\pm1$ when they differ. That is how (4.4) is assembled (Problem 5).

---

### Problem 2. The quantum Hall effect in graphene

**(a)** Each Landau level holds $4eB/h$ states per unit area (spin and valley). At charge neutrality the $n=0$ level is half filled (it is shared by electrons and holes), so the Fermi level lies in the gap above $n=0$ when $2eB/h$ extra electrons have been added, in the gap above $n=1$ when $6eB/h$ have been added, and so on: $\nu = \pm4(N+\tfrac12) = \pm2,\pm6,\pm10,\dots$ The plateaus are at $\lvert\sigma_{xy}\rvert = 4(N+\tfrac12)e^2/h$, the "half-integer" quantum Hall effect, whose offset is the Berry phase $\pi$ of the Dirac cones (equivalently, the zero-energy Landau level). Hall resistances:

| $\nu$ | $R_{xy} = h/(\nu e^2)$ |
|---|---|
| 2 | 12 906.40 Ω |
| 6 | 4 302.13 Ω |
| 10 | 2 581.28 Ω |

**(b)** $B = n_sh/(2e) = 4.14$ T. $E_1-E_0 = \sqrt{2e\hbar v_F^2B} = 73.8$ meV. In GaAs at the same field $\hbar\omega_c = \hbar eB/m^* = 7.15$ meV, ten times smaller; graphene's gap grows as $\sqrt B$ and is large because the Dirac velocity is high.

**(c)** $E_1(45\ \text{T}) = 243$ meV, while $k_BT = 25.9$ meV at 300 K: the ratio is 9.4, enough to suppress thermal activation across the gap ($e^{-E_1/2k_BT}\approx0.9\%$ for the $\nu=2$ plateau, whose gap is $E_1-E_0$) and to see a plateau. For GaAs at 45 T, $\hbar\omega_c = 77.8$ meV, a third of graphene's gap, and the quantum Hall effect is not observed at room temperature; mobility also falls strongly with temperature in GaAs.

---

### Problem 3. SSH end states

**(a)** On a half-infinite chain with sites $A_1,B_1,A_2,\dots$, the eigenvalue equations are

$$
E\psi_{A,1} = v\psi_{B,1},\qquad E\psi_{A,n} = v\psi_{B,n}+w\psi_{B,n-1}\ (n\ge2),\qquad E\psi_{B,n} = v\psi_{A,n}+w\psi_{A,n+1}.
$$

At $E=0$ with $\psi_{B,n}=0$ for all $n$, the $A$ equations are satisfied identically, and the $B$ equations require $v\psi_{A,n}+w\psi_{A,n+1} = 0$, so $\psi_{A,n} = (-v/w)^{n-1}\psi_{A,1}$, which is (3.3). It is normalisable iff $v<w$. The weight on $B$ is zero by construction; chiral symmetry guarantees that a zero mode can be chosen to live on one sublattice, because $\sigma_z$ maps the $E$ eigenspace to the $-E$ eigenspace, hence the zero-energy space to itself.

**(b)** $\lvert\psi_{A,n}\rvert^2\propto(v/w)^{2n} = e^{-2n\ln(w/v)}$, so $\xi = 1/\ln(w/v)$ unit cells: $\xi = 1/\ln2 = 1.44$ cells for $v/w=0.5$ and $\xi = 1/\ln1.25 = 4.48$ cells for $v/w = 0.8$. The localisation length diverges as $v\to w$, where the gap closes.

**(c)** Hopping $A\to A$ and $B\to B$ breaks chiral (sublattice) symmetry: $\sigma_zH(k)\sigma_z\ne-H(k)$ because the new term is proportional to the identity, $2t'\cos k\,\mathbb{1}$. To first order the end state's energy shifts by

$$
E^{(1)} = \langle\psi\vert H'\vert\psi\rangle = 2t'\sum_n\psi_{A,n}\psi_{A,n+1} = 2t'\left(-\frac{v}{w}\right),
$$

using $\sum_n\psi_{A,n}\psi_{A,n+1} = \lvert\psi_{A,1}\rvert^2r/(1-r^2)$ with $r = -v/w$ and normalisation $\lvert\psi_{A,1}\rvert^2 = 1-r^2$. The end states survive for small $t'$ (they are still bound states in the gap), but they are no longer pinned at zero energy, and nothing prevents a larger $t'$ or other perturbations from pushing them into a band. The identity term does not change $\mathbf{d}(k)$, so the winding number can still be computed, but it no longer protects anything: the pinning of the end states at $E=0$ relied on chiral symmetry, which is gone. Equivalently, the SSH chain with $t'\ne0$ is in class AI (time reversal only), where one-dimensional insulators have no topological invariant.

---

### Problem 4. Hall conductances of the Hofstadter butterfly

**(a)** $\alpha = 1/3$ ($p=1$, $q=3$). Gap $r=1$: $1 = 3s+t$ with $\lvert t\rvert\le1$ gives $t=1$, $s=0$. Gap $r=2$: $2 = 3s+t$ gives $t=-1$, $s=1$. So $\sigma_{xy} = +1$ and $-1$ in units of $e^2/h$. From (1.6), $\sigma_{xy}^{(r)} = -\sum_{n\le r}C_n$: $C_1 = -1$, $C_1+C_2 = 1\Rightarrow C_2 = 2$, and $C_3 = -(C_1+C_2) = -1$ since the total is zero. Chern numbers $(-1,2,-1)$.

**(b)** $\alpha = 2/5$:

| $r$ | equation $r = 5s+2t$ | $t_r$ | $s_r$ | $\sigma_{xy}$ ($e^2/h$) |
|---|---|---|---|---|
| 1 | $1 = 5\cdot1+2\cdot(-2)$ | $-2$ | 1 | $-2$ |
| 2 | $2 = 5\cdot0+2\cdot1$ | 1 | 0 | 1 |
| 3 | $3 = 5\cdot1+2\cdot(-1)$ | $-1$ | 1 | $-1$ |
| 4 | $4 = 5\cdot0+2\cdot2$ | 2 | 0 | 2 |

The band Chern numbers follow from successive differences, $C_r = -(\sigma^{(r)}-\sigma^{(r-1)})$: $(2,-3,2,-3,2)$, summing to zero. Script 03 obtains exactly these by the FHS method.

**(c)** With $r$ of 5 subbands filled the density is $r/5$ per plaquette: $1/5, 2/5, 3/5, 4/5$. Compare $s_r+t_r\alpha$: $1-2(0.4) = 0.2$, $0+0.4 = 0.4$, $1-0.4 = 0.6$, $0+0.8 = 0.8$. Agreement. Along a gap the integers are fixed, so $n a^2 = s_r+t_r\alpha$ with $\alpha = QBa^2/h$, and the charge density is $\rho = Qn = Q(s_r+t_r\alpha)/a^2$. Streda's formula gives $\sigma_{xy} = \partial\rho/\partial B = Qt_r\,(Qa^2/h)/a^2 = t_rQ^2/h$.

**(d)** For $\alpha = -1/3$ ($p=-1$): $1 = 3s-t$ gives $t = -1$; $2 = 3s-t$ gives $t = 1$. The Hall conductances are $-1$ and $+1$: reversing the field reverses every Hall conductance, as it must. For electrons in $B>0$ near the band bottom the lowest gap gives $\sigma_{xy} = -e^2/h$, agreeing with the Drude sign of Section 2.1.

---

### Problem 5. The Haldane model phase diagram

**(a)** $\mathbf{K}\cdot\boldsymbol\delta_1 = 0$, $\mathbf{K}\cdot\boldsymbol\delta_2 = \frac{4\pi}{3\sqrt3}\cdot\frac{\sqrt3}{2} = \frac{2\pi}{3}$, $\mathbf{K}\cdot\boldsymbol\delta_3 = -\frac{2\pi}{3}$, so $d_x+id_y = t_1(1+e^{2\pi i/3}+e^{-2\pi i/3}) = 0$; the same holds at $-\mathbf{K}$. The second-neighbour vectors are $\mathbf{b}_1 = (\sqrt3,0)$, $\mathbf{b}_2 = (-\tfrac{\sqrt3}{2},-\tfrac32)$, $\mathbf{b}_3 = (-\tfrac{\sqrt3}{2},\tfrac32)$, giving $\mathbf{K}\cdot\mathbf{b}_i = 4\pi/3,\ -2\pi/3,\ -2\pi/3$ and $\sum_i\sin(\mathbf{K}\cdot\mathbf{b}_i) = 3\times(-\tfrac{\sqrt3}{2}) = -\tfrac{3\sqrt3}{2}$. At $\mathbf{K}'$ the sum is $+\tfrac{3\sqrt3}{2}$. Hence $d_z(\mathbf{K}) = M+3\sqrt3\,t_2\sin\phi$ and $d_z(\mathbf{K}') = M-3\sqrt3\,t_2\sin\phi$.

**(b)** Expanding $e^{i(\mathbf{K}+\mathbf{q})\cdot\boldsymbol\delta_i}\approx e^{i\mathbf{K}\cdot\boldsymbol\delta_i}(1+i\mathbf{q}\cdot\boldsymbol\delta_i)$ and using (a), $d_x+id_y\approx it_1\sum_ie^{i\mathbf{K}\cdot\boldsymbol\delta_i}\,\mathbf{q}\cdot\boldsymbol\delta_i$. With the phases $1, e^{2\pi i/3}, e^{-2\pi i/3}$ for $i = 1,2,3$:

$$
\sum_ie^{i\mathbf{K}\cdot\boldsymbol\delta_i}\delta_{i,x} = \tfrac{\sqrt3}{2}\bigl(e^{2\pi i/3}-e^{-2\pi i/3}\bigr) = \tfrac32i,
\qquad
\sum_ie^{i\mathbf{K}\cdot\boldsymbol\delta_i}\delta_{i,y} = 1-\tfrac12\bigl(e^{2\pi i/3}+e^{-2\pi i/3}\bigr) = \tfrac32 .
$$

So $d_x+id_y\approx it_1(\tfrac32iq_x+\tfrac32q_y) = \tfrac32t_1(-q_x+iq_y)$: $(d_x,d_y) = \tfrac32t_1(-q_x,\ q_y)$, with Jacobian determinant $-\tfrac94t_1^2<0$. At $\mathbf{K}' = -\mathbf{K}$ the phases are conjugated, the $x$ sum becomes $-\tfrac32i$ and the $y$ sum stays $\tfrac32$, so $(d_x,d_y) = \tfrac32t_1(q_x,\ q_y)$ with determinant $+\tfrac94t_1^2$. Opposite orientations: opposite chiralities. (A numerical check: evaluating $d_x,d_y$ at $\mathbf{K}+\mathbf{q}$ for small $\mathbf{q}$ reproduces these matrices.)

**(c)** Near a Dirac point with $(d_x,d_y) = J\mathbf{q}$, Problem 1 with the map's orientation included gives the lower band a contribution $\tfrac12\operatorname{sgn}(\det J)\operatorname{sgn}(d_z)$: a reflection of the $\mathbf{q}$ plane reverses the sign of the solid angle swept. Hence

$$
C_- = \tfrac12\operatorname{sgn}d_z(\mathbf{K}')-\tfrac12\operatorname{sgn}d_z(\mathbf{K}) = \tfrac12\Bigl[\operatorname{sgn}\bigl(M-3\sqrt3\,t_2\sin\phi\bigr)-\operatorname{sgn}\bigl(M+3\sqrt3\,t_2\sin\phi\bigr)\Bigr],
$$

which is (4.4). Strictly, this sum of half-integers is justified as follows: the curvature away from the Dirac points varies continuously with $M$ and $\phi$, so $C_-$ can change only when a Dirac mass changes sign, and then by $\pm1$ as computed; for $\lvert M\rvert\gg t_2$ both masses have the sign of $M$, the bands are nearly sublattice-polarised, and $C_-=0$, which fixes the constant. Phase diagram: two lobes bounded by $M = \pm3\sqrt3\,t_2\sin\phi$, with $C_- = -1$ in the lobe $0<\phi<\pi$, $C_- = +1$ in the lobe $-\pi<\phi<0$, and $C_- = 0$ outside; the lobes pinch off at $\phi = 0,\pm\pi$, where time reversal is restored. Script 01 reproduces this, including the sign, on both a skewed and a Cartesian $\mathbf{k}$ grid.

**(d)** A Chern insulator requires $\lvert M\rvert<3\sqrt3\lvert t_2\sin\phi\rvert$: the time-reversal-breaking mass must beat the inversion-breaking mass at one valley. In hBN, $M\approx2$ eV and $t_2\sin\phi=0$, so it is a trivial insulator. A complex $t_2$ with zero net flux requires broken time reversal at the scale of the lattice: a staggered magnetic field with a flux of order a flux quantum per unit cell area ($\sim h/e$ per $0.05\ \text{nm}^2$, of order $10^5$ T), or magnetic order with strong spin–orbit coupling. Real Chern insulators therefore use magnetic dopants or intrinsic magnetism (Section 4.3), or Floquet driving in cold atoms.

---

### Problem 6. Edge states of an HgTe quantum well

**(a)** $M/B = (-10)/(-686)>0$: inverted, topological. The bulk gap at $\mathbf{k}=0$ is $2\lvert M\rvert = 20$ meV.

**(b)** With $k_y\to-i\partial_y$, $-k_y\sigma_y\to i\sigma_y\partial_y$ and $k^2\to k_x^2-\partial_y^2$. At $k_x = 0$ and $E=0$, acting on $\chi e^{-\lambda y}$:

$$
\bigl[-iA\lambda\,\sigma_y+(M+B\lambda^2)\,\sigma_z\bigr]\chi = 0 .
$$

Multiplying by $\sigma_z$ and using $\sigma_z\sigma_y = -i\sigma_x$ gives $\bigl[(M+B\lambda^2)-A\lambda\sigma_x\bigr]\chi = 0$, so $\chi$ is an eigenvector of $\sigma_x$, $\sigma_x\chi = s\chi$, and $B\lambda^2-sA\lambda+M = 0$. Its roots satisfy $\lambda_1\lambda_2 = M/B$ and $\lambda_1+\lambda_2 = sA/B$. The boundary condition $\psi(0)=0$ needs a combination $\chi(e^{-\lambda_1y}-e^{-\lambda_2y})$ of two decaying solutions with the *same* $\chi$, so both roots must have positive real part: this needs $\lambda_1\lambda_2 = M/B>0$ and $s = \operatorname{sgn}(A/B)$. If $M/B<0$ one root is negative and no edge state exists.

**(c)** Here $s = \operatorname{sgn}(365/(-686)) = -1$ and $\lambda = [sA\pm\sqrt{A^2-4BM}]/(2B) = [-365\pm325.2]/(-1372)\ \text{nm}^{-1}$, so $\lambda_1 = 0.503\ \text{nm}^{-1}$ and $\lambda_2 = 0.0290\ \text{nm}^{-1}$: decay lengths 2.0 nm and 34.5 nm. The longer one sets the edge-state width. At nonzero $k_x$, the added term $Ak_x\sigma_x$ acts on $\chi$ as $sAk_x$, and the $-Bk_x^2\sigma_z$ term only shifts $M\to M-Bk_x^2$ (changing $\lambda$ slightly), so $E = sAk_x$ exactly in this $D=0$ model. The edge velocity is $\lvert A\rvert/\hbar = 365\ \text{meV nm}/\hbar = 5.5\times10^5$ m/s.

**(d)** $\sqrt{1-D^2/B^2} = \sqrt{1-(512/686)^2} = 0.666$, so $v = 3.7\times10^5$ m/s. The other block is $h_\downarrow(\mathbf{k}) = h_\uparrow^*(-\mathbf{k})$, the time-reversed partner, so its edge state at $k_x$ is the Kramers partner of the spin-up state at $-k_x$ and has the opposite velocity. The two form a helical pair: spin up right-moving, spin down left-moving, on the same edge.

---

### Problem 7. Coastal Kelvin waves as boundary modes

**(a)** With $v\equiv0$, (12.1) becomes $\partial_t\eta+H\partial_xu = 0$, $\partial_tu = -g\partial_x\eta$, $fu = -g\partial_y\eta$. The first two give the non-dispersive wave equation along $x$, so $\omega = sck$ with $s = \pm1$, and for $e^{i(kx-\omega t)}$, $u = (gk/\omega)\eta = (g/sc)\eta$. The third then gives $\partial_y\eta = -(fs/c)\eta$, so $\eta\propto e^{-fsy/c}$. For fluid in $y<0$ the solution must decay as $y\to-\infty$, which requires $fs<0$, so $s = -1$ for $f>0$: $\omega = -ck$. With $\omega>0$ this means $k<0$: the wave propagates westward (in $-x$), with the coast (to the north) on its right. This is the northern-hemisphere rule: Kelvin waves travel with the coast on the right. The decay length is $c/f$, the Rossby radius of deformation.

**(b)** $f = 2\Omega_E\sin50° = 1.117\times10^{-4}\ \text{s}^{-1}$, $c = \sqrt{gH} = 24.3$ m/s, decay length $c/f = 217$ km. The M$_2$ wavelength is $c\times12.42\ \text{h} = 1085$ km. In a channel narrower than the Rossby radius the cross-channel amplitude gradient is still visible: the tide propagating up the English Channel has the French coast on its right, consistent with the larger tidal ranges on that side (the real Channel tide is a superposition of incident and reflected Kelvin waves).

**(c)** In script 04 the northern wall ($y = +L$, $f>0$, fluid to the south) is exactly case (a): its coastal Kelvin wave has $\omega = -ck$, so with $\omega>0$ it has negative group velocity and crosses any positive frequency level going down as $k$ increases: contribution $-1$. At the southern wall ($y=-L$, $f<0$, fluid to the north) the mirror image $y\to-y$, $f\to-f$ of (a) applies: again $\omega = -ck$, westward, contribution $-1$. Total $-2$. In topological language, each wall is an interface between the rotating fluid and an "empty" region, and the counts from all interfaces of a closed domain must sum to zero, because the spectral flow of the whole (finite, Hermitian) problem across a gap of the full spectrum vanishes.

---

### Problem 8. The plasma analogy and the quasihole charge

**(a)** $\lvert\Psi_m\rvert^2 = \prod_{i<j}\lvert z_i-z_j\rvert^{2m}\exp(-\sum_k\lvert z_k\rvert^2/2\ell_B^2) = \exp\bigl[2m\sum_{i<j}\ln\lvert z_i-z_j\rvert-\sum_k\lvert z_k\rvert^2/2\ell_B^2\bigr]$. Writing this as $e^{-\beta U}$ with $\beta = 2/m$ requires $U = -m^2\sum_{i<j}\ln\lvert z_i-z_j\rvert+(m/4\ell_B^2)\sum_k\lvert z_k\rvert^2$, which is (7.2) (the $\ln\ell_B$ in the README makes the argument dimensionless and only adds a constant).

**(b)** The pair term $-m^2\ln r_{ij}$ is the interaction of two charges $Q = m$. A particle of charge $m$ in the potential $\pi\rho_br^2/2$ of a background has energy $m\pi\rho_br^2/2$; matching $m\lvert z\rvert^2/4\ell_B^2$ gives $\rho_b = 1/(2\pi\ell_B^2)$. Local neutrality, $m\,n = \rho_b$, gives the particle (electron) density $n = 1/(2\pi m\ell_B^2)$, and since a full Landau level has density $1/(2\pi\ell_B^2)$, $\nu = 1/m$.

**(c)** $\lvert\prod_i(z_i-w)\rvert^2 = \exp(2\sum_i\ln\lvert z_i-w\rvert) = \exp[-\beta(-m\sum_i\ln\lvert z_i-w\rvert)]$, so $U$ gains $-m\cdot1\cdot\sum_i\ln\lvert z_i-w\rvert$: the interaction of each plasma particle (charge $m$) with a fixed impurity of charge 1 at $w$. A plasma in its liquid phase screens it perfectly by depleting plasma charge 1 near $w$, which is $1/m$ of a particle, i.e. $1/m$ of an electron. Removing $1/m$ of an electron (charge $-e$) leaves a net charge $+e/m$: the quasihole charge is $e/m$, in agreement with the flux-insertion argument.

---

### Problem 9. The toric code on different surfaces

**(a)** $A_v$ is a product of $X$s on the four edges at $v$, $B_p$ a product of $Z$s on the four edges of $p$. If $v$ is a corner of $p$ they share exactly two edges, otherwise none. $X_jZ_j = -Z_jX_j$ on each shared edge, so they commute in either case: $(-1)^2 = 1$ or $(-1)^0 = 1$.

**(b)** Each edge belongs to exactly two stars, so $\prod_vA_v = \prod_jX_j^2 = \mathbb{1}$; each edge borders exactly two plaquettes, so $\prod_pB_p = \mathbb{1}$. A product of a subset $S$ of stars equals the identity only if every edge is covered an even number of times by stars in $S$, which forces $S$ to be empty or all vertices (on a connected lattice); similarly for plaquettes. So there are exactly two relations, $2L^2-2$ independent commuting stabilisers on $2L^2$ qubits, and the ground space (all stabilisers $+1$) has dimension $2^{2L^2-(2L^2-2)} = 4$.

**(c)** In general the qubits are the $E$ edges and the independent stabilisers number $(V-1)+(F-1)$, so the degeneracy is $2^{E-V-F+2} = 2^{2g} = 4^g$, using $V-E+F = 2-2g$. A sphere ($g=0$) has a unique ground state; a torus has 4. This is the hallmark of topological order: the degeneracy depends only on topology.

**(d)** At a rough boundary a $Z$ string may end on a dangling edge without creating a vertex excitation, so $e$ particles (created at the ends of $Z$ strings) can be absorbed there; at a smooth boundary $X$ strings on the dual lattice can end, absorbing $m$ particles. The logical operators are a $Z$ string running from the left rough boundary to the right one, and an $X$ string on the dual lattice running from top to bottom. They cross once, so they anticommute: one logical qubit, degeneracy 2. This is the planar surface code of Module 16: errors become logical only when a chain of them stretches across the patch, which is why the code distance is $L$.

---

### Problem 10. Chern numbers of touching bands (computational)

**Method.** The Harper matrix and the FHS loop of `03_hofstadter_tknn.py` were reused. For (b), each link variable became $\det(U_{\mathbf{k}}^\dagger U_{\mathbf{k}+\delta_\mu})$, with $U_{\mathbf{k}}$ the $4\times2$ matrix of the two central eigenvectors.

**(a)** Results at $\alpha = 1/4$:

| grid | $C_1$ | $C_2$ | $C_3$ | $C_4$ |
|---|---|---|---|---|
| $20\times20$ | $-1$ | 2 | 0 | $-1$ |
| $30\times30$ | $-1$ | 2 | 2 | $-1$ |
| $40\times40$ | $-1$ | 2 | 0 | $-1$ |
| $41\times41$ | $-1$ | 3 | 2 | $-1$ |

The outer bands are stable at $-1$. The central bands give values that change with the grid and do not even sum to the same total. The two central bands touch at four Dirac points in the magnetic Brillouin zone ($k_x = 0$, $k_y = 0,\pi/2,\pi,3\pi/2$ for the gauge of the script), where the individual eigenvectors are discontinuous.

**(b)** The two-band FHS sum gives $C_{2+3} = 2$ on every grid. Below the gap $r=1$, $\sigma_{xy} = -C_1 = 1$; the Diophantine equation $1 = 4s+t$, $\lvert t\rvert\le2$, gives $t=1$. Below the gap $r=3$, $\sigma_{xy} = -(C_1+C_{2+3}) = -1$; the Diophantine equation $3 = 4s+t$ gives $t = -1$ ($s=1$). Agreement. The equation for $r=2$ has two solutions ($t = \pm2$), reflecting the fact that there is no gap there.

**(c)** A Chern number is defined for a set of bands separated by gaps from all others everywhere in the zone, because only then is the projector onto the set smooth on the torus. Where two bands touch, the individual eigenvectors (and hence each band's Berry connection) are singular at the touching points, and the curvature of each contains delta-function contributions whose split between the two bands is arbitrary. The projector onto both bands together is smooth, so their total Chern number is well defined. This is also why Weyl points carry quantised charge: the Chern number on a sphere around the touching point is defined because the bands are separated on the sphere.

---

### Problem 11. The Haldane chain beyond AKLT (computational)

**Method.** The open-chain Hamiltonian was built with the sparse Kronecker products of `aklt_open`, with the bond term $\hat{\mathbf{S}}_i\cdot\hat{\mathbf{S}}_{i+1}$ only, and restricted to the sectors $S^z_{\text{tot}} = 0$ and 1 by selecting basis states. Lanczos (`eigsh`) gave the lowest eigenvalues; $L=12$ takes under a second.

**(a)** and **(b)**:

| $L$ | $E_{\text{singlet}}$ | $E_{\text{triplet}}$ | $E_t-E_s$ |
|---|---|---|---|
| 4 | $-4.645751$ | $-4.136582$ | $+0.5092$ |
| 5 | $-5.283567$ | $-5.830213$ | $-0.5466$ |
| 6 | $-7.370275$ | $-7.062489$ | $+0.3078$ |
| 7 | $-8.303576$ | $-8.634532$ | $-0.3310$ |
| 8 | $-10.124637$ | $-9.922759$ | $+0.2019$ |
| 9 | $-11.220229$ | $-11.432932$ | $-0.2127$ |
| 10 | $-12.894560$ | $-12.756229$ | $+0.1383$ |
| 11 | $-14.088587$ | $-14.230359$ | $-0.1418$ |
| 12 | $-15.674010$ | $-15.576869$ | $+0.0971$ |

(energies in units of $J$). The ground state is a singlet for even $L$ and a triplet for odd $L$, and the splitting falls steadily. From even $L$: $\xi = 2/\ln(0.2019/0.1383) = 5.3$ sites from $L = 8,10$ and $2/\ln(0.1383/0.0971) = 5.7$ from $L = 10,12$, rising towards the bulk correlation length of about 6 sites (White and Huse 1993) as the end states separate. The next excitation lies well above these four states (by $0.79J$ at $L=12$, approaching the Haldane gap $0.41J$ slowly because of the $1/L^2$ kinetic energy of a magnon in a finite box).

**(c)** Each end of the chain carries an effective spin-½ (the unpaired half of the valence-bond picture), with an exponential tail of length $\xi$ into the bulk. Their overlap produces an effective exchange $J_{\text{eff}}\hat{\mathbf{s}}_L\cdot\hat{\mathbf{s}}_R$ that splits singlet from triplet by $J_{\text{eff}}$, with sign alternating as $(-1)^L$ because the bulk's short-range antiferromagnetic correlations make the two end spins align or anti-align depending on the parity of $L$. In the AKLT chain the edge spins are exactly decoupled: the valence-bond state with any of the four edge configurations is annihilated by every $P_2$, so all four are exact zero-energy (frustration-free) ground states at every $L$. The Heisenberg chain is in the same phase but has finite-range "dressing" of the edge spins, hence a finite exponentially small splitting.

---

### Problem 12. Equatorial waves with a different Coriolis profile (computational)

**(a)** With $v\equiv0$, the $\eta$ and $u$ equations of (12.1) still give $\omega = \pm ck$ and $u = \pm(g/c)\eta$, and the $v$ equation becomes $f(y)u = -g\partial_y\eta$. For $\omega = +ck$, $u = (g/c)\eta$ and $\partial_y\eta = -(f/c)\eta$, so $\eta\propto\exp\bigl(-c^{-1}\int_0^yf\,dy'\bigr)$. If $f$ is positive to the north and negative to the south, the exponent tends to $-\infty$ in both directions and the mode is trapped; the opposite sign $\omega = -ck$ would grow in both directions. The frequency $\omega = ck$ does not depend on the profile at all. For $f = f_0\tanh(y/w)$: $\int_0^yf\,dy' = f_0w\ln\cosh(y/w)$, so $\eta\propto[\cosh(y/w)]^{-f_0w/c}$, which for $\lvert y\rvert\gg w$ decays as $e^{-f_0\lvert y\rvert/c}$ (the off-equatorial deformation radius $c/f_0$).

**(b)** **Method:** in `04_equatorial_waves.py`, the face values of $f$ were replaced by $f_0\tanh(y_f/w)$, the $k$ grid was refined to 481 points on $[-6,6]$ (offset by 0.0037 so that no grid point falls exactly on a crossing), and the branch-crossing count of the script was applied with "equatorial" meaning mean $\lvert y\rvert<L/3$ and "wall" meaning mean $\lvert y\rvert>2L/3$, $L = 10$.

| $(f_0, w)$ | level $0.5f_0$ | $0.7f_0$ | $0.9f_0$ | Kelvin $\lvert\omega-ck\rvert$ at $k=1$ | max profile error |
|---|---|---|---|---|---|
| (1, 1) | $+2$ / $-2$ | $+2$ / $-2$ | $+2$ / $-2$ | $9\times10^{-16}$ | $2.5\times10^{-4}$ |
| (2, 0.5) | $+2$ / $-2$ | $+2$ / $-2$ | $+2$ / $-2$ | $3\times10^{-15}$ | $1.0\times10^{-3}$ |

(entries: net equatorial / net wall crossings). Two equatorial modes cross every level, with the walls contributing $-2$, independent of the profile. The discrete Kelvin mode has $\omega = ck$ to machine precision (the staggered discretisation preserves the exact $v=0$ solution), and its profile matches $[\cosh(y/w)]^{-f_0w}$ to the grid's truncation error.

**(c)** Far from the interface $f\to\pm f_0$ is constant, so the bulk spectrum is that of the $f$-plane: a geostrophic band at $\omega = 0$ and Poincaré bands with $\lvert\omega\rvert\ge f_0$. The bulk gap is therefore $(0, f_0)$, and spectral flow must be counted at a level inside it. (On the $\beta$-plane there is no bulk gap in the strict sense because $f$ grows without bound; the Rossby modes fill the low frequencies, and the script's levels lie above the Rossby band.) If $w$ or the deformation radius $c/f_0$ is not small compared with the distance to the walls, interface and wall modes overlap and the classification by position fails; with $(f_0,w) = (0.5,3)$ in the same domain the count gives $+1/-1$ at some levels, an artefact of the domain size, not of the topology.

---

### Problem 13. Assessing a Majorana claim

A model answer, about 350 words:

*Zero-bias peaks.* A Majorana zero mode at a wire end produces a zero-bias tunnelling peak whose height should saturate at $2e^2/h$ at low temperature. But Andreev bound states formed by smooth confinement or disorder can sit near zero energy over wide ranges of field and gate voltage, and Kondo resonances also produce zero-bias peaks. A peak is necessary, not sufficient. The 2018 report of a quantised peak was retracted in 2021, which shows how selective data presentation can mislead.

*Parity measurement.* Coupling a wire to quantum dots and reading out the capacitance of an interferometer loop can measure the fermion parity of the wire in a single shot. That establishes a two-level system with long-lived parity, which a topological wire would have, but a trivial wire with a low-energy Andreev state can too. Topological protection would show as parity lifetime and splitting that improve exponentially with wire length. Non-abelian statistics needs more: braiding or a measurement-based equivalent with at least four Majoranas, showing that the outcome of a sequence of parity measurements depends on their order as the Ising fusion rules predict.

*Magnitudes.* From Worked example 3, $\xi\approx200$ nm against wire lengths of order a micrometre, so splittings are only $e^{-5}$ times the gap; induced gaps are 0.1–0.3 meV, comparable to disorder in the chemical potential. The topological regime, if present, occupies a small window of parameters, and the gap protocol used to locate it depends on analysis choices.

*Status as of December 2026.* The *Nature* paper of February 2025 reported a parity measurement; the journal's editorial note stated that it is not evidence for Majorana zero modes. The topological gap protocol has been criticised (Legg, with a Matters Arising accepted in 2026), and the authors maintain their claims. Established: a parity readout in InAs–Al devices. Claimed: that the devices are topological. Contested: the protocol and the data analysis. Not demonstrated by anyone: non-abelian exchange in a solid-state device. "Protected by the laws of physics" overstates any of this.
