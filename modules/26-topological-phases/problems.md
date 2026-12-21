# Module 26: Problems

Difficulty marks follow [notation.md](../notation.md): ★ about 15–30 minutes, ★★ about an hour, ★★★ several hours or open-ended. Equation numbers refer to the [README](README.md). Conventions are those of the README: $\mathbf{A}_n = i\langle u_n\vert\nabla_{\mathbf{k}}u_n\rangle$, $\Omega_n = \partial_{k_x}A_{n,y}-\partial_{k_y}A_{n,x}$, $C_n = (2\pi)^{-1}\int\Omega_n\,d^2k$, electron charge $-e$.

---

### Problem 1. The massive Dirac fermion and half-integer Chern numbers ★

A single two-dimensional Dirac cone with a mass has $H(\mathbf{k}) = \hbar v(k_x\sigma_x+k_y\sigma_y)+m\sigma_z$, with $v>0$ a velocity (m/s), $m$ a mass energy (J) and $\mathbf{k}$ ranging over the whole plane.

(a) Using (1.4), find the Berry curvature $\Omega_-(\mathbf{k})$ of the lower band as a function of $k = \lvert\mathbf{k}\rvert$. Give its units and its value at $k=0$.

(b) Integrate over the plane to find $C_- = (2\pi)^{-1}\int\Omega_-\,d^2k$. Express the answer in terms of $\operatorname{sgn}(m)$.

(c) The answer to (b) is not an integer. Explain in two or three sentences why this does not contradict Section 1.2, and how (4.4) uses it.

---

### Problem 2. The quantum Hall effect in graphene ★

Graphene's low-energy electrons are massless Dirac fermions with $v_F = 1.0\times10^{6}$ m/s, four-fold degenerate (spin and valley). Their Landau levels are $E_n = \operatorname{sgn}(n)\sqrt{2e\hbar v_F^2\lvert n\rvert B}$, $n = 0,\pm1,\pm2,\dots$, and the $n=0$ level is shared equally between electrons and holes.

(a) Show that the Hall conductivity plateaus are at $\lvert\sigma_{xy}\rvert = 4(N+\tfrac12)e^2/h$, $N = 0,1,2,\dots$, and give the corresponding Hall resistances in ohms for the first three plateaus.

(b) A sample has electron density $n_s = 2.0\times10^{15}\ \text{m}^{-2}$. At what field is it at filling $\nu = 2$? What is the gap $E_1-E_0$ at that field in meV, and how does it compare with the cyclotron gap of a GaAs 2DEG ($m^* = 0.067m_e$) at the same field?

(c) The quantum Hall effect in graphene has been observed at room temperature in a field of 45 T (Novoselov et al. 2007). Compute $E_1$ at 45 T and compare it with $k_BT$ at 300 K. Would GaAs work under the same conditions?

---

### Problem 3. SSH end states ★

For the SSH chain (3.1) with $0<v<w$:

(a) Derive (3.3) from the Schrödinger equation on a half-infinite chain, and show that the zero mode has no weight on the $B$ sublattice.

(b) Define the localisation length $\xi$ (in unit cells) by $\lvert\psi_{A,n}\rvert^2\propto e^{-2n/\xi}$. Find $\xi$ for $v/w = 0.5$ and $v/w = 0.8$.

(c) Add a next-nearest-neighbour hopping $t'$ between $A$ sites (and between $B$ sites) of neighbouring cells. Which symmetry is broken, what happens to the energy of the end states to first order in $t'$, and are they still guaranteed to exist inside the gap? Answer in words, with one equation.

---

### Problem 4. Hall conductances of the Hofstadter butterfly ★

(a) For flux $\alpha = 1/3$ per plaquette, solve the Diophantine equation (2.6) for both gaps. Give $s_r$, $t_r$ and $\sigma_{xy}$ in units of $e^2/h$, and deduce the Chern number of each of the three subbands from (1.6).

(b) Repeat for $\alpha = 2/5$ (four gaps, five subbands).

(c) For $\alpha = 2/5$, check that the number of states per plaquette below each gap equals $s_r+t_r\alpha$, and explain how Streda's formula (2.7) turns this into the Hall conductance.

(d) For electrons the flux $\alpha$ is negative. What are the Hall conductances in the gaps at $\alpha = -1/3$?

---

### Problem 5. The Haldane model phase diagram ★★

Use the conventions of (4.3) with nearest-neighbour distance $a=1$: $\boldsymbol\delta_1 = (0,1)$, $\boldsymbol\delta_2 = (\tfrac{\sqrt3}{2},-\tfrac12)$, $\boldsymbol\delta_3 = (-\tfrac{\sqrt3}{2},-\tfrac12)$.

(a) Show that $\mathbf{K} = (4\pi/3\sqrt3,\ 0)$ and $\mathbf{K}' = -\mathbf{K}$ are zeros of $d_x+id_y$, and compute $\sum_i\sin(\mathbf{k}\cdot\mathbf{b}_i)$ at both points.

(b) Expand $d_x+id_y$ to first order in $\mathbf{q} = \mathbf{k}-\mathbf{K}$ and in $\mathbf{q} = \mathbf{k}-\mathbf{K}'$, and show that the two Dirac points have opposite chirality (the map $\mathbf{q}\mapsto(d_x,d_y)$ has opposite orientation).

(c) Using Problem 1, derive (4.4). Sketch the phase diagram in the $(\phi, M/t_2)$ plane.

(d) Hexagonal boron nitride is graphene's lattice with different atoms on the two sublattices ($M\approx2$ eV) and no complex hopping. Graphene on a substrate that induces a small $M$ and a small spin-independent $t_2\sin\phi$ would be a Chern insulator if what inequality held? Why is a complex $t_2$ hard to obtain in a real material?

---

### Problem 6. Edge states of an HgTe quantum well ★★

Take one spin block of the BHZ model (5.2) with $\epsilon(\mathbf{k}) = 0$ (that is, $C_0 = D = 0$) and representative parameters close to those fitted for a 7 nm HgTe well: $A = 365$ meV nm, $B = -686$ meV nm², $M = -10$ meV.

(a) Is this well in the inverted (topological) regime? What is the bulk gap at $\mathbf{k}=0$?

(b) Consider the half-plane $y>0$ with hard-wall boundary condition $\psi(y=0) = 0$. At $k_x = 0$, look for a zero-energy solution $\psi = \chi\,e^{-\lambda y}$ with constant spinor $\chi$. Show that $\chi$ must be an eigenvector of $\sigma_x$ with eigenvalue $s=\pm1$ and that $B\lambda^2-sA\lambda+M = 0$. Show that a solution satisfying the boundary condition exists only if $M/B>0$.

(c) Find the two decay lengths $1/\lambda$ in nm, and show that at nonzero $k_x$ the edge state has $E = sAk_x$. Give the edge velocity in m/s.

(d) With $D\ne0$ the edge velocity becomes $(A/\hbar)\sqrt{1-D^2/B^2}$. Evaluate it for $D = -512$ meV nm². Why do the helical edge states of the other spin block propagate the opposite way?

---

### Problem 7. Coastal Kelvin waves as boundary modes ★★

(a) For the shallow-water equations (12.1) on an $f$-plane with $f>0$, fluid occupying $y<0$ and a straight coast at $y=0$ (so $v=0$ there), look for a solution with $v\equiv0$ everywhere. Show that $\omega = \pm ck$ and that only one sign gives a solution decaying away from the coast. In which direction does it propagate, and with the coast on which side?

(b) Evaluate the decay length for a shelf sea of depth $H = 60$ m at latitude $50°$N, and the wavelength of the semidiurnal M$_2$ tide (period 12.42 h) carried as a Kelvin wave.

(c) Script 04 finds that the modes trapped at its two walls ($y = \pm L$) cross the frequency gap with net multiplicity $-2$, cancelling the $+2$ of the equatorial modes. Using (a), explain the sign of each wall's contribution.

---

### Problem 8. The plasma analogy and the quasihole charge ★★

(a) Starting from (7.1), show that $\lvert\Psi_m\rvert^2 = e^{-\beta U}$ with $\beta = 2/m$ and $U$ given by (7.2).

(b) In two dimensions the potential of a point charge $Q$ is $-Q\ln r$, and a uniform background of charge density $-\rho_b$ produces the potential $\pi\rho_br^2/2$ (in units where Poisson's equation reads $\nabla^2\phi = -2\pi\rho$). Identify the charge $Q$ of each plasma particle and the background density $\rho_b$ from (7.2). Requiring local neutrality, deduce the electron density and show $\nu = 1/m$.

(c) The quasihole wavefunction $\prod_i(z_i-w)\Psi_m$ adds a term to $U$. Interpret it as a fixed impurity of what charge? If the plasma screens it perfectly, how many electrons are missing near $w$, and what is the quasihole charge in units of $e$?

---

### Problem 9. The toric code on different surfaces ★★

(a) Prove that every $A_v$ commutes with every $B_p$ in (8.1).

(b) On an $L\times L$ torus, show that $\prod_vA_v = \prod_pB_p = \mathbb{1}$ and that these are the only relations among the stabilisers. Deduce the ground-state degeneracy.

(c) On a closed surface of genus $g$ (any cellulation with $E$ edges, $V$ vertices and $F$ faces), use Euler's formula $V-E+F = 2-2g$ to show that the degeneracy is $4^g$.

(d) On a planar $L\times L$ patch with "rough" boundaries on the left and right (plaquettes truncated to three edges) and "smooth" boundaries top and bottom (vertices truncated to three edges), the degeneracy is 2. Explain qualitatively which string operators act as logical operators, and connect this to the surface code of Module 16.

---

### Problem 10. Chern numbers of touching bands (computational) ★★★

Extend `03_hofstadter_tknn.py`.

(a) At $\alpha = 1/4$ the two central subbands touch at isolated points. Compute the FHS Chern number of each of the four subbands separately on grids of 20, 30 and 40 points, and show that the values for the two central bands are not stable or not meaningful.

(b) Generalise (1.7) to a group of $N_b$ bands by replacing each link overlap with $\det\bigl[\langle u_{a\mathbf{k}}\vert u_{b,\mathbf{k}+\delta_\mu}\rangle\bigr]_{a,b}$. Compute the Chern number of the two central bands taken together, and check that the total over all filled bands below each true gap agrees with the Diophantine equation (2.6).

(c) Explain why only the combined Chern number of touching bands is defined.

---

### Problem 11. The Haldane chain beyond AKLT (computational) ★★★

Extend the AKLT part of `02_ssh_kitaev_aklt.py` to the spin-1 Heisenberg chain $\hat H = \sum_i\hat{\mathbf{S}}_i\cdot\hat{\mathbf{S}}_{i+1}$ with open ends.

(a) For $L = 4,\dots,12$, compute the lowest energies in the sectors $S^z_{\text{tot}} = 0$ and $S^z_{\text{tot}} = 1$, and identify the lowest singlet and the lowest triplet.

(b) Show that these four states (one singlet, one triplet) become degenerate as $L$ grows, with a splitting that alternates in sign with $L$ and decays exponentially. Estimate the decay length $\xi$ from pairs of even $L$, and compare with the bulk correlation length of about 6 sites.

(c) Interpret the result in terms of two effective spin-½s at the ends coupled by $J_{\text{eff}}\propto(-1)^Le^{-L/\xi}$. Why does the AKLT chain show an exact four-fold degeneracy at every $L$ while the Heisenberg chain does not?

---

### Problem 12. Equatorial waves with a different Coriolis profile (computational) ★★★

Extend `04_equatorial_waves.py` by replacing $f = \beta y$ with $f(y) = f_0\tanh(y/w)$, in units where $c=1$.

(a) Show analytically that for *any* $f(y)$ that is positive for $y\to+\infty$ and negative for $y\to-\infty$, the shallow-water equations have an exact Kelvin solution with $v = 0$, $\omega = ck$ and $\eta\propto\exp\bigl(-c^{-1}\int_0^yf\,dy'\bigr)$. Evaluate it for the $\tanh$ profile.

(b) Numerically, for $(f_0, w) = (1,1)$ and $(2, 0.5)$, compute the spectrum between walls at $y = \pm10$ and count the net number of equatorially trapped branches crossing the levels $\omega = 0.5f_0$, $0.7f_0$ and $0.9f_0$. Check the numerical Kelvin mode against (a).

(c) Why are the levels chosen inside $(0, f_0)$ here rather than above a Rossby band as in the script? What goes wrong in a fixed domain if the interface width $w$ becomes comparable to the distance to the walls?

---

### Problem 13. Assessing a Majorana claim (explain and criticise) ★★

A press release states: "We have created a topological qubit, protected by the laws of physics, based on Majorana zero modes in a nanowire, demonstrated by a single-shot measurement of its parity."

Write a critical assessment of no more than 400 words. Address: (i) what a zero-bias conductance peak does and does not establish; (ii) what an interferometric parity measurement in a single wire establishes, and what additional experiment would demonstrate non-abelian statistics; (iii) why the magnitudes in Worked example 3 make the topological regime hard to verify; (iv) the status of the specific 2025 claim as of the end of 2026. Distinguish what is established, what is claimed, and what is contested.
