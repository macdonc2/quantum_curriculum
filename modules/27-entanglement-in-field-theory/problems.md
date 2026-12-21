# Module 27: Problems

Difficulty: ★ direct application (15–30 min); ★★ multi-step (about an hour); ★★★ computational or research-flavoured (several hours). Equation numbers refer to the [README](README.md). Natural units $\hbar=c=k_B=1$ unless a problem gives SI data; entropies in nats.

---

### Problem 1 ★ Rényi entropies of an interval

The twist-field weight in a 1+1-dimensional CFT is $h_n=\frac{c}{24}(n-\frac1n)$ (eq. 3.5).

(a) Derive $S_n(l)=\frac{c}{6}(1+\frac1n)\ln(l/\epsilon)+c_n'$ and give the coefficient of $\ln l$ for $n=1,2,3,\infty$.

(b) Hence predict $\Delta_n\equiv S_n(2l)-S_n(l)$ for the half-filled hopping chain ($c=1$) for $n=1,2,3,\infty$.

(c) Using the Rényi form of (2.3), compute $S_n(l)$ for $l=64,128,256,512$ (even $l$) with the correlation matrix (2.4) and compare the differences with (b). Which $n$ converges slowest, and why might that be?

*Answer form:* four coefficients, four predicted $\Delta_n$ in nats, a table of numerical differences.

---

### Problem 2 ★ The Unruh temperature of an electron in a storage ring

An electron of energy $E=45.6$ GeV circulates in a ring with bending radius $\rho=3.1$ km (the parameters of LEP at the $Z$ pole). Its proper acceleration is $a=\gamma^2v^2/\rho\simeq\gamma^2c^2/\rho$.

(a) Compute $\gamma$, $a$ in $\text{m s}^{-2}$ and the Unruh temperature (4.6) in K and in eV.

(b) The derivation of Section 4.4 assumed uniform linear acceleration. State which step fails for circular motion, and what you would expect for the response of a detector (for example the electron's spin) carried around the ring.

*Answer form:* three numbers with units and a short explanation.

---

### Problem 3 ★ Toric-code entropies of a square and an annulus

Use (6.2): a simply connected region of the toric code whose boundary is crossed by $n_\partial$ links has $S=(n_\partial-1)\ln2$.

(a) A square region whose boundary is crossed by $4L$ links: give $S(L)$, identify $\alpha$ and $\gamma$ in (6.1).

(b) An annulus whose outer boundary is crossed by $4L_2$ links and inner boundary by $4L_1$ links. Generalise the counting argument and give $S$.

(c) Explain why each connected component of the boundary contributes $-\gamma$, and why this makes the Levin–Wen combination of annuli and disks isolate $2\gamma$.

*Answer form:* formulas for $S$ and a short argument.

---

### Problem 4 ★ How large must an MPS be?

(a) A matrix product state has bond dimension $\chi$. Prove that the entropy of any contiguous block of an open chain is at most $\ln\chi$ if the block touches an end, and $2\ln\chi$ otherwise.

(b) At a critical point, an MPS of bond dimension $\chi$ behaves as if the system had a correlation length $\xi_\chi\approx\chi^{\kappa}$ with $\kappa=6/[c(\sqrt{12/c}+1)]$. Find $\kappa$ and the $\chi$ needed for $\xi_\chi=1000$ sites for the hopping chain ($c=1$) and the critical Ising chain ($c=\tfrac12$).

(c) What bond dimension does a 100-qubit state with a volume-law half-chain entropy need, and how much memory would one tensor of that size occupy at 16 bytes per complex number?

*Answer form:* a short proof and four numbers.

---

### Problem 5 ★ Explain and criticise

Each of the following statements appeared in popular accounts. For each, say what is right, what is wrong, and what the correct statement is, citing the relevant section of the README.

(a) "The Reeh–Schlieder theorem means an experimenter on Earth can instantly create a particle on the Moon."

(b) "The entanglement entropy of the vacuum inside a sphere is a thermodynamic entropy, and since it is proportional to the area it could, in principle, be extracted as heat."

(c) "An accelerating thermometer reads the Unruh temperature because the vacuum is full of hot particles that an inertial observer does not notice."

(d) "Random states are maximally entangled, so the most useful quantum computers would prepare random states."

*Answer form:* one paragraph per statement.

---

### Problem 6 ★★ Thermal area law for mutual information, tested on a real chain

(a) Derive (5.3) from the variational principle for the free energy. Explain why the constant part of $H_\partial$ drops out, and show that the bound can be sharpened to $I(A{:}B)\le2\beta\min_\lambda\lVert H_\partial-\lambda\mathbb 1\rVert$.

(b) In Sr$_2$CuO$_3$ the boundary term between two halves of a chain is one exchange bond $J\,\mathbf S_i\cdot\mathbf S_{i+1}$ with $J/k_B=2797$ K. Evaluate the bound at 300 K and at 10 K.

(c) Estimate the actual mutual information between two adjacent long halves of the chain at these temperatures from (3.8), up to the non-universal constant, using $\xi_T$ from Worked example 1 ($4.66a$ at 300 K). How tight is the bound, and why does it become useless as $T\to0$?

*Answer form:* derivation; two bounds in nats; two estimates in nats.

---

### Problem 7 ★★ Measuring the central charge with a calorimeter

(a) Derive (3.7) and (3.8) by mapping the twist-field two-point function from the plane to a cylinder, $w=\frac{L}{2\pi i}\ln z$ (and $L\to i\beta v$).

(b) From the large-$l$ limit of (3.8), read off the thermal entropy density $s(T)$ and deduce the heat capacity per unit length.

(c) For Sr$_2$CuO$_3$ (spin-½ chain, $c=1$, spacing $a=3.91$ Å), neutron scattering gives $J/k_B=2797$ K (Worked example 1). Suppose a different analysis had given $J/k_B=1700$ K. Compute the magnetic $C/T$ per mole of Cu in both cases, using $v=\pi Ja/2\hbar$, and show that the answer is independent of $a$. In what temperature window would a specific-heat measurement discriminate, given that the chains order three-dimensionally at about 5 K, and what must be subtracted?

*Answer form:* two derivations and two values of $C/T$ in $\text{mJ mol}^{-1}\text{K}^{-2}$.

---

### Problem 8 ★★ The entanglement of a two-dimensional electron gas

A GaAs heterostructure holds a two-dimensional electron gas of density $n=2\times10^{11}\ \text{cm}^{-2}$ with a circular Fermi surface and two spin states. Treat the electrons as free.

(a) Find $k_F$ and the Fermi wavelength.

(b) Evaluate the Widom formula (5.4) for a square region of side $L$ and show that $S\simeq\frac{4}{3\pi}k_FL\ln(k_FL)$, including spin.

(c) Evaluate $S$ for $L=1\ \mu\text{m}$ and compare it with a pure area-law estimate of order $k_FL$.

(d) Interactions turn the gas into a Fermi liquid. Would you expect the $L\ln L$ law to survive? Give the physical argument.

*Answer form:* numbers with units, a formula, and a short argument.

---

### Problem 9 ★★ The quasiparticle picture, done carefully

(a) For an interval of length $l$ and pairs emitted uniformly in space with velocities $\pm v$, show that the measure of emission points for which exactly one member lies in the interval at time $t$ is $2\min(2\lvert v\rvert t,l)$, and hence derive (8.1).

(b) For the Néel state $\lvert1010\dots\rangle$, show that $\langle c_k^\dagger c_q\rangle=\tfrac12(\delta_{kq}+\delta_{k,q+\pi})$. Which modes are the entangled partners, what is their relative velocity under $\epsilon_k=-\cos k$, and why is $s(k)=\ln2$?

(c) Evaluate (8.1) for $l=40$ at $t=10$ and $t=40$ and compare with the exact free-fermion values 9.03 and 23.52 nats (computed with the method of script 03 on a 600-site chain). Which regime shows the larger relative deviation, and why?

*Answer form:* a derivation, a short calculation, and two numbers.

---

### Problem 10 ★★ The randomised-measurement estimator

(a) For one qubit, show that the Haar average of $u^{\dagger\otimes2}\lvert ss'\rangle\langle ss'\rvert u^{\otimes2}$ is $(\mathbb 1+\mathbb F)/6$ for $s=s'$ and $(2\mathbb 1-\mathbb F)/6$ for $s\ne s'$, and deduce (9.2).

(b) Check (9.2) for a single qubit in a pure state and in the maximally mixed state, computing the Haar average explicitly (for a pure state, $p=\lvert\langle0\vert u\vert\psi\rangle\rvert^2$ is uniformly distributed on $[0,1]$).

(c) Explain why the number of measurements required grows exponentially in $N_A$ even though (9.2) is exact.

*Answer form:* two derivations and a short explanation.

---

### Problem 11 ★★★ The entropic $c$-function of a gapped chain (computational)

Extend script 01 to the dimerised chain $H=-\tfrac12\sum_j(1+(-1)^j\delta)(c_j^\dagger c_{j+1}+\text{h.c.})$ at half filling, which has a gap $\propto\delta$ and correlation length $\xi\propto1/\delta$.

(a) Compute $S(l)$ for blocks in the middle of a 2000-site open chain, averaging over the two parities of the starting site, for $\delta=0.01,0.02,0.05,0.1,0.2$ and $4\le l\le500$.

(b) Compute $C(l)=l\,dS/dl$ (10.1) and verify that it is non-increasing, starting near $\tfrac13$ and ending at 0.

(c) Show that the saturation value grows as $\tfrac13\ln(1/\delta)$, and relate the coefficient to (3.9).

(d) Plot $C$ against $l\delta$ and comment on the collapse.

*Answer form:* figures, the monotonicity check, and the fitted slope.

---

### Problem 12 ★★★ A quench that ignores a term in the Hamiltonian (computational)

Add next-nearest-neighbour hopping to the chain of script 03, $\epsilon_k=-\cos k-t_2\cos2k$, and quench from the Néel state.

(a) A naive use of (8.1) with $v_k=\sin k+2t_2\sin2k$ and partners at $\pm k$ predicts that $S(t)$ depends on $t_2$. Using Problem 9(b), give the correct quasiparticle prediction.

(b) Run the quench for $t_2=0,0.3,0.6$ with $l=40$ and compare.

(c) Explain the result exactly, without the quasiparticle picture.

*Answer form:* a prediction, a table of $S(t)$, and an exact argument.

---

### Problem 13 ★★★ The butterfly velocity of a random circuit (computational)

Using the brickwork Haar circuits of script 04 on $L=14$ qubits, compute the averaged OTOC $C(x,t)=1-\operatorname{Re}\langle Z_0(t)Z_xZ_0(t)Z_x\rangle$ at infinite temperature, where $Z_0(t)=U^\dagger Z_0U$.

(a) Explain how to evaluate the infinite-temperature trace with a single random state, and the order in which the layers act on $Z_0$ in the Heisenberg picture.

(b) Locate the front, where $C=\tfrac12$, as a function of the number of layers and fit $v_B$.

(c) Derive $v_B=(q^2-1)/(q^2+1)$ for qudits of dimension $q$ from the motion of the right endpoint of the operator, and compare with (b).

*Answer form:* a table or figure of $C(x,t)$, a fitted $v_B$ in sites per layer, and a derivation.
