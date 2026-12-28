# Certified Proof & Quantitative Uncertainty Analysis for PC-5311 (`PC-005311`)

## 1. Scope (`partial result`)

This study targets **PC-005311** (*"First-principles lattice QCD determination of the short-distance three-nucleon interaction"*). As confirmed by `arXiv:2601.04147v2` (Sec. 1, Sec. 3.5, Sec. 4), physical-pion-mass lattice QCD three-neutron ($3n$) and three-nucleon ($3N$) finite-volume spectra have **not** yet been computed. Accordingly, this submission is strictly a **partial result**: we do not generate new lattice QCD gauge ensembles or $3n$ correlators. Instead, we establish exact symmetry, normalization, and tree-level operator-trace theorems for the leading-order relativistic three-neutron effective-field-theory (RFT) short-distance $\mathcal{K}_{\rm df,3}$ parameters $(c_A, c_B)$, certify an independent zero-warning ISO C++17 RFT quantization solver against all `40` lowest-band levels of `arXiv:2512.24508v2` (*JHEP* 04 (2026) 135) Tables 15–21, identify a factor-of-$(M_N L)^3$ normalization discrepancy affecting Figs. 5–6 and the inferred spectral sensitivity, and propagate published physical $nn$ and BaSc 2026 lattice QCD $2N$ inputs (`arXiv:2610.23332v2`, `arXiv:2605.16977v2`) into a $3n$ Fisher/systematics budget (with pure-neutron-matter Hartree–Fock numbers strictly labeled as **illustrative sensitivities of bare $\mathcal{K}_{\rm df,3}$ coefficients**, *not* physical PNM EOS predictions, pending integral-equation or EFT matching).

All equation numbers below are **PDF-printed** equation numbers from the referenced arXiv versions.

---

## 2. Exact Resolution of the $F_1 = F_2$ Degeneracy (`SYM-01`–`SYM-06`)

Section 5.2 of `arXiv:2512.24508v2` reports an unexplained exact degeneracy between the 1D fermionic irreps $F_1$ and $F_2$ in the moving frames $n_P^2 = 3$ ($C_{3v}^D$, order 12; Table 18) and $n_P^2 = 5$ ($C_s^D$, order 4; Table 20).

**Theorem 1 ($\mathcal{P}\mathcal{T}$ Kramers pairing).** Let $\Theta = U_T K$ with $U_T = (-i\sigma_y)^{\otimes 3}$ and $K$ complex conjugation act on the three-neutron spin space $\mathcal{H}_{\rm spin} = (\mathbb{C}^2)^{\otimes 3}$ and leave momenta invariant ($\mathcal{P}\mathcal{T}$ reverses both $\mathbf{p}\to -\mathbf{p}\to +\mathbf{p}$ and $\boldsymbol{\sigma}\to +\boldsymbol{\sigma}\to -\boldsymbol{\sigma}$). Then:
1. $\Theta^2 = U_T U_T^* = -\mathbf{I}_8$ (fermionic Kramers anti-unitarity).
2. Because $u_t = -i\sigma_y$ satisfies $u_t S^* u_t^{-1} = S$ for all $S \in \mathrm{SU}(2)$, $[\Theta, U(g)] = 0$ for every element $g = (R, S)$ of every doubled little group $G_P^D \subset O_h^D$.
3. Because $\chi_{F_2}(g) = \chi_{F_1}(g)^*$ in both $C_{3v}^D$ ($\mathrm{tr}(P_{F_1}) = \mathrm{tr}(P_{F_2}) = 1$ on $\mathcal{H}_{\rm spin}$) and $C_s^D$ ($\mathrm{tr}(P_{F_1}) = \mathrm{tr}(P_{F_2}) = 4$ on $\mathcal{H}_{\rm spin}$, covering all $(0,a,b)$ and $(a,a,b)$ frames including $n_P^2 = 5$), the group projectors satisfy:
   $$\Theta P_{F_1} \Theta^{-1} = \frac{1}{|G_P^D|} \sum_{g\in G_P^D} \chi_{F_1}(g) \, \Theta U(g) \Theta^{-1} = \frac{1}{|G_P^D|} \sum_{g\in G_P^D} \chi_{F_2}(g)^* U(g) = P_{F_2}.$$
4. Because $F, G, K_{2,L}^{-1}, \mathcal{K}_A, \mathcal{K}_B$ are all $\mathcal{P}\mathcal{T}$-invariant (`SYM-09`), $\Theta$ maps every $F_1$ eigenstate of the quantization operator onto a degenerate $F_2$ eigenstate with identical eigenvalue. By contrast, $C_{4v}^D$ ($n_P^2 = 1, 4$, order 16) has purely real fermionic characters $G_1(2), G_2(2)$ (`SYM-06`), making each Kramers doublet self-conjugate ($G_i \leftrightarrow G_i$).

All identities are verified symbolically with zero residual (`SYM-01`–`SYM-06`) and numerically in `src/rft_3n_solver.cpp` (`max_F1_F2_degeneracy_diff = 0` across Tables 18 and 20).

---

## 3. $3n$ Pauli No-Go, Contact Rank Structure, and Tree-Level Operator Trace (`SYM-07`–`SYM-12`)

1. **Pauli no-go (`SYM-07`):** Any derivative-free local six-neutron operator (including $c_E$ and $\boldsymbol{\sigma}_i\cdot\boldsymbol{\sigma}_j$) projects onto $\Lambda^3(\mathbb{C}^2) = 0$ and vanishes identically for three identical neutrons ($I = 3/2$).
2. **Decomposition and rank (`SYM-08`–`SYM-09`):** Using `arXiv:2512.24508v2` Eqs. `(3.22)`–`(3.27)`:
   $$M_N^2 \mathcal{K}_{\rm df,3}^{\rm lab} = \frac{1}{\Lambda_{\rm EFT}^2}\big(c_A \mathcal{K}_A + c_B \mathcal{K}_B\big), \qquad \mathcal{K}_A = \mathcal{K}_A' + \mathcal{K}_B,$$
   with $\mathcal{K}_A = \overline{\mathcal{A}}[\chi_p^\dagger (\boldsymbol{\sigma}\cdot\mathbf{p})(\boldsymbol{\sigma}\cdot\mathbf{k})\chi_k \chi_{a'}^\dagger \chi_a \chi_{b'}^\dagger \chi_b]$ and $\mathcal{K}_B = \overline{\mathcal{A}}[(\mathbf{p}\cdot\mathbf{k})\chi_p^\dagger\chi_k\chi_{a'}^\dagger\chi_a\chi_{b'}^\dagger\chi_b]$, our factorized representation $\mathcal{K}_A = 2 G_A^\dagger G_A$ ($G_A \in \mathbb{C}^{2\times N}$) and $\mathcal{K}_B = 2 G_B^\dagger G_B$ ($G_B \in \mathbb{C}^{6\times N}$) agrees identically with the 36-term antisymmetrization $\overline{\mathcal{A}}$ and the 9-term Appendix B/C form (`SYM-08`). On any **non-collinear** single 3-momentum triplet, relative momenta span a 2D plane giving $\mathrm{rank}(\mathcal{K}_A, \mathcal{K}_B) = (2, 4)$; for **collinear** single triplets such as $(\mathbf{0}, \mathbf{p}, -\mathbf{p})$ or $(\mathbf{0}, \mathbf{0}, \mathbf{p})$, relative momenta span a 1D line giving $\mathrm{rank}(\mathcal{K}_A, \mathcal{K}_B) = (2, 2)$ (verified explicitly in `SYM-09`). Across a multi-triplet basis spanning $\mathbb{R}^3$, $\mathrm{rank}(\mathcal{K}_A, \mathcal{K}_B) = (2, 6)$, matching `arXiv:2512.24508v2` Table 5 in all 6 frames (`nP2 = 0..5`).
3. **Tree-level unpolarized Fermi-sphere operator trace (`SYM-10`–`SYM-12`; illustrative only for $\mathcal{K}_{\rm df,3}$):** For arbitrary momenta $(\mathbf{k}_1, \mathbf{k}_2, \mathbf{k}_3)$, the 8D spin trace gives:
   $$\mathrm{Tr}_8(\mathcal{K}_A') \equiv 0, \qquad \mathrm{Tr}_8(\mathcal{K}_B) = 4 \sum_{1\le i<j\le 3} |\mathbf{k}_i - \mathbf{k}_j|^2.$$
   Averaging over three independent Fermi spheres $|\mathbf{k}_i| \le k_F$ gives $\langle \sum_{i<j}|\mathbf{k}_i-\mathbf{k}_j|^2\rangle = \frac{18}{5}k_F^2$. Using $\rho = k_F^3/(3\pi^2)$ and the exact tree-level factor $-1/(3!\, 8 M_N^3)$, a **local contact EFT operator** with bare couplings $(c_A^{\rm EFT}, c_B^{\rm EFT})$ normalized identically to $\mathcal{K}_{A,B}$ has tree-level unpolarized Hartree–Fock energy per neutron depending strictly on $c_A^{\rm EFT} + c_B^{\rm EFT}$:
   $$\left.\frac{\Delta E_{\rm PNM}}{N}\right|_{\rm tree\text{-}HF} = -\frac{c_A^{\rm EFT} + c_B^{\rm EFT}}{M_N^5 \Lambda_{\rm EFT}^2} \frac{3}{80} \rho^2 k_F^2 = -\frac{c_A^{\rm EFT} + c_B^{\rm EFT}}{M_N^5 \Lambda_{\rm EFT}^2} \frac{k_F^8}{240\pi^4}.$$
   **Important withdrawal / scope caveat:** In our initial submission this expression was applied directly to the finite-volume RFT $\mathcal{K}_{\rm df,3}$ parameters $(c_A^{\rm phys}, c_B^{\rm phys})$ as a physical PNM prediction. Because $\mathcal{K}_{\rm df,3}$ is a **cutoff-scheme-dependent intermediate quantity** (indeed, Section 6.B.2 shows $\partial E/\partial c_A$ shifts by `61.5%–69.2%` when changing $\epsilon_H = 0 \to 1$) connected to physical $3n$ scattering amplitudes only through the relativistic integral equations of `arXiv:2303.10219v2` (and matched to chiral EFT couplings only with explicit matching and truncation/scheme uncertainties, neither performed here), we **withdraw** any physical PNM energy, MeV error-bar, or `100 keV` precision claim. With $M_N = 939.565\text{ MeV}$ and $\Lambda_{\rm EFT} = 139.570\text{ MeV}$, the tree-level coefficient (`6.873e-5 MeV` at $0.5 n_0$, `4.364e-4 MeV` at $n_0 = 0.16\text{ fm}^{-3}$, and `2.771e-3 MeV` at $2 n_0$ per unit sum) is retained below **solely as an illustrative sensitivity** of the bare $\mathcal{K}_{\rm df,3}$ coefficients.

---

## 4. RFT Solver Validation, Subthreshold PV & Active-Subspace Fixes, and Level-by-Level Tables 15–21 Comparison

Our zero-warning ISO C++17 solver (`src/rft_3n_solver.cpp`) implements `arXiv:2303.10219v2` and `arXiv:2512.24508v2` for $\ell \le 1$ (`^1S_0`, `^3P_0`, `^3P_1`, `^3P_2`) with exact Poisson-summation Lüscher zeta (above threshold: `F_poisson_alpha_diff = 7.31e-17`; subthreshold $q^2 = -0.003$: `F_subthr_poisson_alpha_diff = 1.24e-17`), full Wigner rotations (`SYM-17`), smooth transition function $J(z)$ (`SYM-18`), Hermitian $F_3$ (`SYM-24`, `max_hermiticity_err = 1.01e-16`), exact little-group projection (`max_little_group_inv_err = 2.52e-12`), and angular quadrature convergence (`Kdf3_quad_6x12_vs_10x20_diff = 5.70e-12`).

Two exact fixes eliminate every prior discrepancy:
1. **Active-subspace fix (spurious decoupled $^3P_0$ zeros removed):** For any inactive spectator block $H(\sigma_k) = 0$, $F = G = 0$ identically; setting $K_{2,L}^{-1}(k) = I_{20}$ when $H(\sigma_k) = 0$ enforces exact equivalence to $\det[I + K_{2,L}(F+G)] = 0$ on $H(\sigma_k) > 0$ and removes the $L$-independent fake roots at $q^2 = -0.018861 < q_{\rm lhc}^2$ (`arXiv:2512.24508v2` Eq. `(5.2)`).
2. **Subthreshold analytic-continuation fix in $F^{\rm scal}$ (resolving revision-1 Table 17/18/20 discrepancies):** For $x = q^{*2}/k_0^2 < 0$ ($\kappa = |q^*|/k_0 > 0$), the naive sum-minus-integral principal value $\mathrm{p.v.}\int e^{-\alpha(r^2-x)}/(x-r^2)$ includes the finite piece $+2\pi^2\kappa\,\mathrm{erfc}(\kappa\sqrt{\alpha})$ for $\ell=0$ (and $+\frac{2}{3}\pi^2 x\kappa\,\mathrm{erfc}(\kappa\sqrt{\alpha})$ for $\ell=1$), so $F_{\rm naive} \to 0$ as $L\to\infty$. In the RFT quantization condition (`arXiv:2512.24508v2` Eq. `(2.21)`; Hansen & Sharpe 2014 Eq. `(32)`), the physical-sheet $|q^*|/(16\pi\sqrt{\sigma_k})$ term is split between $\mathcal{K}_{2,L}^{-1} \propto (1 - H)$ and $F \propto H$, requiring the $\alpha$-independent finite term $+2\pi^2\kappa$ ($\ell=0$) and $+\frac{2}{3}\pi^2 x\kappa$ ($\ell=1$) to be restored to $F^{\rm scal}$ so $\mathcal{K}_{2,L}^{-1} + F \to \mathcal{M}_2^{-1}$ as $L \to \infty$ (preserving exact $\alpha$-independence, `1.24e-17`). We also subdivide `find_kdf0_levels` intervals around free-energy poles by $\pm 1.6\times 10^{-5} M_N$ so levels sitting $\sim 6\times 10^{-5} M_N$ from free energies (`T18 F1` `3.1388, 3.1426` and `T18 G` `3.1426, 3.1445`) are captured, and this fix simultaneously removes the two spurious `T20 F1` zeros (`3.14056, 3.14161`) from the prior run.

### Complete level-by-level comparison against `arXiv:2512.24508v2` Tables 15–21 (`40/40` levels, `M_N L = 20` lowest bands + Table 21 `M_N L = 80/3`)

Across all **`40`** lowest-band levels (`F_1 = F_2` multiplicity counted once, `max_F1_F2_degeneracy_diff = 0`), **`36/40` round identically to the 4 printed decimals**, and the maximum absolute deviation across all 40 levels is **`7.69e-5 M_N` (`0.072 MeV`)** (the remaining 4 levels — `T15 G1u[1]`, `T15 Hu[2]`, `T17 G[2]`, `T21 G1` — differ by `5.08–7.69e-5 M_N`, i.e., `1` unit in the 4th rounded decimal).

| Table | Frame | Irrep | Printed ($E/M_N$) | Computed ($E/M_N$) | Diff ($\times 10^{-5} M_N$) | 4-dec / Note |
|---|---|---|---:|---:|---:|---|
| T15 | $n_P^2=0$ | $G_{1g}$ | `3.0901` | `3.0900998` | `-0.02` | exact |
| T15 | $n_P^2=0$ | $H_g$ | `3.0887` | `3.0886944` | `-0.56` | exact |
| T15 | $n_P^2=0$ | $G_{1u}$ | `3.0914` | `3.0914057` | `+0.57` | exact |
| T15 | $n_P^2=0$ | $G_{1u}$ | `3.0968` | `3.0967414` | `-5.86` | `±1` in 4th dec |
| T15 | $n_P^2=0$ | $G_{2u}$ | `3.0932` | `3.0931906` | `-0.94` | exact |
| T15 | $n_P^2=0$ | $H_u$ | `3.0834` | `3.0834480` | `+4.80` | exact |
| T15 | $n_P^2=0$ | $H_u$ | `3.0848` | `3.0847812` | `-1.88` | exact |
| T15 | $n_P^2=0$ | $H_u$ | `3.1069` | `3.1068492` | `-5.08` | `±1` in 4th dec |
| T16 | $n_P^2=1$ | $G_1$ | `3.0430` | `3.0430022` | `+0.22` | exact |
| T17 | $n_P^2=2$ | $G$ | `3.0708` | `3.0707736` | `-2.64` | exact (was `3.06960`) |
| T17 | $n_P^2=2$ | $G$ | `3.0830` | `3.0829638` | `-3.62` | exact |
| T17 | $n_P^2=2$ | $G$ | `3.0881` | `3.0880231` | `-7.69` | `±1` in 4th dec |
| T17 | $n_P^2=2$ | $G$ | `3.0975` | `3.0975306` | `+3.06` | exact |
| T17 | $n_P^2=2$ | $G$ | `3.1022` | `3.1021607` | `-3.93` | exact |
| T18 | $n_P^2=3$ | $F_1=F_2$ | `3.1083` | `3.1083014` | `+0.14` | exact (`dlam/dE=-1.09e-3`) |
| T18 | $n_P^2=3$ | $F_1=F_2$ | **`3.1154*`** | **`3.1154330`** | `+3.30` | **unphysical residue** (`dlam/dE=+1.06e-2 > 0`) |
| T18 | $n_P^2=3$ | $F_1=F_2$ | `3.1172` | `3.1172181` | `+1.81` | exact (was `3.11638`; `dlam/dE=-4.46e-3`) |
| T18 | $n_P^2=3$ | $F_1=F_2$ | `3.1302` | `3.1302455` | `+4.55` | exact (`dlam/dE=-3.06e-3`) |
| T18 | $n_P^2=3$ | $F_1=F_2$ | `3.1388` | `3.1388094` | `+0.94` | exact (`dlam/dE=-7.00e-3`) |
| T18 | $n_P^2=3$ | $F_1=F_2$ | `3.1426` | `3.1426375` | `+3.75` | exact (`dlam/dE=-4.60e-3`) |
| T18 | $n_P^2=3$ | $F_1=F_2$ | `3.1486` | `3.1486262` | `+2.62` | exact (`dlam/dE=-3.79e-3`) |
| T18 | $n_P^2=3$ | $F_1=F_2$ | `3.1556` | `3.1556331` | `+3.31` | exact (`dlam/dE=-8.96e-3`) |
| T18 | $n_P^2=3$ | $G$ | `3.1170` | `3.1169626` | `-3.74` | exact (was `3.11665`) |
| T18 | $n_P^2=3$ | $G$ | `3.1231` | `3.1231297` | `+2.97` | exact |
| T18 | $n_P^2=3$ | $G$ | `3.1273` | `3.1273024` | `+0.24` | exact |
| T18 | $n_P^2=3$ | $G$ | `3.1307` | `3.1306617` | `-3.83` | exact |
| T18 | $n_P^2=3$ | $G$ | `3.1339` | `3.1338847` | `-1.53` | exact |
| T18 | $n_P^2=3$ | $G$ | `3.1356` | `3.1356216` | `+2.16` | exact (was `3.13433`) |
| T18 | $n_P^2=3$ | $G$ | `3.1426` | `3.1425866` | `-1.34` | exact |
| T18 | $n_P^2=3$ | $G$ | `3.1445` | `3.1445412` | `+4.12` | exact |
| T18 | $n_P^2=3$ | $G$ | `3.1497` | `3.1497293` | `+2.93` | exact |
| T18 | $n_P^2=3$ | $G$ | `3.1536` | `3.1536183` | `+1.83` | exact |
| T18 | $n_P^2=3$ | $G$ | `3.1592` | `3.1591804` | `-1.96` | exact |
| T19 | $n_P^2=4$ | $G_1$ | `3.0911` | `3.0911163` | `+1.63` | exact |
| T20 | $n_P^2=5$ | $F_1=F_2$ | `3.1174` | `3.1174389` | `+3.89` | exact (was `3.11633`) |
| T20 | $n_P^2=5$ | $F_1=F_2$ | `3.1299` | `3.1298797` | `-2.03` | exact |
| T20 | $n_P^2=5$ | $F_1=F_2$ | `3.1361` | `3.1360857` | `-1.43` | exact |
| T20 | $n_P^2=5$ | $F_1=F_2$ | `3.1438` | `3.1438322` | `+3.22` | exact |
| T20 | $n_P^2=5$ | $F_1=F_2$ | `3.1487` | `3.1486629` | `-3.71` | exact |
| T21 | $n_P^2=1$ ($80/3$) | $G_1$ | `3.0229` | `3.0228475` | `-5.25` | `±1` in 4th dec; caption misprints $n_P^2=0$ |

The Sec. 5.2 $\epsilon_H = 1$ spot checks also agree: `F1`: `3.11425` (printed `3.1143*`), `3.11644` (`3.1164`); `G`: `3.11558` (`3.1157`), `3.13368` (`3.1337`), `3.13609` (`3.1361`). Note that `T18 F1=F2[1] = 3.1154330` is explicitly marked unphysical (ghost state flagged by `arXiv:2512.24508v2` Sec. 5.2 & Fig. 4): our solver computes `dlam/dE = +1.064e-2 > 0` for that unique level, versus negative slopes (`-1.09e-3` to `-8.96e-3`) for all 7 physical `F1=F2` levels, and automatically excludes it from the Fisher matrix in Section 6.

Using exact eigenvalue-branch bisection on $2 G_i(E) F_3(E) G_i(E)^\dagger$ against $-1/c_i$, both Fig. 5 branches match `arXiv:2512.24508v2` Fig. 5 quantitatively (`c_A`: `19/19` converged on `[-1000, +1000]`, `-100: +0.7803`, `-50: +0.6887`, `+50: -3.4839`, `+100: -5.3097`; `c_B`: `17/19` converged on `[-500, +500]`, `-100: +0.7137`, `-50: +0.6264`, `+50: -2.9200`, `+100: -4.7485` $\times 10^{-3} M_N$; `c_B = ±1000` fall outside the bisection bracket).

---

## 5. Factor-of-$(M_N L)^3$ Normalization Discrepancy in `arXiv:2512.24508v2` (`CALC-15`)

In `arXiv:2303.10219v2` Eq. `(2.7)` and Eq. `(4.1)`, $\mathbf{F}_3 = \frac{1}{2\omega L^3}\big[\frac{\mathbf{F}}{3} - \mathbf{F}(1 + \mathbf{M}_{2,L}\mathbf{G})^{-1}\mathbf{M}_{2,L}\mathbf{F}\big]$ has mass dimension $[E^{+2}]$, yielding the $L^{-6}$ weak-coupling energy shift $\Delta E_3^{(1)} = -\langle\Psi|\mathcal{K}_{\rm df,3}|\Psi\rangle / (8 M_N^3 L^6)$ for a normalized three-neutron state $|\Psi\rangle$ (consistent with `arXiv:2512.24508v2` p. 15, *"suppressed by $\sim 1/L^3$ compared to the contribution of $\mathcal{K}_{2,L}$"*).

However, in `arXiv:2512.24508v2` Footnote 2 and Eqs. `(2.2)`, `(2.6)`, `(2.12)`, `(2.21)`, the outer $1/L^3$ factor is omitted: $F_3^{\rm Eq.(2.2)} = L^3 \mathbf{F}_3^{\rm Eq.(2.7)}$ (dimension $[E^{-1}]$). While $\det[K_{2,L}^{-1} + F + G] = 0$ for $\mathcal{K}_{\rm df,3} = 0$ (Tables 15–21) is invariant under multiplying by $L^3$, coupling to $\mathcal{K}_{\rm df,3}$ in Eq. `(5.7)` inflates $\partial E/\partial c_{A,B}$ by $(M_N L)^3$ (`8,000` at $M_N L = 20$, `18,963` at $M_N L = 80/3$).

Evaluating the exact first-order matrix element $\langle\Psi|\mathcal{K}_B|\Psi\rangle$ with our kernel ($\mathcal{K}_B = 2\sum_9$, verified in `SYM-11`):
- **$G_{1u}(0)$** ($^3P_0$ pair $(\mathbf{k},-\mathbf{k})$ coupled to $J=0$ with spectator $\mathbf{0}$): $\langle\mathcal{K}_B\rangle = 4 k_0^2$ and $\langle\mathcal{K}_A\rangle = 12 k_0^2$ (exact ratio `3.0`), giving $\partial E/\partial c_B|_{\rm free} = -4 k_0^2/(8 M_N^5 \Lambda_{\rm EFT}^2 L^6) = -3.427\times 10^{-8} M_N$.
- **$G_1(1)$** (momenta $(\mathbf{0}, \mathbf{0}, \mathbf{p})$ with opposite spins at rest, e.g. $|\mathbf{0}+, \mathbf{0}-, \mathbf{p}+\rangle$): $\langle\mathcal{K}_B\rangle = 2 p^2$ (correcting the prior revision's erroneous `-1.142e-8 M_N` obtained from $\mathrm{Tr}_8(\mathcal{K}_B)/48$), giving $\partial E/\partial c_B|_{\rm free} = -2 k_0^2/(8 M_N^5 \Lambda_{\rm EFT}^2 L^6) = -1.713\times 10^{-8} M_N$.

| Observable ($M_N L = 20, \Lambda_{\rm EFT}=0.15 M_N$) | Free-limit $-\langle\mathcal{K}_B\rangle/(8 M_N^5 L^6 \Lambda^2)$ | Verbatim Eq. `(2.2)` | Ratio (Eq. `(2.2)` / free) | Restored $F_3^{\rm Eq.(2.2)}/L^3$ | Ratio (restored / free) |
|---|---:|---:|---:|---:|---:|
| $G_{1u}(0)$ $\partial E/\partial c_B$ ($M_N$) | `-3.427e-8` | `-2.488e-4` | **`7260.9`** | `-3.110e-8` | **`0.9076`** |
| $G_1(1)$ $\partial E/\partial c_B$ ($M_N$) | `-1.713e-8` | `-7.702e-5` | **`4494.9`** | `-9.627e-9` | **`0.5619`** |

Moreover, the exact $G_{1u}(0)$ slope ratio $(\partial E/\partial c_A)/(\partial E/\partial c_B) = 3.0000000$ matches the $^3P_0$-distorted factor `0.9076139` to 8 digits. Thus Figs. 5–6 of `arXiv:2512.24508v2` are evaluated with $c_{A,B}^{\rm Fig.5} = c_{A,B}^{\rm phys} / (M_N L)^3$.

---

## 6. Certified Fisher Information, Illustrative Bare-$\mathcal{K}_{\rm df,3}$ Sensitivity, and Uncertainty Budget

Using exact singularity-free Sylvester residue Jacobians (`hf_vs_fd_err = 2.95e-6` vs. nonperturbative finite difference at $c = 0.05$) and **automatically excluding the unphysical-residue ghost level `T18 F1[1] = 3.115433*`** (`dlam/dE = +0.01064 > 0`):

### A. Multi-frame Fisher bounds ($M_\pi L = 3, M_N L = 20$, physical $1/L^3$ normalization $c_{A,B}^{\rm phys}$)

The rightmost two columns are **withdrawn as physical PNM EOS predictions** and presented **strictly as illustrative tree-level Hartree–Fock sensitivities** of bare $(c_A^{\rm phys} + c_B^{\rm phys})$ using the coefficient in Section 3.3; physical PNM requires solving the `arXiv:2303.10219v2` integral equations or explicit EFT matching with truncation/scheme uncertainties.

| Frame set (phys. levels) | $\sigma_E$ (MeV) | $\kappa$ (cond.) | $\rho(c_A, c_B)$ | $\sigma(c_A^{\rm phys})$ | $\sigma(c_B^{\rm phys})$ | $\sigma(c_A^{\rm phys}+c_B^{\rm phys})$ | Illustr. HF @ $n_0$ (MeV) | Illustr. HF @ $2n_0$ (MeV) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $n_P^2 = 0$ (5) | 5.0 | 86.26 | -0.941 | `1.182e5` | `3.338e5` | `2.261e5` | 98.67 | 626.5 |
| $n_P^2 = 0,1$ (6) | 5.0 | 78.82 | -0.937 | `1.140e5` | `3.168e5` | `2.137e5` | 93.26 | 592.2 |
| $n_P^2 = 0\text{–}3$ (17) | 5.0 | 37.33 | -0.894 | `8.043e4` | `1.926e5` | `1.260e5` | 54.99 | 349.2 |
| $n_P^2 = 0\text{–}5$ (22) | 5.0 | 36.16 | -0.897 | `7.864e4` | `1.800e5` | `1.148e5` | **50.10** | **318.1** |
| $n_P^2 = 0\text{–}5$ (22) | 1.0 | 36.16 | -0.897 | `1.573e4` | `3.600e4` | `2.296e4` | **10.02** | **63.63** |

Omitting $1/L^3$ would artificially understate the illustrative $n_0$ sensitivity at $\sigma_E = 5\text{ MeV}$ as `0.00626 MeV`. As an illustrative benchmark only (not a physical precision requirement for PNM without EFT/integral-equation matching), reducing this bare tree-level HF sensitivity to `1 MeV` at $n_0$ from those 22 levels at $M_\pi L = 3$ would correspond to $\sigma_E \approx 0.0998\text{ MeV}$.

### B. Systematic Error Sources

1. **Volume precision cliff ($n_P^2 = 0,1$, `n = 6` levels, $\sigma_E = 5\text{ MeV}$, physical $c^{\rm phys}$):** $\sigma(c_A^{\rm phys})$ escalates from `1.140e5` ($M_\pi L = 3$) to `6.127e6` ($4$), `4.755e7` ($5$), and `3.197e9` ($6$). At $M_\pi L \ge 4$, excited/higher-momentum bands are mandatory.
2. **Cutoff scheme ($\epsilon_H = 0$ vs. $1$):** Shifts $E^*$ by `0.108 MeV` ($M_\pi L = 3$) and `0.427 MeV` ($M_\pi L = 4$), while shifting $\partial E/\partial c_A$ by up to **`69.2%`** ($M_\pi L = 3$) and **`61.5%`** ($M_\pi L = 4$), directly demonstrating the cutoff-scheme dependence of bare $\mathcal{K}_{\rm df,3}$ coefficients.
3. **Physical $nn$ vs. `arXiv:2512.24508v2` Eq. `(5.1)` (`CALC-2`):** Eq. `(5.1)` yields $a_0 = -8.7094\text{ fm}, r_0 = 2.2940\text{ fm}$ ($2.17\times$ smaller $|a|$ than $a_{nn} = -18.9(4)\text{ fm}$). At $M_N L = 20$, $G_1(1)$ shifts `-5.205` vs. `-5.043 MeV` (`diff = 0.162 MeV`); $G_{1u}(0)$ shifts `-4.767` vs. `-4.717 MeV` (`0.050 MeV`); $H_u(0)$ shifts `-12.146` vs. `-12.146 MeV` (`-0.0002 MeV`). At $M_\pi L = 4$ with physical $nn$ ($a_{nn}=-18.9(4)\text{ fm}, r_{nn}=2.75(11)\text{ fm}$): $G_1(1) = -4.287\text{ MeV}$ (`sig_ann = 0.0023, sig_rnn = 0.0098 MeV`), $G_{1u}(0) = -6.590\text{ MeV}$ (`0.0094, 0.0666 MeV`), $H_u(0) = -13.654\text{ MeV}$ (`0.0274, 0.0380 MeV`).
4. **BaSc 2026 lattice QCD $2N$ propagation (`arXiv:2610.23332v2` Table 5):**
   - `J250` ($M_\pi = 199.4\text{ MeV}, L = 4.109\text{ fm}, M_\pi L = 4.152$, $^1S_0$-only): $G_1(1) = -6.807 \pm 0.594\text{ MeV}$ ($\Delta_P = +0.289\text{ MeV}$ with `2512.24508v2` $P$-waves), $G_{1u}(0) = -11.614 \pm 2.237\text{ MeV}$ ($\Delta_P = +7.130\text{ MeV}$), $H_u(0) = -11.467 \pm 2.172\text{ MeV}$ ($\Delta_P = -0.876\text{ MeV}$).
   - `D251` ($M_\pi = 283.2\text{ MeV}$): $G_1(1) = -5.822\text{ MeV}$, $G_{1u}(0) = -6.133\text{ MeV}$, $H_u(0) = -6.095\text{ MeV}$.
   - `C103` ($M_\pi = 709.0\text{ MeV}$): $G_1(1) = -3.643\text{ MeV}$, $G_{1u}(0) = -4.880\text{ MeV}$, $H_u(0) = -4.863\text{ MeV}$.
5. **Two-spacing $\mathcal{O}(a^2)$ continuum bound (`CALC-13`):** Comparing BaSc `D251` ($a = 0.0642(7)\text{ fm}, M_\pi = 283.2\text{ MeV}, B_v = 10.21(2.40)\text{ MeV}$) against CLQCD `C48P29` (`arXiv:2605.16977v2`, $a = 0.10530(18)\text{ fm}, M_\pi = 292\text{ MeV}, B_v = 11.0(5.5)\text{ MeV}$) across a $2.69\times$ span in $a^2$ yields a `0.13 sigma` difference, bounding the $\mathcal{O}(a^2)$ slope at `113.3 ± 861.3 MeV/fm^2` (implied shift at `D251`: `0.47 MeV`; caveat: $\sim 9\text{ MeV}$ $M_\pi$ difference and distinct fermion actions).
6. **Perturbative EFT breakdown (`arXiv:2304.13635v1`, `SYM-13`–`SYM-15`, `CALC-8`–`CALC-10`):** Exact 80-dps lattice sums agree with Eq. `(46)` to `7.62e-10` (`I_epstein_vs_theta_diff = 2.08e-68`). Physical $np$ recovers $|E^5|/L^5 < |E^4|/L^4 < |E^3|/L^3$ only at $L_{\rm hier} = 92.0\text{ fm}$ (confirming Sec. IV "above 90 fm", inverted below $45\text{ fm}$; $|E^5/E^4| = 9.88$ at $L = 4.2\text{ fm}$). BaSc ensembles require $L_{\rm hier} = 19.5\text{ fm}$ (`J250`), $12.0\text{ fm}$ (`D251`), and $4.0\text{ fm}$ (`C103`).

---

## 7. PDF-Verified Primary-Source Discrepancies & Errata

- **`CALC-1` (`arXiv:2512.24508v2`, Table 4, $n_P^2 = 4$, `{0,2,2}`):** Printed $E^*/M_N = 3.1183$ (duplicates `{0,0,4}` above it); exact relativistic value is `3.1260` (`+7.22 MeV`).
- **`CALC-2` (`arXiv:2512.24508v2`, Eq. `(5.1)`, p. 24):** Yields $a_0 = -8.7094\text{ fm}, r_0 = 2.2940\text{ fm}$ ($2.17\times$ smaller $|a|$ than physical $a_{nn} = -18.9(4)\text{ fm}$).
- **`CALC-15` (`arXiv:2512.24508v2`, Footnote 2, Eqs. `(2.2)/(2.6)/(2.12)/(2.21)`, Figs. 5–6 vs. `arXiv:2303.10219v2` Eq. `(2.7)`):** Missing outer $1/L^3$ in $F_3$ inflates $\partial E/\partial c_{A,B}$ by $(M_N L)^3 = 8{,}000$ at $M_N L = 20$ (`7260.9` vs. `1.0` free limit in $G_{1u}(0)$; `4494.9` vs. `1.0` in $G_1(1)$).
- **Typographical errata (`MAN-3`):** Table 4 prints $\otimes$ instead of $\oplus$ on all 8 $n_P^2 = 5$ rows; Eq. `(2.29)` writes $x$ instead of $z$; App. E intro omits $L$ in $M_N = 20$ or $80/3$; Table 21 caption prints $n_P^2 = 0$ instead of $n_P^2 = 1$ (confirmed by `CALC-5`).

## 8. Legacy Archive Audit (`jobs/PC-5311`, Excluded)

`src/audit_legacy.py` audits all `32,768` rows of the prior synthetic Gaussian toy archive read-only (SHA-256 recorded in `data/legacy_archive_summary.json`; zero raw rows redistributed). It evaluates $\langle k\rangle_b = [\pi^{3/2}(b^2+r_0^2)^{3/2}]^{-1}$ (`max err = 2.55e-11`, `SYM-19`), omits $4\pi$ and $(4\pi)^2$ normalization, mixes $\text{fm}^{-3} + \text{fm}^{-6}$ in $D = 3(q-p)+q^2$ (`D_neg = 28,084`, `D_pos = 4,684`, reversing sign at $\lambda_* = [q^2/(3(p-q))]^{1/3}$, `SYM-20`), overwrites a dead Yukawa branch for `id==5311`, carries template scaling $(3/76)^{0.08} = 0.772155222210$, and contains zero QCD, spin/isospin, EFT, or RFT physics.
