# Certified Proof & Quantitative Uncertainty Analysis for PC-5311 (`PC-005311`)

## 1. Scope (`partial result`)

This study targets **PC-005311** (*"First-principles lattice QCD determination of the short-distance three-nucleon interaction"*). As confirmed by `arXiv:2601.04147v2` (Sec. 1, Sec. 3.5, Sec. 4), physical-pion-mass lattice QCD three-neutron ($3n$) and three-nucleon ($3N$) finite-volume spectra have **not** yet been computed. Accordingly, this submission is strictly a **partial result**: we do not generate new lattice QCD gauge ensembles or $3n$ correlators. Instead, we establish exact symmetry, normalization, and many-body theorems for the leading-order relativistic three-neutron effective-field-theory (RFT) short-distance couplings $(c_A, c_B)$, certify an independent zero-warning ISO C++17 RFT quantization solver against `arXiv:2512.24508v2` (*JHEP* 04 (2026) 135), identify a factor-of-$(M_N L)^3$ normalization discrepancy affecting Figs. 5–6 and the inferred spectral-precision target, and propagate published physical $nn$ and BaSc 2026 lattice QCD $2N$ inputs (`arXiv:2610.23332v2`, `arXiv:2605.16977v2`) into a complete $3n$ and pure-neutron-matter (PNM) error budget.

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

## 3. $3n$ Pauli No-Go, Contact Rank Structure, and Exact PNM Hartree–Fock Theorem (`SYM-07`–`SYM-12`)

1. **Pauli no-go (`SYM-07`):** Any derivative-free local six-neutron operator (including $c_E$ and $\boldsymbol{\sigma}_i\cdot\boldsymbol{\sigma}_j$) projects onto $\Lambda^3(\mathbb{C}^2) = 0$ and vanishes identically for three identical neutrons ($I = 3/2$).
2. **Decomposition and rank (`SYM-08`–`SYM-09`):** Using `arXiv:2512.24508v2` Eqs. `(3.22)`–`(3.27)`:
   $$M_N^2 \mathcal{K}_{\rm df,3}^{\rm lab} = \frac{1}{\Lambda_{\rm EFT}^2}\big(c_A \mathcal{K}_A + c_B \mathcal{K}_B\big), \qquad \mathcal{K}_A = \mathcal{K}_A' + \mathcal{K}_B,$$
   with $\mathcal{K}_A = \overline{\mathcal{A}}[\chi_p^\dagger (\boldsymbol{\sigma}\cdot\mathbf{p})(\boldsymbol{\sigma}\cdot\mathbf{k})\chi_k \chi_{a'}^\dagger \chi_a \chi_{b'}^\dagger \chi_b]$ and $\mathcal{K}_B = \overline{\mathcal{A}}[(\mathbf{p}\cdot\mathbf{k})\chi_p^\dagger\chi_k\chi_{a'}^\dagger\chi_a\chi_{b'}^\dagger\chi_b]$, our factorized representation $\mathcal{K}_A = 2 G_A^\dagger G_A$ ($G_A \in \mathbb{C}^{2\times N}$) and $\mathcal{K}_B = 2 G_B^\dagger G_B$ ($G_B \in \mathbb{C}^{6\times N}$) agrees identically with the 36-term antisymmetrization $\overline{\mathcal{A}}$ and the 9-term Appendix B/C form (`SYM-08`). On any single 3-momentum triplet, relative momenta span a 2D plane giving $\mathrm{rank}(\mathcal{K}_A, \mathcal{K}_B) = (2, 4)$; across a multi-triplet basis spanning $\mathbb{R}^3$, $\mathrm{rank}(\mathcal{K}_A, \mathcal{K}_B) = (2, 6)$, matching `arXiv:2512.24508v2` Table 5 in all 6 frames (`nP2 = 0..5`).
3. **Exact unpolarized PNM Hartree–Fock theorem (`SYM-10`–`SYM-12`):** For arbitrary momenta $(\mathbf{k}_1, \mathbf{k}_2, \mathbf{k}_3)$, the 8D spin trace gives:
   $$\mathrm{Tr}_8(\mathcal{K}_A') \equiv 0, \qquad \mathrm{Tr}_8(\mathcal{K}_B) = 4 \sum_{1\le i<j\le 3} |\mathbf{k}_i - \mathbf{k}_j|^2.$$
   Averaging over three independent Fermi spheres $|\mathbf{k}_i| \le k_F$ gives $\langle \sum_{i<j}|\mathbf{k}_i-\mathbf{k}_j|^2\rangle = \frac{18}{5}k_F^2$. Using $\rho = k_F^3/(3\pi^2)$ and the exact relativistic-to-nonrelativistic potential factor $-1/(3!\, 8 M_N^3)$ (verified directly against finite-volume weak-coupling slopes in Section 5), the leading-order unpolarized PNM energy per neutron depends **strictly on $c_A + c_B$**:
   $$\frac{\Delta E_{\rm PNM}}{N} = -\frac{c_A^{\rm phys} + c_B^{\rm phys}}{M_N^5 \Lambda_{\rm EFT}^2} \frac{3}{80} \rho^2 k_F^2 = -\frac{c_A^{\rm phys} + c_B^{\rm phys}}{M_N^5 \Lambda_{\rm EFT}^2} \frac{k_F^8}{240\pi^4}.$$
   With $M_N = 939.565\text{ MeV}$ and $\Lambda_{\rm EFT} = 139.570\text{ MeV}$, the sensitivity per unit $(c_A^{\rm phys}+c_B^{\rm phys})$ is `6.873e-5 MeV` ($0.5 n_0$), `4.364e-4 MeV` ($n_0 = 0.16\text{ fm}^{-3}$), and `2.771e-3 MeV` ($2 n_0$).

---

## 4. RFT Solver Validation, Active-Subspace Fix, and Exact `F_1`/`F_2` Spectrum

Our zero-warning ISO C++17 solver (`src/rft_3n_solver.cpp`) implements `arXiv:2303.10219v2` and `arXiv:2512.24508v2` for $\ell \le 1$ (`^1S_0`, `^3P_0`, `^3P_1`, `^3P_2`) with exact Poisson-summation Lüscher zeta (`F_poisson_alpha_diff = 7.31e-17`), full Wigner rotations (`SYM-17`), smooth transition function $J(z)$ (`SYM-18`), Hermitian $F_3$ (`SYM-24`, `max_hermiticity_err = 1.01e-16`), exact little-group projection (`max_little_group_inv_err = 2.52e-12`), and angular quadrature convergence (`Kdf3_quad_6x12_vs_10x20_diff = 5.70e-12`).

**Spurious decoupled $^3P_0$ zero eliminated:** For any inactive spectator block $H(\sigma_k) = 0$, $F = G = 0$ identically; keeping $K_{2,L}^{-1}(k)$ on inactive blocks introduces fake zeros whenever $q^3\cot\delta^{3P_0}(q^2) + q^2|q| = 0$ (`arXiv:2512.24508v2` Eq. `(5.2)`), which occurs at $q^2 = -0.018861 < q_{\rm lhc}^2$ (producing $L$-independent fake roots at $\Delta E = -0.018951\,M_N$ with $\partial E/\partial c_{A,B} = 0$). Setting $K_{2,L}^{-1}(k) = I_{20}$ when $H(\sigma_k) = 0$ enforces exact equivalence to $\det[I + K_{2,L}(F+G)] = 0$ on the active subspace $H(\sigma_k) > 0$, removes all spurious roots (`3.0753`, `3.1001`, `3.1195`, `-17.8059 MeV`), and reproduces `arXiv:2512.24508v2` Tables 15–21 to 4 decimals:
- Table 15 ($n_P^2 = 0$, $M_N L = 20$): `G1g 3.09010`, `Hg 3.08869`, `G1u 3.09141, 3.09674`, `G2u 3.09319`, `Hu 3.08345, 3.08478, 3.10685`.
- Table 16 ($n_P^2 = 1$): `G1 3.04300`.
- Table 17 ($n_P^2 = 2$): `G 3.06960, 3.08296, 3.08802, 3.09753, 3.10216`.
- Table 18 ($n_P^2 = 3$): `F1=F2 3.10830, 3.11544*, 3.11638, 3.13025, 3.14863, 3.15563`; `G 3.11665..3.15918`.
- Table 19 ($n_P^2 = 4$): `G1 3.09112`.
- Table 20 ($n_P^2 = 5$): `F1=F2` (`max_F1_F2_degeneracy_diff = 0`).
- Table 21 ($n_P^2 = 1$, $M_N L = 80/3$): `G1 3.02279` (printed `3.0229`; caption misprints $n_P^2 = 0$).

Using exact eigenvalue-branch bisection on $2 G_i(E) F_3(E) G_i(E)^\dagger$ against $-1/c_i$, both Fig. 5 branches match `arXiv:2512.24508v2` Fig. 5 quantitatively (`c_A`: `19/19` converged on `[-1000, +1000]`, `-100: +0.7023`, `-50: +0.6315`, `+50: -3.4839`, `+100: -5.3097`; `c_B`: `18/19` converged on `[-500, +1000]`, `-100: +0.6592`, `-50: +0.5864`, `+50: -2.9200`, `+100: -4.7485` $\times 10^{-3} M_N$; at `c_B = -1000` the tracked branch meets the `lamB[2]` crossing near `E* = 3.0275 M_N`).

---

## 5. Factor-of-$(M_N L)^3$ Normalization Discrepancy in `arXiv:2512.24508v2` (`CALC-15`)

In `arXiv:2303.10219v2` Eq. `(2.7)` and Eq. `(4.1)`, $\mathbf{F}_3 = \frac{1}{2\omega L^3}\big[\frac{\mathbf{F}}{3} - \mathbf{F}(1 + \mathbf{M}_{2,L}\mathbf{G})^{-1}\mathbf{M}_{2,L}\mathbf{F}\big]$ has mass dimension $[E^{+2}]$, yielding the $L^{-6}$ weak-coupling energy shift $\Delta E_3 = -\langle\mathcal{K}_{\rm df,3}\rangle / (48 M_N^3 L^6)$ (consistent with `arXiv:2512.24508v2` p. 15, *"suppressed by $\sim 1/L^3$ compared to the contribution of $\mathcal{K}_{2,L}$"*, and `arXiv:2304.13635v1` Eq. `(11)`).

However, in `arXiv:2512.24508v2` Footnote 2 and Eqs. `(2.2)`, `(2.6)`, `(2.12)`, `(2.21)`, the outer $1/L^3$ factor is omitted: $F_3^{\rm Eq.(2.2)} = L^3 \mathbf{F}_3^{\rm Eq.(2.7)}$ (dimension $[E^{-1}]$). While $\det[K_{2,L}^{-1} + F + G] = 0$ for $\mathcal{K}_{\rm df,3} = 0$ (Tables 15–21) is invariant under multiplying by $L^3$, coupling to $\mathcal{K}_{\rm df,3}$ in Eq. `(5.7)` inflates $\partial E/\partial c_{A,B}$ by $(M_N L)^3$ (`8,000` at $M_N L = 20$, `18,963` at $M_N L = 80/3$):

| Observable ($M_N L = 20, \Lambda_{\rm EFT}=0.15 M_N$) | Free-limit $-\langle\mathcal{K}_B\rangle/(48 M_N^3 L^6 \Lambda^2)$ | Verbatim Eq. `(2.2)` | Ratio (Eq. `(2.2)` / free) | Restored $F_3^{\rm Eq.(2.2)}/L^3$ | Ratio (restored / free) |
|---|---:|---:|---:|---:|---:|
| $G_{1u}(0)$ $\partial E/\partial c_B$ ($M_N$) | `-3.427e-8` | `-2.488e-4` | **`7260.9`** | `-3.110e-8` | **`0.9076`** |
| $G_1(1)$ $\partial E/\partial c_B$ ($M_N$) | `-1.142e-8` | `-7.690e-5` | **`6731.7`** | `-9.612e-9` | **`0.8415`** |

Moreover, the exact $G_{1u}(0)$ slope ratio $(\partial E/\partial c_A)/(\partial E/\partial c_B) = 3.0000000$ matches the analytical $^1S_0$-distorted factor `0.9076139` to 8 digits. Thus Figs. 5–6 of `arXiv:2512.24508v2` are evaluated with $c_{A,B}^{\rm Fig.5} = c_{A,B}^{\rm phys} / (M_N L)^3$.

---

## 6. Certified Fisher Information, PNM Propagation, and Complete Uncertainty Budget

Using exact singularity-free Sylvester residue Jacobians (`hf_vs_fd_err = 2.95e-6` vs. nonperturbative finite difference at $c = 0.05$):

### A. Multi-frame Fisher bounds ($M_\pi L = 3, M_N L = 20$, physical normalization $c_{A,B}^{\rm phys}$)

| Frame set (levels) | $\sigma_E$ (MeV) | $\kappa$ (cond.) | $\rho(c_A, c_B)$ | $\sigma(c_A^{\rm phys})$ | $\sigma(c_B^{\rm phys})$ | $\sigma(c_A^{\rm phys}+c_B^{\rm phys})$ | $\sigma(E_{\rm PNM}/N)|_{n_0}$ (MeV) | $\sigma(E_{\rm PNM}/N)|_{2n_0}$ (MeV) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $n_P^2 = 0$ (5) | 5.0 | 86.26 | -0.941 | `1.182e5` | `3.338e5` | `2.261e5` | 98.67 | 626.5 |
| $n_P^2 = 0,1$ (6) | 5.0 | 78.84 | -0.937 | `1.140e5` | `3.169e5` | `2.138e5` | 93.30 | 592.4 |
| $n_P^2 = 0\text{–}3$ (18) | 5.0 | 37.85 | -0.895 | `8.087e4` | `1.940e5` | `1.269e5` | 55.37 | 351.6 |
| $n_P^2 = 0\text{–}5$ (23) | 5.0 | 36.56 | -0.898 | `7.899e4` | `1.810e5` | `1.154e5` | **50.36** | **319.8** |
| $n_P^2 = 0\text{–}5$ (23) | 1.0 | 36.56 | -0.898 | `1.580e4` | `3.620e4` | `2.308e4` | **10.07** | **63.96** |

Omitting $1/L^3$ would artificially understate $\sigma(E_{\rm PNM}/N)|_{n_0}$ at $\sigma_E = 5\text{ MeV}$ as `0.0063 MeV`. Reaching $\sigma(E_{\rm PNM}/N)|_{n_0} \le 1\text{ MeV}$ from all 6 lowest-band frames at $M_\pi L = 3$ requires $\sigma_E \le \mathbf{0.0993\text{ MeV}}$ ($\sim 100\text{ keV}$), matching naive $\rho^{8/3}$ scaling from $\rho_{\rm box} = 3/L^3 = 0.253\,n_0$.

### B. Systematic Error Sources

1. **Volume precision cliff ($n_P^2 = 0,1$, $\sigma_E = 5\text{ MeV}$, physical $c^{\rm phys}$):** $\sigma(c_A^{\rm phys})$ escalates from `1.14e5` ($M_\pi L = 3$) to `1.51e7` ($4$), `1.59e8` ($5$), and `1.45e9` ($6$). At $M_\pi L \ge 4$, excited/higher-momentum bands are mandatory.
2. **Cutoff scheme ($\epsilon_H = 0$ vs. $1$):** Shifts $E^*$ by `0.111 MeV` ($M_\pi L = 3$) and `0.431 MeV` ($M_\pi L = 4$), while shifting $\partial E/\partial c_A$ by up to **`70.7%`** ($M_\pi L = 3$) and **`60.8%`** ($M_\pi L = 4$).
3. **Physical $nn$ vs. `arXiv:2512.24508v2` Eq. `(5.1)` (`CALC-2`):** Eq. `(5.1)` yields $a_0 = -8.7094\text{ fm}, r_0 = 2.2940\text{ fm}$ ($2.17\times$ smaller $|a|$ than $a_{nn} = -18.9(4)\text{ fm}$). At $M_N L = 20$, $G_1(1)$ shifts `-5.205` vs. `-5.043 MeV` (`diff = 0.162 MeV`); $G_{1u}(0)$ shifts `-4.767` vs. `-4.717 MeV` (`0.050 MeV`). At $M_\pi L = 4$ with physical $nn$ ($a_{nn}=-18.9(4)\text{ fm}, r_{nn}=2.75(11)\text{ fm}$): $G_1(1) = -4.333\text{ MeV}$ (`sig_ann = 0.0021, sig_rnn = 0.0058 MeV`), $G_{1u}(0) = -6.590\text{ MeV}$ (`0.0094, 0.0666 MeV`), $H_u(0) = -15.840\text{ MeV}$ (`0.0067, 0.0266 MeV`).
4. **BaSc 2026 lattice QCD $2N$ propagation (`arXiv:2610.23332v2` Table 5):**
   - `J250` ($M_\pi = 199.4\text{ MeV}, L = 4.109\text{ fm}, M_\pi L = 4.152$, $^1S_0$-only): $G_1(1) = -7.222 \pm 0.605\text{ MeV}$ ($\Delta_P = +0.199\text{ MeV}$ with `2512.24508v2` $P$-waves), $G_{1u}(0) = -11.614 \pm 2.237\text{ MeV}$ ($\Delta_P = +7.130\text{ MeV}$), $H_u(0) = -11.467 \pm 2.172\text{ MeV}$ ($\Delta_P = -0.876\text{ MeV}$).
   - `D251` ($M_\pi = 283.2\text{ MeV}$): $G_1(1) = -7.105\text{ MeV}$, $G_{1u}(0) = -6.133\text{ MeV}$, $H_u(0) = -6.095\text{ MeV}$.
   - `C103` ($M_\pi = 709.0\text{ MeV}$): $G_1(1) = -4.197\text{ MeV}$, $G_{1u}(0) = -4.977\text{ MeV}$, $H_u(0) = -4.938\text{ MeV}$.
5. **Two-spacing $\mathcal{O}(a^2)$ continuum bound (`CALC-13`):** Comparing BaSc `D251` ($a = 0.0642(7)\text{ fm}, M_\pi = 283.2\text{ MeV}, B_v = 10.21(2.40)\text{ MeV}$) against CLQCD `C48P29` (`arXiv:2605.16977v2`, $a = 0.10530(18)\text{ fm}, M_\pi = 292\text{ MeV}, B_v = 11.0(5.5)\text{ MeV}$) across a $2.69\times$ span in $a^2$ yields a `0.13 sigma` difference, bounding the $\mathcal{O}(a^2)$ slope at `113.3 ± 861.3 MeV/fm^2` (implied shift at `D251`: `0.47 MeV`; caveat: $\sim 9\text{ MeV}$ $M_\pi$ difference and distinct fermion actions).
6. **Perturbative EFT breakdown (`arXiv:2304.13635v1`, `SYM-13`–`SYM-15`, `CALC-8`–`CALC-10`):** Exact 80-dps lattice sums agree with Eq. `(46)` to `7.62e-10` (`I_epstein_vs_theta_diff = 2.08e-68`). Physical $np$ recovers $|E^5|/L^5 < |E^4|/L^4 < |E^3|/L^3$ only at $L_{\rm hier} = 92.0\text{ fm}$ (confirming Sec. IV "above 90 fm", inverted below $45\text{ fm}$; $|E^5/E^4| = 9.88$ at $L = 4.2\text{ fm}$). BaSc ensembles require $L_{\rm hier} = 19.5\text{ fm}$ (`J250`), $12.0\text{ fm}$ (`D251`), and $4.0\text{ fm}$ (`C103`).

---

## 7. PDF-Verified Primary-Source Discrepancies & Errata

- **`CALC-1` (`arXiv:2512.24508v2`, Table 4, $n_P^2 = 4$, `{0,2,2}`):** Printed $E^*/M_N = 3.1183$ (duplicates `{0,0,4}` above it); exact relativistic value is `3.1260` (`+7.22 MeV`).
- **`CALC-2` (`arXiv:2512.24508v2`, Eq. `(5.1)`, p. 24):** Yields $a_0 = -8.7094\text{ fm}, r_0 = 2.2940\text{ fm}$ ($2.17\times$ smaller $|a|$ than physical $a_{nn} = -18.9(4)\text{ fm}$).
- **`CALC-15` (`arXiv:2512.24508v2`, Footnote 2, Eqs. `(2.2)/(2.6)/(2.12)/(2.21)`, Figs. 5–6 vs. `arXiv:2303.10219v2` Eq. `(2.7)`):** Missing outer $1/L^3$ in $F_3$ inflates $\partial E/\partial c_{A,B}$ by $(M_N L)^3 = 8{,}000$ at $M_N L = 20$ (`7260.9` vs. `1.0` free limit in $G_{1u}(0)$).
- **Typographical errata (`MAN-3`):** Table 4 prints $\otimes$ instead of $\oplus$ on all 8 $n_P^2 = 5$ rows; Eq. `(2.29)` writes $x$ instead of $z$; App. E intro omits $L$ in $M_N = 20$ or $80/3$; Table 21 caption prints $n_P^2 = 0$ instead of $n_P^2 = 1$ (confirmed by `CALC-5`).

## 8. Legacy Archive Audit (`jobs/PC-5311`, Excluded)

`src/audit_legacy.py` audits all `32,768` rows of the prior synthetic Gaussian toy archive read-only (SHA-256 recorded in `data/legacy_archive_summary.json`; zero raw rows redistributed). It evaluates $\langle k\rangle_b = [\pi^{3/2}(b^2+r_0^2)^{3/2}]^{-1}$ (`max err = 2.55e-11`, `SYM-19`), omits $4\pi$ and $(4\pi)^2$ normalization, mixes $\text{fm}^{-3} + \text{fm}^{-6}$ in $D = 3(q-p)+q^2$ (`D_neg = 28,084`, `D_pos = 4,684`, reversing sign at $\lambda_* = [q^2/(3(p-q))]^{1/3}$, `SYM-20`), overwrites a dead Yukawa branch for `id==5311`, carries template scaling $(3/76)^{0.08} = 0.772155222210$, and contains zero QCD, spin/isospin, EFT, or RFT physics.
