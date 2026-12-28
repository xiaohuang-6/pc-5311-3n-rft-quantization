# PC-5311 (`PC-005311`): Relativistic Three-Neutron RFT Quantization, Symmetry Proofs, Normalization Audit, and Certified Fisher / Uncertainty Budget

**Claim:** `partial result` (no new physical-pion-mass lattice QCD 3n/3N gauge ensemble or spectrum is generated; those remain open per `arXiv:2601.04147v2` Sec. 1, Sec. 3.5, and Sec. 4).

**Author / Solver:** Xiao Huang (Duke University, `xiaohuang-6`, ORCID `https://orcid.org/0000-0002-8680-7029`)

## What This Repository Certifies

1. **Exact `24/24` zero-residual SymPy proofs (`src/exact_symbolic_proofs.py` → `data/symbolic_proofs.json`):**
   - Resolves the open exact $F_1 = F_2$ degeneracy observed in `arXiv:2512.24508v2` Sec. 5.2 (`n_P^2 = 3`, $C_{3v}^D$, and `n_P^2 = 5`, $C_s^D$) via anti-unitary $\Theta = \mathcal{P}\mathcal{T} = (-i\sigma_y)^{\otimes 3}K$ ($\Theta^2 = -\mathbf{I}_8$, $[\Theta, U(g)] = 0$, $\Theta P_{F_1}\Theta^{-1} = P_{F_2}$, contrasted with purely real $C_{4v}^D$ doublets $G_1, G_2$) (`SYM-01`–`SYM-06`).
   - Proves the $3n$ Pauli no-go theorem (all derivative-free local $6n$ contacts vanish; $c_E$ decouples), exact Pauli/Appendix B–C equivalence, **non-collinear** single-triplet rank `(2, 4)` vs. **collinear** `(0, p, -p)` / `(0, 0, p)` rank `(2, 2)` vs. multi-triplet rank `(2, 6)`, and the exact **tree-level** unpolarized Fermi-sphere trace $\mathrm{Tr}_8(\mathcal{K}_A') \equiv 0$, $\mathrm{Tr}_8(\mathcal{K}_B) = 4\sum_{i<j}|\mathbf{k}_i-\mathbf{k}_j|^2$, and $G_1(1)$ element $\langle 0+,0-,p+|\mathcal{K}_B|0+,0-,p+\rangle = 2p^2$ (with tree-level HF formula explicitly marked **illustrative only** for bare $\mathcal{K}_{\rm df,3}$ coefficients, not a physical PNM EOS prediction without integral-equation or EFT matching) (`SYM-07`–`SYM-12`).
   - Certifies `arXiv:2304.13635v1` Eqs. `(11)` & `(45)` ($\mathrm{d}E_6/\mathrm{d}\ln\mu = 0$, Wigner $\mathrm{SU}(4)$ 3-boson limit, effective-range and $1/M^3$ matching), `arXiv:1106.2276v3` Eq. `(3.2)` parity-odd decoupling, $\mathrm{SU}(2)$ Wigner identity, transition function $J(z)$, legacy defect identities, Fisher determinant, two-spacing $\mathcal{O}(a^2)$ bound, OPE left-hand cut, and Hermiticity of $F_3$ (`SYM-13`–`SYM-24`).

2. **Zero-warning ISO C++17 relativistic $3n$ RFT quantization solver (`src/rft_3n_solver.cpp` → `data/rft_3n_results.json`):**
   - Full $\ell \le 1$ ($^1S_0, {}^3P_0, {}^3P_1, {}^3P_2$) quantization condition with exact Poisson-summation Lüscher zeta (above threshold `F_poisson_alpha_diff = 7.31e-17`, subthreshold `F_subthr_poisson_alpha_diff = 1.24e-17`), restored subthreshold RFT finite PV terms $+2\pi^2\kappa$ ($\ell=0$) and $+\frac{2}{3}\pi^2 x\kappa$ ($\ell=1$) so $\mathcal{K}_{2,L}^{-1} + F \to \mathcal{M}_2^{-1}$ as $L\to\infty$, Wigner spin rotations, Hermitian eigensolver (`max_hermiticity_err = 1.01e-16`), little-group invariance across $n_P^2 = 0\text{–}5$ (`max_little_group_inv_err = 2.52e-12`), active-block $K_{2,L}^{-1} = I_{20}$ enforcement on $H(k)=0$, free-pole interval subdivision, exact ranks `(2, 6)` matching Table 5, and exact `F1 == F2` degeneracy (`max_F1_F2_degeneracy_diff = 0`).
   - Reproduces **all `40/40` lowest-band levels** of `arXiv:2512.24508v2` Tables 15–21 to `<= 7.69e-5 M_N` (`0.072 MeV`; `36/40` round identically to 4 printed decimals, with the remaining 4 differing by `5.08–7.69e-5 M_N`), flags `T18 F1=F2[1] = 3.1154330` (`3.1154*`) as an **unphysical-residue ghost state** (`dlam/dE = +1.064e-2 > 0`), confirms Sec. 5.2 $\epsilon_H = 1$ shifts (`F1: 3.11425*, 3.11644`; `G: 3.11558, 3.13368, 3.13609`), and matches both Fig. 5 branches (`c_A`: `19/19` on `[-1000,+1000]`; `c_B`: `17/19` on `[-500,+500]`).
   - Computes exact singularity-free Sylvester residue Jacobians $\partial E/\partial c_{A,B}$ across $n_P^2 = 0\text{–}5$, $M_\pi L = 3\text{–}6$, $\epsilon_H = 0, 1$, physical $nn$, and published BaSc 2026 (`arXiv:2610.23332v2`) `J250`, `D251`, and `C103` $2N$ inputs with stat+sys variations and $P$-wave ablation.

3. **80-dps `mpmath` / 50-digit `python-flint` Arb certification (`src/arb_certify.py` → `data/arb_cert_results.json`):**
   - Certifies 3D lattice sums $I, J, K$ (`I_epstein_vs_theta_diff = 2.08e-68`), level-by-level Tables 15–21 comparison (`36/40` exact 4-dec, `max = 7.69e-5 M_N`), and BMR2023 perturbative breakdown ($L_{\rm hier} = 92.0\text{ fm}$ physical $np$, $19.5\text{ fm}$ `J250`, $12.0\text{ fm}$ `D251`, $4.0\text{ fm}$ `C103`).
   - **Key normalization finding (`CALC-15`):** Audits `arXiv:2512.24508v2` Footnote 2 / Eqs. `(2.2), (2.6), (2.12), (2.21)` / Figs. 5–6 versus `arXiv:2303.10219v2` Eq. `(2.7)` and exact weak-coupling shift $-\langle \Psi|\mathcal{K}_{A,B}|\Psi\rangle/(8 M_N^3 L^6 \Lambda_{\rm EFT}^2)$. Restoring $1/L^3$ maps $c_{A,B}^{\rm phys} = (M_N L)^3 c_{A,B}^{\rm Fig.5}$ (`8,000x` at $M_N L = 20$), reconciling $G_{1u}(0)$ (`<K_B>=4k_0^2`, free `-3.427e-8 M_N`) to `0.9076` (`7260.9` verbatim) and $G_1(1)$ (`<K_B>=2k_0^2`, free `-1.713e-8 M_N`) to `0.5619` (`4494.9` verbatim).
   - **Fisher & systematics (excluding ghost `3.1154*`, `n = 22` physical levels at $M_\pi L = 3, \sigma_E = 5\text{ MeV}$):** `cond = 36.16`, `rho = -0.897`, $\sigma(c_A^{\rm phys}) = 7.86\times 10^4$, $\sigma(c_B^{\rm phys}) = 1.80\times 10^5$, $\sigma(c_A^{\rm phys}+c_B^{\rm phys}) = 1.15\times 10^5$. Illustrative tree-level HF sensitivity only (withdrawn as physical PNM EOS predictions due to cutoff-scheme dependence `61.5%–69.2%` under $\epsilon_H = 0 \to 1$ and missing integral-equation/EFT matching): `50.10 MeV` at $n_0$ (vs. `0.00626 MeV` Eq. `(2.2)` artifact). Also propagates physical $nn$, BaSc `J250`/`D251`/`C103`, volume cliff ($M_\pi L = 3\text{–}6$), and two-spacing $\mathcal{O}(a^2)$ bound (`D251` vs. `C48P29`, `arXiv:2605.16977v2`: `113.3 ± 861.3 MeV/fm^2`).

4. **Computed primary-source audit (`src/audit_primary_sources.py` → `data/primary_source_audit.json`):** `13/16` `checked_by_calculation` matches (incl. `CALC-16` covering all `40` levels of Tables 15–21), **`3` PDF-verified discrepancies** (`CALC-1`, `CALC-2`, `CALC-15`), `8` `manual_reading_only` entries, zero hardcoded `verified`/`confirmed` booleans.

5. **Read-only legacy archive audit (`src/audit_legacy.py` → `data/legacy_archive_summary.json`):** Audits all `32,768` synthetic Gaussian toy rows (SHA-256 recorded, excluded from all physics, zero raw rows redistributed).

## Reproducing & Verifying

```bash
bash verify.sh
```

`verify.sh` refuses `python3 -O` and `PYTHONOPTIMIZE=1`, verifies `PYC_COUNT=0`, checks `manifest.json` SHA-256 integrity, builds `src/rft_3n_solver.cpp` with `-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror` and checks byte-identical replay of `data/rft_3n_results.json`, verifies all `24/24` SymPy proofs, `arb_certify.py`, `audit_legacy.py` (works offline too), `audit_primary_sources.py`, runs `24/24` adversarial tamper rejection tests (`src/tamper_suite.py`), and scans for leaks/forbidden files (`LEAK_HITS=0`).

## File Layout

- `src/` — SymPy, Arb/mpmath, C++17 RFT solver, legacy audit, computed primary-source audit, manifest builder, 24-test tamper suite.
- `data/` — Regenerable certified JSON outputs (`symbolic_proofs.json`, `rft_3n_results.json`, `arb_cert_results.json`, `primary_source_audit.json`, `legacy_archive_summary.json`).
- `proof.md` — Full derivation, complete 40-level Tables 15–21 comparison, PDF-printed equation citations, error budget, errata table, and honest scope statement.
- `log.md` — Slurm provenance and bug-fix chronology (incl. `revision-1` fixes).
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `verify.sh`, `manifest.json`, `check_output.txt`, `LICENSE` (Apache-2.0 code / CC BY 4.0 text & data).

No third-party PDFs, `.tex` sources, checkers, or raw legacy archive JSON rows are redistributed.
