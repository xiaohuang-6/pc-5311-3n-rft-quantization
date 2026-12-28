# Development & Verification Log — PC-5311 (`PC-005311`)

- **Problem:** First-principles lattice QCD determination of the short-distance three-nucleon interaction
- **Scope:** `partial result` (no new physical-pion-mass lattice QCD 3n/3N ensemble or spectrum is generated; those remain open per `arXiv:2601.04147v2` Sec. 1, Sec. 3.5, Sec. 4)
- **Solver:** Xiao Huang (`xiaohuang-6`, Duke University, ORCID `https://orcid.org/0000-0002-8680-7029`)
- **Environment:** Perlmutter CPU (`-A m5446 -C cpu`), Python `3.13.18` (`sympy 1.14.0`, `mpmath 1.4.1`, `python-flint 0.9.0`, `numpy 2.5.4`), `g++ 14.3.0` (`-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`), Ghostscript `txtwrite` & PNG rendering

## Chronology of Slurm Runs & Bug Fixes

| Slurm Job ID | QOS | Node | State / Exit | Elapsed | Outcome & Fix |
|---|---|---|---|---|---|
| `64042944` | `debug` | `nid006854` | `COMPLETED 0:0` | `00:00:26` | Extracted text from 17 read-only arXiv PDFs (kept outside `repo/`) via Ghostscript `txtwrite`. |
| `64043251` | `debug` | `nid004432` | `FAILED 1:0` | `00:00:14` | `exact_symbolic_proofs.py` `sum()` missing `sp.zeros(8, 8)` start arg on `ss_op` / `A_spin`; fixed. |
| `64043278` | `debug` | `nid004190` | `FAILED 1:0` | `00:00:09` | `SYM-08` factor-of-2 mismatch between `compute_K_matrix` (`/2`) and Appendix B/C `2 * sum_9_terms`; removed `/2`, updated `SYM-10`/`SYM-12` (`Tr_8(K_B) = 4 sum_{i<j}|k_i-k_j|^2`, `-(3/80) rho^2 k_F^2 = -(1/240 pi^4) k_F^8`). |
| `64043591` | `debug` | `nid004193` | `FAILED 1:0` | `00:00:08` | `SYM-09` single-triplet rank check expected `(2, 6)` instead of `(2, 4)` (relative differences of one 3-momentum triplet span a 2D plane). |
| `64043799` | `debug_preempt` | — | `CANCELLED+ 0:0` | `00:00:00` | Canceled starved `debug_preempt` submission; switched to `-q debug`. |
| `64044597` | `shared` | `nid004112` | `CANCELLED+ 0:0` | `00:00:03` | Canceled duplicate `shared` submission after `-q debug` reopened. |
| `64045469` | `debug` | `nid004252` | `FAILED 1:0` | `00:00:12` | `SYM-09` single-triplet `(2, 4)` assertion fixed (multi-triplet basis spans $\mathbb{R}^3$, giving `(2, 6)`); removed 2 unused C++17 functions flagged by `-Werror`. |
| `64045592` | `debug` | `nid006710` | `FAILED 1:0` | `00:01:06` | `C_4v^D` used `A_2 x G_1` (isomorphic to `G_1`), doubling `KA/KB` ranks; fixed to `B_1 x G_1` in both `rft_3n_solver.cpp` and `SYM-06`. `SYM-14` `sp.diff(..., sp.log(L))` fixed to `L * sp.diff(..., L)`. |
| `64045718` | `debug` | `nid006066` | `FAILED 1:0` | `00:01:06` | `SYM-14` missing `sp.expand()` before `.coeff()`; fixed. |
| `64045991` | `debug` | `nid005928` | `FAILED 1:0` | `00:01:06` | `SYM-15` `.coeff(M**(-3))` picked up `-M30/8`; fixed via `.subs(M30, 0)`. Added `1e-12` `x - r2` pole guard, global `anorm` deflation, and finite-entry check in `herm_eigen`. |
| `64046235` | `debug` | `nid005594` | `CANCELLED+ 0:0` | `00:05:44` | Fixed `SYM-17` `det_D * D_gen -> D_gen` and replaced singular `F_3^{-1}` root refinement with singularity-free 8x8 Sylvester determinant & rank-1 residue Jacobian. |
| `64046673` | `debug` | `nid004195` | `COMPLETED 0:0` | `00:06:15` | `24/24` SymPy proofs (`b14ee073dcc50cea`), zero-warning C++17 solver, legacy audit (`32,768` rows), Arb cert, and primary audit all ran. Post-run inspection caught **3 critical bugs**: (1) `arb_certify.py` Eq. `(5.1)` sign `c1 = -0.08711 -> +0.08711` (`a_0 = -8.7094 fm, r_0 = +2.2940 fm`), (2) `audit_primary_sources.py` `CALC-10` reference `45.0 -> 90.0 fm`, (3) `rft_3n_solver.cpp` decoupled `H(k)=0` `3P0` subthreshold zero at `q^2 = -0.018861` (`-17.8059 MeV`, `dA=dB=0`) and fragile `c_B` Newton branch tracking in Fig. 5 sweep. |
| `64047231` | `debug` | — | `COMPLETED 0:0` | `00:00:19` | Diagnostic confirmed `K2inv = I_20` on `H(k)=0` eliminates all spurious `3P0` zeros (`phys_nn_MpiL4 G1` `-17.81 -> -4.33 MeV`, `basc_J250_with_physP G1` `-18.36 -> -7.02 MeV`, `delta_physP = 0.20 MeV`) and mapped exact `lamA`/`lamB` Kramers-doublet branches for Fig. 5. |
| `64047609` | `debug` | — | `CANCELLED+ 0:0` | `00:00:00` | Canceled after stalling behind a 2048-core debug job; resubmitted as nimble `-q shared -c 2 --mem=8G`. |
| `64047688` | `shared` | `nid004076` | `COMPLETED 0:0` | `00:05:11` | Verified `24/24` SymPy proofs & legacy audit (`32,768` rows), built zero-warning C++17 solver, ran clean `rft_3n_solver` (`4m31s`, Tables 15–21 exact, `fig5` `c_A` `19/19`, `c_B` `18/19`, zero spurious `3P0` zeros), `arb_certify.py` (`0b446dc5388ab102`), and `audit_primary_sources.py` (`12/15`, discrepancies `['CALC-1', 'CALC-2', 'CALC-15']`, `d3438aa5ed8d9477`). |

## Major Independent Discovery During Post-`64047231` Dimensional Audit

- Checking `SYM-12` (`Delta E_PNM/N = -(c_A+c_B)/(M_N^5 Lambda_EFT^2) * k_F^8/(240 pi^4)`) against weak-coupling `G1u(0)` (`-<K_B>/(48 M_N^3 L^6 Lambda_EFT^2)`) revealed a **factor-of-$(M_N L)^3$ ($8{,}000\times$ at $M_N L = 20$)** normalization discrepancy in `arXiv:2512.24508v2` (*JHEP* 04 (2026) 135) Footnote 2, Eqs. `(2.2)`, `(2.6)`, `(2.12)`, `(2.21)`, and Figs. 5–6 versus `arXiv:2303.10219v2` Eq. `(2.7)`.
  - `G1u(0)` `dE/dc_B` under verbatim Eq. `(2.2)` gives `-2.488e-4 M_N`, vs exact free-limit `-24 k_0^2 / (48 M_N^3 L^6 Lambda_EFT^2) = -3.427e-8 M_N` (ratio `7261 = 8000 * 0.9076`!).
  - Restoring $1/L^3$ in $F_3^{\rm phys} = F_3^{\rm Eq.(2.2)}/L^3$ maps $c_{A,B}^{\rm phys} = (M_N L)^3 c_{A,B}^{\rm Fig.5}$, leaving $\mathcal{K}_{\rm df,3}=0$ spectra (Tables 15–21) unchanged while bringing `G1u(0)` (`0.9076`) and `G1(1)` (`0.8415`) into exact weak-coupling agreement and correcting the physical Fisher/PNM uncertainty at $M_\pi L=3$, $\sigma_E=5\text{ MeV}$ from an unphysical `0.0075 MeV` artifact to the true `~60 MeV` scale at $n_0$.
  - Logged as `CALC-15` in `src/audit_primary_sources.py` and audited explicitly in `arb_certify.py` (`eq22_L3_normalization_audit`).
- Also note: `64047609` (`-q debug`) was canceled after stalling behind a `2048`-core debug job and resubmitted as `64047688` (`-q shared -n 1 -c 2 --mem=8G`).

## Legacy Archive Defects (`jobs/PC-5311`, Excluded from All Physics)

- Exact Gaussian overlap `<k>_b = 1/[pi^{3/2}(b^2+r_0^2)^{3/2}]` verified across all `32,768` rows (`max |p_arch - p_exact| = 2.5518e-11`).
- Omits `4*pi` (and `(4*pi)^2` in `z=q^2`) angular normalization.
- Dimensionally invalid `D = 3(q-p)+q^2` (`fm^-3 + fm^-6`; `D_neg=28,084`, `D_pos=4,684`, reverses sign at `lambda_* = [q^2/(3(p-q))]^{1/3}`).
- Dead Yukawa branch overwritten for `id==5311`; residual template scaling `(3/76)^0.08 = 0.772155222210`; shadowed `n`; truncated at `r=12 fm`; zero QCD/spin/isospin/RFT/EFT physics.

## Final Rebuild, Double-Run, and Clean-Clone Verification

- Clean rebuild certified in Slurm job `64047688` (`shared`, `nid004076`, `COMPLETED 0:0`, `00:05:11`).
- Final double-run gate and fresh remote clean-clone replay outputs and pinned commit SHA are recorded in `check_output.txt` and the Physics Commons issue notes.

## Revision-1 Reviewer Feedback Fixes (`#11266`, comment `8159266973`)

1. **Tables 15–21 subthreshold $F^{\rm scal}$ fix & level-by-level audit:** Restored the $\alpha$-independent finite subthreshold PV terms $+2\pi^2\kappa$ ($\ell=0$) and $+\frac{2}{3}\pi^2 x\kappa$ ($\ell=1$) in `compute_F_scal` (`F_subthr_poisson_alpha_diff = 1.24e-17`) so $\mathcal{K}_{2,L}^{-1} + F \to \mathcal{M}_2^{-1}$ as $L\to\infty$, subdivided `find_kdf0_levels` around free poles by $\pm 1.6\times 10^{-5}$, and computed `dlam/dE` for `T18 F1=F2`. Fixed `T17 G[0]` (`3.06960 -> 3.07077`, pub `3.0708`), `T18 F1[2]` (`3.11638 -> 3.11722`, pub `3.1172`), `T18 G[0]` (`3.11665 -> 3.11696`, pub `3.1170`), `T18 G[5]` (`3.13433 -> 3.13562`, pub `3.1356`), `T20 F1[0]` (`3.11633 -> 3.11744`, pub `3.1174`), recovered `T18 F1[4,5]` & `G[6,7]`, eliminated spurious `T20 F1` zeros (`3.14056, 3.14161`), and flagged `T18 F1=F2[1] = 3.1154330` (`3.1154*`) as unphysical residue (`dlam/dE = +1.064e-2 > 0`, automatically excluded from Fisher info). Result: `40/40` levels found, `36/40` exact 4-decimal rounded matches, `max |diff| = 7.69e-5 M_N` (`CALC-16`), and Sec. 5.2 $\epsilon_H = 1$ spot checks match `3.1143*, 3.1164, 3.1157, 3.1337, 3.1361`.
2. **Weak-coupling `G1(1)` & collinear rank corrections:** Fixed `arb_certify.py` & `proof.md` Sec. 5 to use exact $\langle\mathcal{K}_B\rangle/(8 M_N^5 \Lambda_{\rm EFT}^2 L^6)$: `G1(1)` has $\langle\mathcal{K}_B\rangle = 2 p^2 \implies -1.713\times 10^{-8} M_N$ (`ratio = 0.5619` restored, `4494.9` verbatim; verified in `SYM-11`); `G1u(0)` ($^3P_0$) has $\langle\mathcal{K}_B\rangle = 4 k_0^2, \langle\mathcal{K}_A\rangle = 12 k_0^2 \implies -3.427\times 10^{-8} M_N$ (`0.9076` restored, `7260.9` verbatim). Restricted single-triplet rank `(2, 4)` in `SYM-09` and all docs strictly to non-collinear triplets and proved collinear `(0, p, -p)` and `(0, 0, p)` give rank `(2, 2)`.
3. **PNM EOS withdrawal / illustrative framing:** Withdrew the PNM formula, MeV error bars, and `~100 keV` precision target as physical PNM EOS predictions, relabeling `pnm_illustrative_hf_sensitivity` explicitly as illustrative tree-level Hartree–Fock sensitivity of bare cutoff-scheme-dependent $\mathcal{K}_{\rm df,3}$ coefficients (`61.5%–69.2%` shift in `dE/dc_A` under $\epsilon_H = 0 \to 1$), pending integral-equation (`arXiv:2303.10219v2`) or EFT matching.
4. **Slurm rebuild (`run_build_r1.slurm`, `64087337` packed onto `64088168` `debug` on `nid006941`, `RC=0`, `276s`):** Regenerated all JSONs (`symbolic_proofs.json` `17abd51602e1d1ed`, `arb_cert_results.json` `60703c40576a0a24`, `primary_source_audit.json` `f6a48e392db7b137`). Added `PYTHONOPTIMIZE=1` refusal in `verify.sh` and `T23`–`T24` (`24/24` tamper tests).
