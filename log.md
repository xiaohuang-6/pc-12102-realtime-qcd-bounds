# Research & Verification Log — PC-012102

1. **Duplicate check:**
   - Searched `accepted.json` (Round 7 archive) for `PC-12102`, `PC-012102`, `real-time QCD`, `continuum real-time`, `2608.16783`, `2507.15840`: `0` matches.
   - Searched live GitHub issues (`--state all`) for `PC-12102`, `PC-012102`, `2608.16783`, `2507.15840`, `2605.20417`, `2608.21258`, `real-time QCD`, `axial-gauge`, `SU(3)`: `0` duplicate submissions for PC-012102. (Related but distinct issue `#3929` addresses PC-5329, uniform BQS pressure equivalence.)

2. **Initial solver & data audit:**
   - Read the problem metadata, README, and 37-line SU(3) heat-kernel truncation script.
   - Identified exact parameter grid: `6` spatial sizes `N in {8, 12, 16, 24, 32, 48}`, `64` heat-kernel parameters `t in [1e-3, 10^{-0.5}]`, `32` tolerances `eps in [1e-4, 1e-1]`, total `12,288` rows.
   - Packaged all `12,288` rows in scrubbed form into `data/pc12102_audit_summary.json.gz` (`220,466` bytes, `gz sha256 = e8937b657d5b1ead692e1972560f96ec8e7894879888d9883978ff3faefa2dff`, `raw sha256 = 7ce7d559b2480f135c0707fd5bcec7ad46b9709dfc004501e5874cca27654ce9`).
   - Verified `0` arithmetic mismatches in `K`, `link_qubits`, `total_gauge_qubits`, `tail_sum`, `last_bin`, and `wilson_shots` across all `12,288` rows; flagged `float64` integer-precision loss on `dim` starting at `K = 232` (`b = 54`); proved `k >= 801` omitted tail satisfies `links * tail / W <= 6.17784e-59`; checked shifted Weyl asymptotic `W(t) t^4 e^{-t} / (sqrt(3) pi) -> 1` (initial rounding superseded by exact `arf.man_exp()` intervals `[0.999999999999, 1.000000000001]` in item 6).
   - Documented why the static heat-kernel envelope alone does not bound real-time continuum QCD evolution.

3. **Primary literature download & verification:**
   - Downloaded LaTeX sources for `arXiv:2507.15840v2`, `arXiv:2608.16783v2` (*Phys. Rev. D* 114, 094507 (2026)), `arXiv:2605.20417v1`, `arXiv:2608.21258v1`, `arXiv:2506.06511v2`, and `arXiv:2110.06942`.
   - Crossref-verified `14/14` DOIs and live HTTP-checked all cited arXiv/DOI URLs (`HTTP 200` on all arXiv abstracts and non-paywalled DOIs; Crossref metadata confirmed for the Science 2012 paper paired with `arXiv:1111.3633`).
   - Caught exact `Ross & Selinger (2016)` statement (`3 log_2(1/eps) + O(log log(1/eps))` typical case under mild number-theoretic hypothesis) and exact continuum-limit Kogut–Susskind `H_B = (1/(a g^2)) sum_P (6 - Tr(U_P + U_P^dag))` normalization matching the Wilson action.

4. **Analytical derivations & literature errata:**
   - Derived exact Peter–Weyl polynomials `S(k)`, `D_tri(K)`, `D_sq(L)` (`D_sq/D_tri -> 62`), Theorem 1 error budget + exact `SU(3)` `Re Tr(U)/3 in [-1/2, 1]` range, and Theorem 2 non-asymptotic `(3+1)D` SU(3) Kogut–Susskind truncation theorem (initial `A_sector` bound and `K_tilde = 886,846` superseded by rigorous block-commutator `A_direct` bound and `K_tilde = 1,076,884` in item 6).
   - Audited `arXiv:2608.16783v2` line by line:
     - Confirmed all 8 SU(3) structure-constant/generator counts `[54, 364, 50, 8, 8, 17, 100, 15]` and scalar metaplectic identity on `L^2(R)` (both `Delta > 0` and `Delta < 0`).
     - Proved Defect 4a: row `l^1` norm `floor((L+1)^2/4)/2` vs. spectral `l^2` norm in Eq. (4.21) (ratio `-> pi^2/8`, exact saturation on `a = 8`).
     - Proved Defect 4b: missing `x_3 = 0` Dirichlet boundary term in Eq. (3.9c), sharp `Delta E_1 = 25/3` (vs. `32/3`), dropped `(kappa + 1)`, and infidelity-vs-`L^2`-norm qubit penalty (initial `+9` to `+12` superseded by `+10` to `+13` via `eps_p = eps^2/8` in item 6).
     - Proved Defect 4c: linear operator extraction in Eq. (5.9) (from scalar identity Eq. (5.8)) converges to the wrong `O^2` Hamiltonian as `Delta t -> 0`; proved exact constant-`b_0` identity, symmetric 5-term `O`-linear `O(Delta^3)` fix (`ratio = 7.8234`), and 9/17-term `b=e, c=d` fix with exact ordering shift `+1/2`.
   - Recounted Davoudi & Stryker (2026) Table 1 counts in exact integer arithmetic and evaluated RESOs Bessel finite-volume bounds (`m_pi` and `eps_E = 10 MeV`) in 80-digit `arb`.

5. **Verification catches & fixes during `verify.py` development:**
   - Caught and replaced two-argument `flint.arb(num, den)` calls (which construct a ball `num +/- den`) with exact division `arb(num) / den`; recomputed exact `B3-nf2` `K_tilde = 886,846` (correcting provisional `1.055e6`, later superseded by `1,076,884` with `A_direct` in item 6).
   - Replaced `N_step = 2000` test tolerance for the `O(N_t^{-1/2})` `M_lin` convergence with `N_step = 200,000` separating `lambda = -1` (`< 1e-6`) and `lambda = +2` (`< 2e-2`), both `> 1.0` away from the true `O` evolution.
   - Removed literal synthetic tokens from `verify.py`'s privacy self-test and regexes so the verifier itself passes with `0` privacy hits.
   - Caught and fixed the `pi/3` vs `2pi/3` Weyl-chamber angle range in the initial exploration of `W(t) t^4`, discovering the exact shifted Weyl asymptotic `W(t) t^4 e^{-t} / (sqrt(3) pi) -> 1`.
   - Caught and fixed `Decimal.quantize(Decimal(10)**k)` for `k > 0` (which carries exponent `0` rather than `k`) by switching to `Decimal(f"1e{exp - sig + 1}")` with strict post-format string-level outward-rounding assertions, confirming `R_quoted^{3/2} in [5.143492460e+13, 5.143492461e+13]` and `R_tight^{3/2} in [4.515548936e+12, 4.515548937e+12]`.
   - Re-audited every cited equation and lemma number directly against the downloaded arXiv LaTeX sources (`2608.16783v2`: Eqs. `(3.9c), (4.21), (4.22), (4.27), (4.30), (5.8), (5.9)`; `2110.06942`: Lemmas `1, 2, 3, 4`, Thm `1`, and `eq:first_order_trotter_error_exact` in Proof of Thm `3`; `2506.06511v2`: Eq. `(9)` / `eq:eps_suppression`).

6. **Referee round-1 remediation (6 blocking + 6 minor fixes):**
   - Dropped invalid `A_sector` decomposition in Theorem 2 (boundary term `Pi H_diag Pi H_off overline{Pi}` does not cancel); replaced with the rigorous block-commutator `A_direct = 2 E_max ||H_off|| + 2 ||H_M|| ||H_hop|| + ||H_M|| ||H_off|| + ||H_off||^2` bound (stress-tested on the referee counterexample and 100 random matrices, plus `Delta - 1` minimality assertions). Revised benchmarks: `B1-YM` (`Delta=19, K_tilde=2,504`), `B2-nf2` (`Delta=23, K_tilde=19,560`), `B3-nf2` (`Delta=35, K_tilde=1,076,884`), `B3-g10` (`Delta=35, K_tilde=220,322`, exact `g=10`).
   - Corrected total plaquette norm to `||H_P|| = 9/(a g^2)` (with traceless `||H_P^{off}|| = 6/(a g^2)` after moving the scalar `6 N_P/(a g^2)` into `H_R^{(l)}`/`H_diag`).
   - Replaced `arb.lower()/upper().str(..., radius=False)` with exact `arf.man_exp()` rational outward rounding (`Fraction` exact floor/ceil, non-degeneracy assertion), and included the certified `k >= 801` tail ball in the Weyl check (`[0.999999999999, 1.000000000001]` at `t = 0.01, 0.003, 0.001`).
   - Corrected Theorem 4b `L^2` norm budget across both `A` and `Pi` truncations to `eps_p = eps^2/8` (from `2 sqrt(2 eps_p) <= eps`): `L=8: 53 (+10)`, `L=16: 67 (+12)`, `L=32: 76 (+13)`, `L=1000: 120 (+13)`.
   - Fixed reversed SU(3) `66` (non-commuting) vs `298` (commuting) index-count sentence and triality congruence sign `3Y - (p - q) = 0 (mod 3)`.
   - Resolved all 6 minor citation/precision items: `Lemma 3 / Theorem 1` attribution in Theorem 2 proof, Markov (not Chebyshev) in Corollary 2.1, `Delta > 0` qualifier + symbolic `Delta^{3/2}` and `Delta < 0` assertions in Theorem 4c, `~10^{10}` (`arXiv:2507.15840`) vs `~10^{11}` (`arXiv:2605.20417`), `sqrt(-Re Delta) = 2 m_pi` / `epsilon = 2 m_pi eps_E` in RESOs, and `30/31 HTTP 200, 14/14 Crossref OK` heading.

7. **Referee round-2 remediation (`[H_tilde, H]` `(1,1)` block):**
   - Corrected the displayed block matrix from `[[A, B], [-B^dag, 0]]` to the exact `[[0, B], [-B^dag, 0]]` (since `Pi((Pi H)^2 - (H Pi)^2)Pi = (Pi H Pi)^2 - (Pi H Pi)^2 = 0` identically) with `B = Pi(H_E + H_M + H_off) Pi H_off overline{Pi}`, tightening `A(K_tilde) = (E_max(K_tilde) + ||H_M|| + ||H_off||) ||H_off||`.
   - Added explicit `Pi [H_tilde, H] Pi == 0` assertions on the counterexample and 100 random block matrices in `verify.py`.
   - Refreshed certified `err <=` bounds (`Delta, K_tilde, b_d, b_r, Q_d, Q_r` unchanged): `B1-YM: 1.26508e-4`, `B2-nf2: 1.04190e-4`, `B3-nf2: 9.86727e-5`, `B3-g10: 2.22735e-5`.
