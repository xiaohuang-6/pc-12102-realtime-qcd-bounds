# Certified Partial Result: End-to-End Resource Bounds for a Continuum Real-Time QCD Observable (PC-012102)

This package presents a rigorously verified **partial result** for **PC-012102** (*End-to-end resource bounds for a continuum real-time QCD observable*). It combines five self-contained analytical theorems with outward-rounded `python-flint` (`arb`, 80 decimal digits) interval arithmetic, exact `sympy`/`fractions.Fraction` algebra, a full 12,288-row audit of the accompanying SU(3) heat-kernel truncation archive, and mathematically proven errata and fixes for the accepted axial-gauge QCD resource study [`arXiv:2608.16783v2`](https://arxiv.org/abs/2608.16783) (*Phys. Rev. D* 114, 094507 (2026)).

## What Is Proved vs. What Remains Open

- **Proved (certified here):**
  1. **Theorem 1 (Master Error Budget & Measurement Complexity):** End-to-end additive error decomposition in renormalized observable units (exposing `Z_O^{-1}` error amplification and `Z_O^{-2}` shot amplification), exact normalized-state projection bound `sqrt(2*(1 - sqrt(1 - eta^2))) <= sqrt(2)*eta`, exact SU(3) normalized Wilson-loop character range `[-1/2, 1]` (yielding a `9/16` Hoeffding shot reduction over Hadamard-test outcomes in `{-1,+1}`), and explicit shot counts at 95% confidence.
  2. **Theorem 2 & 2b (Non-Asymptotic (3+1)D SU(3) Kogut–Susskind Truncation):** Explicit-constant extension of Tong et al. ([`arXiv:2110.06942`](https://arxiv.org/abs/2110.06942)) to `(3+1)D` SU(3) QCD with staggered fermions using `lambda = p + q`, exact closed-form Peter–Weyl shell and cumulative polynomials `D_tri(K)` and `D_sq(L)` (`D_sq/D_tri -> 62`), exact operator norms (`||H_P|| = 9/(a g^2)`, `||H_P^{off}|| = 6/(a g^2)`, `chi = 24/(a g^2) + 3 n_f/(2a)`), shifted `H' = H - C I` (`C = 6 N_P/(a g^2)`) with global-phase cancellation on the initial support (and unshifted `C[Pi, H']` noted), rigorous block-commutator `A(K_tilde)` bound, **sharper direct Duhamel comparison (Theorem 2b)** against `P H P + Q H Q` retaining the finite geometric-tail inequality (`K_dir = 43,090`, already sufficient at `K = 50,000` for `B3-nf2`), Stirling direct-cutoff scaling (`K - Lambda_0 = e x + (c - 1/2) log x + O(1)` for growing `x` with `B/eps = Theta(x^c)`, `c > 1/2`, vs. `log(B/eps)/log log(B/eps)` at fixed `x` and `B/eps -> inf`), Markov initial-state cutoff `Lambda_0`, and concrete benchmarks framed as **sufficient estimates** accounting for volume/accuracy dependence of `Delta`.
  3. **Theorem 3 (Full 12,288-Row Archive Audit & Heat-Kernel Tail Certification):** Exact SHA-256 verification and row-by-row recomputation of all `6 x 2048 = 12,288` rows in `data/pc12102_audit_summary.json.gz`, exact float64 integer-precision loss threshold (`K = 232`, `b = 54`), certified geometric-series upper bound on the omitted `k >= 801` tail (`links * tail_{k>=801}/W <= 6.17784e-59`), exact shifted Weyl heat-kernel asymptotic `W(t) t^4 e^{-t} / (sqrt(3)*pi) -> 1`, and explicit audit of the physical modeling gaps relative to real-time continuum QCD.
  4. **Theorem 4 (Certified Canonical Errata & Conditional Estimates for `arXiv:2608.16783v2`):** Closed-form proof of the 1D Dirichlet discrete Laplacian Green's function row `l^1` norm `floor((L+1)^2/4)/2` versus the spectral `l^2` norm (ratio `-> pi^2/8 in [1.233700550136, 1.233700550137]`, exactly saturated on a commuting product Fock state for `a = 8`); exact Dirichlet `x_3 = 0` boundary-term omission, sufficient `Delta E_1` coefficient `25/3` and tighter color-triplet Casimir bound `16/3` (vs. `32/3`), Markov `kappa` note and mutual disturbance of non-commuting `P_A, P_Pi`; exact SU(3) nonzero index counts (`[54, 364, 50, 8, 8, 17, 100, 15]`); exact `SL(2,R)` proof (for self-adjoint `O` strongly commuting with `x` and `p`, noting `A^b Pi^b` is nonsymmetric) that linear operator extraction in `H_{A Pi A Pi}` (`x_3 = x_3'`) converges to the wrong `O^2` Hamiltonian as `Delta t -> 0` (including exact `Delta = -h < 0` opposite-sign leading terms `M_12 = +2 sqrt(2) lambda(lambda^2-1) h^{3/2}`, `M_21 = -2 sqrt(2) lambda(lambda^2-1) h^{3/2}`), plus exact **canonical operator-algebra** constant-`b_0`, symmetric `O`-linear 5-factor (canonical rescaling or adjusted shear `exp(-i q^2/(2 alpha))` for `q = alpha p`, fixed-fiber `SL(2,R)` matrix order `O(Delta^3)`), and 9/17-term fixes (formal orders) with exact finite-matrix ordering correction `-[X_b, P_b][X_c, P_c]/2`; and **conditional** axial-gauge qubit estimates (`+10` to `+13` for `25/3, kappa+1, eps^2/8`; `+9` to `+12` for `16/3, kappa, eps^2/8`) under the stated `L^2` error metric.
  5. **Theorem 5 (Cross-Paradigm Resource Comparison & Fixed-Regulator Single-Mode FV Factors):** Exact integer recount of Davoudi & Stryker ([`arXiv:2608.21258`](https://arxiv.org/abs/2608.21258)) Table 1 (`1,470,021,852,266,496 / 1,062,882` and tightened `290,374,686,867,456 / 1,062,882`), comparison with Rhodes–Kreshchuk–Pathak ([`arXiv:2405.10416`](https://arxiv.org/abs/2405.10416)), exact Eq. (6) complex square-root single-mode RESOs factors from [`arXiv:2506.06511v2`](https://arxiv.org/abs/2506.06511) (noting threshold `Re Delta >= 0`, diagram prefactors/sums scope, and factor-of-2 prose correction), and Ross–Selinger ([`arXiv:1403.2975`](https://arxiv.org/abs/1403.2975)) logarithmic `T`-gate synthesis scaling.
- **Open (not claimed here):** Non-perturbative rigorous bounds on the continuum discretization error `epsilon_a` (Symanzik `O(a^p)` coefficients) for dynamical `(3+1)D` QCD, rigorous preparation costs for arbitrary physical hadron/scattering/thermal states, non-perturbative or full multi-diagram observable finite-volume upper bounds beyond single-mode effective-theory factors, finite-register encoding/digitization error bounds (`epsilon_digit`) in axial gauge, and full gate-level fault-tolerant magic-state distillation layouts.

## Key Certified Numbers

| Quantity | Certified Value / Bound |
|---|---|
| `B3-nf2` (`L=1000, a=0.01 fm, T=10 fm, n_f=2, eps=10^{-3}`) sufficient cutoff (Thm 2 / Thm 2b) | `1,076,884` (`err <= 9.86727e-5`) / `43,090` (`err <= 9.13339e-4`; `K=50,000` suffices) |
| `B3-nf2` total logical qubits (Thm 2 / Thm 2b, dense / register + fermions) | `4.59e11` / `5.28e11` (`b_d = 151, b_r = 174`) / `3.48e11` / `4.08e11` (`b_d = 114, b_r = 134`) |
| Archive rows verified (`data/pc12102_audit_summary.json.gz`) | `12,288 / 12,288` (`K_err = 0`, `b_err = 0`, `tail_{k>=801}` `<= 6.17784e-59`) |
| `arXiv:2608.16783v2` Green's function `l^1 / l^2` asymptote | `pi^2/8 in [1.233700550136, 1.233700550137]` |
| Conditional axial `n_A` (`L=1000, g=1.0, eps=10^{-3}`): Yao / infid / `25/3,k+1` / `16/3,k` | `107` / `108` / `120` (`+13`) / `119` (`+12`) |
| Davoudi–Stryker 2026 plaquette ratio `R_quoted` / `R_tight` | `[1383052730.469135, 1383052730.469136]` / `[273195601.080323, 273195601.080324]` |
| RESOs single-mode `L(exp<=10^{-3})` (`m_pi` / hyp. `M=2m_pi, eps=2m_pi*10 MeV`) | `[9.766301, 9.766302]` fm / `[272.661014, 272.661015]` fm (`[0.031640, 0.031641]` at `136.308649 fm`) |
| Hadamard (`R=2`) / direct (`R=3/2`) shots (`eps=10^{-3}`, 95% conf.) | `29,511,036` / `16,599,958` |

## Reproduction

```sh
sh verify.sh
```

The output is byte-identical to [`check_output.txt`](check_output.txt) and ends with `SUMMARY_JSON` containing `"status":"PASS"`, `9/9` tamper tests rejected, `0` privacy hits, and `0` trailing whitespace.

## Files

- [`proof.md`](proof.md): Full derivations, proofs, errata, archive audit, open gaps, and verified citations.
- [`verify.py`](verify.py): Self-contained certified verification suite (`python-flint`, `sympy`, `numpy`, `scipy`, `Decimal`).
- [`verify.sh`](verify.sh): Reproducible single-threaded wrapper.
- [`check_output.txt`](check_output.txt): Byte-identical verification output.
- [`data/pc12102_audit_summary.json.gz`](data/pc12102_audit_summary.json.gz): Scrubbed 12,288-row archive (`gz sha256 = e8937b65...`, `raw sha256 = 7ce7d559...`).
- [`candidate.json`](candidate.json): Structured summary and metadata.
- [`log.md`](log.md): Chronological research and verification log.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
