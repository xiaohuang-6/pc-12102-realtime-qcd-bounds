# PC-012102: End-to-End Resource Bounds for a Continuum Real-Time QCD Observable (Partial Result)

## 1. Scope and Setup

We study `(3+1)D` quantum chromodynamics (gauge group `SU(3)`, `N_c = 3`, `n_f` fundamental fermion flavors) on a cubic spatial lattice of linear size `L` sites (physical box `L_phys = L a`, site count `V = L^3`, periodic links `N_links = 3V`, unoriented spatial plaquettes `N_P = 3V`), in natural units `hbar = c = 1`, for a specified physical evolution time `T_phys = T_lat * a`, target total additive error `epsilon > 0`, and statistical failure probability `delta in (0, 1)` (default `delta = 0.05`, 95% confidence).

We analyze two Hamiltonian formulations and their universal Clifford+`T` gate counts:

1. **Kogut–Susskind (KS) electric-irrep Hamiltonian** with `n_f` staggered flavors (Section 3, matching Davoudi [1], Kan–Nam [5], Rhodes–Kreshchuk–Pathak [6], Davoudi–Stryker [2], and the audited heat-kernel archive in Section 4):
   - Fundamental generators `T^a = lambda^a / 2` satisfying `Tr(T^a T^b) = (1/2) delta^{ab}`.
   - Electric term `H_E = (g^2 / (2a)) sum_l C_2(l)`, diagonal on Peter–Weyl link states `|(p_l, q_l), lambda_l^L, lambda_l^R>` with quadratic Casimir `C_2(p, q) = (p^2 + q^2 + p q + 3(p + q)) / 3` and irrep dimension `d(p, q) = (p + 1)(q + 1)(p + q + 2) / 2`.
   - Magnetic term `H_B = (1 / (a g^2)) sum_P (6 - Tr(U_P + U_P^dag))`. Expanding `U_P = exp(i g a^2 F_{ij}^a T^a + O(a^3))` gives `6 - Tr(U_P + U_P^dag) = (1/2) g^2 a^4 sum_a (F_{ij}^a)^2 + O(a^6)`, so `H_B -> (1/2) a^3 sum_{x, a, i<j} (F_{ij}^a)^2 = (1/2) a^3 sum_{x, a, k} (B_k^a)^2`, matching the continuum Yang–Mills energy density and the Wilson action `S_W = (2 N_c / g^2) sum_P (1 - Re Tr(U_P) / N_c)` divided by `a` at `a_t = a`. (Note that `E_l^a = (a^2/g) Pi_k^a` yields `H_E -> (1/2) a^3 sum (Pi_k^a)^2`.)
   - Staggered hopping term `H_hop = (1/(2a)) sum_{f=1}^{n_f} sum_{l=(x, mu)} eta_mu(x) (psi_{f,x}^dag U_l psi_{f,x+mu} + h.c.)` with `eta_mu(x) in {+1, -1}`.
   - Staggered mass term `H_M = sum_{f=1}^{n_f} m_f sum_x (-1)^x psi_{f,x}^dag psi_{f,x}`.
2. **Axial-gauge (`A_3^a = 0`) field-basis Hamiltonian** with Dirichlet boundary conditions and `n_f` four-component Wilson flavors (Section 5, auditing Yao [3], *Phys. Rev. D* 114, 094507 (2026), `arXiv:2608.16783v2`).

**Concrete Initial State and Observable.**
- *Observable:* Let `O_W = (1/3) Re Tr(W_C)` be a normalized closed spatial Wilson loop (gauge-invariant, Hermitian, `||O_W|| <= 1`). In the continuum, multiplicative perimeter/cusp renormalization defines `O_ren = Z_O(a)^{-1} O_bare(a, L)` (with `Z_O(a) = exp(-c_P L_C / a)` for a smooth loop of perimeter `L_C`, or `Z_O = 1` for a fixed-physical-size smeared/gradient-flowed loop). More generally, let `O` be any gauge-invariant Hermitian observable with bare operator norm `||O|| <= B_O` and measurement outcomes in `[a_O, b_O]` of width `R_O = b_O - a_O`.
- *Initial state:* For explicit zero-preparation-cost witness benchmarks, we take the strong-coupling gauge vacuum `|0>` (`p_l = q_l = 0` on all links, so `Lambda_0 = 0`, `epsilon_prep = 0`). For a general physical initial state `|psi_0>`, we retain `epsilon_prep >= |||psi_0> - |tilde{psi}_0>||` and initial electric cutoff `Lambda_0` explicitly (Section 3.4 bounds `Lambda_0` via Markov's inequality from the initial electric energy `E_E`).

**Honest Partial-Result Boundary.** No non-perturbative rigorous upper bound on the continuum lattice-spacing error `epsilon_a^ren` (Symanzik `O(a^p)` matrix-element coefficients) for dynamical `(3+1)D` QCD is currently proved, nor is a polynomial-time fault-tolerant preparation cost known for general energetic hadronic, nuclear, or thermal states. Theorems 1–5 establish a **conditional master error budget** (Theorem 1, assuming certified bounds on each constituent error term are supplied), rigorous operator-norm/truncation bounds for the lattice Kogut–Susskind Hamiltonian (Theorem 2 and the sharper direct Duhamel comparison in Theorem 2b), a complete audit of the static heat-kernel archive (Theorem 3), certified canonical operator-algebra errata and conditional resource estimates for the axial-gauge study (Theorem 4), and fixed-regulator single-mode exponential suppression factors alongside cross-paradigm gate-count recounts and leading-order rotation-synthesis estimates (Theorem 5). They do **not** establish certified end-to-end bounds on `epsilon_a^ren`, general `epsilon_prep`, non-perturbative observable finite-volume errors `epsilon_L^ren`, axial-gauge finite-register digitization errors `epsilon_digit`, or full gate-level `epsilon_evo` and `epsilon_synth` for continuum QCD.

---

## 2. Theorem 1: End-to-End Error Budget, Projection Bound, and Measurement Complexity

**Statement.** Let `O_cont,inf` be the continuum, infinite-volume expectation value of the renormalized observable, `O_ren(a, L) = Z_O^{-1} <psi_0| e^{iTH} O e^{-iTH} |psi_0>` the exact bare-lattice value divided by `Z_O > 0`, and `hat{O}_ren = Z_O^{-1} hat{O}_bare` the empirical average of `M` i.i.d. bounded measurements `X_i in [a_O, b_O]` (`R_O = b_O - a_O`) performed on a normalized state `|psi_alg>` produced by:
1. initial-state preparation error `|||psi_0> - |psi_0,prep>|| <= epsilon_prep`,
2. initial-state gauge-cutoff projection error `|||psi_0,prep> - |psi_0,cut>|| <= epsilon_init`,
3. Hamiltonian truncation error `||(e^{-iT H_tilde} - e^{-iTH}) Pi_0|| <= epsilon_trunc`,
4. variable digitization error (in field-basis encodings) `<= epsilon_digit`,
5. unitary time-evolution algorithmic error (product formula or qubitization) `<= epsilon_evo`,
6. Clifford+`T` gate-synthesis error `<= epsilon_synth`.

Define the discretization and finite-volume errors by `|O_cont,inf - O_ren(a, inf)| <= epsilon_a^ren` and `|O_ren(a, inf) - O_ren(a, L)| <= epsilon_L^ren`. Then, with probability at least `1 - delta`:

```
|O_cont,inf - hat{O}_ren| <= epsilon_a^ren + epsilon_L^ren
  + Z_O^{-1} [ 2 B_O (epsilon_prep + epsilon_init + epsilon_trunc + epsilon_digit + epsilon_evo + epsilon_synth) + epsilon_stat ],
```

where the finite-sample error `epsilon_stat` is satisfied whenever

```
M >= ceil( (R_O^2 / (2 epsilon_stat^2)) * ln(2 / delta) ).
```

In terms of renormalized observable accuracy `epsilon_stat^ren = Z_O^{-1} epsilon_stat`, shot complexity scales as `M >= ceil((R_O^2 / (2 Z_O^2 (epsilon_stat^ren)^2)) ln(2/delta))` (a `Z_O^{-2}` amplification).

**Proof.**
1. *Expectation-value Lipschitz bound:* For any two unit vectors `|psi>, |phi>` and Hermitian `O` with `||O|| <= B_O`,
   `|<psi|O|psi> - <phi|O|phi>| = |(<psi| - <phi|) O |psi> + <phi| O (|psi> - |phi>)| <= 2 ||O|| |||psi> - |phi>|| <= 2 B_O |||psi> - |phi>||` by triangle and Cauchy–Schwarz inequalities.
2. *Telescoping state error:* Unitarity of `e^{-iTH}`, `e^{-iT H_tilde}`, and ideal/synthesized circuits yields `|||psi_exact> - |psi_alg>|| <= epsilon_prep + epsilon_init + epsilon_trunc + epsilon_digit + epsilon_evo + epsilon_synth`.
3. *Hoeffding's inequality:* For i.i.d. `X_i in [a_O, b_O]` with mean `mu = <psi_alg|O|psi_alg>`, `Pr(|M^{-1} sum_i X_i - mu| >= epsilon_stat) <= 2 exp(-2 M epsilon_stat^2 / R_O^2) <= delta`, giving the stated `M`. Combining with `epsilon_a^ren` and `epsilon_L^ren` via the triangle inequality completes the proof. `[]`

**Lemma 1.1 (Exact Normalized Projection Error).** Let `P` be an orthogonal projector and `|psi>` a unit vector with leakage `eta = ||(I - P)|psi>|| < 1`. For the normalized projected state `|psi_tilde> = P|psi> / ||P|psi>||`:

```
|||psi> - |psi_tilde>|| = sqrt(2 (1 - sqrt(1 - eta^2))) <= sqrt(2) eta.
```

*Proof.* `<psi|psi_tilde> = ||P|psi>|| = sqrt(1 - eta^2)` is real and positive, so `|||psi> - |psi_tilde>||^2 = 2 - 2 sqrt(1 - eta^2) = 2 eta^2 / (1 + sqrt(1 - eta^2)) <= 2 eta^2`. `[]`

Consequently, choosing `eta < epsilon / 8` (as in the audited archive) yields general observable error `<= 2 B_O sqrt(2) (epsilon/8) = (sqrt(2)/4) B_O epsilon`; for `B_O = 1`, `sqrt(2)/4 in [0.353553390593, 0.353553390594] < 0.5`, leaving over `epsilon/2` for statistical estimation. (If `[O, P] = 0`, the tighter bound `|<psi|O|psi> - <psi_tilde|O|psi_tilde>| <= 2 B_O eta^2` holds because `<psi|O|psi> = (1 - eta^2)<psi_tilde|O|psi_tilde> + <psi|(I-P)O(I-P)|psi>`.)

**Lemma 1.2 (Exact SU(3) Wilson-Loop Range).** Every `U in SU(3)` has eigenvalues `e^{i theta_1}, e^{i theta_2}, e^{-i(theta_1+theta_2)}`. Let `c = cos((theta_1 + theta_2)/2)` and `d = cos((theta_1 - theta_2)/2)`. Then

```
Re Tr(U) = cos theta_1 + cos theta_2 + cos(theta_1 + theta_2)
         = 2 c d + 2 c^2 - 1 = 2 (c + d/2)^2 - d^2/2 - 1 >= -3/2,
```

with equality at `theta_1 = theta_2 = 2 pi / 3` (`U = e^{2pi i/3} I_3`, where `c = -1/2, d = 1`). Thus `Re Tr(U) / 3 in [-1/2, 1]` with width `R_O = 3/2` (if directly projectively measured in the magnetic basis, where all `U_l` commute). A single-qubit Hadamard test returns outcomes in `{-1, +1}` with width `R_O = 2`. Hence direct measurement reduces the Hoeffding shot count by exact ratio `(3/2)^2 / 2^2 = 9/16`.

At `delta = 0.05` (`2/delta = 40`) and half-budget `epsilon_stat = epsilon/2` (`Z_O = 1`):

| `epsilon` | Hadamard (`R_O = 2`) | Direct (`R_O = 3/2`) |
|---|---|---|
| `1e-1` | `2,952` | `1,660` |
| `1e-2` | `295,111` | `166,000` |
| `1e-3` | `29,511,036` | `16,599,958` |
| `1e-4` | `2,951,103,564` | `1,659,995,755` |

---

## 3. Theorem 2: Non-Asymptotic `(3+1)D` SU(3) Kogut–Susskind Electric-Basis Truncation

Tong et al. [4] (`Quantum 6, 816 (2022)`, `arXiv:2110.06942`) proved asymptotic `Omega(...)` Hamiltonian-truncation bounds for `(2+1)D` `U(1)` and `SU(2)`. Below we prove an explicit, **non-asymptotic** `(3+1)D` `SU(3)` theorem with all constants computed explicitly.

### 3.1 Exact Peter–Weyl Shell and Cumulative Dimension Polynomials

For the triangular cutoff `p + q <= K` (`k = p + q`) and square cutoff `0 <= p, q <= L`, summing `d(p, q)^2 = (p+1)^2 (q+1)^2 (p+q+2)^2 / 4` yields exact closed-form polynomials (verified symbolically and by brute integer summation in `verify.py`):

- Shell dimension: `S(k) = sum_{p+q=k} d(p,q)^2 = (k+1)(k+2)^3(k+3)(k^2+4k+5) / 120`.
- Triangular cumulative dimension:
  `D_tri(K) = sum_{k=0}^K S(k) = (K+1)(K+2)^2(K+3)^2(K+4)(3K^2+15K+20) / 2880 = K^8 / 960 + O(K^7)`.
  For `K = 418`, `D_tri(418) = 1,018,242,071,164,432,555`, requiring `b_dense(418) = ceil(log_2 D_tri(418)) = 60` qubits.
- Square cumulative dimension:
  `D_sq(L) = sum_{p=0}^L sum_{q=0}^L d(p,q)^2 = (L+1)^2(L+2)^2(93 L^4 + 558 L^3 + 1205 L^2 + 1104 L + 360) / 1440 = (93/1440) L^8 + O(L^7)`.
  Asymptotically `D_sq(L) / D_tri(L) -> (93/1440) / (1/960) = 62`, saving `log_2(62) approx 5.95` qubits per link for the triangular cutoff `p+q <= K`.
- Explicit subgroup-register encoding `|(p,q),(T^L,T_z^L,Y^L),(T^R,T_z^R,Y^R)>` with `p+q <= K` takes `p,q,T^{L,R} in {0..K}` (step `1` or `1/2`, `K+1` values each), `T_z^{L,R}` (`2K+1` values), and `Y^{L,R} in [-2K/3, 2K/3]` (step `1/3`, `4K+1` values), giving
  `b_reg(K) = 2 ceil(log_2(K+1)) + 2 [ ceil(log_2(K+1)) + ceil(log_2(2K+1)) + ceil(log_2(4K+1)) ]`
  (2 qubits can be saved per link using triality congruence `3Y - (p - q) = 0 (mod 3)`).

### 3.2 Selection Rule and Exact Operator Norms

Set the local link quantum number `lambda_l = p_l + q_l in Z_{>= 0}`, with mutually commuting projectors `Pi_m^{(l)}` onto `p_l + q_l = m`, and `Pi_{[0,K]}^all = prod_{l=1}^{N_links} Pi_{[0,K]}^{(l)}`.

1. **Selection rule (`|Delta lambda_l| <= 1`):** Tensor products with fundamental `(1,0)` and antifundamental `(0,1)` give `(p,q) x (1,0) subset {(p+1,q), (p-1,q+1), (p,q-1)}` and `(p,q) x (0,1) subset {(p,q+1), (p+1,q-1), (p-1,q)}`. In all cases `Delta(p+q) in {-1, 0, +1}`.
2. **Plaquette norm:** In the magnetic basis `L^2(SU(3)^4)`, `U_P` acts as pointwise multiplication by a matrix `g_P in SU(3)`. By Lemma 1.2, `Re Tr(g_P) in [-3/2, 3]`, so `6 - Tr(g_P + g_P^dag) = 6 - 2 Re Tr(g_P) in [0, 9]`, giving exact total norm `||H_P|| = 9 / (a g^2)`. Moving the scalar constant `6 N_P / (a g^2)` into `H_R^{(l)}` (and `H_diag`), the traceless off-diagonal plaquette term `H_P^{off} = -(1/(a g^2))(Tr U_P + Tr U_P^dag)` satisfies `||H_P^{off}|| = 6 / (a g^2)` (exact).
3. **Hopping norm:** Fixing a link `l` and diagonalizing `U_l` in `L^2(SU(3))`, for every `g in SU(3)` the single-flavor bilinear `psi_x^dag g psi_{x+mu} + h.c.` has `6x6` single-particle matrix `M(g) = [[0, g], [g^dag, 0]]`, satisfying `M(g)^2 = I_6` and `Tr M(g) = 0`, so its eigenvalues are `+1` (mult 3) and `-1` (mult 3). Hence its many-body spectrum is `{-3, -2, -1, 0, 1, 2, 3}` and `||psi_{f,x}^dag U_l psi_{f,x+mu} + h.c.|| = 3` (exact).
4. **Local walk-term bound (`r = 0`):** On a periodic 3D cubic lattice (`L >= 3`), each link belongs to `4` spatial plaquettes and `n_f` flavor hopping terms. Letting `H_W^{(l)}` collect those `H_P^{off}` and hopping terms (with the scalar `6 N_P/(a g^2)` absorbed into `H_R^{(l)}`), we obtain `[H_R^{(l)}, Pi_m^{(l)}] = 0` and
   `||H_W^{(l)}|| <= chi := 24 / (a g^2) + 3 n_f / (2 a)`.

### 3.3 Explicit Non-Asymptotic Hamiltonian-Truncation Theorem

**Theorem 2 (Commutator-Based Truncation Bound via Shifted `H'`).** Let `H = H_E + H_B + H_hop + H_M` be the `(3+1)D` SU(3) Kogut–Susskind staggered QCD Hamiltonian on `N_links = 3V` links and `N_P = 3V` plaquettes (`V = L^3`). Set `C = 6 N_P / (a g^2)`, `H' = H - C I = H_diag + H_off` (with `H_diag = H_E + H_M` and `H_off = H_B^{off} + H_hop`), `Pi = Pi_{[0, K_tilde]}^all`, `Q = I - Pi`, `H_tilde = Pi H Pi`, and `H_tilde' = Pi H' Pi = H_tilde - C Pi`. For any `T_phys in R`, integer `Lambda_0 >= 0`, and integer `Delta >= 2`, define

```
J = ceil(2 chi |T_phys|),     K_tilde = Lambda_0 + J (Delta - 1) + 2.
```

Then the shared global phase `e^{-i C T_phys}` cancels on the initial support `Pi_0 := Pi_{[0, Lambda_0]}^all <= Pi`, and

```
||(e^{-i T_phys H_tilde} - e^{-i T_phys H}) Pi_0||
  = ||(e^{-i T_phys H_tilde'} - e^{-i T_phys H'}) Pi_0||
  <= (T_phys^2 / 2) * A(K_tilde) * sqrt(N_links) * J / (2^{Delta - 1} Delta!),
```

where `A(K_tilde)` is the certified explicit upper bound on `||[H_tilde', H']||`:

```
A(K_tilde) = (E_max(K_tilde) + ||H_M|| + ||H_off||) ||H_off||,
```

with `||H_off|| <= 6 N_P / (a g^2) + 3 n_f N_links / (2a)`, `||H_M|| <= 3 n_f m_max V / 2` (exact for even `L` staggered mass; `<= 3 n_f m_max V` for odd `L`), `C_2^max(K) = (K^2 + 3K)/3`, and `E_max(K) = (g^2 / (2a)) N_links C_2^max(K)`. (If one instead bounds the unshifted commutator directly without factoring out `e^{-i C T_phys}`, then `[H_tilde, H] = [H_tilde' + C Pi, H' + C I] = [H_tilde', H'] + C [Pi, H']` includes the nonzero boundary term `C [Pi, H'] = C (Pi H_off Q - Q H_off Pi)`, yielding `||[H_tilde, H]|| <= (E_max(K_tilde) + ||H_M|| + C + ||H_off||) ||H_off|| =: A_unshifted(K_tilde)`.)

**Proof.**
0. *Global-phase cancellation on initial support:* Because `H' = H - C I`, `e^{-i T H} = e^{-i C T} e^{-i T H'}`. Moreover `H_tilde = H_tilde' + C Pi` with `[H_tilde', Pi] = 0`, so `e^{-i T H_tilde} = e^{-i C T Pi} e^{-i T H_tilde'} = e^{-i C T} Pi e^{-i T H_tilde'} + Q`. Since `H_tilde' = Pi H' Pi` leaves `ran(Pi)` invariant and `Lambda_0 <= K_tilde` implies `Pi_0 = Pi Pi_0`, we have `Pi e^{-i T H_tilde'} Pi_0 = e^{-i T H_tilde'} Pi_0` and `Q e^{-i T H_tilde'} Pi_0 = 0`. Thus `e^{-i T H_tilde} Pi_0 = e^{-i C T} e^{-i T H_tilde'} Pi_0`, and multiplying by the scalar phase `e^{-i C T}` preserves operator norm: `||(e^{-i T H_tilde} - e^{-i T H}) Pi_0|| = ||(e^{-i T H_tilde'} - e^{-i T H'}) Pi_0||`.
1. *Short-time single-link leakage:* Writing `H' = H_R'^{(l)} + H_W^{(l)}` with `H_R'^{(l)} = H_R^{(l)} - C I` still commuting with `Pi_m^{(l)}` and `||H_W^{(l)}|| <= chi`, for `|t| <= 1/(2 chi)` and `r = 0`, expanding the interaction-picture Dyson series `T exp(-i int_0^t H_W^{(l)}(s) ds)` beyond order `Delta - 1` yields (matching Lemma 1 of [4]) `||overline{Pi}_{[0, m + Delta - 1]}^{(l)} e^{-itH'} Pi_{[0, m]}^{(l)}|| <= sum_{k>=Delta} (chi |t|)^k / k! <= (1/Delta!) sum_{k>=Delta} 2^{-k} = 1 / (2^{Delta-1} Delta!)`.
2. *Long-time single-link & all-link leakage:* Partitioning `[0, T_phys]` into `J = ceil(2 chi |T_phys|)` subintervals of length `<= 1/(2 chi)` and applying Lemma 3 (`lem:bound_at_Tj`) / Theorem 1 (`thm:long_time_bound`) of [4] (built from Lemmas 1 and 2) gives `||overline{Pi}_{[0, Lambda_0 + J(Delta-1)]}^{(l)} e^{-i s H'} Pi_0|| <= J / (2^{Delta-1} Delta!)` for all `|s| <= |T_phys|`. Applying Lemma 4 (union bound, `lem:union_bound`) of [4] over all `N_links` links multiplies the RHS by `sqrt(N_links)`.
3. *Duhamel identity:* Set `K' = K_tilde - 2 = Lambda_0 + J(Delta - 1)`. Because each application of `H'` shifts any `lambda_l` by at most `1`, `(H_tilde' - H') Pi_0 = 0` and `[H', H_tilde'] Pi_{[0, K']}^all = 0`. Using the first-order Duhamel formula together with `(d/ds_2)(e^{i s_2 H'} (H_tilde' - H') e^{-i s_2 H'}) = i e^{i s_2 H'} [H', H_tilde'] e^{-i s_2 H'}` (cf. `eq:first_order_trotter_error_exact` in the proof of Theorem 3 of [4]),
   `(e^{-iT H_tilde'} - e^{-iT H'}) Pi_0 = int_0^T ds_1 int_0^{s_1} ds_2 e^{-i(T - s_1) H_tilde'} e^{-i(s_1 - s_2) H'} [H', H_tilde'] overline{Pi}_{[0, K']}^all e^{-i s_2 H'} Pi_0`.
   Taking operator norms (for both `T >= 0` and `T < 0`) gives `||(e^{-iT H_tilde'} - e^{-iT H'}) Pi_0|| <= (T^2 / 2) ||[H_tilde', H']|| sqrt(N_links) J / (2^{Delta-1} Delta!)`.
4. *Exact block-commutator bound on `||[H_tilde', H']||` (and unshifted `||[H_tilde, H]||`):* Because `[H_tilde', H'] = (Pi H')^2 - (H' Pi)^2`, its `(1,1)` block is `Pi((Pi H')^2 - (H' Pi)^2)Pi = (Pi H' Pi)^2 - (Pi H' Pi)^2 = 0` identically, and its `(2,2)` block is `Q((Pi H')^2 - (H' Pi)^2)Q = 0`. Thus `[H_tilde', H'] = [[0, B'], [-B'^dag, 0]]`, where `B' = Pi H' Pi H' Q = Pi (H_E + H_M + H_off) Pi H_off Q` (since `Pi H_diag Q = 0`). Hence `||[H_tilde', H']|| = ||B'|| <= (E_max(K_tilde) + ||H_M|| + ||H_off||) ||H_off|| = A(K_tilde)`. Adding `C [Pi, H'] = C (Pi H_off Q - Q H_off Pi)` recovers the exact unshifted commutator `[H_tilde, H] = [[0, B' + C Pi H_off Q], [-(B' + C Pi H_off Q)^dag, 0]]`, bounded by `A_unshifted(K_tilde) = (E_max(K_tilde) + ||H_M|| + C + ||H_off||) ||H_off||`. All identities, global-phase cancellation (`T = +-0.37`), the 2D Duhamel integral (`T = +-0.5`), `Pi [H_tilde', H'] Pi == 0`, and `C [Pi, H'] != 0` are verified in `verify.py` on the boundary-leakage counterexample, a 4-state chain, and 100 random block matrices. `[]`

**Theorem 2b (Sharper Direct Duhamel Comparison with `P H P + Q H Q`).** Let `P = Pi_{[0, K]}^all` and `Q = I - P` for any integer `K >= Lambda_0`, set `H_tilde = P H P`, `H_block = P H P + Q H Q`, and adopt the convention `Pi_{[0, -1]}^all = 0`. Then for all `T_phys in R`,

```
||(e^{-i T_phys H_tilde} - e^{-i T_phys H}) Pi_0||
  <= |T_phys| * ||H_off|| * sqrt(N_links) * sum_{n = K - Lambda_0}^{infty} (chi |T_phys|)^n / n!.
```

*Proof.* Because `H_block` commutes with `P` and `Pi_0 <= P`, `e^{-i T H_tilde} Pi_0 = e^{-i T H_block} Pi_0`. The difference `H - H_block = P H_off Q + Q H_off P` cancels `C I` identically (`P(C I)P + Q(C I)Q = C I`), has orthogonal domain/range blocks so `||H - H_block|| = max(||P H_off Q||, ||Q H_off P||) <= ||H_off||`, and satisfies `H - H_block = (H - H_block) overline{Pi}_{[0, K-1]}^all` because every term in `H_off` shifts each `lambda_l` by at most `1`. First-order Duhamel gives `||(e^{-i T H_block} - e^{-i T H}) Pi_0|| <= int_0^{|T|} ds ||H_off|| ||overline{Pi}_{[0, K-1]}^all e^{-i s H'} Pi_0||`. For each link `l` and any `|s| <= |T|`, terms of order `n < K - Lambda_0` in the interaction-picture Dyson series for `H' = H_R'^{(l)} + H_W^{(l)}` keep `lambda_l <= K - 1`, so `||overline{Pi}_{[0, K-1]}^{(l)} e^{-i s H'} Pi_0|| <= sum_{n >= K - Lambda_0} (chi |s|)^n / n! <= sum_{n >= K - Lambda_0} (chi |T|)^n / n!`. Applying the union bound `overline{Pi}_{[0, K-1]}^all <= sum_{l=1}^{N_links} overline{Pi}_{[0, K-1]}^{(l)}` yields the factor `sqrt(N_links)`, and integrating over `s in [0, |T|]` completes the proof. (With `x = chi |T|` and `M = K - Lambda_0` satisfying `M + 1 > x`, the tail admits the certified finite geometric-tail inequality `sum_{n >= M} x^n / n! <= (x^M / M!) / (1 - x / (M + 1))`.) `[]`

### 3.4 Initial-State Cutoff and Continuum-Limit Benchmarks

**Corollary 2.1 (Markov Initial-State Cutoff).** Using `C_2(p,q) - ((p+q)^2/4 + (p+q)) = (p-q)^2/12 >= 0`, any state with `<H_E> <= E_E` satisfies by Markov's inequality:

```
P(exists l : p_l + q_l > Lambda_0) <= 2 a E_E / (g^2 (Lambda_0^2/4 + Lambda_0)).
```

For `B1-YM` (`a = 0.10 fm`, `g in [1.86395233, 1.86395234]`), `E_E = 10/a` and failure probability `eta^2 = 10^{-4}` (`eta = 10^{-2}`) certify `Lambda_0 = 478`.

Using 1-loop QCD running `g^2(a) = 8 pi^2 / ((11 - 2 n_f/3) ln(hbar c / (a Lambda_QCD)))` with `hbar c = 197.3269804 MeV fm` and illustrative `Lambda_QCD = 250 MeV`, `verify.py` certifies the following **sufficient** truncation cutoffs (`Lambda_0 = 0`, `epsilon_trunc = 10^{-3}`, `m_lat = 0.05` for `n_f = 2`; minimality within each formula is asserted by checking `Delta - 1` or `K_dir - 1` fails; unshifted `A_unshifted` gives the same `Delta`, `K_tilde`, and 6-digit `err <=` values):

| Benchmark | `L` | `a` (fm) | `g(a)` | `T` (fm) | `n_f` | `J` | `Delta` | `K_tilde` (Thm 2) | `err <=` | `b_d` / `b_r` | `Q_d` / `Q_r` | `K_dir` (Thm 2b) | `err_dir <=` | `b_d` / `b_r` (2b) | `Q_d` / `Q_r` (2b) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `B1-YM` | `8` | `0.10` | `[1.86395233, 1.86395234]` | `1.0` | `0` | `139` | `19` | `2,504` | `1.26508e-4` | `81` / `102` | `124,416` / `156,672` | `205` | `6.68318e-4` | `52` / `70` | `79,872` / `107,520` |
| `B2-nf2` | `16` | `0.05` | `[1.72056124, 1.72056125]` | `2.0` | `2` | `889` | `23` | `19,560` | `1.04190e-4` | `105` / `126` | `1,314,816` / `1,572,864` | `1,230` | `8.21070e-4` | `73` / `94` | `921,600` / `1,179,648` |
| `B3-nf2` | `1000` | `0.01` | `[1.36737228, 1.36737229]` | `10.0` | `2` | `31,673` | `35` | `1,076,884` | `9.86727e-5` | `151` / `174` | `4.59e11` / `5.28e11` | `43,090` | `9.13339e-4` | `114` / `134` | `3.48e11` / `4.08e11` |
| `B3-g10` | `1000` | `0.01` | `10` (exact) | `10.0` | `2` | `6,480` | `35` | `220,322` | `2.22735e-5` | `133` / `150` | `4.05e11` / `4.56e11` | `8,850` | `8.09747e-4` | `95` / `118` | `2.91e11` / `3.60e11` |

For `B3-nf2` (`chi |T_phys| in [15836.2359, 15836.2360]`), Theorem 2b's direct Duhamel bound already suffices at `K = 50,000` with `log10(err_upper) <= -3235.7523` (`b_d = 115`, `b_r = 134`, `Q_d = 3.51e11`, `Q_r = 4.08e11`), roughly `25x` smaller than Theorem 2's commutator-based sufficient cutoff `K_tilde = 1,076,884` (and near `e chi |T_phys| approx 43,047`).

*Key physical implication and scaling (sufficient estimates, not lower bounds):* In the continuum limit `a -> 0` at fixed `T_phys`, asymptotic freedom gives `x := chi |T_phys| = Theta((T_phys/a) ln(1/(a Lambda_QCD)))`. In Theorem 2, `A(K_tilde) sqrt(N_links) J` grows polynomially in volume `V`, `T_phys/a`, and `1/g^2`, so `Delta` depends on both `V` and target accuracy `epsilon` (roughly `Delta = Theta(log X / log log X)` for `X ~ V^{5/2} (T_phys/a)^5 g^{-6} / epsilon`, up to `log g` / `K_tilde^2` factors; in `verify.py`, tightening `epsilon` from `10^{-3}` to `10^{-12}` increases `Delta` from `35` to `40`, and enlarging `L` from `1000` to `10000` increases `Delta` from `35` to `39`).

For Theorem 2b, set `x = chi |T_phys| > 0`, `B = |T_phys| ||H_off|| sqrt(N_links) > 0`, `m = K - Lambda_0`, exact tail `S(m, x) = sum_{n >= m} x^n / n!`, and retain Theorem 2b's finite geometric-tail upper bound `U(m, x) = (x^m / m!) / (1 - x / (m + 1))` valid for all `m + 1 > x`. Using Stirling's formula `m! = sqrt(2 pi m) (m / e)^m (1 + O(1/m))`, we have `ln(x^m / m!) = m ln(e x / m) - (1/2) ln(2 pi m) + O(1/m)`, which distinguishes two distinct asymptotic regimes:

1. **Growing `x -> inf` with `B / epsilon = Theta(x^c)`, `c > 1/2`:** Write `B / epsilon = (kappa + o(1)) x^c` (`kappa > 0`) and set `m = e x + delta` with `delta = o(sqrt(x))`. Then `m ln(e x / m) = (e x + delta)(-delta/(e x) + delta^2/(2 e^2 x^2) + O(|delta|^3/x^3)) = -delta - delta^2/(2 e x) + O(|delta|^3/x^2) = -delta + o(1)`, `-(1/2) ln(2 pi m) = -(1/2) ln x - (1/2) ln(2 pi e) + o(1)`, and `1 / (1 - x / (m + 1)) = e / (e - 1) + O((|delta| + 1)/x)` (likewise `S(m, x) / (x^m / m!) -> e / (e - 1)` as `m / x -> e`). Solving `ln S(m, x) = -ln(B / epsilon)` (or `ln U(m, x) = -ln(B / epsilon)`) yields `delta = (c - 1/2) ln x + ln(kappa sqrt(e / (2 pi)) / (e - 1)) + o(1)`, so both the exact tail and Theorem 2b's finite geometric-tail bound cross the target at
   `m = K - Lambda_0 = e x + (c - 1/2) ln x + O(1)`
   (discrete integer crossing `ceil(e x + (c - 1/2) ln x + ln(kappa sqrt(e / (2 pi)) / (e - 1)) + o(1))`; `c > 1/2` guarantees `m > e x` for sufficiently large `x`, so `m + 1 > x` holds automatically). For `kappa = 1`, `c_asym = ln(sqrt(e / (2 pi)) / (e - 1)) in [-0.960264, -0.960263]`, verified in 80-digit `arb` in `verify.py` (all 9 pairs match `m_exact = m_geom = ceil(e x + (c - 1/2) ln x + c_asym)` identically):

| `x` | `c` | `m_exact` | `m_geom` | `m - (e x + (c - 1/2) ln x)` (`arb`) | `ceil(... + c_asym)` |
|---|---|---|---|---|---|
| `100` | `1` | `274` | `274` | `[-0.1308, -0.1307]` | `274` |
| `100` | `2` | `278` | `278` | `[-0.7360, -0.7359]` | `278` |
| `100` | `3` | `283` | `283` | `[-0.3412, -0.3411]` | `283` |
| `1000` | `1` | `2721` | `2721` | `[-0.7358, -0.7357]` | `2721` |
| `1000` | `2` | `2728` | `2728` | `[-0.6435, -0.6434]` | `2728` |
| `1000` | `3` | `2735` | `2735` | `[-0.5513, -0.5512]` | `2735` |
| `10000` | `1` | `27187` | `27187` | `[-0.4235, -0.4234]` | `27187` |
| `10000` | `2` | `27196` | `27196` | `[-0.6338, -0.6337]` | `27196` |
| `10000` | `3` | `27205` | `27205` | `[-0.8442, -0.8441]` | `27205` |

   For `B3-nf2` (`e x in [43047.3525, 43047.3526]`, `c_eff = ln(B/eps) / ln x in [5.00248, 5.00249]`), the Stirling formula gives `[43089.9315, 43089.9316]`, whose ceiling is `43,090 = K_dir`. In the continuum limit `a -> 0` at fixed `T_phys, epsilon`: fixed `L` gives `B / epsilon = Theta(x)` (`c = 1`, `K - Lambda_0 = e x + (1/2) ln x + O(1)`), whereas fixed physical box `L_phys = L a` gives `B / epsilon = Theta(x^{11/2} (ln x)^{-9/2})` (`K - Lambda_0 = e x + 5 ln x - (9/2) ln ln x + O(1)`).
2. **Fixed `x > 0` and increasingly high accuracy (`y := B / epsilon -> inf`, or more generally `x = o(ln y / ln ln y)`):** Here `m / x -> inf`, so `1 / (1 - x / (m + 1)) -> 1`, and Stirling reduces `B S(m, x) = epsilon` (and `B U(m, x) = epsilon`) to `m ln(m / (e x)) + (1/2) ln(2 pi m) = ln y + O(1)`. Inverting via the Lambert `W` function gives `m = ln(B / epsilon) / W(ln(B / epsilon) / (e x)) + O(1) = (1 + o(1)) ln(B / epsilon) / ln ln(B / epsilon)`. This — not the growing-`x`, polynomial-`B/epsilon` regime above — is where `ln(B / epsilon) / ln ln(B / epsilon)` scaling applies (in `verify.py` at fixed `x = 10`: `B/eps = 10^{1000}` gives `m_geom = 706`, Lambert-`W` root `706.73`, ratio to `ln y / ln ln y` equal to `2.3737`; `10^{10000}` gives `4505`, `4505.60`, `1.9652`; `10^{100000}` gives `32494`, `32493.84`, `1.7424`).

Compared to the illustrative `Lambda = 10` used in prior resource studies [1, 2, 13], these **sufficient** `B3-nf2` estimates are `~1.08e5x` larger under Theorem 2 (`K_tilde = 1,076,884`) or `~4.3e3x`–`5.0e3x` larger under Theorem 2b (`K_dir = 43,090` / `K = 50,000`). Because link qubits scale as `O(log K)`, qubit counts increase modestly (`~3.5e11`–`5.28e11`), whereas **sufficient** product-formula gate estimates scaling linearly in `K` [5] incur an `O(K / 10)` penalty relative to post-Trotter interaction-picture qubitization scaling polylogarithmically in `K` [6]. These are upper-bound comparisons, not lower bounds on the minimal physical cutoff.

---

## 4. Theorem 3: Complete Audit of the 12,288-Row SU(3) Heat-Kernel Archive

The scrubbed archive `data/pc12102_audit_summary.json.gz` (`gz sha256 = e8937b657d5b1ead692e1972560f96ec8e7894879888d9883978ff3faefa2dff`, `raw sha256 = 7ce7d559b2480f135c0707fd5bcec7ad46b9709dfc004501e5874cca27654ce9`) stores all `6 x 2048 = 12,288` finite parameter points for `N in {8, 12, 16, 24, 32, 48}`, `t = 10^{-3 + 2.5 (j mod 64)/63}`, and `epsilon = 10^{-1 - 3 floor(j/64)/31}`, computing the SU(3) heat-kernel electric spectrum `w_k(t) = sum_{p+q=k} d(p,q)^2 e^{-t C_2(p,q)}` truncated at `k_max = 800`, selecting the smallest `K` with `3 N^3 tail_t(K) < (epsilon/8)^2`, setting `b = ceil(log_2 D_tri(K))`, `total_gauge_qubits = 3 N^3 b`, and `wilson_shots = ceil(2 ln(40) / (epsilon/2)^2)`.

**Exact Analytical Tail Bound (`k >= 801`).** For every `p + q = k`, `(p+1)(q+1) <= (k+2)^2/4` gives `d(p,q) <= (k+2)^3/8`, and `C_2(p,q) = (k^2 - pq)/3 + k >= k^2/4 + k`. Thus `w_k(t) <= (k+1)(k+2)^6 e^{-t(k^2/4 + k)} / 64 <= (k+2)^7 e^{-t(k^2/4 + k)} / 64`. The consecutive-term bound ratio `r(k) = ((k+3)/(k+2))^7 e^{-t(k/2 + 5/4)}` is strictly decreasing in `k` and `< 1` for all `k >= 801` and `t >= 10^{-3}`, yielding the certified geometric-series bound `sum_{k>=801} w_k(t) <= w_801^{ub}(t) / (1 - r(801))`.

**Audit Findings (all verified in `verify.py`):**
1. **Zero arithmetic bugs in `K`, `b`, `total_gauge_qubits`, `tail_sum`, `last_bin`, `wilson_shots`:** All `12,288 / 12,288` rows match exactly (`K_err = 0`, `b_err = 0`, `max_tail_diff = 0.000e+00`, zero NaN/Inf). Four extremal `N = 48` corners are independently certified in 80-digit `arb` (`j=0: K=341, b=58`; `j=1984: K=418, b=60`; `j=63: K=17, b=25`; `j=2047: K=22, b=28`).
2. **Certified `k >= 801` truncation error:** Across all `64` values of `t` and maximum link count `3 * 48^3 = 331,776`, `links * tail_{k>=801}(t) / W(t) <= 6.17784e-59`, over `48` orders of magnitude below `(10^{-4}/8)^2 = 1.5625e-10`.
3. **Float64 integer-precision threshold:** Using `float64` to accumulate `D_tri(K)` loses exact integer precision at `K = 232` (`b = 54`, exact `9,524,739,685,825,845` vs. float64 `9,524,739,685,825,844`), though no row falls near a power-of-two boundary (`b` has 0 mismatches).
4. **Exact Weyl Heat-Kernel Asymptotic:** Rewriting `C_2(p,q) = ((p+1)^2 + (q+1)^2 + (p+1)(q+1))/3 - 1` and integrating over the Weyl chamber `[0, pi/3]` gives `W(t) ~ e^t sqrt(3) pi / t^4` as `t -> 0^+`. In 80-digit `arb` (converted via exact `arf.man_exp()` rationals and including the certified `k >= 801` tail ball), `W(t) t^4 e^{-t} / (sqrt(3) pi) in [0.999999999999, 1.000000000001]` at `t = 0.01, 0.003, 0.001`.
5. **Shard Summary:**

| Shard | `N` | `K` range | `b` range | `total_gauge_qubits` range | `max tail_sum` | `max last_bin` |
|---|---|---|---|---|---|---|
| `0` | `8` | `[15, 390]` | `[24, 60]` | `[36,864, 92,160]` | `1.550904e-04` | `1.635430e-62` |
| `1` | `12` | `[16, 397]` | `[24, 60]` | `[124,416, 311,040]` | `1.558830e-04` | `5.519577e-62` |
| `2` | `16` | `[16, 401]` | `[24, 60]` | `[294,912, 737,280]` | `1.561962e-04` | `1.308344e-61` |
| `3` | `24` | `[16, 408]` | `[24, 60]` | `[995,328, 2,488,320]` | `1.547585e-04` | `4.415662e-61` |
| `4` | `32` | `[17, 412]` | `[25, 60]` | `[2,457,600, 5,898,240]` | `1.557972e-04` | `1.046675e-60` |
| `5` | `48` | `[17, 418]` | `[25, 60]` | `[8,294,400, 19,906,560]` | `1.543502e-04` | `3.532530e-60` |

6. **Physical Modeling Gaps (Disqualifying the Archive as a Continuum Real-Time Bound):** `t` is a static heat-kernel diffusion parameter rather than real time `T_phys`; no dynamical leakage bound (`Delta K = O(chi T_phys)`) is included (cf. `K = 418` vs. `K_tilde = 1,076,884` in Theorem 2); links are unreduced (`3N^3`, omitting Gauss's law/maximal-tree reduction); fermion qubits, ancillas, gates, Trotter error, state-preparation error, renormalization `Z_O`, discretization error `epsilon_a`, and finite-volume error `epsilon_L` are all absent; `wilson_shots` uses `R_O = 2` (Hadamard test) rather than `R_O = 3/2` (direct color-trace measurement).

---

## 5. Theorem 4: Certified Errata and Fixes for `arXiv:2608.16783v2` (*Phys. Rev. D* 114, 094507 (2026))

We audited every key inequality and circuit identity in Yao [3] (`arXiv:2608.16783v2`, accepted version) using `flint.arb`, `sympy`, and exact SU(3) representation tensors.

### 5.1 Confirmed Correct Elements

All eight SU(3) index-counting integers match exact Gell-Mann computation: `nz(f^{abc}) = 54`, `nz(sum_a f^{abc} f^{ade}) = 364` (`(b=e,c=d): 50`, `(b=e,c!=d): 8`, and `(c=d,b!=e): 8` are the `66` **non-commuting** terms; the remaining `364 - 66 = 298` terms have `b!=e, c!=d`, including `(b=d,c=e): 50`, `(b=d,c!=e): 8`, `(c=e,b!=d): 8`, and `232` others, and have commuting gauge components after local QFTs), `nz(T^a_{ij}) = 17`, `nz(sum_a f^{abc} T^a_{ij}) = 100`, and `nz(sum_a T^a_{ij} T^a_{kl}) = 15`. The scalar metaplectic identity `e^{-i Delta(xp+px)} = e^{-ia x^2} e^{-ib p^2} e^{-ic x^2} e^{-id p^2}` with `b = sqrt(|Delta|/2)`, `a = (1 - e^{-2Delta})/(2 sqrt(2|Delta|))`, `c = (1 - e^{2Delta})/(2 sqrt(2|Delta|))`, `d = -e^{-2Delta} sqrt(|Delta|/2)` holds **exactly** on `L^2(R)` for every real `Delta != 0` (verified symbolically in `SL(2,R)` for both `Delta > 0` and `Delta < 0`, and numerically on the `M=100` harmonic-oscillator basis).

### 5.2 Defect 4a: Green's Function `l^2` vs. `l^1` Norm in Eqs. (4.21)–(4.22) and (4.30)

In [3] Eq. (4.21), the pointwise current term is bounded as `|g ([partial_3^{(L)}]^{-2} J^{ia})(x)| <= g n_f / (sqrt(3) sin^2(pi/(2L+2)))`, substituting the spectral `l^2` norm `1 / (4 sin^2(pi/(2L+2)))` of the 1D Dirichlet discrete Laplacian inverse `G`. This is **false** for pointwise evaluation, which requires the row `l^1` norm `||G||_inf = max_{x_3} sum_{x_3'=1}^L |G(x_3, x_3')|`.

**Exact Closed Form.** Direct inversion confirms `-G(x_3, x_3') = min(x_3, x_3')(L + 1 - max(x_3, x_3')) / (L + 1) > 0` everywhere on `{1,...,L}^2`. Summing over `x_3'` yields `sum_{x_3'=1}^L |G(x_3, x_3')| = x_3(L + 1 - x_3) / 2`, maximized at `x_3 = floor((L+1)/2)`:

```
||G||_inf = floor((L + 1)^2 / 4) / 2   (= (L+1)^2 / 8 for odd L, L(L+2) / 8 for even L).
```

Because `J^{ia}(x')` at distinct `x_3'` are fermion bilinears, they mutually commute, and because `-G(x_3, x_3') > 0` uniformly, the maximum eigenvalue `4 n_f / sqrt(3)` (for `a = 8`, `||T^8||_1 = 2/sqrt(3)`) is **simultaneously attained** at every `x_3'` on a single product Fock state. Thus `||sum_{x_3'} G(x_3, x_3') J^{ia}(x')|| = 2 g n_f floor((L+1)^2/4) / sqrt(3)` is **exact**, exceeding [3]'s bound by the ratio:

| `L` | `||G||_inf` (exact) | `||G||_2` (`arb`) | Ratio `||G||_inf / ||G||_2` |
|---|---|---|---|
| `8` | `10` | `[8.29085936, 8.29085937]` | `[1.20614758, 1.20614759]` |
| `16` | `36` | `[29.36529789, 29.36529790]` | `[1.22593682, 1.22593683]` |
| `32` | `136` | `[110.42214009, 110.42214010]` | `[1.23163706, 1.23163707]` |
| `1000` | `125,250` | `[101524.01066418, 101524.01066419]` | `[1.23369830, 1.23369831]` |

As `L -> inf`, the deficit converges to `pi^2 / 8 in [1.233700550136, 1.233700550137]`.

### 5.3 Defect 4b: Dirichlet Boundary Term, Sufficient `Delta E_1` Coefficients (`25/3` and `16/3`), Cutoff Disturbance, and Conditional Qubit Estimates

1. *Missing `x_3 = 0` term in [3] Eq. (3.9c):* Under `A(0) = A(L+1) = 0`, exact discrete integration by parts gives `(1/2) sum_{x_3=0}^L (A(x_3+1) - A(x_3))^2 = -(1/2) sum_{x_3=1}^L A(x_3) [partial_3^{(L)}]^2 A(x_3)`. Summing `x_3` over `{1,...,L}` omits `(1/2) A_i^a(x_1, x_2, 1)^2` (verified to `10^{-13}`).
2. *Sufficient `Delta E_1` bounds (`25/3` and tighter `16/3`):* Since `||T^a||_1 = 1` for `a = 1..7` and `2/sqrt(3)` for `a = 8`, `sum_{a=1}^8 ||T^a||_1^2 = 7 + 4/3 = 25/3` is a **sufficient** bound tightening [3]'s `32/3` by factor `25/32` (not sharp). Moreover, decomposing `J^{ia}(x) = sum_{s=1}^4 sum_{f=1}^{n_f} sigma_s Q_{s,f}^a` in an eigenbasis of `alpha^i` (`sigma_s in {+1, -1}`), operator Cauchy–Schwarz gives `sum_{a=1}^8 (J^{ia}(x))^2 <= (4 n_f) sum_{s,f} sum_{a=1}^8 (Q_{s,f}^a)^2`. Each single spin/flavor color triplet has Fock space `1 oplus 3 oplus 3bar oplus 1`, whose quadratic Casimir `sum_{a=1}^8 (Q_{s,f}^a)^2` has maximum eigenvalue `C_2(3) = 4/3` (eigenvalues `{0, 0, 4/3, 4/3, 4/3, 4/3, 4/3, 4/3}`, verified on the exact 8-dim Fock space in `verify.py`), yielding `sum_{a=1}^8 (J^{ia}(x))^2 <= (4 n_f)^2 (4/3) = 4 n_f^2 (16/3)` and the tighter sufficient coefficient `16/3` (half of `32/3`).
3. *Markov cutoff `kappa`, sufficient `eps_p = eps^2 / 8` allocation, and mutual cutoff disturbance:* For a continuous tail bound `P(|X| > kappa sigma) = P(X^2 > kappa^2 sigma^2) <= <X^2> / (kappa^2 sigma^2) <= 1 / kappa^2`, Markov's inequality on `X^2` permits `kappa = sqrt(16 V / eps_p)` directly without `+1` (retaining `kappa + 1` is only an optional rounding buffer when snapping to grid spacing `<= sigma`). Allocating `eps` equally across field truncation `P_A` and momentum truncation `P_Pi` via Lemma 1.1 (`2 sqrt(2 eps_p) <= eps`) gives the **sufficient** allocation `eps_p = eps^2 / 8`. However, because `[A, Pi] = i I != 0`, the projections `P_A` and `P_Pi` do **not** commute and disturb each other's cutoffs: applying `P_A` produces sharp boundaries that increase the momentum tail (verified on a 256-point position/DFT grid in `verify.py`, where the momentum tail grows by `10.98x` after `P_A`), and conversely `P_Pi` disturbs `ran(P_A)`. Thus `2 sqrt(2 eps_p) <= eps` requires each tail to hold *after* the preceding projection; evaluating both tails solely on the original state `|psi>` instead yields `||(I - P_Pi P_A)|psi>|| <= 2 sqrt(eps_p)` and normalized distance `|||psi> - P_Pi P_A|psi>/||P_Pi P_A|psi>|||| <= 4 sqrt(eps_p)` (sufficient allocation `eps_p = eps^2 / 16`), while `P_Pi P_A |psi>` still does not lie strictly inside `ran(P_A)`.
4. *Conditional resource estimates (no finite-register digitization proof claimed):* The table below evaluates the phase-space formula `n_A = ceil(log_2(2 A_max Pi_max / pi + 1))` strictly as **conditional resource estimates** for the stated `L^2` tail-allocation metric (not proven finite-register encoding bounds, since discrete wrap-around/aliasing error `epsilon_digit` and mutual cutoff-disturbance bounds remain open):

| `L` | `g` | `eps` | `n_A` ([3] Eq. 4.30) | `n_A` (`25/3, k+1, eps/2` infid.) | `n_A` (`25/3, k+1, eps^2/8`) | `n_A` (`25/3, k, eps^2/8`) | `n_A` (`16/3, k, eps^2/8`) | `n_A` (`16/3, k, eps^2/16`) |
|---|---|---|---|---|---|---|---|---|
| `8` | `1.9` | `1e-2` | `43` | `44` | `53` (`+10`) | `53` | `52` (`+9`) | `53` |
| `16` | `1.5` | `1e-3` | `55` | `55` | `67` (`+12`) | `67` | `67` (`+12`) | `68` |
| `32` | `1.3` | `1e-3` | `63` | `64` | `76` (`+13`) | `76` | `75` (`+12`) | `76` |
| `1000` | `1.0` | `1e-3` | `107` | `108` | `120` (`+13`) | `120` | `119` (`+12`) | `120` |

At `L = 1000`, the conditional gauge-only axial-gauge count is `16 * 119 * 10^9 = 1.904e12` (`16/3, kappa, eps^2/8`) or `1.920e12` (`25/3, kappa+1, eps^2/8` or `16/3, kappa, eps^2/16`) — roughly `3.6x`–`4.2x` the KS `B3-nf2` Theorem 2 counts (`4.59e11` dense / `5.28e11` register, incl. staggered fermions) and `4.7x`–`5.5x` the Theorem 2b direct Duhamel sufficient counts (`3.48e11` / `4.08e11` at `K_dir = 43,090`), noting that the two setups differ in coupling (`g = 1.0` vs. `1.367...`), boundary conditions, and fermion discretization.

### 5.4 Defect 4c: Fatal `SL(2,R)` Operator-Factorization Error in `H_{A Pi A Pi}` (`x_3 = x_3'`) and Exact Fixes

In [3] Eq. (5.9) (built from the scalar identity Eq. (5.8)), the scalar coefficients `a(Delta), b(Delta), c(Delta), d(Delta)` are computed at scalar `Delta = -g^2 sum_d f^{dab} f^{dca} G(x_3, x_3) Delta t / 2` and the operator `O = A_i^b(x) Pi_i^c(x)` is pulled out linearly:

```
exp(-i a [A^a]^2 O) exp(-i b [Pi^a]^2 O) exp(-i c [A^a]^2 O) exp(-i d [Pi^a]^2 O),
```

claiming decomposition into `4 n_A^4` four-Pauli-`Z` rotations. First, **scope of the real spectral-fiber argument:** decomposing `O` into real spectral fibers `lambda in R` requires **`O` to be self-adjoint and strongly commute with `(x, p) = (A_i^a, Pi_i^a)`** (e.g., `O = A_i^b Pi_i^c` with `b != c` and `a not in {b, c}`, or the symmetrized `O = (1/2)(A_i^b Pi_i^b + Pi_i^b A_i^b)` with `a != b`). For `b = c`, the raw product `A_i^b Pi_i^b` is **nonsymmetric** (`(A_i^b Pi_i^b)^dag - A_i^b Pi_i^b = [Pi_i^b, A_i^b] = -i I != 0`, verified on the canonical interior of the `M = 100` HO basis to `5.107e-15`) and does not admit real spectral fibers; the analysis below applies strictly to self-adjoint `O` strongly commuting with `x` and `p`. Because `a, b, c, d` depend **nonlinearly** (`e^{+-2 Delta O}`, `|Delta O|^{+-1/2}`) on `Delta O`, evaluating on a real spectral fiber `lambda in R` yields the exact Heisenberg `SL(2,R)` matrix:

```
M_lin(Delta, lambda) = M_x(lambda a) M_p(lambda b) M_x(lambda c) M_p(lambda d).
```

For `Delta > 0`, `M_11 = 1 + lambda^2 (e^{2 Delta} - 1)` identically, with small-`Delta` expansion

```
M_lin(Delta, lambda) = [[1 + 2 Delta lambda^2, 0], [0, 1 - 2 Delta lambda^2]]
                       - 2 sqrt(2) lambda (lambda^2 - 1) Delta^{3/2} [[0, 1], [1, 0]] + O(Delta^2).
```

For `Delta = -h < 0` (`h > 0`), `M_11 = 1 + lambda^2 (e^{-2h} - 1)` identically, and the off-diagonal leading terms carry **opposite** signs (`M_12 > 0`, `M_21 < 0` for `lambda > 1`):

```
M_lin(-h, lambda) = [[1 - 2 h lambda^2, +2 sqrt(2) lambda (lambda^2 - 1) h^{3/2}],
                     [-2 sqrt(2) lambda (lambda^2 - 1) h^{3/2}, 1 + 2 h lambda^2]] + O(h^2).
```

(Both the `Delta > 0` and `Delta = -h < 0` expansions are verified symbolically in SymPy in `verify.py`.) Consequently, as `N_t = T / Delta t -> inf`, the product `(M_lin(T/N_t, lambda))^{N_t}` **does not converge to** `diag(e^{2 lambda T}, e^{-2 lambda T})` — it converges to the **wrong `O^2` Hamiltonian** `diag(e^{2 lambda^2 T}, e^{-2 lambda^2 T})` (verified numerically at `N_step = 200,000` for both `T = +0.3` and `T = -0.3`: `lambda = -1` gives error `< 1e-6` against `O^2` and `> 1.0` against `O`; `lambda = +2` gives error `< 2e-2` against `O^2`, decaying as `N_t^{-1/2}`, and `> 1.0` against `O`).

**Exact Canonical Operator-Algebra `O`-Linear Fixes (Formal / Fixed-Fiber Symplectic Matrix Orders).**
The three identities below are proved as **exact canonical operator algebra** on `L^2(R)` / `L^2(R^2)` for **self-adjoint `O` strongly commuting with `x` and `p`** (and checked numerically on the interior subspace of truncated harmonic-oscillator matrices). Because no common dense domain and state-dependent or uniform operator-norm remainder bound is proved here for the unbounded operators `(O, x, p)` or `(X_b, P_b, X_c, P_c)` — and finite-register discretization error bounds (periodic QFT wrap-around, aliasing, and bounds on `[X, P] - i I`) remain open — all claimed evolution orders below are identified explicitly as **formal orders** (and, for items 1 and 2, **fixed-fiber `SL(2,R)` symplectic matrix orders** at fixed real `lambda`).
1. *Exact constant-`b_0` identity (fixed-fiber `SL(2,R)` matrix order `O(Delta)`):* For any fixed nonzero real `b_0`, setting `a(Delta O) = (1 - e^{-2 Delta O})/(4 b_0)`, `c(Delta O) = (1 - e^{2 Delta O})/(4 b_0)`, `d(Delta O) = -b_0 e^{-2 Delta O}` satisfies `M_x(a) M_p(b_0) M_x(c) M_p(d) = diag(e^{2 Delta lambda}, e^{-2 Delta lambda})` identically on every real fiber `lambda in R`, including `lambda = 0`. Truncating to order `1` in `Delta O` (`a_1 = Delta O/(2 b_0)`, `c_1 = -Delta O/(2 b_0)`, `d_1 = -b_0(1 - 2 Delta O)`) is purely linear in `O` and matches `diag(e^{2 Delta lambda}, e^{-2 Delta lambda})` through `O(Delta)` in **fixed-fiber `SL(2,R)` symplectic matrix order** (matrix remainder `O(Delta^2)` at fixed `lambda`; formal operator order `O(Delta)`), verified symbolically in `verify.py`.
2. *Exact canonical symmetric `O`-linear 5-factor formula (fixed-fiber `SL(2,R)` matrix order `O(Delta^3)`):* Using the canonical identity `e^{-i p^2/2} x^2 e^{i p^2/2} = (x - p)^2 = x^2 - (xp + px) + p^2` (verified on the `M = 100` harmonic oscillator interior to `4.729e-14`), we write `xp + px = x^2 + p^2 - e^{-i p^2/2} x^2 e^{i p^2/2}`. When `A_max != Pi_max`, either apply a **canonical rescaling** `x_tilde = x / sqrt(alpha)`, `p_tilde = sqrt(alpha) p` (`alpha = A_max / Pi_max > 0`), which preserves `[x_tilde, p_tilde] = i` and `x_tilde p_tilde + p_tilde x_tilde = x p + p x` so that `e^{-i p_tilde^2/2} x_tilde^2 e^{i p_tilde^2/2} = (x_tilde - p_tilde)^2` holds unchanged; or, if using the non-canonical variable `q = alpha p` (`alpha in R \ {0}`), note `[x, q] = i alpha` (not `i`), so by BCH `e^{-i q^2/(2 alpha)} x e^{i q^2/(2 alpha)} = x - q` and `e^{-i q^2/(2 alpha)} x^2 e^{i q^2/(2 alpha)} = (x - q)^2 = x^2 - (x q + q x) + q^2` (adjusting the shear coefficient from `1/2` to `1/(2 alpha)` and dividing the generator by `alpha`; verified on the `M = 100` HO interior for `alpha in {0.35, -0.7, 0.7}` to `5.076e-14`, while unadjusted `e^{-i q^2/2}` fails). The corresponding symmetric 5-factor formula is
   `e^{-i (Delta/(2 alpha)) O x^2} e^{-i (Delta/(2 alpha)) O q^2} [e^{-i q^2/(2 alpha)} e^{+i (Delta/alpha) O x^2} e^{+i q^2/(2 alpha)}] e^{-i (Delta/(2 alpha)) O q^2} e^{-i (Delta/(2 alpha)) O x^2}`
   (reducing identically to `e^{-i (Delta/2) O x^2} e^{-i (Delta/2) O p^2} [e^{-i p^2/2} e^{+i Delta O x^2} e^{+i p^2/2}] e^{-i (Delta/2) O p^2} e^{-i (Delta/2) O x^2}` at `alpha = 1`, and to the `(x_tilde, p_tilde)` canonical form when `alpha > 0`). It is strictly linear in `O`, nonsingular at `O = 0`, formally uses 4-register `x^2 O`, `q^2 O` (`n_A^4` Pauli-`Z` terms) plus two unconditional `e^{+-i q^2/(2 alpha)}` (`n_A^2` terms) as a conditional gate-structure estimate, and has **fixed-fiber `SL(2,R)` symplectic matrix order `O(Delta^3)`** (formal operator order `O(Delta^3)`), with exact leading symplectic remainder (verified symbolically in SymPy for all nonzero real `alpha`)
   `M_5(Delta, lambda; alpha) - diag(e^{2 Delta lambda}, e^{-2 Delta lambda}) = Delta^3 lambda^3 [[-4/3, 2 alpha], [-4/alpha, 4/3]] + O(Delta^4)`.
   Single-state `M = 100` HO vacuum checks at `O = -2`, `Delta = 0.02 -> 0.01`, give halving ratios `7.8234` (`alpha = 1`) and `7.7183` (`alpha = 0.7`).
3. *Exact 9/17-term fix for `b = e, c = d` (`50` terms) and finite-matrix ordering correction (formal Trotter/Strang orders):* For any two mutually commuting pairs `(X_b, P_b)` and `(X_c, P_c)` (with no assumption that `[X_b, P_b] = i I`), exact noncommutative algebra gives
   `(X_b P_c)(X_c P_b) + (X_c P_b)(X_b P_c) = (1/2)(X_b P_b + P_b X_b)(X_c P_c + P_c X_c) - (1/2)[X_b, P_b][X_c, P_c]`,
   verified symbolically in SymPy and across all `144` entries of the truncated `12 x 12` two-mode matrix to `2.287e-14`. On the canonical interior subspace where `[X_b, P_b] = [X_c, P_c] = i I`, the correction reduces to `-(i I)^2 / 2 = +1/2 I` (verified to `8.327e-15`), substituting into `prod_{r,s=1}^3 K_r^{(b)} K_s^{(c)}` with `K_1 = x^2, K_2 = p^2, K_3 = -e^{-ip^2/2} x^2 e^{ip^2/2}` to give 9 canonical terms (formal first-order Trotter order `O(Delta^2)`, or `17` terms of formal symmetric Strang order `O(Delta^3)`), avoiding the invalid nested nonlinear substitution in [3]; finite-matrix implementations must retain the explicit `-[X_b, P_b][X_c, P_c]/2` correction.

Note also that [3] uses a constant `10--50` `T`-gate-per-rotation factor; asymptotically in Clifford+`T` synthesis one must include the logarithmic Ross–Selinger cost (Theorem 5).

---

## 6. Theorem 5: Cross-Paradigm Resource Comparison, Finite-Volume Bounds, and Synthesis Cost

1. **Exact Davoudi–Stryker (2026) [2] Table 1 Recount (`arXiv:2608.21258`).** Using the exact `SU(3)` ladder-operator transition multiplicities `S = [[12,12,6],[12,12,6],[6,6,3]]`, Kan–Nam quoted `S'`, and tightened ladder counts `S_T`, `verify.py` reproduces every integer:
   - Hopping: quoted `13,872`, tightened `9,248`, SVD-split `75`.
   - Plaquette: quoted `1,470,021,852,266,496`, tightened `290,374,686,867,456`, SVD-split `1,062,882`.
   - Ratios: `R_quoted in [1383052730.469135, 1383052730.469136]`, `R_quoted^{3/2} in [5.143492460e+13, 5.143492461e+13]` (`~10^{13.711}`); `R_tight in [273195601.080323, 273195601.080324]`, `R_tight^{3/2} in [4.515548936e+12, 4.515548937e+12]` (`~10^{12.655}`).
2. **Comparison with Post-Trotter Qubitization [6] (`arXiv:2405.10416`).** Prior literature (all assuming an illustrative `Lambda = 10`) quotes `~10^{10}` qubits and `~10^{49}--10^{53}` `T` gates in [1] (`V = 10 x 10 x 10`, `a in [10^{-2}, 1]`, `m = g = 10`, Kan–Nam [5]) and `~10^{11}` qubits in [9] (`V = (10 fm)^3`, `a = 10^{-2} fm`, `T` comparable to lattice extent, `epsilon in [10^{-3}, 10^{-1}]`, `~10^{49}--10^{50}` `T` gates for Kan–Nam [5], `~10^{35}--10^{40}` for Davoudi–Stryker [2], and `~10^{27}` for Rhodes–Kreshchuk–Pathak [6]). Substituting our **sufficient** `B3-nf2` estimates gives `Q_d / Q_r = 4.59e11 / 5.28e11` at `K_tilde = 1,076,884` (Theorem 2) or `3.48e11 / 4.08e11` at `K_dir = 43,090` (`3.51e11 / 4.08e11` at `K = 50,000`, Theorem 2b), inflating sufficient linear-in-`K` 2nd-order PF gate bounds by `O(K/10)` (`~1.08e5x` or `~4.3e3x`–`5.0e3x`) while increasing interaction-picture qubitization only by `polylog(K)`.
3. **Finite-Volume RESOs Single-Mode Factors [7] (`arXiv:2506.06511v2`).** From Eqs. (6) (`eq:Delta`), (9) (`eq:eps_suppression`), and (10) (`eq:final_formula`) of [7], each nonzero Poisson winding vector `n in Z^{N_L d} \ {0}` enters the finite-volume correction of a scalar Feynman diagram with loop-momentum assignment `k^i = f^i_a ell^a + F^i_A P^A` through the integral
   `[2 / (4 pi)^{N_L D/2}] int delta(sum_i u^i - 1) du g^{-D/2} <e^{i L n_a . p^a}> (2 sqrt(Delta) / (L ||n||))^nu K_nu(L ||n|| sqrt(Delta))`,
   where `nu = -N_P + N_L D/2`, `||n|| = sqrt(-g^{ab} n_a . n_b)`, and
   `Delta = m^2 + g^{ab} p_a . p_b - sum_i u^i (F^i_A P^A)^2 - i eps`  (Eq. (6) of [7]).
   For `Delta = -M^2 - i eps` with `M > 0, eps > 0`, the exact principal complex square root satisfies (verified symbolically in `verify.py`)
   `Re sqrt(Delta) = sqrt((sqrt(M^4 + eps^2) - M^2) / 2) = eps / (2 M) - eps^3 / (16 M^5) + O(eps^5 / M^9) < eps / (2 M)`.
   *(Note: the prose immediately above Eq. (8) of `arXiv:2506.06511v2` writes `Re sqrt(Delta) approx eps / sqrt(-Re Delta)`, missing this factor of `2` in the denominator.)*

   **Equal-mass two-pion bubble kinematics (`m = m_pi = 139.57039 MeV`).** For Fig. 2(a) of [7] (`N_L = 1, N_P = 2, D = 4`, `k^1 = ell^1, k^2 = -ell^1 + P`, `s = P^2`, `u^1 + u^2 = 1`), `g_{11} = 1`, `||n|| = |n_1| >= 1`, `nu = 0`, and Eq. (6) reduces to `Delta(u) = m_pi^2 - u^1 u^2 s - i eps` (verified symbolically in `verify.py`). Thus:
   - *At threshold (`s = 4 m_pi^2`):* `Re Delta(u) = m_pi^2 (1 - 4 u^1 u^2) = m_pi^2 (u^1 - u^2)^2 >= 0` everywhere on `[0, 1]`, vanishing only at the midpoint `u^1 = u^2 = 1/2`, where `Delta = -i eps` and `Re sqrt(-i eps) = sqrt(eps / 2)`. With fixed propagator regulator `eps = 2 m_pi eps_E` (`eps_E = 10 MeV`, `eps = 2791.4078 MeV^2`), `Re sqrt(-i eps) in [37.359120, 37.359121] MeV`, so the single-mode factor `e^{-L_phys Re sqrt(Delta)} <= 10^{-3}` at `L_phys in [36.486043, 36.486044] fm`.
   - *Best-case subthreshold regime (`Re sqrt(Delta) approx m_pi`):* at `L_phys = 10 fm`, `m_pi L_phys in [7.07305152, 7.07305153]`, so `e^{-m_pi L_phys} <= 8.47643e-4`; achieving `10^{-3}` requires `L_phys in [9.766301, 9.766302] fm`.
   - *Above-threshold negative real part (`M = 2 m_pi`, fixed `eps = 2 m_pi eps_E`, `eps_E = 10 MeV`):* `Re Delta = -4 m_pi^2` is attained at the bubble midpoint `u^1 = u^2 = 1/2` for `s = 20 m_pi^2` (`E_cm = 2 sqrt(5) m_pi in [624.1777, 624.1778] MeV`). Using the exact Eq. (6) complex square root gives `Re sqrt(Delta) in [4.999198, 4.999199] MeV` (close to `eps/(2M) = eps_E/2 = 5 MeV`, not `10 MeV`). Without boost averaging, the single-mode factor at `L_phys = 136.308649 fm` is `[0.031640, 0.031641]` (not `10^{-3}`), and reaching `e^{-L_phys Re sqrt(Delta)} <= 10^{-3}` requires `L_phys in [272.661014, 272.661015] fm`.
   - *Fig. 3 kinematics of [7] (`s = (2.5 m_pi)^2`, `eps = 0.1 m_pi^2`, midpoint `u^1 = u^2 = 1/2`):* `M = (3/4) m_pi`, `Re sqrt(Delta) in [9.268432, 9.268433] MeV`, and single-mode `10^{-3}` length `L_phys in [147.067641, 147.067642] fm`.

   *Scope limitation (not an observable finite-volume upper bound):* The numbers above evaluate only the asymptotic single-mode (`||n|| = 1`) exponential decay factor `e^{-L_phys Re sqrt(Delta)}` at fixed `(u, eps)`. Turning them into a certified upper bound on an observable's `epsilon_L^ren` requires additionally bounding the Feynman-parameter integral, the Bessel power/prefactor `2 (4 pi)^{-N_L D/2} g^{-D/2} (2 sqrt(Delta)/(L||n||))^nu`, the infinite winding sum over `n in Z^{N_L d} \ {0}`, derivative insertions for non-scalar vertices (Appendix A of [7]), sums over all effective-theory diagrams and non-perturbative couplings/vertices, and the map between the propagator `i eps` (mass-squared units, Eq. (3) of [7]) and real-time damping `varepsilon` (energy units, Eq. (1) of [7]).
4. **Ross–Selinger Clifford+`T` Rotation Synthesis [8] (`arXiv:1403.2975`).** Under the mild number-theoretic hypothesis of [8], typical ancilla-free synthesis of `N_rot` arbitrary `R_z` gates to total error `epsilon_synth = 10^{-3}` requires `3 log_2(N_rot / epsilon_synth) + O(log log(N_rot / epsilon_synth))` `T` gates per rotation:
   - `N_rot = 10^{10}`: `[129.5551, 129.5552]` `T`/rot; `10^{27}`: `[298.9735, 298.9736]` `T`/rot; `10^{40}`: `[428.5287, 428.5288]` `T`/rot; `10^{50}`: `[528.1865, 528.1866]` `T`/rot (an order of magnitude above the constant `10--50` heuristic of [3]).

---

## 7. Open Gaps Toward a Full Solution of PC-012102

To upgrade this partial result to a full solution of PC-012102 requires:
1. A non-perturbative, rigorous bound on the continuum lattice-spacing error `epsilon_a^ren` (Symanzik `O(a^p)` coefficients, e.g. with improved Hamiltonians [11] and SBTE renormalization protocols [12]).
2. Certified state-preparation qubit/gate bounds for physically nontrivial initial states (QCD vacuum, hadrons, scattering wave packets, finite-temperature ensembles) beyond `|0>` or assumed `Lambda_0`.
3. Sharper dynamical truncation bounds eliminating the `O(T_phys / a)` worst-case triangle inequality (e.g., energy-conserving or Monte-Carlo-assisted bounds [10] extended to real time).
4. Explicit gate-level compilation of SU(3) Clebsch–Gordan arithmetic in [6], error-corrected code-distance/magic-state-factory layouts, and rigorous non-perturbative finite-volume bounds beyond effective-theory diagrams [7].

---

## References (14/14 Crossref OK; 30/31 URLs HTTP 200 — `doi.org/10.1126/science.1217069` returns HTTP 403, paired with HTTP 200 `arXiv:1111.3633`)

1. Z. Davoudi, *TASI/CERN/KITP Lecture Notes on "Toward Quantum Computing Gauge Theories of Nature"*, [`arXiv:2507.15840`](https://arxiv.org/abs/2507.15840) (2025); published in *Eur. Phys. J. Spec. Top.* **235**, 3847–3890 (2026), [`doi:10.1140/epjs/s11734-026-02313-y`](https://doi.org/10.1140/epjs/s11734-026-02313-y).
2. Z. Davoudi and J. R. Stryker, *Exponential-in-`N_c^2` cost reduction of product-formula-based quantum simulations of quantum chromodynamics*, [`arXiv:2608.21258`](https://arxiv.org/abs/2608.21258) (2026).
3. X. Yao, *Quantum simulation of QCD in axial gauge*, *Phys. Rev. D* **114**, 094507 (2026), [`doi:10.1103/64qx-5xts`](https://doi.org/10.1103/64qx-5xts), [`arXiv:2608.16783`](https://arxiv.org/abs/2608.16783) (v2, accepted version).
4. Y. Tong, V. V. Albert, J. R. McClean, J. Preskill, and Y. Su, *Provably accurate simulation of gauge theories and bosonic systems*, *Quantum* **6**, 816 (2022), [`doi:10.22331/q-2022-09-22-816`](https://doi.org/10.22331/q-2022-09-22-816), [`arXiv:2110.06942`](https://arxiv.org/abs/2110.06942).
5. A. Kan and Y. Nam, *Lattice Quantum Chromodynamics and Electrodynamics on a Universal Quantum Computer*, [`arXiv:2107.12769`](https://arxiv.org/abs/2107.12769) (2021).
6. M. L. Rhodes, M. Kreshchuk, and S. Pathak, *Exponential Improvements in the Simulation of Lattice Gauge Theories Using Near-Optimal Techniques*, *PRX Quantum* **5**, 040347 (2024), [`doi:10.1103/PRXQuantum.5.040347`](https://doi.org/10.1103/PRXQuantum.5.040347), [`arXiv:2405.10416`](https://arxiv.org/abs/2405.10416).
7. I. M. Burbano, M. A. Carrillo, R. Urek, A. N. Ciavarella, and R. A. Briceño, *Real-time Estimators for Scattering Observables: A full account of finite volume errors for quantum simulation*, [`arXiv:2506.06511`](https://arxiv.org/abs/2506.06511) (v2, 2026).
8. N. J. Ross and P. Selinger, *Optimal ancilla-free Clifford+T approximation of z-rotations*, *Quantum Inf. Comput.* **16**, 901–953 (2016), [`doi:10.26421/QIC16.11-12-1`](https://doi.org/10.26421/QIC16.11-12-1), [`arXiv:1403.2975`](https://arxiv.org/abs/1403.2975).
9. Z. Davoudi, *Quantum Simulation of Gauge Theories for Particle and Nuclear Physics*, [`arXiv:2605.20417`](https://arxiv.org/abs/2605.20417) (2026).
10. J. Yang, C. F. Kane, and S. Jabeen, *Tightening energy-based boson truncation bound using Monte Carlo-assisted methods*, [`arXiv:2604.24896`](https://arxiv.org/abs/2604.24896) (2026).
11. M. Carena, H. Lamm, Y.-Y. Li, and W. Liu, *Lattice renormalization of quantum simulations*, *Phys. Rev. D* **104**, 094519 (2021), [`doi:10.1103/PhysRevD.104.094519`](https://doi.org/10.1103/PhysRevD.104.094519), [`arXiv:2107.01166`](https://arxiv.org/abs/2107.01166); and *Improved Hamiltonians for Quantum Simulations of Gauge Theories*, *Phys. Rev. Lett.* **129**, 051601 (2022), [`doi:10.1103/PhysRevLett.129.051601`](https://doi.org/10.1103/PhysRevLett.129.051601), [`arXiv:2203.02823`](https://arxiv.org/abs/2203.02823).
12. C. F. Kane, S. Hariprakash, and C. W. Bauer, *Obtaining continuum physics from dynamical simulations of Hamiltonian lattice gauge theories*, [`arXiv:2506.16559`](https://arxiv.org/abs/2506.16559) (2025).
13. J. Kogut and L. Susskind, *Hamiltonian formulation of Wilson's lattice gauge theories*, *Phys. Rev. D* **11**, 395–408 (1975), [`doi:10.1103/PhysRevD.11.395`](https://doi.org/10.1103/PhysRevD.11.395); T. Byrnes and Y. Yamamoto, *Simulating lattice gauge theories on a quantum computer*, *Phys. Rev. A* **73**, 022328 (2006), [`doi:10.1103/PhysRevA.73.022328`](https://doi.org/10.1103/PhysRevA.73.022328).
14. A. M. Childs, Y. Su, M. C. Tran, N. Wiebe, and S. Zhu, *Theory of Trotter Error with Commutator Scaling*, *Phys. Rev. X* **11**, 011020 (2021), [`doi:10.1103/PhysRevX.11.011020`](https://doi.org/10.1103/PhysRevX.11.011020), [`arXiv:1912.08854`](https://arxiv.org/abs/1912.08854); Z. Davoudi, A. F. Shaw, and J. R. Stryker, *General quantum algorithms for Hamiltonian simulation with applications to a non-Abelian lattice gauge theory*, *Quantum* **7**, 1213 (2023), [`doi:10.22331/q-2023-12-20-1213`](https://doi.org/10.22331/q-2023-12-20-1213).
15. A. Ciavarella, N. Klco, and M. J. Savage, *Trailhead for quantum simulation of SU(3) Yang-Mills lattice gauge theory in the local multiplet basis*, *Phys. Rev. D* **103**, 094501 (2021), [`doi:10.1103/PhysRevD.103.094501`](https://doi.org/10.1103/PhysRevD.103.094501), [`arXiv:2102.07855`](https://arxiv.org/abs/2102.07855); S. P. Jordan, K. S. M. Lee, and J. Preskill, *Quantum Algorithms for Quantum Field Theories*, *Science* **336**, 1130–1133 (2012), [`doi:10.1126/science.1217069`](https://doi.org/10.1126/science.1217069), [`arXiv:1111.3633`](https://arxiv.org/abs/1111.3633).
16. X. Yao, *Quantum simulation of QED in Coulomb gauge*, *Phys. Rev. D* **113**, 034510 (2026), [`doi:10.1103/t9b1-2vmh`](https://doi.org/10.1103/t9b1-2vmh), [`arXiv:2507.01089`](https://arxiv.org/abs/2507.01089).
