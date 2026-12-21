# Verification Ledger — `ymqm-continuum-mass-gap-v3`

## 1. Machine-Checked Components
1. **Arb Verifier (`scripts/verify_ymqm.py`, 100-decimal-digit working precision, tested on Python 3.12/3.13 + `python-flint 0.9.0`):**
   - Exact rational $\mathfrak{sp}(4, \mathbb{R})$ action and integer Gram matrix construction.
   - Exact verification of $\mathrm{SO}(2)$ charge conservation, quartic bandwidth $\le 4$, real symmetry $H_{\mathrm{raw}} = H_{\mathrm{raw}}^T$, and Gaussian trial energies ($9/4, 15/4$).
   - Rigorous Arb interval $K$-shell Cholesky orthonormalization and sound symmetric-pivoted $LDL^T$ inertia (unconditional interval updates) on $G$ and $L_R - sI$ across all 21 nonnegative sectors $m \in \{0, 2, \dots, 40\}$, plus Rayleigh–Ritz upper inertia on $H_{\mathrm{orth}} - sI$ on the core sectors $m = 0, 2$ ($m = -2$ and $-40 \le m \le -4$ follow by exact unitary reflection equivalence), yielding a mass-gap enclosure of width $1.65 \times 10^{-8}$.
   - Production mathematical/metadata validation (`validate_stored_certificate`) against `certs/ymqm_su2_2mat_R64_cert.json` (decoupled from version-dependent diagnostic pivot ball strings), outward-rounded Figure 1 display containment check (`verify_figure_outward_enclosures`), and full declaration-body parsing against `lean/YmqmMassGap/BazleyAlgebra.lean` (rejecting trailing and multiline arithmetic continuations).
2. **Adversarial Negative Controls (`scripts/test_verify_negative.py`):**
   - 37 targeted corruption attacks (including unsound zero-containing off-diagonal Arb ball `[[1, arb(0,2)], [arb(0,2), 1]]`, Lean single-line and multiline arithmetic continuation tampers, production `validate_stored_certificate` metadata tamper, and inward-truncated figure display tamper) verifying fail-closed `VerificationError` rejection under `python3 -B -O`.
3. **Lean 4 Helper Package (`lean/`, `v4.36.0`, zero Mathlib):**
   - `YmqmMassGap/ConfinementThreshold.lean`: `oscDeg_ge_absCharge`, `tail_threshold_cleared`, `singlet_tail_threshold`, `high_charge_excluded`, `low_degree_positive`, `global_A_strict_margin`, `laplacian_bound_R6`.
   - `YmqmMassGap/Sp4Algebra.lean`: `gen_dK_bound`, `hkin_conserves_charge`, `V_product_conserves_charge`, `quartic_bandwidth`, `sector_dims_R60`, `sector_dims_R64`.
   - `YmqmMassGap/BazleyAlgebra.lean`: `bazley_projection_identity`, `bazley_monotonicity`, `certified_interval_ordering_arith`, `certified_interval_mass_gap_arith` (integer-arithmetic checks on externally Arb-certified rational endpoints).
   - `YmqmMassGap/AxiomAudit.lean`: informational `#print axioms` report on all 15 headline declarations confirming strictly `[propext, Classical.choice, Quot.sound]` (`0 sorry`, `0 native_decide`).

## 2. Explicit Scope Boundaries
Lean 4 does not formalize unbounded Hilbert-space functional analysis, essential self-adjointness, Löwner–Heinz operator monotonicity, Weyl's invariant theorem, Gaussian expectation-value derivations, or the Arb $LDL^T$ matrix factorizations; those links rest on the explicit paper proofs in Sections 2–3 and the independent Arb verifier `scripts/verify_ymqm.py`. The continuum spectral enclosures are external inputs to the Lean arithmetic checks.
