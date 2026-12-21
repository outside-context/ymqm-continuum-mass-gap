# Certified Spectral Ordering and Mass Gap for Untruncated Two-Matrix Bosonic $\mathrm{SU}(2)$ Yang–Mills Quantum Mechanics

**Paper:** [paper/main.pdf](paper/main.pdf) · **Verifiers:** Arb (`python-flint 0.9.0`, 100-digit working precision) + Zero-Dep Lean `v4.36.0` (15 audited arithmetic/combinatorial helper decls, `0 sorry`) · **License:** MIT

This archive establishes a rigorous, computer-assisted eigenvalue-counting, $\mathrm{SO}(2)$ symmetry-ordering, and mass-gap theorem for the untruncated two-matrix bosonic $\mathrm{SU}(2)$ Yang–Mills quantum-mechanical Hamiltonian $H = \frac{1}{2}(-\Delta_x - \Delta_y + |x \times y|^2)$ on $\mathcal{H}_{\mathrm{phys}} = L^2(\mathbb{R}^3 \times \mathbb{R}^3)^{\mathrm{SO}(3)}$.

While the numerical spectrum and parity/charge structure were previously computed variationally (notably by Hübener–Sekino–Eisert 2015 and Trzetrzelewski 2025), our contribution provides rigorous two-sided untruncated enclosures (mass-gap enclosure width $1.65 \times 10^{-8}$) and complete all-sector exclusion below $19/5 = 3.80$ using sound Arb $LDL^T$ Sylvester inertia at 100-decimal-digit working precision with zero floating-point eigensolvers.

![Certified spectrum and analytic confinement wall](assets/overview.png)
**Figure 1** ([paper/main.pdf](paper/main.pdf)): (a) Certified spectrum across $\mathrm{SO}(2)$ sectors $m \in 2\mathbb{Z}$ showing $E_0 < E_1 = E_2 < E_3 < 19/5 < E_4$ and mass gap $\Delta_{\mathrm{phys}} \in [1.2441493304, 1.2441493469]$ (displayed labels outward-rounded to contain the certified enclosures); (b) analytic transverse-confinement lower bound $\frac{1}{2}\sqrt{2N+4}-\frac{1}{2}$ versus the step-function tail operator $D = 4(I - P_{40})$.

## Main Results

| Result | Summary | Reference |
|---|---|---|
| **Analytic confinement wall** | Proves $H \succeq \frac{1}{4}p^2 + \frac{1}{2}r \implies H \succeq \frac{1}{2}\sqrt{2N+4} - \frac{1}{2}I$, yielding global strict positivity $A_{\mathrm{rem}} = H - 4(I - P_{40}) \succeq (\sqrt{22}-\frac{9}{2})I \succ 0$ and analytic exclusion of all $\lvert m\rvert \ge 42$ below energy $4$ (plus a 6D radial Hardy bound excluding $\lvert m\rvert \ge 10$ above $19/5$). | Thm. 2.1, Cor. 2.2, Rem. 4.2 |
| **$\mathfrak{sp}(4,\mathbb{R})$ & Bazley closure** | Exact pure-integer $\mathfrak{sp}(4,\mathbb{R})$ action on the dense $\mathrm{SO}(3)$-singlet subspace (quartic bandwidth $\Delta N \le 4$) and finite-rank perturbation $L_R$ of $4I$ yield computable finite-dimensional two-sided Sylvester-inertia count bounds below $4$ on $\mathrm{Ran}\,P_{R+4}$. | Prop. 3.1, Thm. 3.2 |
| **Certified spectrum & ordering** | Certifies all 21 nonnegative sectors $m \in \{0, 2, \dots, 40\}$ in sound Arb at 100-digit working precision ($R=64$ core, $R=60$ exclusion): $E_0 \in [2.1107035522, 2.1107035525]$ ($m=0$), $E_1 = E_2 \in [3.3548528829, 3.3548528991]$ ($m=\pm 2$), $E_3 \in [3.6067809844, 3.6067811308]$ ($m=0$), and $E_4 > 19/5$. | Thm. 4.1, Table 2 |
| **Certified mass gap** | Proves $\Delta_{\mathrm{phys}} = E_1 - E_0 \in [1.2441493304, 1.2441493469]$ (width $1.65 \times 10^{-8}$) with rigorous control of the infinite-dimensional remainder. | Thm. 4.1 |

```math
H = \frac{1}{2}\big(-\Delta_x - \Delta_y + |x \times y|^2\big) \succeq \frac{1}{2}\sqrt{2N+4} - \frac{1}{2}I, \qquad \Delta_{\mathrm{phys}} = E_1 - E_0 \in [1.2441493304,\, 1.2441493469].
```

## Quick Start / Reproduce

Tested on Python 3.12/3.13 with `python-flint==0.9.0` (Arb) and `elan` / Lean `v4.36.0` (zero external Lean dependencies; optional `matplotlib` and `pillow` for regenerating Figure 1 via `scripts/make_figures.py`).

```bash
# 1. Verify bundle checksums
sha256sum -c SHA256SUMS.txt

# 2. Run sound Arb verifier (100-digit working precision) & 37-case negative-control suite
python3 -B -O scripts/verify_ymqm.py
python3 -B -O scripts/test_verify_negative.py

# 3. Build zero-dependency Lean v4.36.0 companion package & inspect axiom report
cd lean && lake build
```

## Verification Scope & Trust Boundary

- **Classical analysis on paper (Sections 2–3):** Essential self-adjointness on $C_c^\infty(\mathbb{R}^6)$, transverse oscillator confinement, unbounded Löwner–Heinz operator monotonicity, Weyl's invariant theorem, and Sylvester's law of inertia.
- **Arb Python verifier (`scripts/verify_ymqm.py`):** Independently constructs the exact rational $\mathfrak{sp}(4,\mathbb{R})$ action and Gram matrices, verifies charge conservation, quartic bandwidth, symmetry, and Gaussian trial energies ($9/4, 15/4$), and performs sound Arb $LDL^T$ inertia at 100-digit working precision on $G$ and $L_R - sI$ across all 21 nonnegative sectors $m \in \{0, 2, \dots, 40\}$ (plus $H_{\mathrm{orth}} - sI$ on $m = 0, 2$).
- **Certificate sync, figure containment & negative controls:** Validates mathematical/metadata equality against `certs/ymqm_su2_2mat_R64_cert.json` (decoupled from version-dependent diagnostic pivot ball strings), checks outward-rounded Figure 1 display containment, and parses complete declaration bodies in `lean/YmqmMassGap/BazleyAlgebra.lean` to reject trailing or multiline arithmetic tampering. `scripts/test_verify_negative.py` verifies fail-closed `VerificationError` rejection on 37 specified corruption modes.
- **Lean `v4.36.0` companion (`lean/`, zero Mathlib):** Checks 15 narrow algebraic/arithmetic helper lemmas (`ConfinementThreshold`, `Sp4Algebra`, `BazleyAlgebra`, including `certified_interval_ordering_arith` and `certified_interval_mass_gap_arith` on externally Arb-certified rational endpoints) with an informational axiom report (`AxiomAudit.lean`) confirming strictly `propext`, `Classical.choice`, and `Quot.sound` (`0 sorry`, `0 native_decide`).
- **Explicit Lean boundary:** Lean does not formalize unbounded Hilbert-space functional analysis, Löwner–Heinz operator monotonicity, Gaussian expectation-value derivations, or the Arb matrix factorizations. See [VERIFICATION.md](VERIFICATION.md) and [THEOREM_MAP.json](THEOREM_MAP.json).

## Citation & Provenance

```bibtex
@misc{whetstone2026ymqmmassgap,
  author = {Whetstone Math},
  title  = {Certified Spectral Ordering and Mass Gap for Untruncated Two-Matrix Bosonic SU(2) Yang--Mills Quantum Mechanics},
  year   = {2026},
  month  = dec,
  note   = {Companion archive ymqm-continuum-mass-gap-v3}
}
```

**Authorship and AI Assistance:** Analytical derivations, $\mathfrak{sp}(4,\mathbb{R})$ implementation, 100-digit Arb inertia verification, Lean 4 helper formalization, and manuscript drafting were produced with AI assistance under human problem direction and oversight, supplemented by automated independent multi-model adversarial review and machine verification. A line-by-line human proof check has not yet been performed; the authors take responsibility for addressing any reported errors.

Released under the MIT License.
