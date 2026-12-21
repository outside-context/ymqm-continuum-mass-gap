/-
  YmqmMassGap.BazleyAlgebra
  Integer-arithmetic Bazley/Schur quadratic identity and scaled-integer
  interval arithmetic on externally Arb-certified rational endpoints.
-/

namespace YmqmMassGap

/-- Integer-ring quadratic identity underlying the Bazley/Schur projection:
    for integers representing quadratic-form values uAu = <u, A u>,
    vAv = <v, A v>, uAv = <u, A v>, Galerkin orthogonality uAv = vAv implies
      uAu - vAv = uAu - 2 * uAv + vAv.
    (The Hilbert-space operator inequalities A >= 0 and L_R <= H are proved
    analytically in the manuscript; this file checks the scalar identity over Int.) -/
theorem bazley_projection_identity
    (uAu vAv uAv : Int)
    (h_galerkin : uAv = vAv) :
    uAu - vAv = (uAu - 2 * uAv + vAv) := by
  omega

/-- Monotonicity corollary over Int: if uAu - 2*uAv + vAv >= 0 and uAv = vAv,
    then vAv <= uAu. -/
theorem bazley_monotonicity
    (uAu vAv uAv : Int)
    (h_galerkin : uAv = vAv)
    (h_pos : 0 ≤ uAu - 2 * uAv + vAv) :
    vAv ≤ uAu := by
  omega

/-- Scaled-integer (factor 10^10) rational interval endpoints imported as external
    inputs from the Python/Arb verifier (scripts/verify_ymqm.py) at R = 64:
      E_0       in [2.1107035522, 2.1107035525]
      E_1 = E_2 in [3.3548528829, 3.3548528991]
      E_3       in [3.6067809844, 3.6067811308]
      E_4       >  3.8000000000 (= 19/5)
    The two theorems below verify only the integer ordering and interval subtraction
    on these externally certified rational endpoints; the spectral enclosures
    themselves are certified by the analytic proof plus Arb inertia computations. -/
def E0_lo : Int := 21107035522
def E0_hi : Int := 21107035525
def E1_lo : Int := 33548528829
def E1_hi : Int := 33548528991
def E3_lo : Int := 36067809844
def E3_hi : Int := 36067811308
def E4_lo : Int := 38000000000

theorem certified_interval_ordering_arith :
    20000000000 < E0_lo ∧
    E0_lo < E0_hi ∧
    E0_hi < 22500000000 ∧
    22500000000 < 32500000000 ∧
    32500000000 < E1_lo ∧
    E1_lo < E1_hi ∧
    E1_hi < 35000000000 ∧
    35000000000 < E3_lo ∧
    E3_lo < E3_hi ∧
    E3_hi < 37500000000 ∧
    37500000000 < E4_lo := by
  decide

theorem certified_interval_mass_gap_arith :
    E1_lo - E0_hi = 12441493304 ∧
    E1_hi - E0_lo = 12441493469 ∧
    12441493304 < 12441493469 ∧
    (E1_hi - E0_lo) - (E1_lo - E0_hi) = 165 := by
  decide

end YmqmMassGap
