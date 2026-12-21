#!/usr/bin/env python3
"""Adversarial negative-control test suite for verify_ymqm.py (35 cases).

Verifies that verify_ymqm.py fails closed (raises VerificationError) under
35 specified mathematical, algebraic, numerical, and certificate corruptions
under `python3 -B -O`.
"""

from __future__ import annotations

import copy
import json
import pathlib
import sys
import tempfile
from fractions import Fraction

import flint

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

import verify_ymqm as vy  # noqa: E402


def expect_fail(name: str, fn) -> None:
    try:
        fn()
    except vy.VerificationError:
        return
    raise AssertionError(f"Negative control {name} FAILED TO REJECT!")


def main() -> int:
    flint.ctx.dps = 100
    gc = vy.GramCache()
    passed = 0

    def run(name: str, fn) -> None:
        nonlocal passed
        expect_fail(name, fn)
        passed += 1

    # 1. Unknown sp(4, R) generator
    run("01_unknown_generator", lambda: vy._apply_op_q({(0, 0, 0): Fraction(1)}, "BAD_OP"))

    # 2. Empty Gram shell Cholesky
    run("02_empty_cholesky", lambda: vy.arb_cholesky(flint.arb_mat(0, 0)))

    # 3. Non-square Gram shell Cholesky
    run("03_nonsquare_cholesky", lambda: vy.arb_cholesky(flint.arb_mat(2, 3)))

    # 4. Indefinite 2x2 Gram shell Cholesky
    run("04_indefinite_cholesky", lambda: vy.arb_cholesky(flint.arb_mat(2, 2, [1, 2, 2, 1])))

    # 5. Zero pivot in Gram shell Cholesky
    run("05_zero_cholesky", lambda: vy.arb_cholesky(flint.arb_mat(2, 2, [0, 0, 0, 1])))

    # 6. Empty inertia matrix
    run("06_empty_inertia", lambda: vy.arb_symmetric_inertia(flint.arb_mat(0, 0)))

    # 7. Non-square inertia matrix
    run("07_nonsquare_inertia", lambda: vy.arb_symmetric_inertia(flint.arb_mat(2, 3)))

    # 8. Singular 2x2 matrix (zero pivot)
    run("08_singular_inertia", lambda: vy.arb_symmetric_inertia(flint.arb_mat(2, 2, [1, 1, 1, 1])))

    # 9. Indeterminate interval containing zero on diagonal
    z_ball = flint.arb(0, 1e-10)
    run("09_indeterminate_pivot", lambda: vy.arb_symmetric_inertia(flint.arb_mat(1, 1, [z_ball])))

    # 10. Wide interval crossing zero in 2x2 Schur complement
    run(
        "10_indeterminate_schur",
        lambda: vy.arb_symmetric_inertia(flint.arb_mat(2, 2, [1, 1, 1, flint.arb(1, 1e-5)])),
    )

    # 11. Negative charge index q < 0
    run("11_negative_q", lambda: vy.build_sector_operators(-1, 40, gc))

    # 12. Odd cutoff R
    run("12_odd_R", lambda: vy.build_sector_operators(0, 41, gc))

    # 13. Cutoff R < 40 (below tail threshold)
    run("13_small_R", lambda: vy.build_sector_operators(0, 38, gc))

    # 14. Charge conservation violation injected into apply_hamiltonian_q
    orig_h = vy.apply_hamiltonian_q

    def bad_charge_h(state):
        res = orig_h(state)
        s0 = next(iter(state))
        res[(s0[0] + 1, s0[1], s0[2])] = Fraction(1, 7)
        return res

    def test_bad_charge():
        vy.apply_hamiltonian_q = bad_charge_h
        try:
            vy.build_sector_operators(0, 40, gc)
        finally:
            vy.apply_hamiltonian_q = orig_h

    run("14_charge_violation", test_bad_charge)

    # 15. Quartic bandwidth violation (|Delta N| = 6) injected
    def bad_bw_h(state):
        res = orig_h(state)
        s0 = next(iter(state))
        res[(s0[0], s0[1], s0[2] + 3)] = Fraction(1, 11)
        return res

    def test_bad_bw():
        vy.apply_hamiltonian_q = bad_bw_h
        try:
            vy.build_sector_operators(0, 40, gc)
        finally:
            vy.apply_hamiltonian_q = orig_h

    run("15_bandwidth_violation", test_bad_bw)

    # 16. Non-symmetric Hamiltonian perturbation
    def bad_sym_h(state):
        res = orig_h(state)
        if (0, 0, 0) in state:
            res[(0, 0, 1)] = res.get((0, 0, 1), Fraction(0)) + Fraction(1, 3)
        return res

    def test_bad_sym():
        vy.apply_hamiltonian_q = bad_sym_h
        try:
            vy.build_sector_operators(0, 40, gc)
        finally:
            vy.apply_hamiltonian_q = orig_h

    run("16_nonsymmetric_H", test_bad_sym)

    # 17. Corrupted Gaussian trial energy m=0
    def bad_trial_m0():
        vy.apply_hamiltonian_q = lambda st: {next(iter(st)): Fraction(2)}
        try:
            vy.verify_gaussian_trials(gc)
        finally:
            vy.apply_hamiltonian_q = orig_h

    run("17_bad_trial_m0", bad_trial_m0)

    # 18. Corrupted Gaussian trial energy m=2
    def bad_trial_m2():
        def h_m2_bad(st):
            if (1, 0, 0) in st:
                return {(1, 0, 0): Fraction(4)}
            return orig_h(st)

        vy.apply_hamiltonian_q = h_m2_bad
        try:
            vy.verify_gaussian_trials(gc)
        finally:
            vy.apply_hamiltonian_q = orig_h

    run("18_bad_trial_m2", bad_trial_m2)

    # Build a small sector (q=0, R=40) to test inertia threshold rejections cheaply
    _, _, h40, _, l40 = vy.build_sector_operators(0, 40, gc)

    # 19. False lower bound on E0 (shift above E0 => n_-(L - s I) >= 1 != 0)
    def test_false_e0_lo():
        c, _, _ = vy.inertia_at_shift(l40, Fraction(22, 10))
        vy.require(c == 0, "False E0 lower bound rejected")

    run("19_false_E0_lower", test_false_e0_lo)

    # 20. False upper bound on E0 (shift below E0 => n_-(H - s I) == 0 < 1)
    def test_false_e0_hi():
        c, _, _ = vy.inertia_at_shift(h40, Fraction(20, 10))
        vy.require(c >= 1, "False E0 upper bound rejected")

    run("20_false_E0_upper", test_false_e0_hi)

    # 21. False upper bound on E3 (shift below E3 => n_-(H - s I) == 1 < 2)
    def test_false_e3_hi():
        c, _, _ = vy.inertia_at_shift(h40, Fraction(35, 10))
        vy.require(c >= 2, "False E3 upper bound rejected")

    run("21_false_E3_upper", test_false_e3_hi)

    # 22. False lower bound on E3 (shift above E3 => n_-(L - s I) >= 2 != 1)
    def test_false_e3_lo():
        c, _, _ = vy.inertia_at_shift(l40, Fraction(38, 10))
        vy.require(c == 1, "False E3 lower bound rejected")

    run("22_false_E3_lower", test_false_e3_lo)

    # 23-30. Lean sync tamper tests on every literal + missing Lean file
    cert_path = ROOT / "certs" / "ymqm_su2_2mat_R64_cert.json"
    if cert_path.exists():
        base_cert = json.loads(cert_path.read_text(encoding="utf-8"))
    else:
        base_cert = {
            "enclosures": {
                "E0": {"lo_scaled_1e10": 21107035522, "hi_scaled_1e10": 21107035525},
                "E1": {"lo_scaled_1e10": 33548528829, "hi_scaled_1e10": 33548528991},
                "E3": {"lo_scaled_1e10": 36067809844, "hi_scaled_1e10": 36067811308},
                "E4_lower_threshold_scaled_1e10": 38000000000,
            }
        }

    run("23_missing_lean_file", lambda: vy.verify_lean_sync(pathlib.Path("/nonexistent_ymqm_dir"), base_cert))

    for idx_t, (key, sub) in enumerate(
        [
            ("E0", "lo_scaled_1e10"),
            ("E0", "hi_scaled_1e10"),
            ("E1", "lo_scaled_1e10"),
            ("E1", "hi_scaled_1e10"),
            ("E3", "lo_scaled_1e10"),
            ("E3", "hi_scaled_1e10"),
        ],
        start=24,
    ):
        def make_tamper(k=key, s=sub):
            c_bad = copy.deepcopy(base_cert)
            c_bad["enclosures"][k][s] += 1
            vy.verify_lean_sync(ROOT, c_bad)

        run(f"{idx_t:02d}_lean_sync_tamper_{key}_{sub}", make_tamper)

    def tamper_e4():
        c_bad = copy.deepcopy(base_cert)
        c_bad["enclosures"]["E4_lower_threshold_scaled_1e10"] += 1
        vy.verify_lean_sync(ROOT, c_bad)

    run("30_lean_sync_tamper_E4", tamper_e4)

    # 31. Missing Lean literal definition
    def missing_lean_def():
        with tempfile.TemporaryDirectory() as td:
            p = pathlib.Path(td)
            lf = p / "lean" / "YmqmMassGap" / "BazleyAlgebra.lean"
            lf.parent.mkdir(parents=True)
            lf.write_text("def E0_lo : Int := 21107035522\n", encoding="utf-8")
            vy.verify_lean_sync(p, base_cert)

    run("31_missing_lean_literal", missing_lean_def)

    # 32. Arb precision guard
    def low_dps():
        old = vy.ARB_DPS
        vy.ARB_DPS = 20
        try:
            vy.run_certification(ROOT, write_cert=False)
        finally:
            vy.ARB_DPS = old
            flint.ctx.dps = 100

    run("32_low_arb_dps", low_dps)

    # 33. Unsound zero-containing off-diagonal Arb ball ([[1, arb(0,2)], [arb(0,2), 1]])
    def zero_ball_offdiag():
        x = flint.arb(0, 2)
        m_bad = flint.arb_mat([[flint.arb(1), x], [x, flint.arb(1)]])
        vy.arb_symmetric_inertia(m_bad)

    run("33_zero_ball_offdiag_inertia", zero_ball_offdiag)

    # 34. Lean sync trailing arithmetic expression tamper (def E4_lo : Int := 38000000000 + 1)
    def lean_trailing_expr_tamper():
        with tempfile.TemporaryDirectory() as td:
            p = pathlib.Path(td)
            lf = p / "lean" / "YmqmMassGap" / "BazleyAlgebra.lean"
            lf.parent.mkdir(parents=True)
            orig_txt = (ROOT / "lean" / "YmqmMassGap" / "BazleyAlgebra.lean").read_text(encoding="utf-8")
            bad_txt = orig_txt.replace("def E4_lo : Int := 38000000000", "def E4_lo : Int := 38000000000 + 1")
            lf.write_text(bad_txt, encoding="utf-8")
            vy.verify_lean_sync(p, base_cert)

    run("34_lean_trailing_expr_tamper", lean_trailing_expr_tamper)

    # 35. Production stored-certificate metadata tamper (calls validate_stored_certificate directly)
    def stored_cert_metadata_tamper():
        c_bad = copy.deepcopy(base_cert)
        c_bad["tail_level"] = 9
        c_bad["total_certified_eigenvalues_below_19_5"] = 5
        vy.validate_stored_certificate(c_bad, base_cert)

    run("35_stored_cert_metadata_tamper", stored_cert_metadata_tamper)

    # 36. Lean sync multiline arithmetic continuation tamper (def E4_lo : Int := 38000000000\n  + 1)
    def lean_multiline_continuation_tamper():
        with tempfile.TemporaryDirectory() as td:
            p = pathlib.Path(td)
            lf = p / "lean" / "YmqmMassGap" / "BazleyAlgebra.lean"
            lf.parent.mkdir(parents=True)
            orig_txt = (ROOT / "lean" / "YmqmMassGap" / "BazleyAlgebra.lean").read_text(encoding="utf-8")
            bad_txt = orig_txt.replace("def E4_lo : Int := 38000000000", "def E4_lo : Int := 38000000000\n  + 1")
            lf.write_text(bad_txt, encoding="utf-8")
            vy.verify_lean_sync(p, base_cert)

    run("36_lean_multiline_continuation_tamper", lean_multiline_continuation_tamper)

    # 37. Figure outward-rounding containment check rejects inward-truncated upper bound
    def figure_inward_truncation_tamper():
        orig_fmt = vy.format_outward_interval

        def bad_trunc(lo_s: int, hi_s: int, scale_exp: int = 10, digits: int = 8) -> tuple[str, str]:
            step = 10 ** (scale_exp - digits)
            lo_d = lo_s // step
            hi_d = hi_s // step  # deliberately inward-truncated!
            pow10 = 10 ** digits
            return f"{lo_d // pow10}.{lo_d % pow10:0{digits}d}", f"{hi_d // pow10}.{hi_d % pow10:0{digits}d}"

        vy.format_outward_interval = bad_trunc
        try:
            vy.verify_figure_outward_enclosures(base_cert)
        finally:
            vy.format_outward_interval = orig_fmt

    run("37_figure_inward_truncation_tamper", figure_inward_truncation_tamper)

    print(f"[PASS] All {passed}/37 negative-control corruption attacks rejected with VerificationError.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
