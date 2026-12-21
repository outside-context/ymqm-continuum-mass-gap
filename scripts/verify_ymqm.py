#!/usr/bin/env python3
"""Fail-closed 100-digit Arb verifier for untruncated SU(2) two-matrix YMQM.

Certifies exact continuum eigenvalue counts, SO(2) symmetry ordering,
two-sided enclosures for E_0, E_1 = E_2, E_3, and Delta_phys = E_1 - E_0,
and the strict lower bound E_4 > 19/5 on H_phys = L^2(R^3 x R^3)^{SO(3)}, using:
  1. Exact rational sp(4, R) action on the dense SO(3)-singlet oscillator subspace.
  2. Rigorous 100-digit Arb interval K-shell Cholesky orthonormalization.
  3. Bazley/Schur lower Hamiltonian L_R <= H (for lower bounds N_H(s) <= n_-(L_R - s I))
     and Rayleigh-Ritz restriction H_orth (for upper bounds N_H(s) >= n_-(H_orth - s I)
     on the core sectors m = 0, 2).
  4. Sound 100-digit Arb LDL^T inertia with symmetric diagonal pivoting
     (unconditional interval updates; zero floating-point eigensolvers).
  5. Strict full-line synchronization with lean/YmqmMassGap/BazleyAlgebra.lean
     and full structured equality against certs/ymqm_su2_2mat_R64_cert.json.
"""

from __future__ import annotations

import argparse
import json
import math
import pathlib
import re
import sys
from fractions import Fraction
from typing import Any

import flint

ARB_DPS = 100
TAIL_CUTOFF_N = 40
TAIL_LEVEL = 4
R_CORE = 64
R_EXCLUSION = 60
THRESHOLD_E4 = Fraction(19, 5)
LEAN_SCALE = 10**10

EXPECTED_ENCLOSURES: dict[str, tuple[int, int]] = {
    "E0": (21107035522, 21107035525),
    "E1": (33548528829, 33548528991),
    "E3": (36067809844, 36067811308),
}


class VerificationError(RuntimeError):
    """Raised on any violated mathematical or certificate invariant."""


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise VerificationError(msg)


def _apply_op_q(vec: dict[tuple[int, int, int], Fraction], op: str) -> dict[tuple[int, int, int], Fraction]:
    out: dict[tuple[int, int, int], Fraction] = {}

    def add(k: tuple[int, int, int], v: Fraction) -> None:
        if v:
            out[k] = out.get(k, Fraction(0)) + v

    for (a, b, c), val in vec.items():
        if op == "Ad":
            add((a + 1, b, c), val)
        elif op == "Bd":
            add((a, b + 1, c), val)
        elif op == "Cd":
            add((a, b, c + 1), val)
        elif op == "N3":
            add((a, b, c), val * (2 * (a + b + c) + 3))
        elif op == "Qp":
            if b > 0:
                add((a, b - 1, c + 1), val * (2 * b))
            if c > 0:
                add((a + 1, b, c - 1), val * c)
        elif op == "Qm":
            if a > 0:
                add((a - 1, b, c + 1), val * (2 * a))
            if c > 0:
                add((a, b + 1, c - 1), val * c)
        elif op == "A":
            if a > 0:
                add((a - 1, b, c), val * (2 * a * (2 * a + 2 * c + 1)))
            if c >= 2:
                add((a, b + 1, c - 2), val * (c * (c - 1)))
        elif op == "B":
            if b > 0:
                add((a, b - 1, c), val * (2 * b * (2 * b + 2 * c + 1)))
            if c >= 2:
                add((a + 1, b, c - 2), val * (c * (c - 1)))
        elif op == "C":
            if a > 0 and b > 0:
                add((a - 1, b - 1, c + 1), val * (4 * a * b))
            if c > 0:
                add((a, b, c - 1), val * (c * (2 * a + 2 * b + c + 2)))
        else:
            raise VerificationError(f"Unknown sp(4, R) generator: {op}")
    return out


def _lincomb_q(
    pairs: list[tuple[Fraction, dict[tuple[int, int, int], Fraction]]]
) -> dict[tuple[int, int, int], Fraction]:
    out: dict[tuple[int, int, int], Fraction] = {}
    for w, d in pairs:
        for k, v in d.items():
            out[k] = out.get(k, Fraction(0)) + w * v
    return {k: v for k, v in out.items() if v}


def apply_hamiltonian_q(
    state: dict[tuple[int, int, int], Fraction]
) -> dict[tuple[int, int, int], Fraction]:
    hkin = _lincomb_q([
        (Fraction(1, 2), _apply_op_q(state, "N3")),
        (Fraction(-1, 2), _apply_op_q(state, "C")),
        (Fraction(-1, 2), _apply_op_q(state, "Cd")),
    ])

    def apply_xx(v: dict[tuple[int, int, int], Fraction]) -> dict[tuple[int, int, int], Fraction]:
        return _lincomb_q([
            (Fraction(1), _apply_op_q(v, "N3")),
            (Fraction(1), _apply_op_q(v, "Cd")),
            (Fraction(1), _apply_op_q(v, "C")),
        ])

    def apply_xdxd(v: dict[tuple[int, int, int], Fraction]) -> dict[tuple[int, int, int], Fraction]:
        return _lincomb_q([
            (Fraction(1), _apply_op_q(v, "Ad")),
            (Fraction(1), _apply_op_q(v, "B")),
            (Fraction(2), _apply_op_q(v, "Qp")),
        ])

    def apply_xmxm(v: dict[tuple[int, int, int], Fraction]) -> dict[tuple[int, int, int], Fraction]:
        return _lincomb_q([
            (Fraction(1), _apply_op_q(v, "A")),
            (Fraction(1), _apply_op_q(v, "Bd")),
            (Fraction(2), _apply_op_q(v, "Qm")),
        ])

    v_st = _lincomb_q([
        (Fraction(1, 8), apply_xx(apply_xx(state))),
        (Fraction(-1, 8), apply_xdxd(apply_xmxm(state))),
    ])
    return _lincomb_q([(Fraction(1), hkin), (Fraction(1), v_st)])


class GramCache:
    def __init__(self) -> None:
        self.memo: dict[tuple[tuple[int, int, int], tuple[int, int, int]], int] = {}

    def inner_prod(self, s1: tuple[int, int, int], s2: tuple[int, int, int]) -> int:
        if s1[0] + s1[1] + s1[2] != s2[0] + s2[1] + s2[2]:
            return 0
        if (s1[0] - s1[1]) != (s2[0] - s2[1]):
            return 0
        if s1 == (0, 0, 0) and s2 == (0, 0, 0):
            return 1
        key = (s1, s2) if s1 <= s2 else (s2, s1)
        cached = self.memo.get(key)
        if cached is not None:
            return cached
        a, b, c = s1
        if c > 0:
            res = sum(
                int(v) * self.inner_prod((a, b, c - 1), k)
                for k, v in _apply_op_q({s2: Fraction(1)}, "C").items()
            )
        elif b > 0:
            res = sum(
                int(v) * self.inner_prod((a, b - 1, c), k)
                for k, v in _apply_op_q({s2: Fraction(1)}, "B").items()
            )
        else:
            res = sum(
                int(v) * self.inner_prod((a - 1, b, c), k)
                for k, v in _apply_op_q({s2: Fraction(1)}, "A").items()
            )
        self.memo[key] = res
        return res


def arb_from_fraction(x: Fraction) -> flint.arb:
    return flint.arb(x.numerator) / flint.arb(x.denominator)


def arb_cholesky(sk: flint.arb_mat) -> flint.arb_mat:
    m = sk.nrows()
    require(m >= 1 and sk.ncols() == m, "Gram shell block must be nonempty square")
    l_mat = [[flint.arb(0) for _ in range(m)] for _ in range(m)]
    for i in range(m):
        for j in range(i + 1):
            acc = sk[i, j]
            for k in range(j):
                acc -= l_mat[i][k] * l_mat[j][k]
            if i == j:
                require(bool(acc > 0), f"Non-positive-definite Gram shell pivot at {i}: {acc}")
                l_mat[i][j] = acc.sqrt()
            else:
                l_mat[i][j] = acc / l_mat[j][j]
    return flint.arb_mat(m, m, [l_mat[i][j] for i in range(m) for j in range(m)])


def arb_symmetric_inertia(mat: flint.arb_mat) -> tuple[int, int, flint.arb]:
    """Rigorous 100-digit Arb inertia via LDL^T with symmetric diagonal pivoting.

    Fails closed if any pivot interval contains zero. Returns (n_neg, n_pos, min_abs_piv).
    """
    n = mat.nrows()
    require(n >= 1 and mat.ncols() == n, "Inertia matrix must be nonempty square")
    a = [[mat[i, j] for j in range(n)] for i in range(n)]
    n_neg = 0
    n_pos = 0
    min_abs_piv: flint.arb | None = None

    for k in range(n):
        # Symmetric diagonal pivoting: pick p >= k with strictly larger Arb interval magnitude |a[p][p]|.
        best_p = k
        best_score = abs(a[k][k])
        for p in range(k + 1, n):
            cand = abs(a[p][p])
            if bool(cand > best_score):
                best_p = p
                best_score = cand
        if best_p != k:
            # Swap rows/cols k and best_p in upper-triangular representation.
            # Copy full symmetric row/col swap on remaining active block [k..n-1].
            for j in range(k, n):
                if j == k or j == best_p:
                    continue
                vk = a[k][j] if k < j else a[j][k]
                vp = a[best_p][j] if best_p < j else a[j][best_p]
                if k < j:
                    a[k][j] = vp
                else:
                    a[j][k] = vp
                if best_p < j:
                    a[best_p][j] = vk
                else:
                    a[j][best_p] = vk
            a[k][k], a[best_p][best_p] = a[best_p][best_p], a[k][k]

        d = a[k][k]
        if bool(d > 0):
            n_pos += 1
        elif bool(d < 0):
            n_neg += 1
        else:
            raise VerificationError(f"Zero or indeterminate Arb LDL^T pivot at k={k}: {d}")

        ad = abs(d)
        if min_abs_piv is None or bool(ad < min_abs_piv):
            min_abs_piv = ad

        inv_d = flint.arb(1) / d
        ak = a[k]
        for i in range(k + 1, n):
            lik = ak[i] * inv_d
            if not lik.is_zero():
                ai = a[i]
                for j in range(i, n):
                    ai[j] -= lik * ak[j]

    require(min_abs_piv is not None and bool(min_abs_piv > 0), "Invalid min_abs_piv")
    require(n_neg + n_pos == n, "Inertia count mismatch")
    return n_neg, n_pos, min_abs_piv


def build_sector_operators(
    q: int, r_cut: int, gram_cache: GramCache
) -> tuple[int, int, flint.arb_mat, flint.arb_mat, flint.arb_mat]:
    require(q >= 0, "Charge index q must be nonnegative")
    require(r_cut >= TAIL_CUTOFF_N and r_cut % 2 == 0, "Cutoff R must be even and >= 40")
    k_r = r_cut // 2
    basis = [
        (b + q, b, k - 2 * b - q)
        for k in range(q, k_r + 3)
        for b in range(0, (k - q) // 2 + 1)
    ]
    n = len(basis)
    require(n >= 1, f"Empty sector basis for q={q}, R={r_cut}")
    idx = {s: i for i, s in enumerate(basis)}
    idx_r = [i for i, s in enumerate(basis) if 2 * (s[0] + s[1] + s[2]) <= r_cut]
    n_r = len(idx_r)
    require(n_r >= 1, f"Empty inner basis for q={q}, R={r_cut}")

    # K-shell Cholesky orthonormalization in 100-digit Arb
    t_mat = flint.arb_mat(n, n)
    for k in range(q, k_r + 3):
        ids = [i for i, s in enumerate(basis) if s[0] + s[1] + s[2] == k]
        if not ids:
            continue
        m = len(ids)
        sk = flint.arb_mat(
            m,
            m,
            [flint.arb(gram_cache.inner_prod(basis[ids[i]], basis[ids[j]])) for i in range(m) for j in range(m)],
        )
        lk = arb_cholesky(sk)
        tk = lk.inv()
        for i in range(m):
            for j in range(m):
                t_mat[ids[i], ids[j]] = tk[i, j]

    # Exact rational H_raw = S @ C_H with exact symmetry check
    s_nz = [
        [
            (j, gram_cache.inner_prod(s1, s2))
            for j, s2 in enumerate(basis)
            if s1[0] + s1[1] + s1[2] == s2[0] + s2[1] + s2[2] and gram_cache.inner_prod(s1, s2) != 0
        ]
        for s1 in basis
    ]
    c_h: dict[tuple[int, int], Fraction] = {}
    for j, s in enumerate(basis):
        for target, coeff in apply_hamiltonian_q({s: Fraction(1)}).items():
            # Verify charge conservation and bandwidth <= 4 on every generated term
            require(target[0] - target[1] == q, "SO(2) charge conservation violated")
            deg_diff = abs(2 * (target[0] + target[1] + target[2]) - 2 * (s[0] + s[1] + s[2]))
            require(deg_diff <= 4, f"Quartic bandwidth exceeded: {deg_diff}")
            ti = idx.get(target)
            if ti is not None:
                c_h[(ti, j)] = coeff

    h_raw_q: list[list[Fraction]] = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            acc = Fraction(0)
            for k_idx, sik in s_nz[i]:
                cij = c_h.get((k_idx, j))
                if cij is not None:
                    acc += sik * cij
            h_raw_q[i][j] = acc

    # Exact rational Hermiticity / real-symmetry verification
    for i in range(n):
        for j in range(i + 1, n):
            require(h_raw_q[i][j] == h_raw_q[j][i], f"Non-symmetric H_raw at ({i},{j})")

    h_raw = flint.arb_mat(n, n)
    for i in range(n):
        for j in range(n):
            if h_raw_q[i][j]:
                h_raw[i, j] = arb_from_fraction(h_raw_q[i][j])

    h_orth = t_mat * h_raw * t_mat.transpose()
    for i in range(n):
        for j in range(i + 1, n):
            avg = (h_orth[i, j] + h_orth[j, i]) / 2
            h_orth[i, j] = avg
            h_orth[j, i] = avg

    d_diag = [
        flint.arb(TAIL_LEVEL) if 2 * (basis[i][0] + basis[i][1] + basis[i][2]) > TAIL_CUTOFF_N else flint.arb(0)
        for i in range(n)
    ]
    a_orth = flint.arb_mat(n, n)
    for i in range(n):
        for j in range(n):
            a_orth[i, j] = h_orth[i, j] - (d_diag[i] if i == j else 0)

    g_mat = flint.arb_mat(n_r, n_r, [a_orth[idx_r[i], idx_r[j]] for i in range(n_r) for j in range(n_r)])
    w_mat = flint.arb_mat(n, n_r, [a_orth[i, idx_r[j]] for i in range(n) for j in range(n_r)])
    l_r = w_mat * g_mat.solve(w_mat.transpose())
    for i in range(n):
        l_r[i, i] += d_diag[i]
    for i in range(n):
        for j in range(i + 1, n):
            avg = (l_r[i, j] + l_r[j, i]) / 2
            l_r[i, j] = avg
            l_r[j, i] = avg

    return n, n_r, h_orth, g_mat, l_r


def inertia_at_shift(mat: flint.arb_mat, shift: Fraction) -> tuple[int, int, str]:
    n = mat.nrows()
    s_arb = arb_from_fraction(shift)
    shifted = flint.arb_mat(n, n, [mat[i, j] - (s_arb if i == j else 0) for i in range(n) for j in range(n)])
    nn, np_, mpiv = arb_symmetric_inertia(shifted)
    return nn, np_, mpiv.str(12)


def verify_gaussian_trials(gram_cache: GramCache) -> dict[str, str]:
    # psi_0 = |0,0,0>: <H>/<1> = 9/4
    h0 = apply_hamiltonian_q({(0, 0, 0): Fraction(1)})
    num0 = sum(v * gram_cache.inner_prod((0, 0, 0), k) for k, v in h0.items())
    den0 = gram_cache.inner_prod((0, 0, 0), (0, 0, 0))
    rq0 = num0 / den0
    require(rq0 == Fraction(9, 4), f"Expected <psi_0|H|psi_0>=9/4, got {rq0}")

    # psi_+ = |1,0,0>: <H>/<1> = 15/4
    h1 = apply_hamiltonian_q({(1, 0, 0): Fraction(1)})
    num1 = sum(v * gram_cache.inner_prod((1, 0, 0), k) for k, v in h1.items())
    den1 = gram_cache.inner_prod((1, 0, 0), (1, 0, 0))
    rq1 = num1 / den1
    require(rq1 == Fraction(15, 4), f"Expected <psi_+|H|psi_+>=15/4, got {rq1}")
    return {"psi_0_m0": str(rq0), "psi_plus_m2": str(rq1)}


_TOP_LEVEL_PREFIXES = (
    "def ",
    "theorem ",
    "lemma ",
    "example ",
    "structure ",
    "inductive ",
    "namespace ",
    "end",
    "/--",
    "/-",
    "--",
)


def verify_lean_sync(root: pathlib.Path, cert: dict[str, Any]) -> None:
    lean_file = root / "lean" / "YmqmMassGap" / "BazleyAlgebra.lean"
    require(lean_file.exists(), f"Missing Lean file: {lean_file}")
    lines = lean_file.read_text(encoding="utf-8").splitlines()
    expected_defs = {
        "E0_lo": cert["enclosures"]["E0"]["lo_scaled_1e10"],
        "E0_hi": cert["enclosures"]["E0"]["hi_scaled_1e10"],
        "E1_lo": cert["enclosures"]["E1"]["lo_scaled_1e10"],
        "E1_hi": cert["enclosures"]["E1"]["hi_scaled_1e10"],
        "E3_lo": cert["enclosures"]["E3"]["lo_scaled_1e10"],
        "E3_hi": cert["enclosures"]["E3"]["hi_scaled_1e10"],
        "E4_lo": cert["enclosures"]["E4_lower_threshold_scaled_1e10"],
    }
    for name, val in expected_defs.items():
        pat = re.compile(rf"^def\s+{name}\s*:\s*Int\s*:=\s*(.*)$")
        hits = [(idx, m.group(1)) for idx, line in enumerate(lines) if (m := pat.match(line))]
        require(len(hits) == 1, f"Expected unique exact-integer Lean def {name}, found {len(hits)}")
        idx, rhs = hits[0]
        body_parts = [rhs.strip()]
        # Collect any continuation lines until the next top-level declaration or comment.
        j = idx + 1
        while j < len(lines):
            nxt = lines[j].strip()
            if not nxt:
                j += 1
                continue
            if nxt.startswith(_TOP_LEVEL_PREFIXES):
                break
            body_parts.append(nxt)
            j += 1
        full_body = " ".join(p for p in body_parts if p)
        require(
            re.fullmatch(r"\d+", full_body) is not None,
            f"Lean def {name} body is not a pure decimal integer literal: {full_body!r}",
        )
        lean_val = int(full_body)
        require(lean_val == val, f"Lean sync mismatch for {name}: lean={lean_val} vs cert={val}")


def _strip_diagnostic_pivots(obj: Any) -> Any:
    """Strip version-dependent Arb diagnostic pivot ball strings while preserving all
    mathematical enclosures, inertia counts, dimensions, and metadata."""
    if isinstance(obj, dict):
        return {
            k: _strip_diagnostic_pivots(v)
            for k, v in obj.items()
            if not (k.endswith("_min_piv") or k.endswith("_min_piv_ball"))
        }
    if isinstance(obj, list):
        return [_strip_diagnostic_pivots(x) for x in obj]
    return obj


def format_outward_interval(
    lo_scaled: int, hi_scaled: int, scale_exp: int = 10, digits: int = 8
) -> tuple[str, str]:
    """Format [lo_scaled / 10^scale_exp, hi_scaled / 10^scale_exp] to `digits` decimals
    using exact outward integer rounding (floor for lower, ceil for upper) and assert containment."""
    require(0 <= digits <= scale_exp, f"digits={digits} must be in [0, {scale_exp}]")
    step = 10 ** (scale_exp - digits)
    lo_d = lo_scaled // step
    hi_d = (hi_scaled + step - 1) // step
    require(
        lo_d * step <= lo_scaled and hi_d * step >= hi_scaled,
        "Outward rounding failed containment check",
    )
    pow10 = 10 ** digits
    return f"{lo_d // pow10}.{lo_d % pow10:0{digits}d}", f"{hi_d // pow10}.{hi_d % pow10:0{digits}d}"


def verify_figure_outward_enclosures(cert: dict[str, Any]) -> None:
    """Verify that the outward-rounded display intervals used in Figure 1 strictly
    contain the underlying certified 10^-10 scaled integer enclosures."""
    enc = cert["enclosures"]
    display_specs = [("E0", 10), ("E1", 8), ("E3", 8), ("Delta_phys", 8)]
    for key, digits in display_specs:
        lo_int = enc[key]["lo_scaled_1e10"]
        hi_int = enc[key]["hi_scaled_1e10"]
        lo_s, hi_s = format_outward_interval(lo_int, hi_int, scale_exp=10, digits=digits)
        step = 10 ** (10 - digits)
        lo_disp_1e10 = int(lo_s.replace(".", "")) * step
        hi_disp_1e10 = int(hi_s.replace(".", "")) * step
        require(
            lo_disp_1e10 <= lo_int and hi_disp_1e10 >= hi_int,
            f"Figure outward-rounding containment failed for {key}: [{lo_s}, {hi_s}] vs [{lo_int}, {hi_int}]",
        )


def validate_stored_certificate(stored: dict[str, Any], recomputed: dict[str, Any]) -> None:
    """Fail-closed production validator comparing a stored JSON certificate against
    a freshly recomputed certificate (all mathematical fields & metadata must match exactly)."""
    require(
        _strip_diagnostic_pivots(stored) == _strip_diagnostic_pivots(recomputed),
        "Stored certificate mathematical/metadata equality mismatch",
    )


def run_certification(root: pathlib.Path, write_cert: bool = False) -> dict[str, Any]:
    flint.ctx.dps = ARB_DPS
    require(flint.ctx.dps >= 100, "Arb precision must be >= 100 digits")

    gram_cache = GramCache()
    trials = verify_gaussian_trials(gram_cache)

    e0_lo_int, e0_hi_int = EXPECTED_ENCLOSURES["E0"]
    e1_lo_int, e1_hi_int = EXPECTED_ENCLOSURES["E1"]
    e3_lo_int, e3_hi_int = EXPECTED_ENCLOSURES["E3"]

    e0_lo = Fraction(e0_lo_int, LEAN_SCALE)
    e0_hi = Fraction(e0_hi_int, LEAN_SCALE)
    e1_lo = Fraction(e1_lo_int, LEAN_SCALE)
    e1_hi = Fraction(e1_hi_int, LEAN_SCALE)
    e3_lo = Fraction(e3_lo_int, LEAN_SCALE)
    e3_hi = Fraction(e3_hi_int, LEAN_SCALE)

    # Sector m = 0 at R = 64
    n0, nr0, h0, g0, l0 = build_sector_operators(0, R_CORE, gram_cache)
    gn0, gp0, gmin0 = arb_symmetric_inertia(g0)
    require(gn0 == 0 and gp0 == nr0, f"m=0 G not PD: ({gn0}, {gp0})")

    c_e0_lo, _, p_e0_lo = inertia_at_shift(l0, e0_lo)
    c_e0_hi, _, p_e0_hi = inertia_at_shift(h0, e0_hi)
    c_e3_lo, _, p_e3_lo = inertia_at_shift(l0, e3_lo)
    c_e3_hi, _, p_e3_hi = inertia_at_shift(h0, e3_hi)
    c_m0_19_5, _, p_m0_19_5 = inertia_at_shift(l0, THRESHOLD_E4)

    require(c_e0_lo == 0, f"m=0 lower count at E0_lo must be 0, got {c_e0_lo}")
    require(c_e0_hi >= 1, f"m=0 Ritz count at E0_hi must be >= 1, got {c_e0_hi}")
    require(c_e3_lo == 1, f"m=0 lower count at E3_lo must be 1, got {c_e3_lo}")
    require(c_e3_hi >= 2, f"m=0 Ritz count at E3_hi must be >= 2, got {c_e3_hi}")
    require(c_m0_19_5 == 2, f"m=0 lower count at 19/5 must be 2, got {c_m0_19_5}")

    # Sector m = +2 (and by m <-> -m unitary equivalence, m = -2) at R = 64
    n2, nr2, h2, g2, l2 = build_sector_operators(1, R_CORE, gram_cache)
    gn2, gp2, gmin2 = arb_symmetric_inertia(g2)
    require(gn2 == 0 and gp2 == nr2, f"m=2 G not PD: ({gn2}, {gp2})")

    c_e1_lo, _, p_e1_lo = inertia_at_shift(l2, e1_lo)
    c_e1_hi, _, p_e1_hi = inertia_at_shift(h2, e1_hi)
    c_m2_19_5, _, p_m2_19_5 = inertia_at_shift(l2, THRESHOLD_E4)

    require(c_e1_lo == 0, f"m=2 lower count at E1_lo must be 0, got {c_e1_lo}")
    require(c_e1_hi >= 1, f"m=2 Ritz count at E1_hi must be >= 1, got {c_e1_hi}")
    require(c_m2_19_5 == 1, f"m=2 lower count at 19/5 must be 1, got {c_m2_19_5}")

    # All 19 remaining sectors m = 4, 6, ..., 40 at R = 60
    excluded_sectors: list[dict[str, Any]] = []
    for q in range(2, 21):
        nq, nrq, _, gq, lq = build_sector_operators(q, R_EXCLUSION, gram_cache)
        gnq, gpq, gminq = arb_symmetric_inertia(gq)
        require(gnq == 0 and gpq == nrq, f"m={2*q} G not PD: ({gnq}, {gpq})")
        cq, _, pq = inertia_at_shift(lq, THRESHOLD_E4)
        require(cq == 0, f"m={2*q} must have 0 eigenvalues below 19/5, got {cq}")
        excluded_sectors.append({
            "m": 2 * q,
            "R": R_EXCLUSION,
            "dim_full": nq,
            "dim_R": nrq,
            "G_min_piv": gminq.str(12),
            "N_H_below_19_5_ub": cq,
            "L_19_5_min_piv": pq,
        })

    require(len(excluded_sectors) == 19, "Must certify all 19 sectors m=4..40")

    gap_lo_int = e1_lo_int - e0_hi_int
    gap_hi_int = e1_hi_int - e0_lo_int
    require(gap_lo_int == 12441493304 and gap_hi_int == 12441493469, "Mass-gap arithmetic mismatch")

    cert: dict[str, Any] = {
        "schema": "ymqm-continuum-mass-gap/v1",
        "arb_dps": ARB_DPS,
        "tail_cutoff_N": TAIL_CUTOFF_N,
        "tail_level": TAIL_LEVEL,
        "R_core": R_CORE,
        "R_exclusion": R_EXCLUSION,
        "gaussian_trials": trials,
        "enclosures": {
            "E0": {
                "sector_m": 0,
                "multiplicity": 1,
                "lo_scaled_1e10": e0_lo_int,
                "hi_scaled_1e10": e0_hi_int,
                "lo_str": f"{e0_lo_int / LEAN_SCALE:.10f}",
                "hi_str": f"{e0_hi_int / LEAN_SCALE:.10f}",
                "L_count_at_lo": c_e0_lo,
                "H_count_at_hi": c_e0_hi,
                "L_min_piv_ball": p_e0_lo,
                "H_min_piv_ball": p_e0_hi,
            },
            "E1": {
                "sector_m": "pm2",
                "multiplicity": 2,
                "lo_scaled_1e10": e1_lo_int,
                "hi_scaled_1e10": e1_hi_int,
                "lo_str": f"{e1_lo_int / LEAN_SCALE:.10f}",
                "hi_str": f"{e1_hi_int / LEAN_SCALE:.10f}",
                "L_count_at_lo": c_e1_lo,
                "H_count_at_hi": c_e1_hi,
                "L_min_piv_ball": p_e1_lo,
                "H_min_piv_ball": p_e1_hi,
            },
            "E3": {
                "sector_m": 0,
                "multiplicity": 1,
                "lo_scaled_1e10": e3_lo_int,
                "hi_scaled_1e10": e3_hi_int,
                "lo_str": f"{e3_lo_int / LEAN_SCALE:.10f}",
                "hi_str": f"{e3_hi_int / LEAN_SCALE:.10f}",
                "L_count_at_lo": c_e3_lo,
                "H_count_at_hi": c_e3_hi,
                "L_min_piv_ball": p_e3_lo,
                "H_min_piv_ball": p_e3_hi,
            },
            "Delta_phys": {
                "lo_scaled_1e10": gap_lo_int,
                "hi_scaled_1e10": gap_hi_int,
                "lo_str": f"{gap_lo_int / LEAN_SCALE:.10f}",
                "hi_str": f"{gap_hi_int / LEAN_SCALE:.10f}",
            },
            "E4_lower_threshold_scaled_1e10": int(THRESHOLD_E4 * LEAN_SCALE),
            "E4_lower_threshold_frac": f"{THRESHOLD_E4.numerator}/{THRESHOLD_E4.denominator}",
        },
        "core_sectors": {
            "m0": {
                "R": R_CORE,
                "dim_full": n0,
                "dim_R": nr0,
                "G_min_piv": gmin0.str(12),
                "N_H_below_19_5_ub": c_m0_19_5,
                "L_19_5_min_piv": p_m0_19_5,
            },
            "m2": {
                "R": R_CORE,
                "dim_full": n2,
                "dim_R": nr2,
                "G_min_piv": gmin2.str(12),
                "N_H_below_19_5_ub": c_m2_19_5,
                "L_19_5_min_piv": p_m2_19_5,
            },
        },
        "excluded_sectors_m4_to_m40": excluded_sectors,
        "analytic_excluded_sectors": "|m| >= 42 (N >= 42 => H >= sqrt(22) - 1/2 > 4)",
        "total_certified_eigenvalues_below_19_5": 4,
    }

    verify_lean_sync(root, cert)
    verify_figure_outward_enclosures(cert)

    cert_path = root / "certs" / "ymqm_su2_2mat_R64_cert.json"
    if write_cert:
        cert_path.parent.mkdir(parents=True, exist_ok=True)
        cert_path.write_text(json.dumps(cert, indent=2) + "\n", encoding="utf-8")
    else:
        require(cert_path.exists(), f"Missing certificate file: {cert_path}")
        stored = json.loads(cert_path.read_text(encoding="utf-8"))
        validate_stored_certificate(stored, cert)
    return cert


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify continuum SU(2) YMQM spectral gap certificate.")
    parser.add_argument("--generate", action="store_true", help="Write certs/ymqm_su2_2mat_R64_cert.json")
    args = parser.parse_args()
    root = pathlib.Path(__file__).resolve().parent.parent
    cert = run_certification(root, write_cert=args.generate)
    enc = cert["enclosures"]
    print(
        f"[PASS] 100-digit Arb SU(2) YMQM Continuum Certificate (all 21 sectors |m|<=40 + |m|>40 analytic):\n"
        f"  E_0       in [{enc['E0']['lo_str']}, {enc['E0']['hi_str']}] (m=0, simple)\n"
        f"  E_1 = E_2 in [{enc['E1']['lo_str']}, {enc['E1']['hi_str']}] (m=+-2, doublet)\n"
        f"  E_3       in [{enc['E3']['lo_str']}, {enc['E3']['hi_str']}] (m=0, simple)\n"
        f"  E_4       >  19/5 = 3.8000000000 across ALL SO(2) sectors\n"
        f"  Delta     in [{enc['Delta_phys']['lo_str']}, {enc['Delta_phys']['hi_str']}]\n"
        f"  Lean sync: OK (7 literals matched in lean/YmqmMassGap/BazleyAlgebra.lean)"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
