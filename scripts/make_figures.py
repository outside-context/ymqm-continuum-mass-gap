#!/usr/bin/env python3
"""Generate publication-grade spectrum & confinement-wall figure from cert JSON."""

from __future__ import annotations

import json
import pathlib
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from verify_ymqm import format_outward_interval

ROOT = pathlib.Path(__file__).resolve().parent.parent


def main() -> None:
    cert = json.loads((ROOT / "certs" / "ymqm_su2_2mat_R64_cert.json").read_text(encoding="utf-8"))
    enc = cert["enclosures"]

    e0_lo_disp, e0_hi_disp = format_outward_interval(
        enc["E0"]["lo_scaled_1e10"], enc["E0"]["hi_scaled_1e10"], scale_exp=10, digits=10
    )
    e1_lo_disp, e1_hi_disp = format_outward_interval(
        enc["E1"]["lo_scaled_1e10"], enc["E1"]["hi_scaled_1e10"], scale_exp=10, digits=8
    )
    e3_lo_disp, e3_hi_disp = format_outward_interval(
        enc["E3"]["lo_scaled_1e10"], enc["E3"]["hi_scaled_1e10"], scale_exp=10, digits=8
    )
    gap_lo, gap_hi = format_outward_interval(
        enc["Delta_phys"]["lo_scaled_1e10"], enc["Delta_phys"]["hi_scaled_1e10"], scale_exp=10, digits=8
    )

    e0_mid = 0.5 * (float(enc["E0"]["lo_str"]) + float(enc["E0"]["hi_str"]))
    e1_mid = 0.5 * (float(enc["E1"]["lo_str"]) + float(enc["E1"]["hi_str"]))
    e3_mid = 0.5 * (float(enc["E3"]["lo_str"]) + float(enc["E3"]["hi_str"]))
    e4_thr = float(enc["E4_lower_threshold_scaled_1e10"]) / 1e10

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.5), dpi=220)
    plt.rcParams.update({"font.size": 9.5, "axes.labelsize": 10, "axes.titlesize": 10.5})

    # Panel (a): Certified continuum spectrum & SO(2) sector ordering
    ax1.axhspan(e4_thr, 4.35, color="#e8eef6", alpha=0.80, label=r"Above threshold $E_4 > 19/5$ (not certified empty)")
    ax1.axhline(4.0, color="#3b5998", linestyle="--", linewidth=1.2, label=r"Analytic tail level $4$ ($|m|\geq 42$)")
    ax1.axhline(e4_thr, color="#6c757d", linestyle=":", linewidth=1.2, label=r"Certified lower wall $19/5 = 3.80$")

    levels = [
        (0, e0_mid, rf"$E_0 \in [{e0_lo_disp}, {e0_hi_disp}]\,(m=0)$", "#b22222"),
        (-2, e1_mid, rf"$E_1 = E_2 \in [{e1_lo_disp}, {e1_hi_disp}]\,(m=\pm 2)$", "#1f6f8b"),
        (2, e1_mid, None, "#1f6f8b"),
        (0, e3_mid, rf"$E_3 \in [{e3_lo_disp}, {e3_hi_disp}]\,(m=0)$", "#2e7d32"),
    ]
    for m_val, e_val, lbl, col in levels:
        ax1.hlines(e_val, m_val - 0.65, m_val + 0.65, colors=col, linewidth=2.8, label=lbl)

    # Mark Gaussian analytic upper bounds
    ax1.plot([0], [2.25], marker="v", color="#b22222", markersize=5.5, linestyle="None", label=r"Analytic Gaussian bounds ($9/4, 15/4$)")
    ax1.plot([-2, 2], [3.75, 3.75], marker="v", color="#1f6f8b", markersize=5.5, linestyle="None")

    # Mass gap double arrow
    ax1.annotate(
        "",
        xy=(0.95, e1_mid),
        xytext=(0.95, e0_mid),
        arrowprops=dict(arrowstyle="<->", color="#111111", lw=1.3),
    )
    ax1.text(1.12, 0.5 * (e0_mid + e1_mid), rf"$\Delta_{{\mathrm{{phys}}}} \in [{gap_lo},$" + "\n" + rf"$\quad {gap_hi}]$", fontsize=7.8, va="center")

    # Excluded sectors |m| >= 4 (certified N_H(19/5) = 0)
    for m_ex in [-6, -4, 4, 6]:
        ax1.plot([m_ex], [e4_thr], marker="^", color="#555555", markersize=5)
    ax1.text(4.2, 3.91, r"$|m|\geq 4$: $N_H(19/5)=0$", fontsize=7.8, ha="center", color="#333333")

    ax1.set_xlim(-6.8, 6.8)
    ax1.set_ylim(1.10, 4.25)
    ax1.set_xticks([-6, -4, -2, 0, 2, 4, 6])
    ax1.set_xlabel(r"$SO(2)$ angular-momentum sector $m \in 2\mathbb{Z}$")
    ax1.set_ylabel(r"Untruncated QM energy $E$")
    ax1.set_title(r"(a) Certified Spectrum of $SU(2)$ 2-Matrix YMQM")
    ax1.legend(loc="lower left", fontsize=6.4, framealpha=0.94)
    ax1.grid(True, linestyle=":", alpha=0.4)

    # Panel (b): Analytic confinement lower bound vs step-function tail operator D = 4(I - P_40)
    n_vals = np.arange(0, 62, 2)
    conf_bound = 0.5 * np.sqrt(2.0 * n_vals + 4.0) - 0.5
    ax2.plot(n_vals, conf_bound, color="#1f4e79", linewidth=2.2, label=r"Analytic bound $\frac{1}{2}\sqrt{2N+4}-\frac{1}{2}$")
    # Draw D = 4(I - P_40) honestly as a step function: 0 for N <= 40, 4 for N >= 42
    ax2.plot([0, 40], [0.0, 0.0], color="#b22222", linestyle="--", linewidth=1.5, label=r"Tail operator $D = 4(I - P_{40})$ (step at $N>40$)")
    ax2.plot([40, 40], [0.0, 4.0], color="#b22222", linestyle="--", linewidth=1.1, alpha=0.7)
    ax2.plot([40, 60], [4.0, 4.0], color="#b22222", linestyle="--", linewidth=1.5)
    ax2.axvline(40, color="#6c757d", linestyle=":", linewidth=1.1)
    ax2.fill_between(n_vals[n_vals >= 42], 4.0, conf_bound[n_vals >= 42], color="#c8e6c9", alpha=0.75, label=r"Strict margin $\sqrt{22}-\frac{9}{2} > 0.19$ ($N\geq 42$)")
    ax2.scatter([42], [np.sqrt(22.0) - 0.5], color="#2e7d32", zorder=5, s=30)
    ax2.text(46.0, 3.62, r"$N=42:\ \sqrt{22}-\frac{1}{2}\approx 4.1904$", fontsize=7.9, color="#1b5e20", ha="center")
    ax2.text(20, 1.35, r"$L_{64}$ ($m=0,\pm 2$) & $L_{60}$ ($4\leq |m|\leq 40$)" + "\n" + r"certify all $|m|\leq 40$", fontsize=8.0, ha="center",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="#f8f9fa", edgecolor="#adb5bd"))
    ax2.set_xlim(0, 60)
    ax2.set_ylim(-0.15, 5.3)
    ax2.set_xlabel(r"Total 6D oscillator degree $N = 2(a+b+c) \geq |m|$")
    ax2.set_ylabel(r"Operator lower bound")
    ax2.set_title(r"(b) Analytic Confinement Wall & Positivity of $A_{\mathrm{rem}} = H - D$")
    ax2.legend(loc="upper left", fontsize=7.4, framealpha=0.93)
    ax2.grid(True, linestyle=":", alpha=0.4)

    plt.tight_layout()
    pdf_path = ROOT / "paper" / "figs" / "fig1_ymqm_spectrum.pdf"
    png_raw = ROOT / "assets" / "_tmp_overview.png"
    png_clean = ROOT / "assets" / "overview.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_raw, dpi=180, bbox_inches="tight")
    plt.close(fig)

    with Image.open(png_raw) as im:
        im.convert("RGB").save(png_clean, format="PNG", optimize=True)
    png_raw.unlink()
    print(f"Wrote {pdf_path} and {png_clean}")


if __name__ == "__main__":
    main()
