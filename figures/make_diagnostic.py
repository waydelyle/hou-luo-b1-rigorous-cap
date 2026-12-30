#!/usr/bin/env python3
"""Generate publication-grade 3-panel diagnostic figure for the 1D Hou-Luo B1 CAP.

Reads cap/b1_highprec.json and cap/b1_cap_certificate.json directly and writes
figures/diagnostic.png (<= 150 KB).
"""

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image


REPO_ROOT = Path(__file__).resolve().parent.parent
CAP_DIR = REPO_ROOT / "cap"
OUT_PNG = Path(__file__).resolve().parent / "diagnostic.png"


def main() -> None:
    hp = json.loads((CAP_DIR / "b1_highprec.json").read_text())
    cert = json.loads((CAP_DIR / "b1_cap_certificate.json").read_text())

    # Parse profile arrays
    s = np.array([float(v) for v in hp["s"]], dtype=np.float64)
    w = np.array([float(v) for v in hp["w"]], dtype=np.float64)
    p = np.array([float(v) for v in hp["p"]], dtype=np.float64)
    V = np.array([float(v) for v in hp["V"]], dtype=np.float64)

    # Restrict to physical window X in (0, 5] for Panel A and extend by symmetry
    mask = (s >= -14.0) & (s <= np.log(5.05))
    X_pos = np.exp(s[mask])
    W_pos = w[mask]
    Th_pos = X_pos * p[mask]
    V_pos = V[mask]

    # Prepend origin values (W(0)=0, Theta(0)=0, V(0)=lambda/2) and mirror to [-5, 5]
    c_mid = 0.5 * (float(cert["c_enclosure"][0]) + float(cert["c_enclosure"][1]))
    lam_mid = c_mid - 2.0
    X_full = np.concatenate([-X_pos[::-1], [0.0], X_pos])
    W_full = np.concatenate([-W_pos[::-1], [0.0], W_pos])
    Th_full = np.concatenate([Th_pos[::-1], [0.0], Th_pos])
    V_full = np.concatenate([V_pos[::-1], [0.5 * lam_mid], V_pos])

    # Certificate parameters for Panel B
    Y0 = float(cert["Y0"])
    Z1 = float(cert["Z1_total"])
    Z2 = float(cert["Z2"])
    r0 = float(cert["r0"])
    rstar = float(cert["r_star"])
    inf_V_lo = float(cert["domain_invariants"]["inf_V_lower"])

    disc = (1.0 - Z1) ** 2 - 4.0 * Y0 * Z2
    r_min = ((1.0 - Z1) - np.sqrt(disc)) / (2.0 * Z2)
    r_max = ((1.0 - Z1) + np.sqrt(disc)) / (2.0 * Z2)

    def fmt_sci_outward(val: float, digits: int, round_up: bool) -> str:
        exp = math.floor(math.log10(abs(val)))
        scale = 10.0 ** (digits - exp)
        scaled = math.ceil(val * scale) if round_up else math.floor(val * scale)
        mant = scaled / (10.0 ** digits)
        if mant >= 10.0:
            mant /= 10.0
            exp += 1
        return f"{mant:.{digits}f}e{exp:+03d}"

    r_min_disp = fmt_sci_outward(r_min, 4, round_up=True)
    r_max_disp = fmt_sci_outward(r_max, 4, round_up=False)

    # Style setup
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.4,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(1, 3, figsize=(12.2, 3.95), dpi=150)
    fig.patch.set_facecolor("white")

    # =========================================================================
    # Panel A: Certified whole-line B1 profile W(X), Theta(X), V(X)
    # =========================================================================
    ax = axes[0]
    ax.axhline(0.0, color="#bbbbbb", lw=0.8, zorder=1)
    ax.axvline(0.0, color="#bbbbbb", lw=0.8, zorder=1)
    ax.plot(X_full, W_full, color="#1f5aa6", lw=1.9, label=r"$W(X)$ (odd, $>0$ on $X>0$)", zorder=3)
    ax.plot(X_full, Th_full, color="#1b8a5a", lw=1.7, ls="--", label=r"$\Theta(X)$ (even, $X^2+O(X^4)$)", zorder=3)
    ax.plot(X_full, V_full, color="#c94c24", lw=1.6, label=r"$V(X)=c_1+U(X)/X$ (even)", zorder=3)
    ax.axhline(inf_V_lo, color="#c94c24", lw=1.0, ls=":", alpha=0.9, zorder=2)
    ax.axhspan(0.0, inf_V_lo, color="#fdebe4", alpha=0.55, zorder=0)

    # Mark global minimum of V
    idx_vmin = int(np.argmin(V_pos))
    ax.scatter([X_pos[idx_vmin], -X_pos[idx_vmin]], [V_pos[idx_vmin], V_pos[idx_vmin]],
               color="#c94c24", s=20, zorder=4)
    ax.annotate(
        r"$\inf_{\mathbb{R}} V \geq 0.16713057 > 0$",
        xy=(X_pos[idx_vmin], inf_V_lo),
        xytext=(1.05, -0.62),
        fontsize=7.3,
        color="#9e2f0e",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff8f5", ec="#d88266", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#c94c24", lw=0.9, connectionstyle="arc3,rad=-0.18"),
    )

    ax.set_xlim(-5.0, 5.0)
    ax.set_ylim(-1.55, 2.55)
    ax.set_xlabel(r"Similarity coordinate $X$")
    ax.set_ylabel("Profile amplitude")
    ax.set_title("A. Whole-Line Certified Profile B1", fontweight="bold", pad=7)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#dddddd")
    ax.grid(True, alpha=0.22, lw=0.6)

    # =========================================================================
    # Panel B: Radii polynomial p_cons(r) < 0 on [r_min, r_max]
    # =========================================================================
    ax = axes[1]
    r_grid = np.logspace(-17.0, -4.7, 900)
    p_vals = Y0 + (Z1 - 1.0) * r_grid + Z2 * (r_grid ** 2)
    neg_mask = p_vals < 0.0
    pos_left = (r_grid < r_min) & (p_vals > 0.0)
    pos_right = (r_grid > r_max) & (p_vals > 0.0)

    ax.axvspan(r_min, r_max, color="#e3f3ec", alpha=0.75, zorder=0,
               label=r"Certified $p_{\mathrm{cons}}(r)<0$ window")
    ax.loglog(r_grid[neg_mask], -p_vals[neg_mask], color="#167c52", lw=2.0,
              label=r"$-p_{\mathrm{cons}}(r)$ (certified $<0$)", zorder=3)
    ax.loglog(r_grid[pos_left], p_vals[pos_left], color="#999999", lw=1.2, ls="--",
              label=r"$+p_{\mathrm{cons}}(r)$ (outside window)", zorder=2)
    ax.loglog(r_grid[pos_right], p_vals[pos_right], color="#999999", lw=1.2, ls="--", zorder=2)

    p_r0 = Y0 + (Z1 - 1.0) * r0 + Z2 * (r0 ** 2)
    p_rs = Y0 + (Z1 - 1.0) * rstar + Z2 * (rstar ** 2)
    ax.scatter([r0], [-p_r0], color="#1f5aa6", s=34, zorder=5)
    ax.scatter([rstar], [-p_rs], color="#b83227", s=34, zorder=5)

    ax.annotate(
        "Existence $r_0 = 1.3\\times 10^{-16}$\n$p_{\\mathrm{cons}}(r_0) \\leq -4.30\\times 10^{-18}$",
        xy=(r0, -p_r0),
        xytext=(2.0e-16, 2.0e-13),
        fontsize=7.0,
        color="#133d73",
        bbox=dict(boxstyle="round,pad=0.25", fc="#f3f7fc", ec="#7aa1d2", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#1f5aa6", lw=0.9, connectionstyle="arc3,rad=0.14"),
    )
    ax.annotate(
        "Local uniqueness $r^* = 10^{-6}$\n$p_{\\mathrm{cons}}(r^*) \\leq -6.68\\times 10^{-7}$",
        xy=(rstar, -p_rs),
        xytext=(1.2e-10, 1.2e-11),
        fontsize=7.0,
        color="#8a1f16",
        bbox=dict(boxstyle="round,pad=0.25", fc="#fdf4f3", ec="#d47d75", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#b83227", lw=0.9, connectionstyle="arc3,rad=-0.18"),
    )
    ax.text(
        0.97, 0.04,
        f"Root window: [{r_min_disp}, {r_max_disp}]\n"
        f"$Y_0 \\leq 1.04\\times 10^{{-16}}$, $Z_0+Z_1 \\leq 0.1703$, $Z_2 \\leq 1.62\\times 10^5$",
        transform=ax.transAxes,
        ha="right", va="bottom",
        fontsize=6.5,
        color="#222222",
        bbox=dict(boxstyle="round,pad=0.26", fc="white", ec="#cccccc", lw=0.65),
    )

    ax.set_xlim(1e-17, 2e-5)
    ax.set_ylim(4e-19, 8e-5)
    ax.set_xlabel(r"Ball radius $r$ in $L^\infty_\rho(\mathbb{R})$")
    ax.set_ylabel(r"$|p_{\mathrm{cons}}(r)|$")
    ax.set_title("B. Radii-Polynomial Contraction Window", fontweight="bold", pad=7)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94, edgecolor="#dddddd")
    ax.grid(True, which="major", alpha=0.22, lw=0.6)

    # =========================================================================
    # Panel C: Certified exponent c_1 vs B0 + physical ODE residuals
    # =========================================================================
    ax = axes[2]
    ax.axis("off")
    ax.set_title("C. Certified Exponent & Physical Audit", fontweight="bold", pad=7)

    # Upper sub-axes: c_1 vs B0 separation bar
    sub_top = ax.inset_axes([0.04, 0.65, 0.94, 0.30])
    sub_top.spines["top"].set_visible(False)
    sub_top.spines["right"].set_visible(False)
    sub_top.spines["left"].set_visible(False)

    # Plot c_1 and c_0 positions
    c0_val = 2.99870
    sub_top.hlines(0.52, 2.35, 3.10, color="#cccccc", lw=1.2, zorder=1)
    sub_top.scatter([c_mid], [0.52], color="#1f5aa6", s=54, zorder=4)
    sub_top.errorbar([c0_val], [0.52], xerr=0.00006, fmt="s", color="#666666",
                     ms=5.5, elinewidth=1.4, capsize=3, zorder=4)
    sub_top.annotate(
        "", xy=(c0_val - 0.02, 0.52), xytext=(c_mid + 0.02, 0.52),
        arrowprops=dict(arrowstyle="<->", color="#2e7d32", lw=1.2),
    )
    sub_top.text(0.5 * (c_mid + c0_val), 0.65, r"$\Delta c > 0.55$", ha="center",
                 va="bottom", fontsize=7.5, fontweight="bold", color="#2e7d32")
    sub_top.text(c_mid, 0.17, "B1 (certified)\n2.447674694067243", ha="center",
                 va="top", fontsize=6.9, color="#133d73", fontweight="bold")
    sub_top.text(c0_val, 0.17, "B0 (ground state)\n2.99870 +/- 0.00006", ha="center",
                 va="top", fontsize=6.8, color="#444444")
    sub_top.set_xlim(2.28, 3.18)
    sub_top.set_ylim(-0.34, 0.95)
    sub_top.set_yticks([])
    sub_top.set_xlabel(r"Self-similar blow-up exponent $c$", fontsize=7.8, labelpad=2)
    sub_top.tick_params(axis="x", labelsize=7.2)

    # Lower sub-axes: clean verification summary card
    summary_text = (
        "Certified 15-Digit Exponent (width <= 7.71e-16)\n"
        "  c_1 in [2.44767469406724250878136,\n"
        "          2.44767469406724327917807]\n"
        "\n"
        "Whole-Line Domain Invariants on B(Wbar, 1e-6)\n"
        "  inf_R V >= 0.16713057   c_1 - 2 >= 0.44767173\n"
        "  1/c_1 - 1/4 >= 0.15855052   N = 877 nodes\n"
        "\n"
        "Independent Physical-Space ODE Audit (20 fixed X)\n"
        "  Span: X in [2.08e-20, 6.86e+59]\n"
        "  Max rel. residual (W eq):     8.36e-35\n"
        "  Max rel. residual (Theta eq): 2.19e-34 (<= 2.2e-34)"
    )
    ax.text(
        0.02, 0.00, summary_text,
        transform=ax.transAxes,
        va="bottom", ha="left",
        family="DejaVu Sans Mono",
        fontsize=6.3,
        linespacing=1.22,
        color="#1a1a1a",
        bbox=dict(boxstyle="round,pad=0.38", fc="#f7f9fb", ec="#b9c6d4", lw=0.8),
    )

    fig.tight_layout(w_pad=1.6)
    fig.savefig(OUT_PNG, dpi=150, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    # Optimize PNG size cleanly with 256-color adaptive palette while keeping crisp 150 DPI typography
    with Image.open(OUT_PNG) as img:
        img.convert("RGB").quantize(colors=256, method=Image.Quantize.MEDIANCUT).save(OUT_PNG, optimize=True)
    size_bytes = OUT_PNG.stat().st_size
    print(f"Wrote {OUT_PNG} ({size_bytes:,} bytes, {size_bytes / 1024:.1f} KB)")
    if size_bytes > 150 * 1024:
        raise ValueError(f"PNG exceeds 150 KB: {size_bytes} bytes")


if __name__ == "__main__":
    main()
