#!/usr/bin/env python3
"""Generate publication-quality PDF and PNG figures for:
  sedov-taylor-vishniac-instability-certified (paper.md and intro/intro.md).

Reads certified outputs from results/cert_O2.txt and results/mpmath_crosscheck.txt.
"""

import re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "figures"
INTRO_FIG_DIR = ROOT / "intro" / "figures"
CERT_TXT = ROOT / "results" / "cert_O2.txt"
MP_TXT = ROOT / "results" / "mpmath_crosscheck.txt"


def sedov_profile(gamma, n_pts=400):
    w2 = (gamma - 1.0) / (gamma + 1.0)
    G2 = (gamma + 1.0) / (gamma - 1.0)
    P2 = 2.0 / (gamma + 1.0)
    kc = 13.0 * gamma**2 - 7.0 * gamma + 12.0
    xi_e1 = (gamma - 1.0) / (2.0 * gamma + 1.0)
    xi_e2 = -kc / (5.0 * (2.0 * gamma + 1.0) * (3.0 * gamma - 1.0))
    xi_e3 = -0.4
    G_e1 = 3.0 / (2.0 * gamma + 1.0)
    G_e2 = 2.0 / (gamma - 2.0)
    G_e3 = -kc / ((gamma - 2.0) * (2.0 * gamma + 1.0) * (3.0 * gamma - 1.0))
    P_e1 = gamma / (gamma - 2.0)
    P_e2 = -kc / (5.0 * (gamma - 2.0) * (3.0 * gamma - 1.0))
    P_e3 = 1.2

    def raw(w):
        v = (1.0 + w) / gamma
        f2 = (gamma - 1.0 - w) / gamma
        f3 = (2.0 * gamma + 1.0 - (3.0 * gamma - 1.0) * w) / gamma
        ln_xi = xi_e1 * np.log(w) + xi_e2 * np.log(f3) + xi_e3 * np.log(v)
        ln_G = G_e1 * np.log(w) + G_e2 * np.log(f2) + G_e3 * np.log(f3)
        ln_P = P_e1 * np.log(f2) + P_e2 * np.log(f3) + P_e3 * np.log(v)
        return ln_xi, ln_G, ln_P

    ln_xi0, ln_G0, ln_P0 = raw(w2)
    u_min = -185.0 if gamma < 1.25 else -35.0
    us = np.linspace(u_min, np.log(w2 * (1.0 - 1e-12)), n_pts)
    ws = np.append(np.exp(us), w2)
    ln_xi, ln_G, ln_P = raw(ws)
    xi = np.exp(ln_xi - ln_xi0)
    G = G2 * np.exp(ln_G - ln_G0)
    P = P2 * np.exp(ln_P - ln_P0)
    V = xi * (1.0 + ws) / gamma
    mask = xi >= 0.005
    return xi[mask], G[mask], P[mask], V[mask]


def parse_cert_values():
    s_re = (0.48700136237599378, 0.48700141767989708)
    s_im = (3.2126077978234892, 3.2126078517166761)
    w_re = (0.82278911866833859, 1.2019285869366634)
    w_im = (-0.17657969953138303, 0.18039106400842267)
    if CERT_TXT.exists():
        txt = CERT_TXT.read_text(encoding="utf-8")
        for pat, name in [
            (r"s_star\.re\s*=\s*\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", "s_re"),
            (r"s_star\.im\s*=\s*\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", "s_im"),
            (r"W_iv\.re\s*=\s*\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", "w_re"),
            (r"W_iv\.im\s*=\s*\[([0-9.eE+-]+),\s*([0-9.eE+-]+)\]", "w_im"),
        ]:
            m = re.search(pat, txt)
            if m:
                val = (float(m.group(1)), float(m.group(2)))
                if name == "s_re": s_re = val
                elif name == "s_im": s_im = val
                elif name == "w_re": w_re = val
                elif name == "w_im": w_im = val
    return s_re, s_im, w_re, w_im


def make_fig1():
    xi11, G11, P11, V11 = sedov_profile(1.1)
    xi53, G53, P53, V53 = sedov_profile(5.0 / 3.0)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=220)
    ax = axes[0]
    ax.plot(xi11, G11 / 21.0, color="#b91c1c", lw=2.2, label=r"$\gamma = 11/10$ ($G_2 = 21$, normalized)")
    ax.plot(xi53, G53 / 4.0, color="#1d4ed8", lw=2.0, ls="--", label=r"$\gamma = 5/3$ ($G_2 = 4$, normalized)")
    ax.axvline(0.02, color="#0f766e", lw=1.4, ls=":", label=r"Tail cutoff $\xi_{\min} = 0.02$")
    ax.axvspan(0.0, 0.02, color="#0f766e", alpha=0.10)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.05)
    ax.set_xlabel(r"Similarity radius $\xi = r / R(t)$")
    ax.set_ylabel(r"Normalized density $G(\xi) / G_2$")
    ax.set_title("(a) Thin-shell concentration at $\\gamma = 11/10$")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left")
    ax.grid(alpha=0.25)

    ax = axes[1]
    ax.plot(xi11, P11 / (2.0 / 2.1), color="#b91c1c", lw=2.2, label=r"$P(\xi)/P_2$ ($\gamma=11/10$)")
    ax.plot(xi53, P53 / 0.75, color="#1d4ed8", lw=2.0, ls="--", label=r"$P(\xi)/P_2$ ($\gamma=5/3$)")
    ax.plot(xi11, V11, color="#b45309", lw=1.6, ls="-.", label=r"Velocity $V(\xi)$ ($\gamma=11/10$)")
    ax.axvline(0.02, color="#0f766e", lw=1.4, ls=":")
    ax.axvspan(0.0, 0.02, color="#0f766e", alpha=0.10)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.05)
    ax.set_xlabel(r"Similarity radius $\xi = r / R(t)$")
    ax.set_ylabel(r"Normalized pressure and velocity")
    ax.set_title("(b) Self-similar pressure and velocity profiles")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0.03, 0.96))
    ax.grid(alpha=0.25)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"fig1_sedov_background.{ext}", bbox_inches="tight")
    plt.close(fig)


def make_fig2(s_re, s_im, w_re, w_im):
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), dpi=220)

    ax = axes[0]
    rect_r0 = Rectangle((0.486, 3.2116), 0.002, 0.002,
                        facecolor="#0f766e", alpha=0.14, edgecolor="#0f766e", lw=2.0,
                        label=r"Certified contour $R_0$ ($W = 1$)")
    ax.add_patch(rect_r0)
    rect_kr = Rectangle((0.487000, 3.212606), 0.000003, 0.000004,
                        facecolor="#d97706", alpha=0.45, edgecolor="#b45309", lw=1.5)
    ax.add_patch(rect_kr)
    s_mid_re = 0.5 * (s_re[0] + s_re[1])
    s_mid_im = 0.5 * (s_im[0] + s_im[1])
    ax.scatter([s_mid_re], [s_mid_im], color="#b91c1c", s=45, zorder=5,
               label=r"Certified $s_* \approx 0.48700139 + 3.21260782\,i$")
    ax.annotate("Krawczyk box $S_{\\mathrm{kr}}$\n(width $3\\times 10^{-6}$)",
                xy=(s_mid_re, s_mid_im), xytext=(0.4872, 3.2119),
                arrowprops=dict(arrowstyle="->", color="#b45309", lw=1.3),
                fontsize=8.5, color="#92400e")
    ax.set_xlim(0.4852, 0.4888)
    ax.set_ylim(3.2108, 3.2144)
    ax.set_xlabel(r"Growth rate $\mathrm{Re}(s)$")
    ax.set_ylabel(r"Oscillation frequency $\mathrm{Im}(s)$")
    ax.set_title(r"(a) Certified $R_0$ and Krawczyk root ($\gamma=11/10, \ell=40$)")
    ax.legend(frameon=False, fontsize=8.0, loc="upper left")
    ax.grid(alpha=0.25)

    ax = axes[1]
    ax.axvspan(0.5, 1.5, color="#0f766e", alpha=0.12, label=r"Integer uniqueness strip $(0.5, 1.5)$")
    ax.axvline(1.0, color="#0f766e", lw=1.5, ls="--", label=r"Exact winding $W = 1$")
    w_mid_re = 0.5 * (w_re[0] + w_re[1])
    w_mid_im = 0.5 * (w_im[0] + w_im[1])
    rect_w = Rectangle((w_re[0], w_im[0]), w_re[1] - w_re[0], w_im[1] - w_im[0],
                       facecolor="#2563eb", alpha=0.25, edgecolor="#1d4ed8", lw=2.0,
                       label=r"Certified C99 $W_{\mathrm{iv}}$ enclosure")
    ax.add_patch(rect_w)
    ax.scatter([1.0], [0.0], color="#b91c1c", s=45, zorder=5, label=r"Exact $W = 1 + 0i$")
    ax.scatter([w_mid_re], [w_mid_im], color="#1d4ed8", s=25, zorder=4)
    ax.set_xlim(0.35, 1.65)
    ax.set_ylim(-0.35, 0.35)
    ax.set_xlabel(r"$\mathrm{Re}(W_{\mathrm{iv}})$")
    ax.set_ylabel(r"$\mathrm{Im}(W_{\mathrm{iv}})$")
    ax.set_title("(b) Argument-Principle winding-number enclosure")
    ax.legend(frameon=False, fontsize=8.0, loc="upper right")
    ax.grid(alpha=0.25)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"fig2_vishniac_contour_krawczyk.{ext}", bbox_inches="tight")
    plt.close(fig)


def make_intro_fig(s_re, s_im):
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.0), dpi=220)
    ax = axes[0]
    theta = np.linspace(0, 2 * np.pi, 800)
    r_base = 1.0 + 0.0 * theta
    r_pert = 1.0 + 0.055 * np.cos(40 * theta)
    ax.plot(r_base * np.cos(theta), r_base * np.sin(theta), color="#64748b", lw=1.2, ls="--",
            label="Unperturbed spherical shock")
    ax.plot(r_pert * np.cos(theta), r_pert * np.sin(theta), color="#b91c1c", lw=1.6,
            label=r"Growing $\ell = 40$ Vishniac ripple ($\mathrm{Re}\,s_* > 0.487$)")
    ax.set_aspect("equal")
    ax.set_xlim(-1.35, 1.35)
    ax.set_ylim(-1.60, 1.25)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(r"(a) Overstable thin-shell ripple ($\gamma = 1.1, \ell = 40$)")
    ax.legend(frameon=False, fontsize=7.6, loc="lower center")

    ax = axes[1]
    ax.axvline(0.0, color="#334155", lw=1.4, ls="--", label=r"Stability threshold $\mathrm{Re}(s) = 0$")
    ax.axvspan(0.0, 0.75, color="#dc2626", alpha=0.09, label=r"Unstable half-plane ($\mathrm{Re}(s) > 0$)")
    s_mid_re = 0.5 * (s_re[0] + s_re[1])
    s_mid_im = 0.5 * (s_im[0] + s_im[1])
    ax.errorbar([s_mid_re], [s_mid_im], xerr=[[s_mid_re - s_re[0]], [s_re[1] - s_mid_re]],
                yerr=[[s_mid_im - s_im[0]], [s_im[1] - s_mid_im]],
                fmt="o", color="#b91c1c", capsize=4, lw=2.0,
                label=r"Certified $s_* = 0.48700139 + 3.21260782i$")
    ax.scatter([-1.0, -0.4], [0.0, 0.0], color="#1d4ed8", s=45, zorder=5,
               label=r"$\gamma=5/3$ symmetry modes ($s = -1, -2/5$)")
    ax.set_xlim(-1.25, 0.75)
    ax.set_ylim(-0.4, 3.8)
    ax.set_xlabel(r"Growth rate $\mathrm{Re}(s)$")
    ax.set_ylabel(r"Oscillation frequency $\mathrm{Im}(s)$")
    ax.set_title("(b) Symmetry anchors vs. certified Vishniac overstability")
    ax.legend(frameon=False, fontsize=7.6, loc="upper left")
    ax.grid(alpha=0.25)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(INTRO_FIG_DIR / f"fig1_blast_overstability.{ext}", bbox_inches="tight")
    plt.close(fig)


def main():
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    INTRO_FIG_DIR.mkdir(parents=True, exist_ok=True)
    s_re, s_im, w_re, w_im = parse_cert_values()
    make_fig1()
    make_fig2(s_re, s_im, w_re, w_im)
    make_intro_fig(s_re, s_im)
    print("Generated figures in figures/ and intro/figures/")


if __name__ == "__main__":
    main()
