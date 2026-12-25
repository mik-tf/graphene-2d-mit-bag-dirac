#!/usr/bin/env python3
"""Generate publication-quality figures for the paper and companion introduction.
Floating-point illustration scripts only (never part of any proof).
"""
import os
import numpy as np
from scipy.special import jv, k1
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.4,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

OUT_PAPER = os.path.dirname(os.path.abspath(__file__))
OUT_INTRO = os.path.normpath(os.path.join(OUT_PAPER, "..", "intro", "figures"))
os.makedirs(OUT_INTRO, exist_ok=True)

# Colorblind-safe Okabe-Ito palette
C_BLUE   = "#0072B2"
C_ORANGE = "#D55E00"
C_GREEN  = "#009E73"
C_PURPLE = "#CC79A7"
C_DARK   = "#222222"
C_GOLD   = "#E69F00"

def disk_massive_roots(m, Kmax):
    roots = []
    for ell in range(0, int(Kmax) + 3):
        k0 = max(0.05, ell + 0.5)
        if k0 >= Kmax:
            break
        ks = np.linspace(k0, Kmax, max(160, int((Kmax - k0) / 0.08)))
        al = ks / (np.sqrt(ks * ks + m * m) + m)
        f1 = al * jv(ell + 1, ks) - jv(ell, ks)
        f2 = jv(ell + 1, ks) + al * jv(ell, ks)
        for arr, fn in [
            (f1, lambda k, e=ell: (k / (np.sqrt(k*k + m*m) + m)) * jv(e + 1, k) - jv(e, k)),
            (f2, lambda k, e=ell: jv(e + 1, k) + (k / (np.sqrt(k*k + m*m) + m)) * jv(e, k)),
        ]:
            for i in range(len(ks) - 1):
                if arr[i] * arr[i + 1] < 0:
                    roots.append(brentq(fn, ks[i], ks[i + 1], xtol=1e-11))
    return np.sort(roots)

def make_fig1_massive_disk():
    Kmax = 80.0
    ks = np.linspace(4.0, Kmax, 400)
    ms = [0.0, 0.5, 1.0, 2.0]
    cols = [C_DARK, C_BLUE, C_GREEN, C_ORANGE]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.8))
    for m, col in zip(ms, cols):
        rts = disk_massive_roots(m, Kmax)
        Es = np.sqrt(rts * rts + m * m)
        Lams = np.sqrt(ks * ks + m * m)
        gap_en = np.array([((L - m)**2 * (L + 2*m) / 12.0 - np.sum(np.maximum(L - Es, 0.0))) / L for L in Lams])
        gap_sq = np.array([(k**4 / 8.0 - np.sum(np.maximum(k*k - rts*rts, 0.0))) / (k*k) for k in ks])
        ax1.plot(ks, gap_en, color=col, label=f"$m = {m:g}$")
        asymp = 1.0 / 12.0 + 0.5 * m
        ax1.axhline(asymp, color=col, linestyle="--", linewidth=0.9, alpha=0.65)
        ax2.plot(ks, gap_sq, color=col, label=f"$m = {m:g}$")

    ax1.axhline(0.0, color="#666666", linewidth=0.7)
    ax1.set_xlabel(r"Momentum cutoff $k = \sqrt{\Lambda^2 - m^2}$")
    ax1.set_ylabel(r"$(W_1^{\mathrm{en}}(\Lambda; m) - R_1^{\mathrm{en}}(\Lambda; m)) / \Lambda$")
    ax1.set_title("Energy Riesz-mean deficit on the unit disk")
    ax1.set_xlim(4, Kmax)
    ax1.set_ylim(-0.02, 1.38)
    ax1.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.94)
    ax1.grid(alpha=0.25, linewidth=0.5)

    ax2.axhline(1.0 / 12.0, color=C_DARK, linestyle="--", linewidth=0.9, alpha=0.7, label=r"$1/12$ ($m=0$ limit)")
    ax2.axhline(0.0, color="#666666", linewidth=0.7)
    ax2.set_xlabel(r"Momentum cutoff $k$")
    ax2.set_ylabel(r"$(W_1^{\mathrm{sq}}(k^2) - R_1^{\mathrm{sq}}(k^2; m)) / k^2$")
    ax2.set_title("Quadratic Berezin-Li-Yau margin on the disk")
    ax2.set_xlim(4, Kmax)
    ax2.set_ylim(-0.05, 1.65)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92)
    ax2.grid(alpha=0.25, linewidth=0.5)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_PAPER, "massive_disk_crossover.png"))
    plt.close(fig)
    print("Saved massive_disk_crossover.png")

def E_chowla_selberg(r):
    zeta3 = 1.2020569031595943
    s = -1.5 * zeta3
    for p in range(1, 25):
        a = p * r
        for m in range(0, 25):
            xi = m + 0.5
            arg = 2.0 * np.pi * a * xi
            if arg > 100:
                break
            s += 16.0 * np.pi * (xi / a) * k1(arg)
    return s

def make_fig2_cylinder():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.8))

    # Left: E(alpha / 2) vs aspect ratio alpha = L/W
    alphas = np.linspace(0.95, 3.8, 300)
    vals = np.array([E_chowla_selberg(0.5 * a) for a in alphas])
    alpha_star = 1.7050371914
    ax1.axvspan(0.95, alpha_star, color=C_ORANGE, alpha=0.10, label=r"$\alpha < \alpha_*$: $\gamma_* = \infty$")
    ax1.axvspan(alpha_star, 3.8, color=C_BLUE, alpha=0.08, label=r"$\alpha > \alpha_*$: $3/2 \leq \gamma_* < \infty$")
    ax1.plot(alphas, vals, color=C_DARK, linewidth=1.6)
    ax1.axhline(0.0, color="#666666", linewidth=0.8)
    ax1.axvline(alpha_star, color=C_ORANGE, linestyle="--", linewidth=1.1)
    ax1.scatter([alpha_star], [0.0], color=C_ORANGE, zorder=5, s=36)
    ax1.annotate(r"$\alpha_* \approx 1.7050$", xy=(alpha_star, 0.0), xytext=(alpha_star + 0.28, 1.35),
                 arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.0), fontsize=9, color=C_ORANGE)
    ax1.set_xlabel(r"Cylinder aspect ratio $\alpha = L / W$")
    ax1.set_ylabel(r"Alternating Epstein zeta $\mathcal{E}(\alpha / 2)$")
    ax1.set_title("Aspect-ratio dichotomy on flat cylinders")
    ax1.set_xlim(0.95, 3.8)
    ax1.set_ylim(-2.2, 6.0)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.92)
    ax1.grid(alpha=0.25, linewidth=0.5)

    # Right: Mass restoration on C_{1,1}: (R_1^{mom}(k; m) - W_1(k)) / k vs k
    L, W, Kmax = 1.0, 1.0, 80.0
    ks = np.linspace(5.0, Kmax, 600)
    W1 = (L * W / (12.0 * np.pi)) * ks**3
    for m, col in [(0.0, C_ORANGE), (0.5, C_BLUE), (1.0, C_GREEN)]:
        nmax = int(Kmax * L / (2 * np.pi)) + 2
        jmax = int(Kmax * W / np.pi) + 2
        kys = []
        for j in range(jmax + 1):
            if m == 0.0:
                kys.append((j + 0.5) * np.pi / W)
            else:
                lo = (j + 0.5) * np.pi / W + 1e-12
                hi = (j + 1.0) * np.pi / W - 1e-12
                kys.append(brentq(lambda y: y * np.cos(y * W) + m * np.sin(y * W), lo, hi))
        eigs = []
        for n in range(-nmax, nmax + 1):
            px = 2 * np.pi * n / L
            for py in kys:
                e = np.hypot(px, py)
                if e < Kmax:
                    eigs.append(e)
        eigs = np.array(eigs)
        diff = np.array([np.sum(np.maximum(k - eigs, 0.0)) for k in ks]) - W1
        ax2.plot(ks, diff / ks, color=col, label=f"$m = {m:g}$")
        if m > 0:
            ax2.axhline(-m * L / (2.0 * np.pi), color=col, linestyle="--", linewidth=0.85, alpha=0.65)
    ax2.axhline(0.0, color="#333333", linewidth=0.8)
    ax2.set_xlabel(r"Momentum cutoff $k$")
    ax2.set_ylabel(r"$(R_1^{\mathrm{mom}}(k; m) - W_1(k)) / k$")
    ax2.set_title(r"Breakdown ($m=0$) and mass restoration on $C_{1,1}$")
    ax2.set_xlim(5.0, Kmax)
    ax2.set_ylim(-0.22, 0.14)
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)
    ax2.grid(alpha=0.25, linewidth=0.5)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_PAPER, "cylinder_trichotomy.png"))
    plt.close(fig)
    print("Saved cylinder_trichotomy.png")

def prufer_theta1(k, kappa, rho):
    u0 = np.log(rho)
    L = -u0
    nsteps = max(36, int(np.ceil(max(k, abs(kappa), 1.0) * L / 0.06)))
    du = L / nsteps
    th = -0.25 * np.pi
    u = u0
    for _ in range(nsteps):
        eu = np.exp(u); eu2 = np.exp(u + 0.5 * du); eu4 = np.exp(u + du)
        k1 = k * eu - kappa * np.sin(2.0 * th)
        k2 = k * eu2 - kappa * np.sin(2.0 * (th + 0.5 * du * k1))
        k3 = k * eu2 - kappa * np.sin(2.0 * (th + 0.5 * du * k2))
        k4 = k * eu4 - kappa * np.sin(2.0 * (th + du * k3))
        th += (du / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        u += du
    return th

def annulus_roots(rho, Kmax):
    rts = []
    for s in (-1, 1):
        for ell in range(int(Kmax) + 5):
            kap = s * (ell + 0.5)
            th = prufer_theta1(Kmax, kap, rho)
            cnt = int(np.floor((th - 0.25 * np.pi) / np.pi)) + 1
            if cnt <= 0:
                if ell > Kmax + 2:
                    break
                continue
            for j in range(cnt):
                tgt = 0.25 * np.pi + j * np.pi
                rts.append(brentq(lambda k: prufer_theta1(k, kap, rho) - tgt, 1e-6, Kmax, xtol=1e-7))
    return np.sort(rts)

def make_fig3_annulus_and_intro():
    Kmax = 32.0
    ks = np.linspace(2.0, Kmax, 400)
    rts_disk = disk_massive_roots(0.0, Kmax)
    d_disk = np.array([np.sum(np.maximum(k - rts_disk, 0.0)) - k**3 / 12.0 for k in ks])

    ann_data = {}
    for rho in [0.30, 0.50, 0.70]:
        rts = annulus_roots(rho, Kmax)
        d = np.array([np.sum(np.maximum(k - rts, 0.0)) - (1 - rho*rho) * k**3 / 12.0 for k in ks])
        ann_data[rho] = d

    # Paper Figure 3: Left = R_1 - W_1 on disk vs annuli; Right = Thin-annulus single-band ratio vs rho
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.8))
    ax1.plot(ks, d_disk, color=C_DARK, linewidth=1.6, label=r"Disk $B_1$ ($\chi=1$)")
    for rho, col in [(0.30, C_BLUE), (0.50, C_GREEN), (0.70, C_ORANGE)]:
        ax1.plot(ks, ann_data[rho], color=col, label=rf"Annulus $\rho = {rho:g}$ ($\chi=0$)")
    # Highlight certified violations
    cert_pts = [(4.35, 0.0856, C_BLUE), (20.15, 1.503, C_GREEN), (11.90, 2.313, C_ORANGE)]
    for x, y, col in cert_pts:
        ax1.scatter([x], [y], color=col, edgecolor="white", linewidth=0.7, zorder=6, s=42)
    ax1.axhline(0.0, color="#333333", linewidth=0.9, linestyle="--")
    ax1.set_xlabel(r"Momentum cutoff $k$")
    ax1.set_ylabel(r"$R_1(k; \Omega) - W_1(k; \Omega)$")
    ax1.set_title(r"Topological breakdown: disk ($\chi=1$) vs annuli ($\chi=0$)")
    ax1.set_xlim(2.0, Kmax)
    ax1.set_ylim(-6.5, 5.2)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.19), ncol=2, frameon=True, framealpha=0.94)
    ax1.grid(alpha=0.25, linewidth=0.5)

    # Right panel: Thin-annulus lower bound ratio at k = pi / (1 - rho) vs rho in [0.75, 0.995]
    rhos = np.linspace(0.75, 0.995, 250)
    lb_sq = []
    lb_1 = []
    for r in rhos:
        W = 1.0 - r
        k = np.pi / W
        M = int(np.floor(r * np.sqrt(0.75) * np.pi / W))
        ms = np.arange(1, M + 1, dtype=float)
        es = np.hypot(ms / r, 0.5 * np.pi / W)
        R1sq_lb = 2.0 * np.sum(np.maximum(k*k - es*es, 0.0))
        W1sq = (1 - r*r) * k**4 / 8.0
        R1_lb = 2.0 * np.sum(np.maximum(k - es, 0.0))
        W1 = (1 - r*r) * k**3 / 12.0
        lb_sq.append(R1sq_lb / W1sq)
        lb_1.append(R1_lb / W1)
    lim_sq = 2.0 * np.sqrt(3.0) / np.pi
    lim_1 = 3.0 * (2.0 * np.sqrt(3.0) - np.log(2.0 + np.sqrt(3.0))) / (2.0 * np.pi)
    lim_dir = np.sqrt(3.0) / np.pi

    ax2.plot(rhos, lb_sq, color=C_ORANGE, linewidth=1.6, label=r"$R_1^{\mathrm{sq}} / W_1^{\mathrm{sq}}$ lower bound ($k=\pi/(1-\rho)$)")
    ax2.plot(rhos, lb_1, color=C_BLUE, linewidth=1.5, label=r"$R_1 / W_1$ lower bound ($k=\pi/(1-\rho)$)")
    ax2.axhline(lim_sq, color=C_ORANGE, linestyle=":", linewidth=1.0, label=rf"$2\sqrt{{3}}/\pi \approx {lim_sq:.4f}$")
    ax2.axhline(lim_1, color=C_BLUE, linestyle=":", linewidth=1.0, label=rf"$\gamma=1$ limit $\approx {lim_1:.4f}$")
    ax2.axhline(1.0, color="#333333", linewidth=0.9, linestyle="--")
    ax2.axhline(lim_dir, color=C_GREEN, linestyle="-.", linewidth=1.1, label=rf"Dirichlet ceiling $\sqrt{{3}}/\pi \approx {lim_dir:.4f}$")
    ax2.set_xlabel(r"Inner radius $\rho$")
    ax2.set_ylabel("Ratio to semiclassical Weyl term")
    ax2.set_title("Thin-annulus single-band excess over Weyl")
    ax2.set_xlim(0.75, 0.995)
    ax2.set_ylim(0.48, 1.16)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.19), ncol=2, fontsize=7.6, frameon=True, framealpha=0.94)
    ax2.grid(alpha=0.25, linewidth=0.5)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_PAPER, "annulus_breakdown.png"), bbox_inches="tight")
    plt.close(fig)
    print("Saved annulus_breakdown.png")

    # Companion intro figure: clean, plain-language single visual contrasting disk vs ring
    fig, ax = plt.subplots(figsize=(7.6, 3.8))
    ax.axhspan(0.0, 5.8, color=C_ORANGE, alpha=0.07)
    ax.axhspan(-7.4, 0.0, color=C_BLUE, alpha=0.06)
    ax.plot(ks, d_disk, color=C_BLUE, linewidth=1.9, label="Solid disk (always below the Weyl average)")
    ax.plot(ks, ann_data[0.50], color=C_GREEN, linewidth=1.5, label="Ring with hole radius 0.5 (crosses above)")
    ax.plot(ks, ann_data[0.70], color=C_ORANGE, linewidth=1.6, label="Thin ring with hole radius 0.7 (large crossings above)")
    ax.axhline(0.0, color="#222222", linewidth=1.0, linestyle="--")
    ax.text(29.6, 5.3, "Above Weyl average (inequality fails)", ha="right", va="top", fontsize=9, color=C_ORANGE)
    ax.text(11.4, -4.8, "Below Weyl average\n(inequality holds)", ha="center", va="center", fontsize=9, color=C_BLUE)
    ax.set_xlabel("Momentum cutoff k")
    ax.set_ylabel("First Riesz mean minus Weyl average")
    ax.set_title("Punching a hole breaks the averaged energy bound")
    ax.set_xlim(2.0, Kmax)
    ax.set_ylim(-6.8, 5.8)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94)
    ax.grid(alpha=0.25, linewidth=0.5)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_INTRO, "disk_vs_annulus.png"))
    plt.close(fig)
    print("Saved intro/figures/disk_vs_annulus.png")

if __name__ == "__main__":
    make_fig1_massive_disk()
    make_fig2_cylinder()
    make_fig3_annulus_and_intro()
    print("ALL_FIGURES_DONE")
