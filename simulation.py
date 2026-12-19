#!/usr/bin/env python3
# Author: Gregory Lombardo
# GravityLink simulation: dispersion, tachyonic condensation,
# oscillatory gravity correction, two-boundary path selection,
# the explicit covariant kernel of version 0.2, and the conformal
# matter coupling of version 0.3, and the parameter map of
# version 0.4 (condensed-background Yukawa anchors), and
# the laboratory template-discrimination protocol of version 0.5.
# Units: c = hbar = 1. Default parameters are illustrative, not fitted.

import argparse
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


MU = 1.0
LAMBDA = 1.0
ALPHA = 0.10
ZETA = 0.30  # phenomenological damping in the field simulation
A_KERNEL = 0.30  # dimensionless strength a of the link kernel
M_KERNEL = 0.70  # kernel width scale M, in units of MU
BETA_T = 0.30  # dimensionless conformal matter coupling beta_T


def save(fig, path):
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    print("figure:", path)


def fig_dispersion_potential(out):
    k = np.linspace(0.01, 2.5, 600)
    omega = np.where(k > MU, np.sqrt(np.maximum(k**2 - MU**2, 0.0)), np.nan)
    gamma = np.where(k < MU, np.sqrt(np.maximum(MU**2 - k**2, 0.0)), np.nan)
    vg = np.where(k > MU, k / np.sqrt(np.maximum(k**2 - MU**2, 1e-12)), np.nan)

    t = np.linspace(-1.6, 1.6, 600)
    potential = -0.5 * MU**2 * t**2 + 0.25 * LAMBDA * t**4
    t0 = MU / math.sqrt(LAMBDA)
    vmin = -MU**4 / (4.0 * LAMBDA)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    ax = axes[0]
    ax.plot(k, omega, label=r"$\omega(k)=\sqrt{k^2-\mu^2}$")
    ax.plot(k, gamma, label=r"$\Gamma(k)=\sqrt{\mu^2-k^2}$")
    ax.plot(k, np.minimum(vg, 3.0), "--", label=r"$v_g$ (plafonnée à 3)")
    ax.axvline(MU, color="0.35", linewidth=1)
    ax.set_xlabel(r"$k/\mu$")
    ax.set_ylabel("fréquence, taux ou vitesse")
    ax.set_ylim(0, 3.05)
    ax.set_title("Dispersion tachyonique")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.plot(t, potential)
    ax.plot([-t0, t0], [vmin, vmin], "o", label=r"minima $\pm T_0$")
    ax.plot([0], [0], "x", markersize=9, label="état instable $T=0$")
    ax.set_xlabel(r"$T$")
    ax.set_ylabel(r"$V(T)$")
    ax.set_title(r"Potentiel $V(T)=-\mu^2T^2/2+\lambda T^4/4$")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
    save(fig, out / "fig1_dispersion_potential.png")
    return {"T0": t0, "Vmin": vmin, "m_eff": math.sqrt(2.0) * MU}


def simulate_field(seed):
    n = 512
    length = 64.0
    dx = length / n
    dt = 0.02
    t_max = 14.0
    steps = int(round(t_max / dt))
    x = np.linspace(0.0, length, n, endpoint=False)
    mode = 3
    k0 = 2.0 * math.pi * mode / length
    rng = np.random.default_rng(seed)
    field = 0.02 * np.cos(k0 * x) + 0.002 * rng.standard_normal(n)
    velocity = np.zeros(n)

    def accel(y, v):
        laplacian = (np.roll(y, -1) - 2.0 * y + np.roll(y, 1)) / dx**2
        return laplacian + MU**2 * y - LAMBDA * y**3 - 2.0 * ZETA * v

    snapshot_times = [0.0, 2.0, 4.0, 6.0, 9.0, 14.0]
    snapshots = {0.0: field.copy()}
    times = [0.0]
    rms = [float(np.sqrt(np.mean(field**2)))]

    for step in range(1, steps + 1):
        velocity += dt * accel(field, velocity)
        field += dt * velocity
        t = step * dt
        if step % 5 == 0:
            times.append(t)
            rms.append(float(np.sqrt(np.mean(field**2))))
        for ts in snapshot_times:
            if abs(t - ts) < 0.5 * dt:
                snapshots[ts] = field.copy()

    times = np.array(times)
    rms = np.array(rms)
    mask = (times >= 0.5) & (times <= 3.5)
    fitted_gamma = float(np.polyfit(times[mask], np.log(rms[mask]), 1)[0])
    undamped_gamma = math.sqrt(MU**2 - k0**2)
    theory_gamma = -ZETA + math.sqrt(ZETA**2 + MU**2 - k0**2)
    t0 = MU / math.sqrt(LAMBDA)
    results = {
        "seeded_mode_k0": k0,
        "theory_gamma_undamped": undamped_gamma,
        "theory_gamma_damped": theory_gamma,
        "fitted_gamma_0p5_to_3p5": fitted_gamma,
        "final_rms": float(rms[-1]),
        "final_mean_abs_T": float(np.mean(np.abs(field))),
        "final_fraction_abs_T_above_0p8_T0": float(np.mean(np.abs(field) > 0.8 * t0)),
    }
    return x, snapshots, times, rms, results


def fig_field(out, seed):
    x, snapshots, times, rms, results = simulate_field(seed)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    ax = axes[0]
    for t in sorted(snapshots):
        ax.plot(x, snapshots[t], linewidth=1.2, label="t = {:g}".format(t))
    ax.axhline(1.0, color="0.35", linewidth=1, linestyle=":")
    ax.axhline(-1.0, color="0.35", linewidth=1, linestyle=":")
    ax.set_xlabel("x")
    ax.set_ylabel("T(x, t)")
    ax.set_title("Condensation du champ")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, ncol=2)

    ax = axes[1]
    ax.semilogy(times, rms, label="RMS simulé")
    t_ref = np.linspace(0.5, 3.5, 50)
    i0 = np.searchsorted(times, 0.5)
    ax.semilogy(
        t_ref,
        rms[i0] * np.exp(results["theory_gamma_damped"] * (t_ref - 0.5)),
        "--",
        label=r"pente théorique amortie",
    )
    ax.set_xlabel("t")
    ax.set_ylabel(r"$\sqrt{\langle T^2\rangle}$")
    ax.set_title("Croissance puis saturation")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=8)
    save(fig, out / "fig2_field_condensation.png")
    return results


def fig_gravity(out):
    r = np.linspace(0.8, 20.0, 800)
    phi_newton = -1.0 / r
    phi_tachyon = phi_newton * (1.0 + ALPHA * np.cos(MU * r))
    phi_yukawa = phi_newton * (1.0 + ALPHA * np.exp(-r))

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    ax = axes[0]
    ax.plot(r, phi_newton, label="Newton")
    ax.plot(r, phi_tachyon, label=r"tachyonique, $\cos(\mu r)$")
    ax.plot(r, phi_yukawa, "--", label=r"Yukawa, $e^{-mr}$")
    ax.set_xlabel(r"$r$ (unités $\mu=1$)")
    ax.set_ylabel(r"$\Phi_N(r)$, avec $GM=1$")
    ax.set_title("Potentiel gravitationnel corrigé")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.plot(r, ALPHA * np.cos(MU * r), label=r"$\alpha\cos(\mu r)$")
    ax.plot(r, ALPHA * np.exp(-r), "--", label=r"$\alpha e^{-mr}$")
    ax.axhline(0.0, color="0.35", linewidth=1)
    ax.set_xlabel(r"$r$ (unités $\mu=1$)")
    ax.set_ylabel(r"$\Phi_N/\Phi_{\mathrm{Newton}}-1$")
    ax.set_title("Correction relative")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
    save(fig, out / "fig3_gravity_potential.png")
    return {"alpha": ALPHA, "oscillation_period": 2.0 * math.pi / MU}


def fig_two_boundary(out):
    t = np.linspace(0.0, 1.0, 300)
    target = 1.0
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    ax = axes[0]
    endpoints = {}
    for beta in [0.0, 0.5, 2.0, 10.0, 100.0]:
        slope = beta * target / (1.0 + beta)
        endpoints[str(beta)] = slope
        ax.plot(t, slope * t, label=r"$\beta={:g}$".format(beta))
    ax.plot([1.0], [target], "o", label="attracteur futur")
    ax.set_xlabel("t")
    ax.set_ylabel(r"$\gamma(t)$")
    ax.set_title("Chemins à deux bords")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    ax = axes[1]
    y = np.linspace(-0.6, 1.8, 600)
    beta = 2.0
    mean = beta * target / (1.0 + beta)
    for epsilon in [0.02, 0.10, 0.50]:
        variance = epsilon / (1.0 + beta)
        density = np.exp(-0.5 * (y - mean) ** 2 / variance) / math.sqrt(2.0 * math.pi * variance)
        ax.plot(y, density, label=r"$\varepsilon={:g}$".format(epsilon))
    ax.axvline(target, color="0.35", linewidth=1, linestyle=":")
    ax.set_xlabel(r"extrémité $\gamma(t_1)$")
    ax.set_ylabel("densité")
    ax.set_title(r"Distribution finale, $\beta=2$")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
    save(fig, out / "fig4_two_boundary.png")
    return {"endpoint_by_beta": endpoints, "endpoint_mean_beta_2": mean}



def fig_kernel(out):
    # Kernel operator Khat = a * MU^2 * exp(-(Box + MU^2)^2 / M^4).
    # Flat-space multiplier: a * MU^2 * exp(-(omega^2 - k^2 + MU^2)^2 / M^4).
    # Dispersion root u_* = -s_*, where s_* solves s = a*MU^2*exp(-s^2/M^4).
    lo, hi = 0.0, A_KERNEL * MU**2
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid - A_KERNEL * MU**2 * math.exp(-mid**2 / M_KERNEL**4) > 0:
            hi = mid
        else:
            lo = mid
    s_star = 0.5 * (lo + hi)
    mu_star = math.sqrt(MU**2 + s_star)
    residue = 1.0 / (1.0 + 2.0 * s_star**2 / M_KERNEL**4)
    uniqueness_ratio = abs(A_KERNEL) * MU**2 / M_KERNEL**2
    uniqueness_bound = math.sqrt(math.e / 2.0)
    envelope_length = 4.0 * MU / M_KERNEL**2

    k = np.linspace(0.0, 2.5, 700)
    multiplier = np.exp(-((MU**2 - k**2) ** 2) / M_KERNEL**4)

    # Static kernel K_stat(r) = int dt K(t, r), exact numerical integral.
    r = np.linspace(0.01, 25.0, 500)
    kk = np.linspace(0.0, 4.0, 12001)
    shell = np.exp(-((kk**2 - MU**2) ** 2) / M_KERNEL**4)
    integrand = (kk**2 * shell)[None, :] * np.sinc(np.outer(r, kk) / math.pi)
    k_stat = A_KERNEL * MU**2 / (2.0 * math.pi**2) * np.trapz(integrand, kk, axis=1)
    k_stat_asymptotic = (
        A_KERNEL * MU**2 * M_KERNEL**2
        / (4.0 * math.pi**1.5 * r)
        * np.sin(MU * r)
        * np.exp(-((M_KERNEL**2 * r / (4.0 * MU)) ** 2))
    )
    mask = (r >= 3.0) & (r <= 15.0)
    rel_err = float(np.max(np.abs(r[mask] * (k_stat[mask] - k_stat_asymptotic[mask]))))

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    ax = axes[0]
    ax.plot(k, multiplier, label=r"$\exp[-(\mu^2-k^2)^2/M^4]$")
    ax.axvline(MU, color="0.35", linewidth=1, linestyle=":", label=r"$\mu$")
    ax.axvline(mu_star, color="0.35", linewidth=1, linestyle="--", label=r"$\mu_*$")
    ax.set_xlabel(r"$k/\mu$")
    ax.set_ylabel(r"$\tilde K(0,k)/(a\mu^2)$")
    ax.set_title("Multiplicateur statique du noyau")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.plot(r, r * k_stat / MU**4, label="intégrale exacte")
    ax.plot(r, r * k_stat_asymptotic / MU**4, "--", label="asymptotique en sinus")
    ax.axhline(0.0, color="0.35", linewidth=1)
    ax.set_xlabel(r"$r\mu$")
    ax.set_ylabel(r"$rK_{\mathrm{stat}}(r)/\mu^4$")
    ax.set_title("Noyau statique : sinus sous enveloppe")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
    save(fig, out / "fig5_kernel.png")

    return {
        "a_kernel": A_KERNEL,
        "M_kernel_over_mu": M_KERNEL / MU,
        "s_star_over_mu2": s_star / MU**2,
        "mu_star_over_mu": mu_star / MU,
        "pole_residue_factor": residue,
        "uniqueness_ratio_a_mu2_over_M2": uniqueness_ratio,
        "uniqueness_bound_sqrt_e_over_2": uniqueness_bound,
        "unique_root": bool(uniqueness_ratio < uniqueness_bound),
        "envelope_length_times_mu": envelope_length * MU,
        "static_kernel_asymptotic_max_abs_error_rK_over_mu4_3_to_15": rel_err,
    }



def fig_coupling(out, kernel):
    # Conformal coupling A(T) = exp(beta_T * T / M_Pl).
    # Tachyonic background T ~ 0: alpha_Phi = 2 * beta_T^2 * Z, phase pi.
    # Condensed background T ~ T0: Yukawa amplitude 2 * beta_T^2,
    # range 1 / m_eff with m_eff = sqrt(2) * MU.
    residue = kernel["pole_residue_factor"]
    mu_star = kernel["mu_star_over_mu"] * MU
    alpha_phi = 2.0 * BETA_T**2 * residue
    alpha_yukawa = 2.0 * BETA_T**2
    beta_for_alpha_010 = math.sqrt(0.10 / (2.0 * residue))
    cassini_beta_bound = math.sqrt(2.3e-5 / 4.0)
    cassini_alpha_phi_bound = 2.0 * cassini_beta_bound**2 * residue

    r = np.linspace(0.05, 20.0, 900)
    tachyonic = -alpha_phi * np.cos(mu_star * r)
    condensed = alpha_yukawa * np.exp(-math.sqrt(2.0) * MU * r)

    beta = np.logspace(-4, 0, 400)
    alpha_curve = 2.0 * residue * beta**2

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    ax = axes[0]
    ax.plot(r, tachyonic, label=r"fond $T\approx0$ : $-\alpha_\Phi\cos(\mu_*r)$")
    ax.plot(r, condensed, "--", label=r"fond $T\approx T_0$ : $2\beta_T^2e^{-m_{\mathrm{eff}}r}$")
    ax.axhline(0.0, color="0.35", linewidth=1)
    ax.set_xlabel(r"$r\mu$")
    ax.set_ylabel(r"$\Phi_N/\Phi_{\mathrm{Newton}}-1$")
    ax.set_title(r"Correction relative, $\beta_T=0{,}30$")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.loglog(beta, alpha_curve, label=r"$\alpha_\Phi=2Z\beta_T^2$")
    ax.axhline(1.0, color="0.35", linewidth=1, linestyle=":")
    ax.axvline(cassini_beta_bound, color="0.35", linewidth=1, linestyle="--",
               label="Cassini, longue portée")
    ax.plot([BETA_T], [alpha_phi], "o", label=r"exemple $\beta_T=0{,}30$")
    ax.set_xlabel(r"$\beta_T$")
    ax.set_ylabel(r"$\alpha_\Phi$")
    ax.set_title("Amplitude dérivée du couplage")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=8)
    save(fig, out / "fig6_coupling.png")

    return {
        "beta_T_example": BETA_T,
        "residue_Z": residue,
        "alpha_Phi_example": alpha_phi,
        "phase_phi_rad": math.pi,
        "alpha_yukawa_condensed_example": alpha_yukawa,
        "m_eff_over_mu": math.sqrt(2.0),
        "beta_T_for_alpha_Phi_0p10": beta_for_alpha_010,
        "cassini_long_range_beta_T_bound_approx": cassini_beta_bound,
        "cassini_long_range_alpha_Phi_bound_approx": cassini_alpha_phi_bound,
        "alpha_Phi_by_beta_T": {
            str(b): 2.0 * b**2 * residue for b in [1.0, 0.3, 0.1, 0.01]
        },
    }



def fig_parameter_map(out):
    # Condensed background: alpha_Y = 2 beta_T^2, lambda_Y = 1/(sqrt(2) mu).
    # Anchors are published order-of-magnitude bounds. The dashed envelope
    # interpolates between anchors in log-log space: schematic, not an
    # official exclusion curve.
    hbar_c_ev_m = 1.973269804e-7
    anchors = [
        {"label": "Geraci 10 um", "lambda_m": 1.0e-5, "alpha_max": 1.4e4},
        {"label": "Lee 38.6 um", "lambda_m": 3.86e-5, "alpha_max": 1.0},
        {"label": "Ke 1 cm", "lambda_m": 1.0e-2, "alpha_max": 1.0e-4},
        {"label": "Mines 200 m (sensibilite)", "lambda_m": 200.0, "alpha_max": 1.0e-2},
        {"label": "LAGEOS 1 R_terre", "lambda_m": 6.371e6, "alpha_max": 1.0e-10},
        {"label": "Perigee lunaire 15 R_terre", "lambda_m": 9.5565e7, "alpha_max": 3.0e-11},
        {"label": "Planetes 0.15 UA", "lambda_m": 2.2439e10, "alpha_max": 3.1e-11},
    ]
    for a in anchors:
        a["beta_T_max"] = math.sqrt(a["alpha_max"] / 2.0)
        a["mu_eV"] = hbar_c_ev_m / (math.sqrt(2.0) * a["lambda_m"])

    cassini_beta = math.sqrt(2.3e-5 / 4.0)
    envelope = [
        (1.0e-6, 300.0),
        (1.0e-5, anchors[0]["beta_T_max"]),
        (3.86e-5, anchors[1]["beta_T_max"]),
        (1.0e-2, anchors[2]["beta_T_max"]),
        (200.0, anchors[3]["beta_T_max"]),
        (6.371e6, anchors[4]["beta_T_max"]),
        (9.5565e7, anchors[5]["beta_T_max"]),
        (2.2439e10, anchors[6]["beta_T_max"]),
        (1.496e11, cassini_beta),
        (3.0e12, cassini_beta),
    ]
    ex = np.array([p[0] for p in envelope])
    ey = np.array([p[1] for p in envelope])
    x = np.logspace(-6, math.log10(3.0e12), 900)
    y = 10.0 ** np.interp(np.log10(x), np.log10(ex), np.log10(ey))

    def crossing_short(beta):
        # Log-log interpolation on the Lee to Ke segment.
        x1, y1 = 3.86e-5, anchors[1]["beta_T_max"]
        x2, y2 = 1.0e-2, anchors[2]["beta_T_max"]
        t = (math.log10(beta) - math.log10(y1)) / (math.log10(y2) - math.log10(y1))
        lam = 10.0 ** (math.log10(x1) + t * (math.log10(x2) - math.log10(x1)))
        return {
            "beta_T": beta,
            "lambda_Y_max_m": lam,
            "mu_min_eV": hbar_c_ev_m / (math.sqrt(2.0) * lam),
            "ring_period_max_m_approx": 7.99 * lam,
        }

    fig, ax = plt.subplots(figsize=(10, 5.6))
    ax.fill_between(x, y, 3.0, color="#c0392b", alpha=0.16,
                    label="exclu si fond condensé (schématique)")
    ax.fill_between(x, 1.0e-7, y, color="#1e8449", alpha=0.13,
                    label="encore ouvert si fond condensé")
    ax.loglog(x, y, "--", color="#7b241c", linewidth=1.6,
              label="enveloppe entre ancres publiées")

    labels = {
        "Lee 38.6 um": "Lee\n38,6 um",
        "Ke 1 cm": "Ke\n1 cm",
        "Mines 200 m (sensibilite)": "mines\n200 m",
        "LAGEOS 1 R_terre": "LAGEOS\n1 R terre",
        "Perigee lunaire 15 R_terre": "périgée lunaire",
        "Planetes 0.15 UA": "planètes\n0,15 UA",
    }
    for a in anchors[1:]:
        marker = "s" if "Mines" in a["label"] else "o"
        face = "none" if "Mines" in a["label"] else None
        ax.plot([a["lambda_m"]], [a["beta_T_max"]], marker,
                markerfacecolor=face, markersize=7, color="#1a5276")
        ax.annotate(labels[a["label"]], (a["lambda_m"], a["beta_T_max"]),
                    textcoords="offset points", xytext=(6, 7), fontsize=8)
    ax.annotate("Geraci 10 um : beta_T < 84\nhors cadre, aucune contrainte",
                (1.0e-5, 2.2), fontsize=8, ha="left")
    ax.annotate("", xy=(1.0e-5, 3.0), xytext=(1.0e-5, 1.4),
                arrowprops=dict(arrowstyle="->", color="#1a5276"))

    # Moon segment and Cassini plateau.
    ax.plot([9.5565e7, 3.8226e8], [anchors[5]["beta_T_max"]] * 2,
            color="#1a5276", linewidth=3, alpha=0.55)
    ax.plot([1.496e11, 3.0e12], [cassini_beta] * 2,
            color="#6c3483", linewidth=3, alpha=0.7)
    ax.annotate("Cassini, longue portée", (2.0e11, cassini_beta),
                textcoords="offset points", xytext=(4, 8), fontsize=8)

    for beta, style in [(0.30, "-"), (0.01, ":")]:
        ax.axhline(beta, color="0.25", linewidth=1.1, linestyle=style)
        ax.text(1.3e-6, beta * 1.25, "beta_T = " + str(beta).replace(".", ","),
                fontsize=8)

    ax.set_xlim(1.0e-6, 3.0e12)
    ax.set_ylim(1.0e-7, 3.0)
    ax.set_xlabel(r"portée de Yukawa $\lambda_Y=1/(\sqrt{2}\mu)$ [m]")
    ax.set_ylabel(r"$\beta_T$")
    ax.set_title("Carte des paramètres GravityLink, fond condensé")
    ax.grid(alpha=0.25, which="both")
    ax.legend(fontsize=8, loc="lower left")

    top = ax.twiny()
    tick_lambda = [1e-5, 1e-3, 1e-1, 10.0, 1e3, 1e5, 1e7, 1e9, 1e11]
    top.set_xscale("log")
    top.set_xlim(ax.get_xlim())
    top.set_xticks(tick_lambda)
    top.set_xticklabels([
        ("%.0e" % (hbar_c_ev_m / (math.sqrt(2.0) * lam))).replace("e-0", "e-").replace("e+0", "e")
        for lam in tick_lambda
    ], fontsize=7)
    top.set_xlabel(r"$\mu$ [eV]", fontsize=9)
    save(fig, out / "fig7_parameter_map.png")

    return {
        "definition": "lambda_Y = 1/(sqrt(2) mu); alpha_Y = 2 beta_T^2; beta_T_max = sqrt(alpha_max/2)",
        "anchors": anchors,
        "cassini_long_range_beta_T_max": cassini_beta,
        "short_range_crossings_lee_ke_interpolation": [
            crossing_short(0.30), crossing_short(0.10), crossing_short(0.01)
        ],
        "windows": {
            "beta_T_0p30": "lambda_Y below about 110 um on the Lee-Ke interpolation",
            "beta_T_0p01": "lambda_Y below about 7 mm, or schematic geophysical window",
            "beta_T_0p001": "short range, or long range below the Cassini plateau",
            "earth_planetary_scale": "beta_T of order 4e-6 or below",
        },
    }



def fig_lab_protocol(out, seed):
    # Benchmark from the short-range window of version 0.4.
    beta_t = 0.10
    lambda_y = 200.0e-6
    z_residue = 0.68
    alpha_phi = 2.0 * beta_t**2 * z_residue
    alpha_y = 2.0 * beta_t**2
    ring_period = 8.0 * lambda_y
    k_ring = 2.0 * math.pi / ring_period
    hbar_c_ev_m = 1.973269804e-7
    mu_ev = hbar_c_ev_m / (math.sqrt(2.0) * lambda_y)

    s = np.linspace(52.0e-6, 3.0e-3, 49)
    sigma_geo = 30.0e-6
    envelope = np.exp(-(s - s[0]) / 500.0e-6)

    def osc_template(k):
        return envelope * (-(np.cos(k * s) + k * s * np.sin(k * s))
                           * math.exp(-0.5 * (k * sigma_geo) ** 2))

    def yuk_template(lam):
        return envelope * (1.0 + s / lam) * np.exp(-s / lam)

    # Nuisance basis: constant offset and Newtonian calibration scale.
    nuisance = np.column_stack([np.ones_like(s), envelope])

    def project(v):
        coef = np.linalg.lstsq(nuisance, v, rcond=None)[0]
        return v - nuisance @ coef

    signal_osc = project(alpha_phi * osc_template(k_ring))
    signal_yuk = project(alpha_y * yuk_template(lambda_y)
                         / (1.0 + (sigma_geo / lambda_y) ** 2))

    periods = np.logspace(math.log10(100.0e-6), math.log10(10.0e-3), 240)
    lambdas = np.logspace(math.log10(5.0e-6), math.log10(5.0e-3), 240)
    osc_grid = np.array([project(osc_template(2.0 * math.pi / p)) for p in periods])
    yuk_grid = np.array([project(yuk_template(l)) for l in lambdas])

    def best_residual_norm(signal, grid):
        denom = np.sum(grid * grid, axis=1)
        amp = grid @ signal / denom
        resid2 = np.sum(signal**2) - amp**2 * denom
        i = int(np.argmin(resid2))
        return float(math.sqrt(max(resid2[i], 0.0))), float(amp[i]), i

    resid_osc, amp_yuk_on_osc, i_yuk = best_residual_norm(signal_osc, yuk_grid)
    resid_yuk, amp_osc_on_yuk, i_osc = best_residual_norm(signal_yuk, osc_grid)

    def best_chi2(data, grid, eps):
        denom = np.sum(grid * grid, axis=1)
        gain = (grid @ data) ** 2 / denom
        return float((np.sum(data**2) - np.max(gain)) / eps**2)

    rng = np.random.default_rng(seed + 505)
    monte_carlo = []
    for eps in [0.003, 0.001, 0.0005]:
        row = {"eps_per_point": eps}
        for name, signal in [("oscillating", signal_osc), ("yukawa", signal_yuk)]:
            correct = 0
            margins = []
            trials = 300
            for _ in range(trials):
                data = signal + rng.normal(0.0, eps, len(s))
                chi_osc = best_chi2(data, osc_grid, eps)
                chi_yuk = best_chi2(data, yuk_grid, eps)
                predicted = "oscillating" if chi_osc < chi_yuk else "yukawa"
                correct += int(predicted == name)
                margins.append(chi_yuk - chi_osc if name == "oscillating"
                               else chi_osc - chi_yuk)
            row[name] = {
                "correct_fraction": correct / trials,
                "median_delta_chi2_margin": float(np.median(margins)),
            }
        monte_carlo.append(row)

    # Absolute scale, order of magnitude only: two 10 mg masses,
    # 200 um reference separation, 1 cm torsion arm.
    g_const = 6.67430e-11
    mass = 10.0e-6
    force_ref = g_const * mass**2 / (200.0e-6) ** 2
    torque_ref = force_ref * 0.01
    torque_noise_density = 0.15e-15  # N m / sqrt(Hz), miniature torsion benchmark

    def integration_hours(eps):
        seconds_per_point = (torque_noise_density / (eps * torque_ref)) ** 2
        return seconds_per_point * len(s) / 3600.0

    eps_values = [row["eps_per_point"] for row in monte_carlo]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.8))
    ax = axes[0]
    ax.plot(s * 1e3, signal_osc, color="#7b241c", linewidth=2,
            label="gabarit oscillant")
    ax.plot(s * 1e3, signal_yuk, color="#1a5276", linewidth=2,
            label="gabarit de Yukawa")
    ax.fill_between(s * 1e3, -0.003, 0.003, color="0.5", alpha=0.18,
                    label="bruit par point, eps = 0,003")
    ax.axhline(0.0, color="0.3", linewidth=0.9)
    ax.set_xlabel("séparation source-test [mm]")
    ax.set_ylabel("résidu normalisé")
    ax.set_title("Signaux après projection des nuisances")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    ax = axes[1]
    x = np.arange(len(eps_values))
    width = 0.36
    ax.bar(x - width / 2,
           [100 * row["oscillating"]["correct_fraction"] for row in monte_carlo],
           width, color="#7b241c", label="vrai signal oscillant")
    ax.bar(x + width / 2,
           [100 * row["yukawa"]["correct_fraction"] for row in monte_carlo],
           width, color="#1a5276", label="vrai signal de Yukawa")
    ax.set_xticks(x)
    ax.set_xticklabels(["0,003", "0,001", "0,0005"])
    ax.set_xlabel("bruit relatif par point eps")
    ax.set_ylabel("classification correcte [%]")
    ax.set_ylim(0, 108)
    ax.set_title("Discrimination Monte Carlo, 300 tirages")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8)
    save(fig, out / "fig8_lab_protocol.png")

    return {
        "benchmark": {
            "beta_T": beta_t,
            "lambda_Y_m": lambda_y,
            "mu_eV": mu_ev,
            "ring_period_m": ring_period,
            "alpha_Phi": alpha_phi,
            "alpha_Y": alpha_y,
            "separation_min_m": float(s[0]),
            "separation_max_m": float(s[-1]),
            "n_points": int(len(s)),
            "sigma_geo_m": sigma_geo,
            "nuisance_basis": ["constant offset", "Newtonian calibration envelope"],
        },
        "projected_signal_norms": {
            "oscillating": float(np.linalg.norm(signal_osc)),
            "yukawa": float(np.linalg.norm(signal_yuk)),
        },
        "best_wrong_template_residuals": {
            "oscillating_fitted_by_yukawa": {
                "residual_norm": resid_osc,
                "best_lambda_m": float(lambdas[i_yuk]),
                "best_amplitude": amp_yuk_on_osc,
            },
            "yukawa_fitted_by_oscillating": {
                "residual_norm": resid_yuk,
                "best_period_m": float(periods[i_osc]),
                "best_amplitude": amp_osc_on_yuk,
            },
        },
        "eps_required_5sigma": {
            "detect_oscillating": float(np.linalg.norm(signal_osc) / 5.0),
            "discriminate_oscillating_from_yukawa": resid_osc / 5.0,
            "discriminate_yukawa_from_oscillating": resid_yuk / 5.0,
            "discriminate_both_directions": min(resid_osc, resid_yuk) / 5.0,
        },
        "monte_carlo": monte_carlo,
        "absolute_scale_order_of_magnitude": {
            "mass_each_kg": mass,
            "reference_separation_m": 200.0e-6,
            "torsion_arm_m": 0.01,
            "force_ref_N": force_ref,
            "torque_ref_N_m": torque_ref,
            "torque_noise_density_N_m_sqrtHz": torque_noise_density,
            "integration_hours_total_eps_0p003": integration_hours(0.003),
            "integration_hours_total_eps_0p001": integration_hours(0.001),
            "integration_hours_total_eps_0p0005": integration_hours(0.0005),
        },
    }


def main():
    parser = argparse.ArgumentParser(description="GravityLink illustrative simulation")
    parser.add_argument("--output-dir", default=None, help="Figure directory")
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    here = Path(__file__).resolve().parent
    out = Path(args.output_dir) if args.output_dir else here / "figures"
    out.mkdir(parents=True, exist_ok=True)

    results = {"parameters": {"mu": MU, "lambda": LAMBDA, "alpha": ALPHA, "zeta_damping": ZETA, "a_kernel": A_KERNEL, "M_kernel": M_KERNEL, "beta_T": BETA_T, "seed": args.seed}}
    results["potential"] = fig_dispersion_potential(out)
    results["field"] = fig_field(out, args.seed)
    results["gravity"] = fig_gravity(out)
    results["two_boundary"] = fig_two_boundary(out)
    results["kernel"] = fig_kernel(out)
    results["coupling"] = fig_coupling(out, results["kernel"])
    results["parameter_map"] = fig_parameter_map(out)
    results["lab_protocol"] = fig_lab_protocol(out, args.seed)

    results_path = here / "results.json"
    results_path.write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps(results, indent=2, ensure_ascii=False))
    print("results:", results_path)


if __name__ == "__main__":
    main()
