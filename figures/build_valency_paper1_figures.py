#!/usr/bin/env python3
"""Reproducible standalone figure generator for Gaia DR4 & Multi-Survey False-Positive Traps.

Generates 4 publication-grade 300-DPI colorblind-safe (Okabe-Ito) PNG figures with
all PNG text/time/exif metadata chunks stripped to zero, reading directly from the
public companion evidence tables (VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json)
and plot aggregates (figures/valency_paper1_plot_aggregates_20261228.json) shipped in
this repository (zero external local dependencies).

Usage:
  python figures/build_valency_paper1_figures.py
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import struct
from pathlib import Path
from typing import Any, Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Rectangle
import numpy as np

# Okabe-Ito colorblind-safe palette
C_BLACK = "#111827"
C_ORANGE = "#E69F00"
C_SKY = "#56B4E9"
C_GREEN = "#009E73"
C_YELLOW = "#F0E442"
C_BLUE = "#0072B2"
C_VERMILION = "#D55E00"
C_PURPLE = "#CC79A7"
C_SLATE = "#64748B"
C_LIGHT = "#F8FAFC"

PNG_SIG = b"\x89PNG\r\n\x1a\n"
STRIP_CHUNKS = {b"tEXt", b"iTXt", b"zTXt", b"tIME", b"eXIf"}


def strip_png_metadata(path: Path) -> Tuple[int, List[str]]:
    """Strip all PNG text/time/exif metadata chunks and verify 0 remain."""
    raw = path.read_bytes()
    assert raw[:8] == PNG_SIG, f"Invalid PNG header: {path}"
    out = bytearray(PNG_SIG)
    pos = 8
    removed: List[str] = []
    while pos < len(raw):
        length = struct.unpack(">I", raw[pos : pos + 4])[0]
        ctype = raw[pos + 4 : pos + 8]
        chunk_end = pos + 12 + length
        if ctype in STRIP_CHUNKS:
            removed.append(ctype.decode("ascii", errors="replace"))
        else:
            out.extend(raw[pos:chunk_end])
        pos = chunk_end
    path.write_bytes(bytes(out))

    verify_raw = path.read_bytes()
    pos = 8
    remaining_meta = 0
    while pos < len(verify_raw):
        length = struct.unpack(">I", verify_raw[pos : pos + 4])[0]
        ctype = verify_raw[pos + 4 : pos + 8]
        if ctype in STRIP_CHUNKS:
            remaining_meta += 1
        pos += 12 + length
    assert remaining_meta == 0, f"Residual PNG metadata chunks in {path}: {remaining_meta}"
    return len(verify_raw), removed


def configure_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.8,
        "axes.titlesize": 10.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.8,
        "axes.linewidth": 1.05,
        "xtick.labelsize": 9.0,
        "ytick.labelsize": 9.0,
        "xtick.major.width": 0.95,
        "ytick.major.width": 0.95,
        "legend.fontsize": 8.2,
        "legend.framealpha": 0.96,
        "legend.edgecolor": "#CBD5E1",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "grid.color": "#E2E8F0",
        "grid.linewidth": 0.75,
        "grid.linestyle": "--",
    })


def save_clean(fig: plt.Figure, out_path: Path) -> Dict[str, Any]:
    fig.savefig(out_path, dpi=300, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)
    n_bytes, removed = strip_png_metadata(out_path)
    sha = hashlib.sha256(out_path.read_bytes()).hexdigest()
    return {
        "file": out_path.name,
        "bytes": n_bytes,
        "sha256": sha,
        "stripped_chunks": removed,
        "remaining_text_chunks": 0,
    }


def eq1_dg_bright(db_mag: np.ndarray, f_band: float) -> np.ndarray:
    """Color-dependent Eq. (1) predicted |Delta G| for a brightening prism excursion |Delta band|."""
    return 2.5 * np.log10(1.0 + f_band * (10.0 ** (0.4 * db_mag) - 1.0))


def build_fig1(gaia: Dict[str, Any], out_dir: Path) -> Dict[str, Any]:
    """Figure 1 (v2): Exact transit_id Regime-2/Regime-3 spikes, Eq. (1) color bands, and 18 I/358 real variables."""
    w1 = gaia["weakness_1_exact_transit_id_and_dpac_flag_audit"]
    w2a = gaia["weakness_2_independent_validation_contam_and_color_eq1"]["part_a_triggered_published_real_variables_i358"]

    r2 = w1["three_regime_w1_exact_tid_vs_0p002d_vs_0p15d"]["regime2_hw_clean_keep_bit7"]
    r3 = w1["three_regime_w1_exact_tid_vs_0p002d_vs_0p15d"]["regime3_strict_all_dpac_zero"]
    r2_tid = r2["w1_matching_modes"]["exact_transit_id"]
    r3_tid = r3["w1_matching_modes"]["exact_transit_id"]

    t2_rows = [
        r for r in w1["part1_table2_and_table3_15_stars_exact_transit_id"]
        if r["table_label"].startswith("T2_") and r["table_label"] != "T2_BIT7"
    ]
    t2_b7 = [r for r in t2_rows if r["peak_excursion"]["pass_r2_hw_keep_b7"]]
    t2_b6 = [r for r in t2_rows if r["peak_excursion"]["bit6_prefilter_reject"]]
    assert len(t2_b7) == 7 and len(t2_b6) == 3, f"Expected 7+3 Table 2 rows, got {len(t2_b7)}+{len(t2_b6)}"

    trig_stars = w2a["triggered_stars_table"]
    rescued = w2a["rescued_by_color_eq1_examples"][0]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.8, 6.2), gridspec_kw={"width_ratios": [1.14, 1.04]})
    fig.subplots_adjust(wspace=0.28)

    # --- Panel (a): Exact transit_id |Delta G| (log) vs |Delta BP/RP| (linear) ---
    ax1.axvspan(0.0012, 0.20, ymin=(1.25 - 0.5) / (7.85 - 0.5), ymax=1.0, color=C_VERMILION, alpha=0.07, zorder=1)
    ax1.axvline(0.20, color=C_VERMILION, linestyle="--", linewidth=1.35, zorder=2)
    ax1.axhline(1.25, color=C_SLATE, linestyle=":", linewidth=1.15, zorder=2)

    # Color-dependent Eq. (1) brightening curves + 1:1 achromatic line
    db_grid = np.linspace(0.55, 7.6, 300)
    ax1.plot(db_grid, db_grid, color=C_BLACK, linestyle="-.", linewidth=1.25, alpha=0.72, zorder=2,
             label="1:1 achromatic (|dG| = |dBP/RP|)")
    ax1.plot(eq1_dg_bright(db_grid, 0.50), db_grid, color=C_BLUE, linestyle="-", linewidth=1.6, zorder=3,
             label=r"Eq. (1) $f_{\mathrm{band}}=0.50$ (G2/A0)")
    ax1.plot(eq1_dg_bright(db_grid, 0.22), db_grid, color=C_SKY, linestyle="--", linewidth=1.5, zorder=3,
             label=r"Eq. (1) $f_{\mathrm{BP}}=0.22$ (M4 red)")
    ax1.plot(eq1_dg_bright(db_grid, 0.0064), db_grid, color=C_PURPLE, linestyle=":", linewidth=1.8, zorder=3,
             label=r"Eq. (1) $f_{\mathrm{BP}}=0.0064$ (Mira BP-RP=6.0)")

    # Regime 2 P10-P90 box & median/IQR (N=10,974 exact transit_id matched)
    qg2 = r2_tid["abs_delta_g_quantiles"]
    qb2 = r2["spike_amplitude_quantiles"]
    ax1.add_patch(
        Rectangle(
            (qg2["p10"], qb2["p10"]),
            qg2["p90"] - qg2["p10"],
            qb2["p90"] - qb2["p10"],
            facecolor=C_ORANGE,
            edgecolor=C_VERMILION,
            alpha=0.22,
            linewidth=1.15,
            zorder=3,
            label="Regime 2 P10-P90 (N=10,974; 98.88% <0.20)",
        )
    )
    ax1.errorbar(
        [qg2["median"]],
        [qb2["median"]],
        xerr=[[qg2["median"] - qg2["p25"]], [qg2["p75"] - qg2["median"]]],
        yerr=[[qb2["median"] - qb2["p25"]], [qb2["p75"] - qb2["median"]]],
        fmt="D",
        color=C_VERMILION,
        markersize=6.2,
        capsize=3.2,
        elinewidth=1.5,
        zorder=5,
    )

    # Regime 3 P10-P90 box & median/IQR (N=50 Bit 6/7/hw=0)
    qg3 = r3_tid["abs_delta_g_quantiles"]
    qb3 = r3["spike_amplitude_quantiles"]
    ax1.add_patch(
        Rectangle(
            (qg3["p10"], qb3["p10"]),
            qg3["p90"] - qg3["p10"],
            qb3["p90"] - qb3["p10"],
            facecolor=C_PURPLE,
            edgecolor=C_BLACK,
            alpha=0.35,
            linewidth=1.1,
            zorder=4,
            label="Regime 3 (Bit 6/7/hw=0) P10-P90 (N=50; 98.0% <0.20)",
        )
    )
    ax1.scatter([qg3["median"]], [qb3["median"]], s=48, color=C_PURPLE, edgecolor=C_BLACK, linewidth=0.8, marker="P", zorder=6)

    # Table 2 public spikes split transparently by Bit-7-only (7/10) vs Bit-6 (3/10)
    b7_x = [max(abs(r["peak_excursion"]["match_exact_transit_id"]["delta_g_mag"]), 0.002) for r in t2_b7]
    b7_y = [abs(r["peak_excursion"]["delta_band_mag"]) for r in t2_b7]
    b6_x = [max(abs(r["peak_excursion"]["match_exact_transit_id"]["delta_g_mag"]), 0.002) for r in t2_b6]
    b6_y = [abs(r["peak_excursion"]["delta_band_mag"]) for r in t2_b6]
    ax1.scatter(b7_x, b7_y, s=62, color=C_VERMILION, edgecolor="white", linewidth=0.75, marker="o", zorder=6,
                label="Table 2 hw-clean Bit-7-only spikes (7/10)")
    ax1.scatter(b6_x, b6_y, s=60, color=C_SLATE, edgecolor=C_BLACK, linewidth=0.75, marker="^", zorder=6,
                label="Table 2 pre-filter Bit-6 spikes (3/10)")

    # Triggered I/358 real variables (preserved peak epochs + rescued extreme-red Mira)
    var_x, var_y = [], []
    for s in trig_stars:
        pk = s["peak_triggered_epoch"]
        if pk.get("delta_g_mag") is not None and pk.get("color_eq1_decision") == "PRESERVED":
            var_x.append(max(abs(pk["delta_g_mag"]), 0.002))
            var_y.append(abs(pk["delta_band_mag"]))
    ax1.scatter(var_x, var_y, s=130, color=C_GREEN, edgecolor=C_BLACK, linewidth=0.75, marker="*", zorder=7,
                label="Triggered I/358 variables (preserved peaks)")
    ax1.scatter([abs(rescued["delta_g_mag"])], [abs(rescued["delta_band_mag"])], s=110, color=C_YELLOW,
                edgecolor=C_PURPLE, linewidth=1.35, marker="D", zorder=8,
                label="Mira rescued by color Eq. (1) (f_BP=0.0064)")

    ax1.annotate(
        "DR4 6881224360577942272\nBP -7.10, dG +0.095 (Bit 6)",
        xy=(0.0953, 7.0995),
        xytext=(0.30, 6.82),
        fontsize=7.8,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#F8FAFC", edgecolor=C_SLATE, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=1.1),
        zorder=9,
    )
    ax1.annotate(
        "DR4 6080590023647653504\nRP -5.99, dG -0.010\n(hw-clean, Bit 7 only)",
        xy=(0.0102, 5.9855),
        xytext=(0.0018, 6.72),
        fontsize=7.7,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#FFF7ED", edgecolor=C_VERMILION, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=C_VERMILION, lw=1.1),
        zorder=9,
    )
    ax1.annotate(
        "Rescued Mira (BP-RP = +6.04)\nBP -1.59, dG +0.011 -> PASS\n(Eq. 1 |dG_pred| = 0.023)",
        xy=(0.0113, 1.5879),
        xytext=(0.0017, 4.35),
        fontsize=7.6,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#FDF4FF", edgecolor=C_PURPLE, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.1, connectionstyle="arc3,rad=-0.12"),
        zorder=9,
    )
    ax1.annotate(
        "I/358 variable hosts\n(CV, ECL, Mira, RR:\ndG tracks Eq. 1)",
        xy=(1.71, 2.00),
        xytext=(1.15, 0.72),
        fontsize=7.8,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#ECFDF5", edgecolor=C_GREEN, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.1),
        zorder=9,
    )
    ax1.text(0.225, 4.82, "0.20 mag\nG guard", fontsize=7.9, color=C_VERMILION, fontweight="bold", va="center")

    ax1.set_xscale("log")
    ax1.set_xlim(0.0013, 9.5)
    ax1.set_ylim(0.50, 7.85)
    ax1.set_xlabel(r"Exact-transit_id 9-CCD Gaia $|\Delta G|$ (mag, log scale)")
    ax1.set_ylabel(r"Same-Transit Prism Excursion $|\Delta\mathrm{BP}|$ or $|\Delta\mathrm{RP}|$ (mag)")
    ax1.set_title("(a) Exact-transit_id Focal-Plane Plane & Eq. (1) Color Bands", pad=10)
    ax1.grid(True, which="major", alpha=0.55)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.49, -0.15), ncol=2, frameon=True, fontsize=7.5)

    # --- Panel (b): Triggered I/358 Variable Hosts: Common Matched-Denominator (N=285) Eq. (1) vs. Dropping Bit 7 ---
    s_all = w2a["summary_all_triggered_epochs_hw_clean"]
    s_iso = w2a["summary_isolated_triggered_epochs_hw_clean"]
    by_cls = w2a["summary_by_variable_class"]

    groups = [
        ("All Matched\n(N=285)", s_all["color_eq1_preservation_rate"] * 100.0,
         (1.0 - s_all["frac_tid_matched_bit7_censored"]) * 100.0, "93.7%\n(267/285)", "44.2%\n(126/285)"),
        ("Isolated\n(N=129)", s_iso["color_eq1_preservation_rate"] * 100.0,
         (1.0 - s_iso["frac_tid_matched_bit7_censored"]) * 100.0, "86.0%\n(111/129)", "34.9%\n(45/129)"),
        ("ECL_DEEP\n(N=21*)", by_cls["ECL_DEEP"]["all_triggered_epochs"]["color_eq1_preservation_rate"] * 100.0,
         (1.0 - by_cls["ECL_DEEP"]["all_triggered_epochs"]["frac_tid_matched_bit7_censored"]) * 100.0,
         "85.7%\n(18/21*)", "0.0%\n(0/21)"),
        ("CV Hosts\n(N=156)", by_cls["CV"]["all_triggered_epochs"]["color_eq1_preservation_rate"] * 100.0,
         (1.0 - by_cls["CV"]["all_triggered_epochs"]["frac_tid_matched_bit7_censored"]) * 100.0, "92.9%\n(145/156)", "24.4%\n(38/156)"),
        ("Mira / LPV\n(N=104)", by_cls["LPV_MIRA"]["all_triggered_epochs"]["color_eq1_preservation_rate"] * 100.0,
         (1.0 - by_cls["LPV_MIRA"]["all_triggered_epochs"]["frac_tid_matched_bit7_censored"]) * 100.0, "99.0%\n(103/104)", "84.6%\n(88/104)"),
    ]

    x = np.arange(len(groups))
    w = 0.36
    gap = 0.04
    eq1_vals = [g[1] for g in groups]
    b7_vals = [g[2] for g in groups]

    ax2.bar(x - (w + gap) / 2, eq1_vals, width=w, color=C_GREEN, edgecolor=C_BLACK, linewidth=0.85, zorder=4,
            label="Retained by color-dependent Eq. (1) same-transit_id G (matched set)")
    ax2.bar(x + (w + gap) / 2, b7_vals, width=w, color=C_VERMILION, edgecolor=C_BLACK, linewidth=0.85, zorder=4,
            label="Retained if DPAC phot_ccd_proc Bit 7 is dropped (same matched set)")

    for xi, (_, v1, v2, l1, l2) in zip(x, groups):
        ax2.text(xi - (w + gap) / 2, v1 + 1.6, l1, ha="center", va="bottom", fontsize=6.6, color="#065F46",
                 fontweight="bold", zorder=10)
        ax2.text(xi + (w + gap) / 2, max(v2, 0.0) + 1.6, l2, ha="center", va="bottom", fontsize=6.5, color=C_VERMILION,
                 fontweight="bold", zorder=10)

    ax2.set_xticks(x)
    ax2.set_xticklabels([g[0] for g in groups], fontsize=8.3)
    ax2.set_xlim(-0.56, len(groups) - 0.44)
    ax2.set_ylim(0, 144)
    ax2.set_yticks([0, 20, 40, 60, 80, 100])
    ax2.set_ylabel("Matched Triggered Epochs Retained (%)")
    ax2.set_title("(b) I/358 Variable-Host Retention (Common Matched N=285)", pad=10)
    ax2.grid(True, axis="y", alpha=0.55)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.50, -0.15), ncol=1, frameon=True, fontsize=7.6)

    ax2.text(
        0.50,
        0.975,
        "*ECL_DEEP (N=21): 18/18 dimming minima retained (all 18 carry Bit 7);\n"
        "3/21 flagged are brightening excursions (|dG_tid| <= 0.009 mag; unconfirmed).\n"
        "Common matched N=285 (full triggered N=292: 163/292 = 55.8% Bit 7).\n"
        "15k cohort: Reg. 2 = 98.88% flat <0.20; Reg. 3 (Bit 6/7/hw=0) = 98.00% flat.",
        transform=ax2.transAxes,
        ha="center",
        va="top",
        fontsize=7.1,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.25", facecolor=C_LIGHT, edgecolor="#CBD5E1", lw=0.9),
        zorder=11,
    )

    fig.suptitle(
        "Gaia DR4 Same-Transit Prism-Veto Closure: 15,000-Star Cohort & I/358 Variable Hosts",
        fontsize=12.0,
        fontweight="bold",
        y=1.01,
    )
    return save_clean(fig, out_dir / "fig1_gaia_dr4_same_transit_prism_veto.png")


def build_fig2(tzw: Dict[str, Any], agg: Dict[str, Any], out_dir: Path) -> Dict[str, Any]:
    """Figure 2 (v2): S110 pointing recovery, live S64 15x15 bleed-column diff image, & 60-90\" PRF wings."""
    w12 = tzw["closures"]["W12"]
    w14 = tzw["closures"]["W14"]
    w8 = tzw["closures"]["W8"]
    s64_img = agg["tess_s64_ffi795003_15x15"]

    fig = plt.figure(figsize=(16.2, 6.0))
    gs = GridSpec(2, 3, figure=fig, width_ratios=[1.12, 1.08, 1.08], height_ratios=[1.0, 1.0], wspace=0.34, hspace=0.46)
    ax1 = fig.add_subplot(gs[:, 0])
    ax2 = fig.add_subplot(gs[:, 1])
    ax3a = fig.add_subplot(gs[0, 2])
    ax3b = fig.add_subplot(gs[1, 2])

    # --- Panel (a): S110 Pointing Recovery & S64 Bleed-Free Recovery ---
    ev6200 = w12["events"][1]
    ev6201 = w12["events"][2]
    cases = [
        ("S110 Cam 2-4\nDR4 5909... (Q=0)\nWCS shift 2.20 px", 0.270, 0.048,
         "Raw 0.270x; 122.9\" ctrl\n0.048x (common-mode)", C_SLATE),
        ("S110 Cam 1-4\nBTJD 4360.275\nWCS +2.04 px", ev6200["raw_relative_flux_r1p5"],
         ev6200["model_shift_and_amplitude"]["recovered_amplitude_scale"],
         f"Raw 0.127x -> {ev6200['model_shift_and_amplitude']['recovered_amplitude_scale']:.3f}x\n(7x7 PSF Q: {ev6200['model_attenuation_only']['chi2_Q']:.0f}->{ev6200['model_shift_and_amplitude']['chi2_Q']:.0f})", C_BLUE),
        ("S110 Cam 1-4\nBTJD 4360.277\nWCS +2.28 px", ev6201["raw_relative_flux_r1p5"],
         ev6201["model_shift_and_amplitude"]["recovered_amplitude_scale"],
         f"Raw 0.064x -> {ev6201['model_shift_and_amplitude']['recovered_amplitude_scale']:.3f}x\n(7x7 PSF Q: {ev6201['model_attenuation_only']['chi2_Q']:.0f}->{ev6201['model_shift_and_amplitude']['chi2_Q']:.0f})", C_BLUE),
        ("S64 Cam 3-1\nFFIINDEX 795003\nDR4 5233... (Q=0)",
         w14["exact_ffi_event"]["original_reported_unmasked_annulus_failure"]["event_relative_flux"],
         w14["independent_bleed_free_background_recovery"]["ffiindex_795003_relative_flux_by_estimator"]["robust_2d_tilted_plane_quiet_outer"],
         "4/4 bleed-free bg:\n1.002-1.010x (flat)", C_GREEN),
    ]
    y_idx = np.arange(len(cases))[::-1]
    h = 0.34
    for i, (yi, (lbl, raw_v, rec_v, note, rcol)) in enumerate(zip(y_idx, cases)):
        ax1.barh(yi + h / 2, raw_v, height=h, color=C_VERMILION, edgecolor=C_BLACK, linewidth=0.8,
                 label="Raw / unmasked aperture (Q=0)" if i == 0 else None)
        ax1.barh(yi - h / 2, rec_v, height=h, color=rcol, edgecolor=C_BLACK, linewidth=0.8,
                 label="7x7 shifted PSF / bleed-free recovery" if i == 1 else (
                     "122.9\" same-FFI control (common-mode)" if i == 0 else (
                         "Bleed-free S64 background (4/4)" if i == 3 else None)))
        if raw_v >= 0:
            ax1.text(1.06, yi, note, va="center", ha="left", fontsize=7.6, color=C_BLACK)
        else:
            ax1.text(1.06, yi - h / 2, note, va="center", ha="left", fontsize=7.6, color="#065F46", fontweight="bold")
            ax1.text(-0.08, yi + h / 2 + 0.19, "-1.29x (-8,698 e-/s)", va="bottom", ha="right",
                     fontsize=7.6, color=C_VERMILION, fontweight="bold")

    ax1.axvline(1.0, color=C_GREEN, linestyle="--", linewidth=1.25, zorder=2)
    ax1.axvline(0.0, color=C_BLACK, linestyle="-", linewidth=0.95, zorder=2)
    ax1.axhline(0.50, color=C_SLATE, linestyle=":", linewidth=1.0, alpha=0.8)
    ax1.set_yticks(y_idx)
    ax1.set_yticklabels([c[0] for c in cases], fontsize=8.0)
    ax1.set_xlim(-1.55, 2.75)
    ax1.set_xticks([-1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5])
    ax1.set_ylim(-0.55, 3.60)
    ax1.set_xlabel(r"Relative Flux ($F / F_{\mathrm{median}}$) on Q = 0 Cadences")
    ax1.set_title("(a) S110 Pointing & S64 Bleed Recovery", pad=10)
    ax1.grid(True, axis="x", alpha=0.55)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.45, -0.15), ncol=1, fontsize=7.5, frameon=True)

    # --- Panel (b): Live S64 15x15 Diff Image (FFIINDEX 795003) + Bleed Column Contour ---
    med15 = np.asarray(s64_img["median_image_e_per_s_int"], dtype=float)
    diff15 = np.asarray(s64_img["diff_ffi795003_minus_adj_e_per_s_int"], dtype=float)
    tx, ty = s64_img["target_wcs_xy_px"]

    im = ax2.imshow(
        diff15,
        origin="lower",
        cmap="RdBu_r",
        norm=SymLogNorm(linthresh=150.0, linscale=0.6, vmin=-12000.0, vmax=12000.0),
        interpolation="nearest",
        aspect="equal",
    )
    # Contour of saturated vertical bleed columns (>20,000 e-/s in median frame)
    ax2.contour(med15, levels=[20000.0], colors=[C_YELLOW], linewidths=1.5, linestyles="-", origin="lower")

    # 3x3 target aperture & quiet right-half sky box
    ax2.add_patch(Rectangle((5.5, 5.5), 3.0, 3.0, fill=False, edgecolor=C_GREEN, linewidth=2.0, zorder=5))
    ax2.add_patch(Rectangle((9.5, -0.45), 4.95, 14.9, fill=False, edgecolor=C_SKY, linewidth=1.5, linestyle="--", zorder=4))
    ax2.scatter([tx], [ty], s=105, marker="*", color=C_GREEN, edgecolor=C_BLACK, linewidth=0.7, zorder=6)

    # Annotations on key pixels (bleed-tip jump at y=8..9, x=5 & target 3x3)
    ax2.annotate(
        "Bleed-tip step +1 px\n(y=8,x=5): -10,867\n(y=9,x=5): +11,909 e-/s",
        xy=(5.0, 9.0),
        xytext=(5.4, 12.1),
        fontsize=7.3,
        color=C_BLACK,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFF7ED", edgecolor=C_VERMILION, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=C_VERMILION, lw=1.2),
        zorder=8,
    )
    ax2.annotate(
        "108,588 e-/s\nsaturated bleed\n(x=4..5, 2 px W)",
        xy=(4.5, 2.5),
        xytext=(0.1, 12.2),
        fontsize=7.1,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.20", facecolor="#FEFCE8", edgecolor=C_ORANGE, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.15),
        zorder=8,
    )
    ax2.annotate(
        "Target 3x3\n+1.4 e-/s (+0.009%)",
        xy=(7.06, 7.28),
        xytext=(7.3, 1.3),
        fontsize=7.2,
        color=C_BLACK,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#ECFDF5", edgecolor=C_GREEN, lw=0.95),
        arrowprops=dict(arrowstyle="->", color=C_GREEN, lw=1.2),
        zorder=8,
    )
    ax2.text(12.0, 7.0, "Bleed-free\nquiet sky\n1.002-1.010x", ha="center", va="center",
             fontsize=7.2, color=C_BLUE, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor=C_SKY, alpha=0.92, lw=0.85))

    ax2.set_xlim(-0.5, 14.5)
    ax2.set_ylim(-0.5, 14.5)
    ax2.set_xticks([0, 3, 6, 9, 12, 14])
    ax2.set_yticks([0, 3, 6, 9, 12, 14])
    ax2.set_xlabel("Cutout Pixel x (21\"/px)")
    ax2.set_ylabel("Cutout Pixel y (21\"/px)")
    ax2.set_title("(b) Live S64 15x15 Diff (FFIINDEX 795003)", pad=10)
    cbar = fig.colorbar(im, ax=ax2, orientation="horizontal", fraction=0.055, pad=0.16, aspect=26)
    cbar.set_ticks([-10000, -1000, -100, 0, 100, 1000, 10000])
    cbar.set_ticklabels(["-10k", "-1k", "-100", "0", "+100", "+1k", "+10k"])
    cbar.set_label("Adjacent-Cadence Diff Flux (e-/s/px, symlog)", fontsize=8.0)
    cbar.ax.tick_params(labelsize=7.5)

    # --- Panel (c1): 60-90" PRF Wing Flux Contamination (3x3 vs 5x5) ---
    t73 = w8["targets"]["5941474521131025280"]["psf_aperture_contamination_grid"]
    t60 = w8["targets"]["5918313308663884928"]["psf_aperture_contamination_grid"]

    # Compare Core+Halo 0deg, Moffat beta=2.5 0deg, Moffat beta=2.0 45deg
    cats_c1 = [
        ("73.3\" rival\n(dG=-0.04)\nCore+Halo", t73["tess_core_halo_empirical"]["cardinal_0deg"]["3x3_63as"]["rival_wing_frac_of_aperture_pct"],
         t73["tess_core_halo_empirical"]["cardinal_0deg"]["5x5_105as"]["rival_wing_frac_of_aperture_pct"]),
        ("73.3\" rival\nMoffat b=2.5\n(0-45 deg)", t73["moffat_beta2p5_fwhm2p0"]["cardinal_0deg"]["3x3_63as"]["rival_wing_frac_of_aperture_pct"],
         t73["moffat_beta2p5_fwhm2p0"]["diagonal_45deg"]["5x5_105as"]["rival_wing_frac_of_aperture_pct"]),
        ("60.0\" neigh.\n(dG=+0.59)\nCore+Halo", t60["tess_core_halo_empirical"]["cardinal_0deg"]["3x3_63as"]["rival_wing_frac_of_aperture_pct"],
         t60["tess_core_halo_empirical"]["cardinal_0deg"]["5x5_105as"]["rival_wing_frac_of_aperture_pct"]),
        ("60.0\" neigh.\nMoffat b=2.5\n(0-45 deg)", t60["moffat_beta2p5_fwhm2p0"]["cardinal_0deg"]["3x3_63as"]["rival_wing_frac_of_aperture_pct"],
         t60["moffat_beta2p5_fwhm2p0"]["diagonal_45deg"]["5x5_105as"]["rival_wing_frac_of_aperture_pct"]),
    ]
    xc = np.arange(len(cats_c1))
    wc = 0.36
    v3 = [c[1] for c in cats_c1]
    v5 = [c[2] for c in cats_c1]
    ax3a.bar(xc - wc / 2, v3, width=wc, color=C_SKY, edgecolor=C_BLACK, linewidth=0.75, label="3x3 ap (63\")")
    ax3a.bar(xc + wc / 2, v5, width=wc, color=C_VERMILION, edgecolor=C_BLACK, linewidth=0.75, label="5x5 ap (105\")")
    for xi, a, b in zip(xc, v3, v5):
        ax3a.text(xi - wc / 2, a + 0.6, f"{a:.1f}%", ha="center", va="bottom", fontsize=7.0, color=C_BLUE, fontweight="bold")
        ax3a.text(xi + wc / 2, b + 0.6, f"{b:.1f}%", ha="center", va="bottom", fontsize=7.0, color=C_VERMILION, fontweight="bold")
    ax3a.set_xticks(xc)
    ax3a.set_xticklabels([c[0] for c in cats_c1], fontsize=7.2)
    ax3a.set_ylim(0, 30.0)
    ax3a.set_ylabel("Wing Flux in Ap (%)")
    ax3a.set_title("(c1) 60-90\" PRF Wing Flux (3x3 vs 5x5)", pad=8, fontsize=10.2)
    ax3a.grid(True, axis="y", alpha=0.55)
    ax3a.legend(loc="upper left", ncol=2, fontsize=7.2, frameon=True)

    # --- Panel (c2): 50% Rival Eclipse Centroid Shift: In-Aperture vs Difference-Image ---
    # Gather min..max ranges across all 5 PSF models & 0/45 deg for 50% rival eclipse
    def cen_range(tdict: Dict[str, Any], ap_key: str, field: str) -> Tuple[float, float]:
        vals = []
        for m in tdict.values():
            for ang in ("cardinal_0deg", "diagonal_45deg"):
                vals.append(m[ang][ap_key]["eclipse_scenarios"]["rival_eclipse_50pct"][field])
        return min(vals), max(vals)

    rows_c2 = [
        ("73.3\" 3x3\nIn-Ap Shift", *cen_range(t73, "3x3_63as", "in_aperture_centroid_shift_px"), C_BLUE),
        ("73.3\" 5x5\nIn-Ap Shift", *cen_range(t73, "5x5_105as", "in_aperture_centroid_shift_px"), C_SKY),
        ("60.0\" 5x5\nIn-Ap Shift", *cen_range(t60, "5x5_105as", "in_aperture_centroid_shift_px"), C_SKY),
        ("73.3\" 3x3/5x5\nDiff-Img Offset",
         min(cen_range(t73, "3x3_63as", "difference_image_centroid_offset_px")[0],
             cen_range(t73, "5x5_105as", "difference_image_centroid_offset_px")[0]),
         max(cen_range(t73, "3x3_63as", "difference_image_centroid_offset_px")[1],
             cen_range(t73, "5x5_105as", "difference_image_centroid_offset_px")[1]),
         C_VERMILION),
        ("60.0\" 3x3/5x5\nDiff-Img Offset",
         min(cen_range(t60, "3x3_63as", "difference_image_centroid_offset_px")[0],
             cen_range(t60, "5x5_105as", "difference_image_centroid_offset_px")[0]),
         max(cen_range(t60, "3x3_63as", "difference_image_centroid_offset_px")[1],
             cen_range(t60, "5x5_105as", "difference_image_centroid_offset_px")[1]),
         C_ORANGE),
    ]
    yc2 = np.arange(len(rows_c2))[::-1]
    ax3b.axvline(0.75, color=C_VERMILION, linestyle="--", linewidth=1.35, zorder=2)
    ax3b.text(0.81, 4.45, "0.75 px screen", fontsize=7.1, color=C_VERMILION, fontweight="bold", va="top")

    for yi, (lbl, lo, hi, col) in zip(yc2, rows_c2):
        ax3b.plot([lo, hi], [yi, yi], color=col, linewidth=5.5, solid_capstyle="round", zorder=4)
        ax3b.scatter([lo, hi], [yi, yi], s=26, color=col, edgecolor=C_BLACK, linewidth=0.5, zorder=5)
        ax3b.text(hi + 0.05, yi, f"{lo:.2f}-{hi:.2f}", va="center", ha="left", fontsize=6.6, color=C_BLACK,
                  fontweight="bold",
                  bbox=dict(boxstyle="square,pad=0.05", facecolor="white", edgecolor="none", alpha=0.82), zorder=6)

    ax3b.set_yticks(yc2)
    ax3b.set_yticklabels([r[0] for r in rows_c2], fontsize=7.2)
    ax3b.set_xlim(0.0, 3.25)
    ax3b.set_ylim(-0.6, 4.65)
    ax3b.set_xlabel("Centroid Shift / Offset on 50% Rival Eclipse (px)")
    ax3b.set_title("(c2) In-Aperture Blindness vs. Diff-Image Veto", pad=8, fontsize=10.2)
    ax3b.grid(True, axis="x", alpha=0.55)

    fig.suptitle(
        "TESS Instrumental Traps: S110 Pointing Dips, S64 Bleed Column, & 60-90\" PRF Wing Crowding",
        fontsize=12.1,
        fontweight="bold",
        y=1.01,
    )
    return save_clean(fig, out_dir / "fig2_tess_s109_s110_shared_shutter_and_wings.png")


def build_fig3(gaia: Dict[str, Any], agg: Dict[str, Any], out_dir: Path) -> Dict[str, Any]:
    """Figure 3 (v2): Trap 3 exact 32/678 NULL-ruwe ASA recovery & Trap 4 live joint Bit 20 & valid=True RVS audit."""
    w7 = gaia["weakness_7_rvs_joint_bit20_and_rv_validity_flag"]
    w9 = gaia["weakness_9_epoch_matched_100k_permutations"]
    w10 = gaia["weakness_10_orbital_689_678_cohort_provenance_and_trap3_erratum"]["trap3_exact_null_ruwe_correction"]

    asa_pts = np.asarray(agg["pillar_3_asa_empirical_689_harm_fmp_nullruwe"], dtype=float)
    rvs_pts = np.asarray(agg["pillar_4_rvs_unseen_678_fspec_fast_b20_inv"], dtype=float)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 6.0), gridspec_kw={"width_ratios": [1.0, 1.08]})
    fig.subplots_adjust(wspace=0.28)

    # --- Panel (a): Trap 3 all_source_astrometry recovery across 689 pure-Orbital sources ---
    harm = asa_pts[:, 0]
    fmp = asa_pts[:, 1]
    is_null = asa_pts[:, 2] > 0.5

    clean_m = (fmp == 0) & (harm < 0.20)
    harm_only_m = (fmp == 0) & (harm >= 0.20)
    fmp_null_m = (fmp > 0) & is_null
    fmp_fin_m = (fmp > 0) & (~is_null)

    assert int(fmp_null_m.sum()) == 32 and int(fmp_fin_m.sum()) == 3, "ASA NULL-ruwe split mismatch"

    ax1.axvspan(0.20, 1.95, color=C_ORANGE, alpha=0.08, zorder=1)
    ax1.axhspan(0.5, 9.5, color=C_VERMILION, alpha=0.07, zorder=1)
    ax1.axvline(0.20, color=C_ORANGE, linestyle="--", linewidth=1.35, zorder=2)
    ax1.axhline(0.5, color=C_VERMILION, linestyle="--", linewidth=1.25, zorder=2)

    ax1.scatter(harm[clean_m], fmp[clean_m], s=22, color=C_BLUE, alpha=0.45, edgecolor="none", zorder=3,
                label="Clean in ASA (529/689 = 76.78%)")
    ax1.scatter(harm[harm_only_m], fmp[harm_only_m], s=28, color=C_ORANGE, alpha=0.78, edgecolor=C_BLACK, linewidth=0.35, zorder=4,
                label="Harmonic >= 0.20 only (125/689 = 18.14%)")
    ax1.scatter(harm[fmp_null_m], fmp[fmp_null_m], s=58, color=C_VERMILION, alpha=0.95, edgecolor=C_BLACK, linewidth=0.65, marker="D", zorder=5,
                label="NULL-ruwe silent-zero fmp > 0 (32/678 = 4.72%)")
    ax1.scatter(harm[fmp_fin_m], fmp[fmp_fin_m], s=66, color=C_PURPLE, alpha=0.95, edgecolor=C_BLACK, linewidth=0.75, marker="^", zorder=6,
                label="Finite-ruwe fmp > 0 (3/11; total 35/689 = 5.08%)")

    ax1.text(
        0.02,
        9.10,
        f"Exact NULL-ruwe: {w10['null_gs_ruwe_678_subset']['asa_fmp_gt_0']}/678 (4.72%, 95% CI 3.25-6.60%)\n"
        f"Full 689 cohort: {w10['all_689_orbits']['asa_fmp_gt_0']}/689 (5.08%) fmp>0; "
        f"{w10['all_689_orbits']['union_fmp_or_harm20']}/689 (23.22%) union\n"
        f"(153/678 = 22.57% NULL-ruwe union; 7.18M NSS hard-zeroed)",
        fontsize=7.6,
        color=C_BLACK,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.28", facecolor=C_LIGHT, edgecolor="#CBD5E1", lw=0.95),
        va="top",
    )
    ax1.annotate(
        "DR4 5948737826222192384\nASA fmp = 7, harm = 0.48\n(gaia_source fmp = 0)",
        xy=(0.480, 7.0),
        xytext=(0.95, 6.45),
        fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#FFF7ED", edgecolor=C_VERMILION, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=C_VERMILION, lw=1.15),
        zorder=7,
    )
    ax1.annotate(
        "DR4 4098435025717100672\nfmp = 3, harm = 0.62",
        xy=(0.620, 3.0),
        xytext=(0.98, 4.75),
        fontsize=7.9,
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#FFF7ED", edgecolor=C_VERMILION, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=C_VERMILION, lw=1.15),
        zorder=7,
    )
    ax1.annotate(
        "3 finite-ruwe fmp = 1\n(harm = 0.62, 1.02, 1.86)",
        xy=(1.86, 1.0),
        xytext=(1.05, 2.75),
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#FDF4FF", edgecolor=C_PURPLE, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.15),
        zorder=7,
    )

    ax1.set_xlim(-0.05, 1.95)
    ax1.set_ylim(-0.55, 9.45)
    ax1.set_xlabel("all_source_astrometry  ipd_gof_harmonic_amplitude")
    ax1.set_ylabel("all_source_astrometry  ipd_frac_multi_peak (%)")
    ax1.set_title("(a) Trap 3: Exact NULL-ruwe Silent-Zero Recovery via ASA", pad=10)
    ax1.grid(True, alpha=0.55)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.49, -0.15), ncol=1, fontsize=7.8, frameon=True)

    # --- Panel (b): Trap 4 Live Same-Row (Bit 20 & rv_validity_flag==True & inv==0) RVS Audit ---
    f_spec = rvs_pts[:, 0]
    f_ast = rvs_pts[:, 1]
    b20 = rvs_pts[:, 2] > 0
    inv = rvs_pts[:, 3] > 0
    inv_only = (~b20) & inv
    clean_r = (~b20) & (~inv)

    assert int(b20.sum()) == 486 and int(inv_only.sum()) == 8 and int(clean_r.sum()) == 184

    diag_x = np.logspace(-4.6, 2.8, 200)
    ax2.plot(diag_x, diag_x, color=C_GREEN, linestyle="--", linewidth=1.35, zorder=2,
             label=r"1:1 consistency ($f_{M,\mathrm{ast}} = f_{M,\mathrm{spec}}$)")
    ax2.fill_between(diag_x, diag_x * 0.25, diag_x * 4.0, color=C_GREEN, alpha=0.07, zorder=1)

    # Shade high-f_M outlier zone: f_M,spec >= 10 Msun and f_M,ast <= f_M,spec / 10
    ox = np.logspace(1.0, 4.15, 100)
    ax2.fill_between(ox, 0.005, ox / 10.0, color=C_VERMILION, alpha=0.08, zorder=1)
    ax2.axvline(10.0, ymin=0.0, ymax=0.60, color=C_VERMILION, linestyle=":", linewidth=1.15, zorder=2)

    ax2.scatter(f_spec[b20], f_ast[b20], s=26, color=C_VERMILION, alpha=0.55, marker="x", linewidths=1.0, zorder=3,
                label="Bit 20 > 0 (486/678; 435/678 = 64.2% live joint valid)")
    ax2.scatter(f_spec[inv_only], f_ast[inv_only], s=50, color=C_SLATE, alpha=0.92, edgecolor=C_BLACK, linewidth=0.65, marker="^", zorder=5,
                label="inv2048 only (8/678 = 1.2%; 138/678 bitwise total)")
    ax2.scatter(f_spec[clean_r], f_ast[clean_r], s=26, color=C_BLUE, alpha=0.75, edgecolor="white", linewidth=0.35, marker="o", zorder=4,
                label="Clean (184/678 = 27.1%)")

    # Verified live 100%-joint-Bit20 exemplar from W7 (n_valid_true=14, n_bit20_and_valid_true_inv0=14)
    ex = [r for r in w7["table7_per_target_joint_audit"] if r["source_id"] == "5972624437134620416"][0]
    ax2.scatter([ex["f_m_spec_msun"]], [ex["f_m_ast_msun"]], s=145, color=C_YELLOW, edgecolor=C_VERMILION,
                linewidth=1.5, marker="*", zorder=7,
                label="Live joint-valid exemplar (DR4 5972..., 14/14 valid Bit 20)")

    ax2.annotate(
        "DR4 5972624437134620416\nf_spec = 14.96, f_ast = 0.43 M_sun\n14/14 transits: Bit 20 & valid=True & inv=0",
        xy=(ex["f_m_spec_msun"], ex["f_m_ast_msun"]),
        xytext=(0.004, 0.011),
        fontsize=7.5,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#FEFCE8", edgecolor=C_VERMILION, lw=0.95),
        arrowprops=dict(arrowstyle="->", color=C_VERMILION, lw=1.2, connectionstyle="arc3,rad=-0.14"),
        zorder=8,
    )

    u678 = w7["subsets"]["unseen_678"]
    gsp = w9["global_678_discrepancy_vs_frac_b20"]
    cA = w9["conditional_n_valid_ge_1_live_joint_bit20"]["cohorts"]["A_high_fm_spec_ge_10msun_and_10x_ast"]

    ax2.text(
        4.2e-5,
        19.5,
        f"Live ESA DR4 Joint Audit (N=678 unseen):\n"
        f"- {u678['per_transit']['n_bit20_and_valid_true']:,}/{u678['per_transit']['n_rv_validity_flag_true']:,} (20.83%) valid transits\n"
        f"  carry Bit 20 & valid=True & inv=0\n"
        f"- {u678['per_target']['n_targets_joint_bit20_and_valid_true']}/678 (64.16%) targets (vs 0% inv2048)\n"
        f"- Spearman rho = +{gsp['spearman_rho']:.3f} (p = 1.7e-51)",
        fontsize=7.45,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.28", facecolor=C_LIGHT, edgecolor="#CBD5E1", lw=0.95),
        va="top",
    )
    ax2.text(
        16.0,
        0.048,
        f"f_spec >= 10, >=10x f_ast:\n"
        f"{cA['n_with_joint_b20_valid']}/{cA['n_outliers_with_valid_rv']} (100%) valid-RV\n"
        f"outliers carry joint Bit 20\n"
        f"med 66.7% vs 16.2% peers\n"
        f"MWU p = 3.0e-22\n"
        f"100k perm p = 1e-5",
        fontsize=7.1,
        color=C_VERMILION,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#FFF7ED", edgecolor="#FDBA74", lw=0.9),
        va="center",
    )

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(2.5e-5, 1.2e4)
    ax2.set_ylim(0.006, 26.0)
    ax2.set_xlabel(r"Spectroscopic Mass Function $f_{M,\mathrm{spec}}$ ($M_\odot$, parallax-independent)")
    ax2.set_ylabel(r"Astrometric Mass Function $f_{M,\mathrm{ast}}$ ($M_\odot$)")
    ax2.set_title(r"(b) Trap 4: Live Same-Row (Bit 20 & valid=True & inv=0) Co-Occurrence", pad=10)
    ax2.grid(True, which="major", alpha=0.55)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.49, -0.15), ncol=2, fontsize=7.6, frameon=True)

    fig.suptitle(
        "Gaia DR4 Non-Single-Star Silent-Zero IPD & Live RVS Bit 20 Co-Occurrence (689 Pure-Orbital Sources)",
        fontsize=12.1,
        fontweight="bold",
        y=1.01,
    )
    return save_clean(fig, out_dir / "fig3_gaia_dr4_nss_silent_zero_and_rvs_bit20.png")


def build_fig4(tzw: Dict[str, Any], agg: Dict[str, Any], out_dir: Path) -> Dict[str, Any]:
    """Figure 4 (v2): Reconciled TESS-SPOC PDCSAP, ZTF 2D extinction plane (R^2_LOO=0.928), & 675-config unWISE W3 budget."""
    w6 = tzw["closures"]["W6"]
    w13 = tzw["closures"]["W13"]
    w18 = tzw["closures"]["W18"]
    ztf_agg = agg["ztf_expid320253966_18peers_relative"]

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.5, 5.7), gridspec_kw={"width_ratios": [1.0, 1.08, 1.15]})
    fig.subplots_adjust(wspace=0.33)

    # --- Panel (a): Reconciled TESS-SPOC PDCSAP vs. Gaia T_pred & TIC Tmag ---
    s1 = w6["stars"]["2915587528976642560"]
    s2 = w6["stars"]["5025084081026682880"]
    spoc1 = [p for p in s1["live_mast_products"] if p["product"] == "TESS-SPOC"][0]
    spoc2 = [p for p in s2["live_mast_products"] if p["product"] == "TESS-SPOC"][0]

    # Offsets relative to held-out Gaia T_pred (mag)
    stars_a = [
        ("TIC 33418451\n(DR4 2915..., S32)\nT_pred = 12.494",
         s1["apparent_screening_offset_mag"],
         spoc1["nominal_tmag_zp20p44_pdcsap"] - s1["held_out_gaia_physical_tess_vega_mag"],
         s1["tic_v8_tmag"] - s1["held_out_gaia_physical_tess_vega_mag"]),
        ("TIC 33574977\n(DR4 5025..., S03)\nT_pred = 12.505",
         s2["apparent_screening_offset_mag"],
         spoc2["nominal_tmag_zp20p44_pdcsap"] - s2["held_out_gaia_physical_tess_vega_mag"],
         s2["tic_v8_tmag"] - s2["held_out_gaia_physical_tess_vega_mag"]),
    ]

    ax1.axhspan(-0.10, 0.10, color=C_GREEN, alpha=0.11, zorder=1, label="TESS ZP 20.44 scatter (+-0.10 mag)")
    ax1.axhline(0.0, color=C_BLACK, linestyle="-", linewidth=0.95, zorder=2)

    xa = np.arange(len(stars_a))
    wa = 0.24
    v_app = [r[1] for r in stars_a]
    v_spoc = [r[2] for r in stars_a]
    v_tic = [r[3] for r in stars_a]

    ax1.bar(xa - wa, v_app, width=wa, color=C_VERMILION, edgecolor=C_BLACK, linewidth=0.8, zorder=4,
            label="Apparent QLP / screening offset")
    ax1.bar(xa, v_spoc, width=wa, color=C_BLUE, edgecolor=C_BLACK, linewidth=0.8, zorder=4,
            label="Independent TESS-SPOC PDCSAP (12.437)")
    ax1.bar(xa + wa, v_tic, width=wa, color=C_GREEN, edgecolor=C_BLACK, linewidth=0.8, zorder=4,
            label="TIC v8 Tmag (Gaia-derived ref)")

    for xi, va, vs, vt in zip(xa, v_app, v_spoc, v_tic):
        ax1.text(xi - wa, va - 0.020, f"{va:+.3f}", ha="center", va="top", fontsize=7.8, color=C_VERMILION, fontweight="bold")
        ax1.text(xi, vs - 0.020, f"{vs:+.3f}", ha="center", va="top", fontsize=7.8, color=C_BLUE, fontweight="bold")
        ax1.text(xi + wa, vt + 0.015, f"{vt:+.3f}", ha="center", va="bottom", fontsize=7.8, color="#065F46", fontweight="bold")

    ax1.text(
        0.50,
        0.97,
        "Independent SPOC e-/s (CROWDSAP>0.96,\nFLFRCSAP~0.71) gives T = 12.437 mag in\n"
        "observed SPOC sectors (no -0.25/-0.51).\nLate QLP Q=0 SAP_BKG: S98 22.6k, S97 139k.",
        transform=ax1.transAxes,
        fontsize=7.2,
        color=C_BLACK,
        ha="center",
        va="top",
        bbox=dict(boxstyle="round,pad=0.24", facecolor=C_LIGHT, edgecolor="#CBD5E1", lw=0.9),
        zorder=8,
    )

    ax1.set_xticks(xa)
    ax1.set_xticklabels([r[0] for r in stars_a], fontsize=8.3)
    ax1.set_ylim(-0.62, 0.44)
    ax1.set_ylabel(r"Offset vs. Held-Out Gaia $T_{\mathrm{pred}}$ (mag)")
    ax1.set_title("(a) TESS-SPOC PDCSAP Reconciliation", pad=10)
    ax1.grid(True, axis="y", alpha=0.55)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=1, fontsize=7.5, frameon=True)

    # --- Panel (b): ZTF expid 320253966 2D Spatial Extinction Plane ---
    peers = np.asarray(ztf_agg["peers"], dtype=float)  # dx_kpx, dy_kpx, delta, err, sep_as
    c0, cx, cy = ztf_agg["plane_c0_cx_cy"]
    pred_p = c0 + cx * peers[:, 0] + cy * peers[:, 1]
    obs_p = peers[:, 2]
    err_p = peers[:, 3]
    sep_p = peers[:, 4]

    t_pred = w13["spatial_extinction_2d_plane_regression"]["c0_predicted_at_target_mag"]
    t_pred_se = w13["spatial_extinction_2d_plane_regression"]["c0_formal_se_mag"]
    t_obs = ztf_agg["target_delta_mag"]
    t_err = ztf_agg["target_err_mag"]
    p_med = w13["native_single_frame_psf"]["peer_median_delta_mag"]

    grid_z = np.linspace(0.055, 0.255, 100)
    ax2.plot(grid_z, grid_z, color=C_BLUE, linestyle="-", linewidth=1.6, zorder=2, label="1:1 2D CCD extinction plane")
    ax2.fill_between(grid_z, grid_z - 0.0125, grid_z + 0.0125, color=C_SKY, alpha=0.16, zorder=1,
                     label="Out-of-sample LOO RMS (+-0.0125 mag)")
    ax2.axhline(p_med, color=C_SLATE, linestyle="--", linewidth=1.2, zorder=2,
                label=f"Naive constant peer median (+{p_med:.3f} mag)")

    near_m = sep_p <= 420.0
    far_m = ~near_m
    ax2.errorbar(pred_p[far_m], obs_p[far_m], yerr=err_p[far_m], fmt="o", color=C_SLATE, markersize=5.2,
                 elinewidth=1.0, capsize=2.5, alpha=0.85, zorder=4, label="Same-CCD peers (N=15, >420\")")
    ax2.errorbar(pred_p[near_m], obs_p[near_m], yerr=err_p[near_m], fmt="s", color=C_ORANGE, markeredgecolor=C_BLACK,
                 markersize=6.2, elinewidth=1.1, capsize=2.5, zorder=5, label="3 nearest peers (217-408\")")
    ax2.errorbar([t_pred], [t_obs], xerr=[t_pred_se], yerr=[t_err], fmt="*", color=C_VERMILION, markeredgecolor=C_BLACK,
                 markersize=12.5, elinewidth=1.4, capsize=3.0, zorder=7, label="Target DR4 4004... (+0.07 sigma)")

    # Vertical double-arrow showing collapse from naive 2.49 sigma (+0.103 mag) to +0.07 sigma
    ax2.annotate(
        "",
        xy=(t_pred + 0.010, t_obs),
        xytext=(t_pred + 0.010, p_med),
        arrowprops=dict(arrowstyle="<->", color=C_VERMILION, lw=1.25),
        zorder=6,
    )
    ax2.text(t_pred + 0.013, 0.5 * (t_obs + p_med), "Naive\n+0.103\n(2.49 $\\sigma$)", fontsize=7.2,
             color=C_VERMILION, fontweight="bold", va="center", ha="left")

    z_reg = w13["spatial_extinction_2d_plane_regression"]
    ax2.text(
        0.04,
        0.96,
        "ZTF expid 320253966 (airmass 2.58):\n"
        f"2D plane R^2 = {z_reg['in_sample_r_squared']:.3f}, R^2_LOO = {z_reg['loo_cv_r_squared']:.3f}\n"
        f"Pred at target: +{t_pred:.4f} +- {t_pred_se:.4f} mag\n"
        f"Obs at target:  +{t_obs:.4f} +- {t_err:.4f} mag\n"
        f"Residual: +{z_reg['target_2d_plane_residual_mag']:.4f} mag (+{z_reg['target_2d_plane_z_sigma']:.3f} sigma,\n"
        f"emp. rank p={z_reg['target_empirical_p_two_sided']:.4f})",
        transform=ax2.transAxes,
        fontsize=7.25,
        color=C_BLACK,
        va="top",
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#F0F9FF", edgecolor=C_BLUE, lw=0.95),
    )

    ax2.set_xlim(0.058, 0.258)
    ax2.set_ylim(0.058, 0.262)
    ax2.set_xlabel(r"2D CCD Extinction Plane Prediction $\hat{\Delta r}(x, y)$ (mag)")
    ax2.set_ylabel(r"Observed Native Single-Frame $\Delta r$ (mag)")
    ax2.set_title("(b) ZTF 2D Cloud Gradient Collapse (N=18 Peers)", pad=10)
    ax2.grid(True, alpha=0.55)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=2, fontsize=7.2, frameon=True)

    # --- Panel (c): 675-Config 4-Factor unWISE W3 Uncertainty Budget ---
    u18 = w18["live_unwise_allwise_w3_4factor_uncertainty_propagation"]
    b_obj = u18["baseline_fit_wf1p0_point_gal_0shift_free_plane"]
    base = b_obj["host_flux_fraction"] * 100.0
    base_se = b_obj["host_fraction_stat_se"] * 100.0
    base_sig = b_obj["host_excess_stat_only_sigma"]
    rho_hg = b_obj["flux_anticorrelation_rho"]
    phot = w18["allwise_and_photosphere_reference"]["photosphere_fraction_of_allwise_w3"] * 100.0
    sens = u18["one_axis_systematic_sensitivity_half_spans_on_host_fraction"]
    grid_s = u18["full_4factor_grid_summary"]
    bud = u18["combined_stat_plus_sys_error_budget"]

    gal_ext_pct = (1.0 - (b_obj["host_flux_fraction"] + sens["galaxy_extended_morphology_1p0x_to_1p30x_one_sided_shift"])) * 100.0
    g_lo, g_med, g_hi = [v * 100.0 for v in grid_s["host_fraction_min_med_max"]]
    s_lo, s_hi = grid_s["stat_only_host_excess_sigma_min_max"]

    # Bars: (label, low_pct, high_pct, color, note)
    rows_c = [
        (f"Baseline Stat SE\n(rho = {rho_hg:.3f})",
         base - bud["host_fraction_stat_se"] * 100.0,
         base + bud["host_fraction_stat_se"] * 100.0,
         C_BLUE, f"+/-{base_se:.1f}% ({base_sig:+.2f} $\\sigma$)"),
        ("PSF FWHM\n(0.8-1.2x)",
         base - sens["psf_fwhm_0p8x_to_1p2x"] * 100.0,
         base + sens["psf_fwhm_0p8x_to_1p2x"] * 100.0,
         C_SKY, f"+/-{sens['psf_fwhm_0p8x_to_1p2x']*100.0:.1f}%"),
        ("Sky Background\n(3 models)",
         base - sens["sky_background_model_ann_const_plane"] * 100.0,
         base + sens["sky_background_model_ann_const_plane"] * 100.0,
         C_SKY, f"+/-{sens['sky_background_model_ann_const_plane']*100.0:.1f}%"),
        ("Centroid Shift\n(+-0.3\" / +-0.5\")",
         base - sens["astrometric_centroid_along_axis_pm_0p5as"] * 100.0,
         base + sens["astrometric_centroid_along_axis_pm_0p5as"] * 100.0,
         C_PURPLE, f"+/-{sens['astrometric_centroid_along_axis_pm_0p3as']*100.0:.1f}% (+/-{sens['astrometric_centroid_along_axis_pm_0p5as']*100.0:.1f}%)"),
        ("Extended Galaxy\n(1.0-1.30x)",
         base + sens["galaxy_extended_morphology_1p0x_to_1p30x_one_sided_shift"] * 100.0,
         base,
         C_ORANGE, f"{sens['galaxy_extended_morphology_1p0x_to_1p30x_one_sided_shift']*100.0:.1f}% (gal -> {gal_ext_pct:.1f}%)"),
        (f"675-Config Sys\nEnvelope (med {g_med:.1f}%)",
         g_lo,
         g_hi,
         C_VERMILION, f"[{g_lo:+.1f}%, {g_hi:+.1f}%]"),
    ]

    yc = np.arange(len(rows_c))[::-1]
    ax3.axvline(phot, color=C_GREEN, linestyle="--", linewidth=1.6, zorder=2,
                label=f"Bare photosphere ({phot:.1f}% of W3)")
    ax3.axvline(base, color=C_BLACK, linestyle=":", linewidth=1.25, zorder=2,
                label=f"Baseline WLS host ({base:.1f}%)")

    for i, (yi, (lbl, lo, hi, col, note)) in enumerate(zip(yc, rows_c)):
        bh = 0.50 if i in (0, 5) else 0.42
        ax3.barh(yi, hi - lo, left=lo, height=bh, color=col, alpha=0.80, edgecolor=C_BLACK, linewidth=0.75, zorder=4)
        if i == 3:
            # Overlay inner +-0.3" centroid span in darker shade
            lo3 = base - sens["astrometric_centroid_along_axis_pm_0p3as"] * 100.0
            hi3 = base + sens["astrometric_centroid_along_axis_pm_0p3as"] * 100.0
            ax3.barh(yi, hi3 - lo3, left=lo3, height=bh, color="#7E22CE", alpha=0.55, edgecolor=C_BLACK, linewidth=0.6, zorder=5)
        ax3.text(hi + 1.4, yi, note, va="center", ha="left", fontsize=7.2, color=C_BLACK,
                 fontweight="bold" if i in (4, 5) else "normal")

    ax3.scatter([g_med], [yc[5]], s=44, color="white",
                edgecolor=C_BLACK, linewidth=1.0, marker="D", zorder=6)

    ax3.text(
        0.50,
        0.04,
        "DR4 5738295836120508800 (galaxy 2.75\", p_gal=0.90, 17x17):\n"
        f"Stat SE: {base:.1f} +/- {base_se:.1f}% ({base_sig:+.2f} sigma); 675-config sys\n"
        f"envelope: {g_lo:+.1f}% to {g_hi:+.1f}% (stat-only [{s_lo:+.2f}, {s_hi:+.2f}] sigma).",
        transform=ax3.transAxes,
        ha="center",
        va="bottom",
        fontsize=7.0,
        color=C_BLACK,
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#FFF7ED", edgecolor=C_ORANGE, lw=0.9),
    )

    ax3.set_yticks(yc)
    ax3.set_yticklabels([r[0] for r in rows_c], fontsize=7.7)
    ax3.set_xlim(-10.0, 92.0)
    ax3.set_ylim(-1.65, 5.75)
    ax3.set_xlabel("Host Star Share of Total AllWISE W3 Flux (%)")
    ax3.set_title("(c) 675-Config 4-Factor unWISE W3 Budget", pad=10)
    ax3.grid(True, axis="x", alpha=0.55)
    ax3.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, fontsize=7.4, frameon=True)

    fig.suptitle(
        "Cross-Survey Calibration & Attribution Closure: TESS-SPOC, ZTF 2D Cloud Plane, & unWISE W3",
        fontsize=12.1,
        fontweight="bold",
        y=1.01,
    )
    return save_clean(fig, out_dir / "fig4_cross_survey_qlp_ztf_neowise_workflow.png")


def _build_views_from_evidence_json(
    ev: Dict[str, Any], agg: Dict[str, Any]
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Construct exact plotting views solely from the public evidence JSON + plot aggregates."""
    pillars = ev["pillars"]
    p1 = pillars["pillar_1_gaia_dr4_bprp_same_transit_and_dpac_3regime_audit"]
    p2 = pillars["pillar_2_tess_s110_pointing_s64_bleed_column_and_60_90as_wings"]
    p3 = pillars["pillar_3_gaia_dr4_asymmetric_silent_zero_ipd_nss_trap"]
    p4 = pillars["pillar_4_gaia_dr4_rvs_joint_bit20_valid_and_bit54_scaling"]
    p5 = pillars["pillar_5_cross_survey_spoc_ztf_2d_loo_and_unwise_w3_budget"]

    def _wrap_regime(reg: Dict[str, Any]) -> Dict[str, Any]:
        if "w1_matching_modes" in reg:
            return reg
        wrapped = dict(reg)
        wrapped["w1_matching_modes"] = {
            "exact_transit_id": reg["exact_transit_id"],
            "dt_le_0p002d": reg["dt_le_0p002d"],
            "dt_le_0p15d": reg["dt_le_0p15d"],
        }
        return wrapped

    tr = p1["three_regime_exact_transit_id_results"]
    i358 = dict(p1["triggered_published_real_variables_i358_validation"])
    if "rescued_by_color_eq1_examples" not in i358:
        i358["rescued_by_color_eq1_examples"] = i358["rescued_extreme_red_mira_examples"]

    w7_ev = dict(p4["live_joint_bit20_and_rv_validity_flag_audit_w7"])
    if "table7_per_target_joint_audit" not in w7_ev:
        w7_ev["table7_per_target_joint_audit"] = w7_ev["v1_table7_5_stars_forensic_erratum_audit"]

    gaia_view: Dict[str, Any] = {
        "weakness_1_exact_transit_id_and_dpac_flag_audit": {
            "three_regime_w1_exact_tid_vs_0p002d_vs_0p15d": {
                "regime1_xp_only_v1_like": _wrap_regime(tr["regime1_xp_only_v1_like"]),
                "regime2_hw_clean_keep_bit7": _wrap_regime(tr["regime2_hw_clean_keep_bit7"]),
                "regime3_strict_all_dpac_zero": _wrap_regime(tr["regime3_strict_all_dpac_zero"]),
            },
            "part1_table2_and_table3_15_stars_exact_transit_id": p1[
                "v1_table2_and_table3_15_stars_live_exact_tid_audit"
            ],
        },
        "weakness_2_independent_validation_contam_and_color_eq1": {
            "part_a_triggered_published_real_variables_i358": i358,
        },
        "weakness_7_rvs_joint_bit20_and_rv_validity_flag": w7_ev,
        "weakness_9_epoch_matched_100k_permutations": p4[
            "epoch_matched_100k_permutations_and_mwu_w9"
        ],
        "weakness_10_orbital_689_678_cohort_provenance_and_trap3_erratum": {
            "trap3_exact_null_ruwe_correction": p3["trap3_corrected_recovery_counts"],
        },
    }

    w8_ev = dict(p2["wide_wing_60_to_90as_prf_and_centroid_closure_w8"])
    if "targets" not in w8_ev:
        w8_grids = agg.get("pillar_2_w8_psf_aperture_grids")
        if not w8_grids:
            raise KeyError(
                "Missing 'pillar_2_w8_psf_aperture_grids' in plot aggregates JSON required for standalone Figure 2."
            )
        w8_ev["targets"] = {
            sid: {"psf_aperture_contamination_grid": grid}
            for sid, grid in w8_grids.items()
        }

    tzw_view: Dict[str, Any] = {
        "closures": {
            "W6": p5["tess_qlp_vs_independent_spoc_closure_w6"],
            "W8": w8_ev,
            "W12": p2["s110_cross_camera_and_reproducible_7x7_recipe_w12"],
            "W13": p5["ztf_2d_spatial_extinction_plane_loo_closure_w13"],
            "W14": p2["s64_live_15x15_saturated_bleed_column_closure_w14"],
            "W18": p5["unwise_w3_675config_4factor_uncertainty_budget_w18"],
        }
    }
    return gaia_view, tzw_view


def main() -> int:
    script_dir = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--evidence",
        type=Path,
        default=script_dir.parent / "VALENCY_PAPER1_VERIFIED_EVIDENCE_TABLES_20261228.json",
        help="Public evidence tables JSON shipped with this repository.",
    )
    ap.add_argument(
        "--aggregates",
        type=Path,
        default=script_dir / "valency_paper1_plot_aggregates_20261228.json",
        help="Public plot aggregates JSON shipped in figures/.",
    )
    ap.add_argument(
        "--gaia-closure",
        type=Path,
        default=None,
        help="Optional override: raw Gaia closure JSON (not needed for standalone reproduction).",
    )
    ap.add_argument(
        "--tzw-closure",
        type=Path,
        default=None,
        help="Optional override: raw TESS/ZTF/WISE closure JSON (not needed for standalone reproduction).",
    )
    ap.add_argument("--out-dir", type=Path, default=script_dir)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    agg = json.loads(args.aggregates.read_text(encoding="utf-8"))

    if args.gaia_closure is not None and args.tzw_closure is not None:
        gaia = json.loads(args.gaia_closure.read_text(encoding="utf-8"))
        tzw = json.loads(args.tzw_closure.read_text(encoding="utf-8"))
    else:
        ev = json.loads(args.evidence.read_text(encoding="utf-8"))
        gaia, tzw = _build_views_from_evidence_json(ev, agg)
        if args.gaia_closure is not None:
            gaia = json.loads(args.gaia_closure.read_text(encoding="utf-8"))
        if args.tzw_closure is not None:
            tzw = json.loads(args.tzw_closure.read_text(encoding="utf-8"))

    configure_style()
    manifest = [
        build_fig1(gaia, args.out_dir),
        build_fig2(tzw, agg, args.out_dir),
        build_fig3(gaia, agg, args.out_dir),
        build_fig4(tzw, agg, args.out_dir),
    ]
    print(json.dumps({"status": "PASS", "figures": manifest}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
